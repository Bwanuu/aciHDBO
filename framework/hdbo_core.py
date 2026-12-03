# hdbo_core.py
"""
Shared core of the HDBO benchmark (REMBO, HeSBO, ALEBO, TuRBO-1) for A/Ci parameter fitting.

A method file (rembo.py, hesbo.py, alebo.py, turbo.py) contains only what defines that method in
its publication: the search space / embedding, the GP kernel and how its hyperparameters are fit,
the acquisition and how it is optimized, and method-specific state (e.g. TuRBO's trust region).
Everything else lives here, so it is literally the same code for every method:

  Problem       aci_problem.ACiProblem (or a synthetic test problem): a method proposes
                z in [-1, 1]^D and gets chi^2 back. z = -1 / +1 are the lower / upper bounds of
                ln k, so every evaluated k lies inside its bounds (checked on every evaluation)
  Budget        n_init initial points + max_evals further evaluations. TuRBO's restart designs
                count against the same budget
  Design        n_init scrambled-Sobol points (seeded), drawn in the method's own search space
  GP targets    g = log(chi^2 + log_eps); failed simulations (chi^2 = inf) get the worst finite g;
                standardized to mean 0 / sd 1 over the training set
  Training set  the method's data pool (all points; TuRBO: points since its last restart),
                capped at gp_max_points = the gp_keep_best lowest-chi^2 points + the most recent
  Refit         the GP is rebuilt on the current training set before EVERY proposal, so every new
                point is used immediately. Hyperparameters are re-optimized on the first GP-based
                proposal, then every refit_every GP-based proposals, and whenever a method forces
                it (TuRBO restart, REMBO Algorithm 3). A refit starts from the previous
                hyperparameters (warm start) unless the method resets them
  Acquisition   shared effort settings acq_restarts / acq_raw_samples
  Saving        the whole workspace, atomically, every save_every evaluations, on SIGTERM and on
                Python errors; exact resume (RNG states are saved); per-evaluation CSV log with the
                optimizer time and the simulation time recorded separately; the simulated A/Ci curve
                of every evaluation is kept, so RMSE / WRMSE need no re-simulation

How a method plugs in (see BaseHDBO): subclass it, set x_dim (dimension of the GP inputs), and
implement suggest(), fit_hypers(), build_model(); optionally observe(), data_pool(), config(),
mapping(). suggest() must not change any attribute: it returns a Proposal whose `commit` dict is
applied only after the evaluation has been recorded. That is what makes resume exact.
"""
import argparse
import csv
import hashlib
import math
import os
import pickle
import re
import signal
import sys
import time
from dataclasses import dataclass, field, asdict

import numpy as np
import torch

DTYPE = torch.float64
torch.set_num_threads(int(os.environ.get("SLURM_CPUS_PER_TASK", "1")))

BOUND_TOL = 1e-6   # a proposal may exceed |z| = 1 by at most this much (rounding); it is then clipped


# ======================================================================================
# Shared settings
# ======================================================================================
@dataclass
class SharedSettings:
    """Settings that are identical for every method in the benchmark."""
    n_init: int = 100            # initial design size (TuRBO: also the size of each restart design)
    refit_every: int = 5         # hyperparameters re-optimized every this many GP-based proposals
    gp_max_points: int = 800     # cap on the GP training set
    gp_keep_best: int = 200      # ... of which this many are the lowest-chi^2 points
    log_eps: float = 1e-6        # GP models log(chi^2 + log_eps)
    acq_restarts: int = 10       # acquisition optimizer: number of local optimizations
    acq_raw_samples: int = 512   # acquisition optimizer: random points used to pick the starts

    def validate(self):
        if self.n_init < 2:
            raise ValueError("n_init must be >= 2")
        if self.refit_every < 1:
            raise ValueError("refit_every must be >= 1 (1 = every iteration)")
        if not (0 <= self.gp_keep_best < self.gp_max_points):
            raise ValueError("need 0 <= gp_keep_best < gp_max_points")
        if self.log_eps <= 0:
            raise ValueError("log_eps must be > 0")
        return self


# ======================================================================================
# Small helpers shared by the methods
# ======================================================================================
def seeded_generator(seed):
    """A private torch.Generator for drawing a method's embedding (A, hash, B) from the seed alone."""
    return torch.Generator().manual_seed(int(seed))


def sobol_design(n, lower, upper, seed):
    """n scrambled-Sobol points in the box [lower, upper]; torch float64 tensor of shape (n, dim)."""
    lower = torch.as_tensor(lower, dtype=DTYPE).reshape(-1)
    upper = torch.as_tensor(upper, dtype=DTYPE).reshape(-1)
    eng = torch.quasirandom.SobolEngine(dimension=lower.numel(), scramble=True, seed=int(seed))
    u = eng.draw(int(n), dtype=DTYPE)
    return lower + u * (upper - lower)


def transform_objective(f, log_eps):
    """g = log(chi^2 + eps); failed evaluations (inf/nan) get the worst finite g of the same set."""
    f = np.asarray(f, dtype=float)
    ok = np.isfinite(f)
    g = np.empty_like(f)
    g[ok] = np.log(np.maximum(f[ok], 0.0) + log_eps)
    g[~ok] = g[ok].max() if ok.any() else 0.0
    return g


def select_training(g, max_points, keep_best):
    """Indices kept for the GP: all if n <= max_points, else the keep_best lowest g + the most recent."""
    n = len(g)
    if n <= max_points:
        return np.arange(n)
    best = np.argsort(g, kind="stable")[:keep_best]
    recent = np.arange(n - (max_points - keep_best), n)
    return np.union1d(best, recent)


def standardize(g):
    mu = float(np.mean(g))
    sd = float(np.std(g))
    if not np.isfinite(sd) or sd <= 0:
        sd = 1.0
    return (g - mu) / sd, mu, sd


class GrowArray:
    """Row-appendable float64 array (amortized O(1) appends); pickles only the filled rows."""

    def __init__(self, width):
        self.width = int(width)
        self._a = np.empty((64, self.width), dtype=np.float64)
        self.n = 0

    def append(self, row):
        row = np.asarray(row, dtype=np.float64).reshape(-1)
        if row.shape[0] != self.width:
            raise ValueError(f"row has length {row.shape[0]}, expected {self.width}")
        if self.n == self._a.shape[0]:
            self._a = np.concatenate([self._a, np.empty_like(self._a)], axis=0)
        self._a[self.n] = row
        self.n += 1

    @property
    def data(self):
        return self._a[: self.n]

    def __len__(self):
        return self.n

    def __getstate__(self):
        return {"width": self.width, "rows": self._a[: self.n].copy()}

    def __setstate__(self, state):
        self.width = state["width"]
        rows = state["rows"]
        self._a = np.empty((max(64, 2 * len(rows)), self.width), dtype=np.float64)
        self._a[: len(rows)] = rows
        self.n = len(rows)


@dataclass
class Proposal:
    """What suggest() returns. Nothing on the optimizer changes until the point has been evaluated."""
    x: object                  # GP-input coordinates of the point (length x_dim)
    z: np.ndarray              # the point in [-1, 1]^D that is evaluated
    phase: str                 # "init", "bo", "restart" (TuRBO), ...
    gp_based: bool = False     # proposed by a GP model (counts for the refit schedule)
    refit: bool = False        # hyperparameters were re-optimized for this proposal
    commit: dict = field(default_factory=dict)   # attributes set on the optimizer after evaluation
    info: str = ""             # short text for the log (e.g. trust-region length)


@dataclass
class GPState:
    """Result of BaseHDBO.prepare_model(): the model for this proposal and what went into it."""
    model: object
    hypers: dict
    refit: bool
    X: torch.Tensor            # training inputs (after the cap)
    t: torch.Tensor            # standardized training targets (n, 1)
    best_t: float              # min of t (EI incumbent, minimization)
    idx: np.ndarray            # evaluation indices of the training set
    g_mean: float
    g_sd: float


# ======================================================================================
# Base optimizer
# ======================================================================================
class BaseHDBO:
    """
    Minimizes objective(z), z in [-1, 1]^D. Subclasses implement:

      suggest() -> Proposal                      next point; must not modify self
      fit_hypers(X, t, init) -> dict             maximize the method's hyperparameter objective;
                                                 init = previous hypers (warm start) or None
      build_model(X, t, hypers) -> model         GP conditioned on (X, t) with fixed hypers
      observe(proposal, f)                       optional: update method state after an evaluation
      data_pool() -> index array or None         optional: which evaluations the GP may use (None = all)
      config() -> dict, mapping() -> dict        optional: settings / embedding arrays for saving
      describe_state() -> str                    optional: one-line state for the log

    Hyperparameters must be a dict of plain tensors/floats (picklable, version independent).
    A GP-based suggest() gets its model from self.prepare_model(), which applies the shared
    training-set, target-transform and refit rules.
    """

    method = "base"
    transient = ("model",)   # attributes not pickled (rebuilt from data + hypers when needed)

    def __init__(self, objective, D, x_dim, settings, seed):
        self.objective = objective
        self.D, self.x_dim = int(D), int(x_dim)
        self.s = settings.validate()
        self.seed = int(seed)
        torch.manual_seed(self.seed)
        np.random.seed(self.seed % (2 ** 32))

        self._X = GrowArray(self.x_dim)   # GP-input coordinates of every evaluation
        self._Z = GrowArray(self.D)       # evaluated points in [-1, 1]^D
        self.f = []                       # chi^2 (inf = failed simulation)
        self.phase = []
        self.opt_seconds = []             # time spent choosing the point (GP fit + acquisition)
        self.eval_seconds = []            # time spent in the simulation
        self.hyper_refit = []             # True if hyperparameters were re-optimized for that point
        self.info = []
        self.curves = []                  # simulated A/Ci curve of each evaluation (None if not available)
        self.extras = []                  # per-evaluation extras from the problem (e.g. steady-state flags)

        self.hypers = None                # current hyperparameters (dict)
        self.force_refit = False
        self.since_refit = None           # GP-based proposals made with the current hyperparameters
        self.n_gp_proposals = 0
        self.n_hyper_fits = 0
        self.model = None                 # last model (not saved)
        self._rng_at_step_start = None

    # ---------------- to be implemented by the method ----------------
    def suggest(self):
        raise NotImplementedError

    def fit_hypers(self, X, t, init):
        raise NotImplementedError

    def build_model(self, X, t, hypers):
        raise NotImplementedError

    def observe(self, proposal, f):
        pass

    def data_pool(self):
        return None

    def config(self):
        return {}

    def mapping(self):
        return {}

    def describe_state(self):
        return ""

    # ---------------- data access ----------------
    @property
    def n_evals(self):
        return len(self.f)

    @property
    def X(self):
        return self._X.data

    @property
    def Z(self):
        return self._Z.data

    def best(self, pool=None):
        """(index, chi^2) of the best evaluation (optionally within an index pool)."""
        f = np.asarray(self.f, dtype=float)
        idx = np.arange(len(f)) if pool is None else np.asarray(pool, dtype=int)
        if len(idx) == 0:
            return -1, float("inf")
        i = int(idx[np.argmin(f[idx])])
        return i, float(f[i])

    # ---------------- shared GP pipeline ----------------
    def refit_due(self):
        return (self.hypers is None or self.force_refit or self.since_refit is None
                or self.since_refit >= self.s.refit_every)

    def training_data(self, pool=None):
        """Shared rules: log transform, failure penalty, cap (best + most recent), standardization."""
        idx_pool = np.arange(self.n_evals) if pool is None else np.asarray(pool, dtype=int)
        if len(idx_pool) == 0:
            raise RuntimeError("no data for the GP")
        g = transform_objective(np.asarray(self.f, dtype=float)[idx_pool], self.s.log_eps)
        sel = select_training(g, self.s.gp_max_points, self.s.gp_keep_best)
        t, mu, sd = standardize(g[sel])
        idx = idx_pool[sel]
        X = torch.as_tensor(self.X[idx], dtype=DTYPE)
        t = torch.as_tensor(t, dtype=DTYPE).view(-1, 1)
        return X, t, float(t.min()), idx, mu, sd

    def prepare_model(self):
        """Model for the next GP-based proposal under the shared refit schedule (does not modify self)."""
        X, t, best_t, idx, mu, sd = self.training_data(self.data_pool())
        refit = self.refit_due()
        hypers = self.fit_hypers(X, t, self.hypers) if refit else self.hypers
        model = self.build_model(X, t, hypers)
        return GPState(model=model, hypers=hypers, refit=refit, X=X, t=t, best_t=best_t, idx=idx,
                       g_mean=mu, g_sd=sd)

    # ---------------- one iteration ----------------
    def _checked_z(self, z):
        z = np.asarray(z, dtype=float).reshape(-1)
        if z.shape[0] != self.D:
            raise RuntimeError(f"{self.method} proposed z of length {z.shape[0]}, expected {self.D}")
        if not np.all(np.isfinite(z)):
            raise RuntimeError(f"{self.method} proposed a non-finite point")
        excess = float(np.max(np.abs(z)) - 1.0)
        if excess > BOUND_TOL:
            raise RuntimeError(f"{self.method} proposed a point outside the bounds (max |z| - 1 = {excess:.3g})")
        return np.clip(z, -1.0, 1.0)

    def _evaluate(self, z):
        """(chi^2, curve, extras, seconds). Uses objective.evaluate(z) -> (chi^2, curve[, extras]) when the
        problem has it; extras is a dict of small arrays (e.g. steady-state flags), stored per evaluation."""
        t0 = time.time()
        curve, extras = None, None
        try:
            if hasattr(self.objective, "evaluate"):
                out = self.objective.evaluate(z)
                val, curve = out[0], out[1]
                extras = out[2] if len(out) > 2 else None
                val = float(val)
                curve = np.asarray(curve, dtype=float).reshape(-1).copy()
            else:
                val = float(self.objective(z))
        except Exception as e:  # a crashed simulation must not end a long HPC run
            print(f"[warn] objective raised {type(e).__name__}: {e} -> recorded as failed", flush=True)
            val, curve, extras = float("inf"), None, None
        if math.isnan(val):
            val = float("inf")
        return val, curve, extras, time.time() - t0

    def step(self):
        """Propose, evaluate, record, then commit the method's state changes."""
        self._rng_at_step_start = (torch.get_rng_state(), np.random.get_state())
        t0 = time.time()
        prop = self.suggest()
        t_opt = time.time() - t0
        z = self._checked_z(prop.z)
        val, curve, extras, t_eval = self._evaluate(z)

        self._X.append(np.asarray(torch.as_tensor(prop.x, dtype=DTYPE).detach().cpu()).reshape(-1))
        self._Z.append(z)
        self.f.append(val)
        self.phase.append(prop.phase)
        self.opt_seconds.append(t_opt)
        self.eval_seconds.append(t_eval)
        self.hyper_refit.append(bool(prop.refit))
        self.info.append(prop.info)
        self.curves.append(curve)
        if not hasattr(self, "extras"):
            self.extras = [None] * (len(self.f) - 1)
        self.extras.append(extras)
        for k, v in prop.commit.items():
            setattr(self, k, v)
        if prop.gp_based:
            self.n_gp_proposals += 1
            if prop.refit:
                self.n_hyper_fits += 1
                self.since_refit = 1
                self.force_refit = False
            else:
                self.since_refit += 1
        self.observe(prop, val)
        self._rng_at_step_start = None
        return prop, val

    def rng_state_for_saving(self):
        """RNG states that reproduce the next step exactly, even if saved mid-iteration."""
        if self._rng_at_step_start is not None:
            return {"torch": self._rng_at_step_start[0], "numpy": self._rng_at_step_start[1]}
        return {"torch": torch.get_rng_state(), "numpy": np.random.get_state()}

    # ---------------- pickling ----------------
    def __getstate__(self):
        state = self.__dict__.copy()
        for k in self.transient:
            if k in state:
                state[k] = None
        return state

    def __setstate__(self, state):
        self.__dict__.update(state)


# ======================================================================================
# Saving and loading
# ======================================================================================
def _atomic_write(write_fn, path, suffix=".tmp"):
    """Write to a temporary file, then rename: an interrupted save never damages the previous file."""
    tmp = path + suffix
    write_fn(tmp)
    os.replace(tmp, path)


def _environment():
    import platform
    import scipy
    import gpytorch
    import botorch
    return {
        "python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
        "torch": torch.__version__, "gpytorch": gpytorch.__version__, "botorch": botorch.__version__,
        "host": platform.node(), "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
        "slurm_array_task_id": os.environ.get("SLURM_ARRAY_TASK_ID"),
        "saved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    }


def results_dict(opt, problem):
    """Plain arrays: everything needed for analysis without the code."""
    f = np.asarray(opt.f, dtype=float)
    Z = opt.Z.copy()
    i_best = int(np.argmin(f)) if len(f) else -1
    res = {
        "method": opt.method, "z_samples": Z, "x_samples": opt.X.copy(), "chi2": f,
        "best_chi2_so_far": np.minimum.accumulate(f) if len(f) else f,
        "phase": np.asarray(opt.phase, dtype=str),
        "opt_seconds": np.asarray(opt.opt_seconds, dtype=float),
        "eval_seconds": np.asarray(opt.eval_seconds, dtype=float),
        "hyper_refit": np.asarray(opt.hyper_refit, dtype=bool),
        "best_index": i_best, "best_chi2": float(f[i_best]) if len(f) else float("inf"),
        "best_z": Z[i_best] if len(f) else np.full(opt.D, np.nan),
    }
    if hasattr(problem, "z_to_k_many"):
        K = problem.z_to_k_many(Z) if len(f) else np.empty((0, getattr(problem, "n_total", opt.D)))
        res["k_samples"] = K
        res["best_k"] = K[i_best] if len(f) else np.full(K.shape[1], np.nan)
    for name in ("param_bounds", "active_mask"):
        if hasattr(problem, name):
            res[name] = np.asarray(getattr(problem, name))
    if hasattr(problem, "model_ctx"):
        mc = problem.model_ctx
        res["true_k"] = mc["true_k"]                        # the (perturbed) values to recover
        if "ref_k" in mc:
            res["ref_k"] = mc["ref_k"]                      # reference values the boxes are built around
        if "perturbed_mask" in mc:
            res["perturbed_mask"] = np.asarray(mc["perturbed_mask"], dtype=bool)
        if mc.get("param_names") is not None:
            res["param_names"] = np.asarray(mc["param_names"], dtype=str)
    if hasattr(problem, "target_ctx"):
        for name in ("co2_range", "targetACi", "sigma_array"):
            res[name] = problem.target_ctx[name]
    curves = getattr(opt, "curves", [])
    widths = {len(c) for c in curves if c is not None}
    if len(widths) == 1:
        w = widths.pop()
        A = np.full((len(f), w), np.nan)
        for i, c in enumerate(curves):
            if c is not None:
                A[i] = c
        res["anet_curves"] = A
        if hasattr(problem, "target_ctx"):
            target = np.asarray(problem.target_ctx["targetACi"], dtype=float)
            sigma = np.asarray(problem.target_ctx["sigma_array"], dtype=float)
            ok = np.all(np.isfinite(A), axis=1)
            rmse = np.full(len(f), np.inf)
            wrmse = np.full(len(f), np.inf)
            rmse[ok] = np.sqrt(np.mean((target - A[ok]) ** 2, axis=1))
            wrmse[ok] = np.sqrt(np.mean(((target - A[ok]) / sigma) ** 2, axis=1))
            res["rmse"], res["wrmse"] = rmse, wrmse
    extras = getattr(opt, "extras", [])
    keys = sorted({k for e in extras if e for k in e})
    for key in keys:                                   # e.g. sim_steady_flags, sim_t_reached (C3-CN)
        vals = [np.asarray(e[key], dtype=float).reshape(-1) if e and key in e else None for e in extras]
        widths = {len(v) for v in vals if v is not None}
        if len(widths) == 1:
            w = widths.pop()
            A = np.full((len(f), w), np.nan)
            for i, v in enumerate(vals[:len(f)]):
                if v is not None:
                    A[i] = v
            res["sim_" + key] = A
    for k, v in opt.mapping().items():
        res["map_" + k] = np.asarray(v)
    return res


def save_workspace(path, opt, problem, run_info, with_npz=True):
    """
    Save the whole run:
      ws["optimizer"]    the complete optimizer object (data, embedding, hyperparameters, counters,
                         method state); the GP itself is rebuilt from these when needed
      ws["problem"]      the complete problem (A/Ci model, target, bounds, z -> k mapping)
      ws["run_info"]     run id, method, command-line arguments, problem settings
      ws["rng"]          random-number states (torch, numpy) for an exact resume
      ws["environment"]  package versions, host, SLURM job id, time of saving
      ws["results"]      plain arrays: z, x, k, chi^2, timings, best point, bounds, embedding, ...
    With with_npz=True a copy of ws["results"] is also written as .npz (numpy only).
    """
    results = results_dict(opt, problem)
    ws = {"optimizer": opt, "problem": problem, "run_info": run_info, "rng": opt.rng_state_for_saving(),
          "environment": _environment(), "results": results}

    def write_pickle(tmp):
        with open(tmp, "wb") as fh:
            pickle.dump(ws, fh, protocol=pickle.HIGHEST_PROTOCOL)

    _atomic_write(write_pickle, path)
    if with_npz:
        npz_path = (path[:-4] if path.endswith(".pkl") else path) + ".npz"
        _atomic_write(lambda tmp: np.savez(tmp, **results), npz_path, suffix=".tmp.npz")


def load_workspace(path):
    """ws = load_workspace("..._final.pkl"). The method file, hdbo_core.py and aci_problem.py must be importable."""
    with open(path, "rb") as fh:
        return pickle.load(fh)


def write_history_csv(path, opt, problem=None):
    f = np.asarray(opt.f, dtype=float)
    best_so_far = np.minimum.accumulate(f) if len(f) else f
    rmse = [""] * len(f)
    if problem is not None and hasattr(problem, "target_ctx"):
        target = np.asarray(problem.target_ctx["targetACi"], dtype=float)
        for i, c in enumerate(getattr(opt, "curves", [])):
            if c is not None and len(c) == len(target):
                rmse[i] = repr(float(np.sqrt(np.mean((target - c) ** 2)))) if np.all(np.isfinite(c)) else "inf"

    def write_csv(tmp):
        with open(tmp, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["eval", "phase", "chi2", "best_chi2_so_far", "rmse", "opt_seconds", "sim_seconds",
                        "hyper_refit", "info"])
            for i in range(len(f)):
                w.writerow([i + 1, opt.phase[i], repr(float(f[i])), repr(float(best_so_far[i])), rmse[i],
                            f"{opt.opt_seconds[i]:.3f}", f"{opt.eval_seconds[i]:.3f}", int(opt.hyper_refit[i]),
                            opt.info[i]])

    _atomic_write(write_csv, path)


# ======================================================================================
# Command line (shared by all method files)
# ======================================================================================
# Arguments that may differ when resuming; every other argument must match the checkpoint.
RESUME_MUTABLE_ARGS = {"max_evals", "save_every", "milestone_every", "resume", "out_dir", "dataset_xlsx", "run_id",
                       "matlab_model_dir"}


def common_argparser(description):
    ap = argparse.ArgumentParser(description=description,
                                 formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    g = ap.add_argument_group("problem (keep identical across methods)")
    g.add_argument("--dataset-xlsx", type=str, default="dataset.xlsx")
    g.add_argument("--problem-seed", type=int, default=0, help="fixes the bound shifts")
    g.add_argument("--bound-half-width", type=float, default=0.5, help="box half-width in decades")
    g.add_argument("--bound-shift", type=float, default=0.4,
                   help="max random shift of box centres in decades (0 = centred on reference k)")
    g.add_argument("--bound-margin", type=float, default=0.1,
                   help="the true k is kept at least this many decades inside its box")
    g.add_argument("--perturb-pathways", type=str, default="CBC,RES,SUC",
                   help="comma-separated name suffixes of the perturbed pathways")
    g.add_argument("--perturb-factor", type=float, default=1.5,
                   help="true k = reference k x factor for those pathways (1 = no perturbation)")
    g.add_argument("--perturb-sigma", type=float, default=0.0,
                   help="optional extra log-normal noise on the same parameters (0 = off)")
    g.add_argument("--perturb-seed", type=int, default=0, help="seed of that noise")
    g.add_argument("--test-problem", choices=["none", "branin", "hartmann6"], default="none",
                   help="run on a synthetic function hidden in D dimensions instead of the A/Ci problem")
    g.add_argument("--test-D", type=int, default=100, help="dimension D of the synthetic test problem")
    g.add_argument("--model", choices=["aci", "c3cn"], default="aci",
                   help="aci: the Python A/Ci model (aci_problem.py); c3cn: the MATLAB C3-CN model (c3cn_problem.py)")

    g = ap.add_argument_group("C3-CN model (--model c3cn; keep identical across methods)")
    g.add_argument("--matlab-model-dir", type=str, default=None,
                   help="folder with C3_CN_*.m and the py_c3cn_*.m bridge files")
    g.add_argument("--c3cn-groups", type=str, default="chloroplast_carbon_core,nitrogen_core,pr_core",
                   help="comma-separated pathway groups (base or combined, see c3cn_problem.py)")
    g.add_argument("--c3cn-classes", type=str, default="KM",
                   help="comma-separated parameter classes: KM, KI, KE, KA, OTHER, VMAX")
    g.add_argument("--c3cn-selection", choices=["all", "effective"], default="effective",
                   help="all: every positive entry of the groups/classes; effective: only entries that change the model")
    g.add_argument("--c3cn-co2-ppm", type=float, default=400.0, help="CO2 used to initialize the model")
    g.add_argument("--c3cn-o2", type=float, default=0.2640, help="chloroplast O2 (mM)")
    g.add_argument("--c3cn-light", type=float, default=1500.0, help="light (umol m-2 s-1)")
    g.add_argument("--c3cn-pathway", type=int, default=5)
    g.add_argument("--c3cn-co2-range", type=str, default="1400:80:12",
                   help="A/Ci CO2 levels in ppm: 'start:stop:n' (evenly spaced) or an explicit list '1400,1000,600'")
    g.add_argument("--c3cn-time-limit", type=float, default=0.0,
                   help="seconds per evaluation before it is recorded as failed (0 = no limit)")
    g.add_argument("--c3cn-jpattern", action="store_true",
                   help="give ode15s the Jacobian sparsity pattern (faster; off = the unchanged simulation)")

    g = ap.add_argument_group("shared optimizer settings (identical for every method)")
    g.add_argument("--seed", type=int, default=123, help="optimizer seed: embedding, Sobol design, restarts")
    g.add_argument("--n-init", type=str, default="100",
                   help="initial design size (TuRBO: also each restart): a number, or <factor>D, e.g. 2D = twice "
                        "the number of searched parameters D")
    g.add_argument("--max-evals", type=int, default=10000, help="evaluations after the initial design")
    g.add_argument("--refit-every", type=int, default=5,
                   help="re-optimize GP hyperparameters every N GP-based proposals (1 = every iteration)")
    g.add_argument("--gp-max-points", type=int, default=800, help="cap on the GP training set")
    g.add_argument("--gp-keep-best", type=int, default=200, help="lowest-chi^2 points always kept in the cap")
    g.add_argument("--acq-restarts", type=int, default=10)
    g.add_argument("--acq-raw-samples", type=int, default=512)

    g = ap.add_argument_group("saving")
    g.add_argument("--save-every", type=int, default=20, help="save the workspace every N evaluations")
    g.add_argument("--milestone-every", type=int, default=0,
                   help="also keep a separate snapshot every N evaluations (0 = off)")
    g.add_argument("--run-id", type=str, default=None)
    g.add_argument("--out-dir", type=str, default=".")
    g.add_argument("--resume", action="store_true", help="continue from <run-id>_latest.pkl if it exists")
    return ap


def resolve_n_init(spec, D=None):
    """'100' -> 100; '2D' (also '2xD', '2*D', '1.5D') -> ceil(factor * D)."""
    s = str(spec).strip()
    m = re.fullmatch(r"(\d+(?:\.\d+)?)\s*[*xX]?\s*[dD]", s)
    if m:
        if D is None:
            raise ValueError(f"--n-init {s} needs the number of parameters D")
        return max(2, int(math.ceil(float(m.group(1)) * int(D))))
    try:
        return int(s)
    except ValueError:
        raise ValueError(f"--n-init must be a number or <factor>D (e.g. 2D), got '{s}'") from None


def settings_from_args(args, D=None):
    return SharedSettings(n_init=resolve_n_init(args.n_init, D), refit_every=args.refit_every,
                          gp_max_points=args.gp_max_points,
                          gp_keep_best=args.gp_keep_best, acq_restarts=args.acq_restarts,
                          acq_raw_samples=args.acq_raw_samples).validate()


def _c3cn_co2_range(spec):
    """'start:stop:n' -> n evenly spaced levels (1400:80:12 = the previous 12 levels); else a comma list."""
    spec = spec.strip()
    if ":" in spec:
        a, b, n = spec.split(":")
        return [float(v) for v in np.linspace(float(a), float(b), int(n))]
    return [float(v) for v in spec.split(",") if v.strip()]


_C3CN_CLASS_ORDER = ("KM", "KI", "KE", "KA", "OTHER", "VMAX")


def c3cn_selection_tag(args):
    """
    '_<groups>_<classes>_<mode>' for the C3-CN run id, e.g. '_cbc-pr-starch-nitrogen_KM_eff' or
    '_full_all_allcls_all'. Group names lose '_core' and their underscores; a very long group list becomes
    'grp<hash>' (the full list is in run_info and the parameter table).
    """
    groups = [g.strip() for g in args.c3cn_groups.split(",") if g.strip()]
    gtag = "-".join((g[:-5] if g.endswith("_core") else g).replace("_", "") for g in groups)
    if len(gtag) > 60:
        gtag = "grp" + hashlib.md5(",".join(sorted(groups)).encode()).hexdigest()[:8]
    classes = {c.strip().upper() for c in args.c3cn_classes.split(",") if c.strip()}
    ctag = "allcls" if classes >= set(_C3CN_CLASS_ORDER) else "-".join(c for c in _C3CN_CLASS_ORDER if c in classes)
    mtag = "eff" if args.c3cn_selection == "effective" else "all"
    return f"_{gtag}_{ctag}_{mtag}"


def build_benchmark_problem(args):
    """(problem, problem_info). The A/Ci problem, the C3-CN model (--model c3cn), or a synthetic test function."""
    if args.test_problem != "none":
        from test_problems import EmbeddedTestProblem
        p = EmbeddedTestProblem(args.test_problem, args.test_D, problem_seed=args.problem_seed)
        return p, p.info()
    if getattr(args, "model", "aci") == "c3cn":
        if not args.matlab_model_dir:
            sys.exit("--model c3cn needs --matlab-model-dir")
        from c3cn_problem import C3CNProblem
        co2 = _c3cn_co2_range(args.c3cn_co2_range)
        p = C3CNProblem(args.matlab_model_dir, groups=args.c3cn_groups, classes=args.c3cn_classes,
                        selection=args.c3cn_selection, co2_ppm=args.c3cn_co2_ppm, o2_chl_mM=args.c3cn_o2,
                        light=args.c3cn_light, pathway=args.c3cn_pathway, co2_range=co2,
                        half_width_decades=args.bound_half_width, max_shift_decades=args.bound_shift,
                        margin_decades=args.bound_margin, problem_seed=args.problem_seed,
                        time_limit_s=args.c3cn_time_limit, use_jpattern=args.c3cn_jpattern)
        info = {"problem": "C3-CN", "problem_seed": args.problem_seed,
                "bound_half_width_decades": args.bound_half_width, "bound_max_shift_decades": args.bound_shift,
                "bound_margin_decades": args.bound_margin, "co2_ppm_levels": co2, "co2_init_ppm": args.c3cn_co2_ppm,
                "o2_chl_mM": args.c3cn_o2, "light": args.c3cn_light, "pathway": args.c3cn_pathway,
                "selection": p.selection_info(), "D_active": p.D, "n_parameters": p.n_total}
        return p, info
    from aci_problem import build_problem
    pathways = tuple(s.strip() for s in args.perturb_pathways.split(",") if s.strip())
    p = build_problem(args.dataset_xlsx, half_width_decades=args.bound_half_width,
                      max_shift_decades=args.bound_shift, problem_seed=args.problem_seed,
                      perturb_pathways=pathways, perturb_factor=args.perturb_factor,
                      perturb_sigma=args.perturb_sigma, perturb_seed=args.perturb_seed,
                      margin_decades=args.bound_margin)
    info = {"problem": "A/Ci", "problem_seed": args.problem_seed,
            "bound_half_width_decades": args.bound_half_width, "bound_max_shift_decades": args.bound_shift,
            "bound_margin_decades": args.bound_margin, "perturbation": p.model_ctx["perturbation"],
            "D_active": p.D, "n_parameters": p.n_total}
    return p, info


_STOP = {"requested": False}


def _on_sigterm(signum, frame):
    # SLURM sends SIGTERM before the time limit (and on scancel): finish the evaluation, save, exit.
    _STOP["requested"] = True


def run_main(args, *, method_label, run_tag, make_optimizer):
    """
    The run loop shared by every method.
      make_optimizer(problem, settings, args) -> BaseHDBO     builds a fresh optimizer
      run_tag                                                  method part of the default run id
    """
    signal.signal(signal.SIGTERM, _on_sigterm)
    os.makedirs(args.out_dir, exist_ok=True)
    problem, problem_info = build_benchmark_problem(args)
    settings = settings_from_args(args, D=problem.D)     # --n-init 2D needs D

    test_tag = "" if args.test_problem == "none" else f"_{args.test_problem}{args.test_D}"
    sel_tag = ""
    if args.test_problem == "none" and getattr(args, "model", "aci") == "c3cn":
        test_tag = "_c3cn"
        sel_tag = c3cn_selection_tag(args)        # e.g. _cbc-pr-starch-nitrogen_KM_eff
    run_id = args.run_id or f"{run_tag}_seed{args.seed}_ps{args.problem_seed}{test_tag}{sel_tag}"
    if not args.run_id and sel_tag and args.resume:
        # runs started before the selection was part of the id are named ..._c3cn: keep resuming those
        legacy_id = f"{run_tag}_seed{args.seed}_ps{args.problem_seed}{test_tag}"
        if (not os.path.exists(os.path.join(args.out_dir, f"{run_id}_latest.pkl"))
                and os.path.exists(os.path.join(args.out_dir, f"{legacy_id}_latest.pkl"))):
            print(f"[info] resuming the earlier run {legacy_id} (started before the selection was part of "
                  f"the run id; it keeps that name)", flush=True)
            run_id = legacy_id
    latest = os.path.join(args.out_dir, f"{run_id}_latest.pkl")
    history_csv = os.path.join(args.out_dir, f"{run_id}_history.csv")
    run_info = {"run_id": run_id, "method": method_label, "problem": problem_info,
                "dataset_xlsx": (os.path.abspath(args.dataset_xlsx)
                                 if args.test_problem == "none" and getattr(args, "model", "aci") == "aci" else None),
                "matlab_model_dir": (os.path.abspath(args.matlab_model_dir)
                                     if getattr(args, "model", "aci") == "c3cn" and args.matlab_model_dir else None),
                "shared_settings": asdict(settings), "args": vars(args)}

    if args.resume and os.path.exists(latest):
        ws = load_workspace(latest)
        if ws["run_info"]["problem"] != problem_info:
            sys.exit(f"Checkpoint {latest} was made for a different problem instance: {ws['run_info']['problem']}")
        if hasattr(problem, "param_bounds") and not np.allclose(ws["problem"].param_bounds, problem.param_bounds):
            sys.exit(f"Checkpoint {latest} has different parameter bounds (dataset changed?)")
        old, new = ws["run_info"]["args"], vars(args)
        diff = {k: (old.get(k), new.get(k)) for k in set(old) | set(new)
                if k not in RESUME_MUTABLE_ARGS and old.get(k) != new.get(k)
                and not (k == "n_init" and str(old.get(k)) == str(new.get(k)))}   # int 100 (older runs) == "100"
        if diff:
            sys.exit(f"Checkpoint {latest} was made with different settings (saved, now): {diff}")
        opt = ws["optimizer"]
        opt.objective = problem
        torch.set_rng_state(ws["rng"]["torch"])
        np.random.set_state(ws["rng"]["numpy"])
        print(f"Resumed {run_id}: {opt.n_evals} evaluations done", flush=True)
    else:
        opt = make_optimizer(problem, settings, args)

    total = settings.n_init + args.max_evals
    print(f"===== {method_label} | run {run_id} =====", flush=True)
    if hasattr(problem, "n_total") and hasattr(problem, "fixed_zero_mask"):
        print(f"parameters: {problem.n_total} total | {problem.D} active (D) | "
              f"{int(np.sum(problem.fixed_zero_mask))} fixed at 0", flush=True)
    print(f"problem: {problem_info}", flush=True)
    print(f"method settings: {opt.config()}", flush=True)
    print(f"shared settings: {asdict(settings)} | budget {total} evaluations", flush=True)
    if hasattr(problem, "write_parameter_table"):
        table_csv = os.path.join(args.out_dir, f"{run_id}_parameters.csv")
        problem.write_parameter_table(table_csv)
        print(f"parameter table (selected entries marked): {table_csv}", flush=True)

    def checkpoint(force=False):
        if force or (args.save_every and opt.n_evals % args.save_every == 0):
            save_workspace(latest, opt, problem, run_info)     # also writes <run-id>_latest.npz
            write_history_csv(history_csv, opt, problem)

    def stop_if_requested():
        if _STOP["requested"]:
            checkpoint(force=True)
            print(f"SIGTERM received: saved {latest} after {opt.n_evals} evaluations; rerun with --resume", flush=True)
            sys.exit(0)

    try:
        while opt.n_evals < total:
            prop, val = opt.step()
            _, fb = opt.best()
            extra = " | hypers re-optimized" if prop.refit else ""
            extra += f" | {prop.info}" if prop.info else ""
            print(f"{prop.phase:<7} eval {opt.n_evals:05d}/{total} | chi2={val:.6g} | best={fb:.6g} | "
                  f"opt {opt.opt_seconds[-1]:.2f}s sim {opt.eval_seconds[-1]:.2f}s{extra}", flush=True)
            checkpoint()
            if args.milestone_every and opt.n_evals % args.milestone_every == 0:
                save_workspace(os.path.join(args.out_dir, f"{run_id}_eval_{opt.n_evals:05d}.pkl"),
                               opt, problem, run_info)
            stop_if_requested()
    except SystemExit:
        raise
    except BaseException as e:
        # Any Python error (or Ctrl-C): save what has been done, then stop with the original error.
        print(f"[error] {type(e).__name__}: {e} -> saving workspace before exiting", flush=True)
        if opt.n_evals:
            checkpoint(force=True)
            print(f"Saved {latest} after {opt.n_evals} evaluations; rerun with --resume", flush=True)
        raise

    checkpoint(force=True)
    save_workspace(os.path.join(args.out_dir, f"{run_id}_final.pkl"), opt, problem, run_info)
    i_best, f_best = opt.best()
    n_init_phase = sum(1 for p in opt.phase if p == "init")
    print(f"\n===== {method_label} FINAL RESULTS =====", flush=True)
    print(f"Run ID: {run_id}")
    print(f"Evaluations: {opt.n_evals} ({n_init_phase} initial design, {opt.n_gp_proposals} GP-based, "
          f"{opt.n_evals - n_init_phase - opt.n_gp_proposals} other) | hyperparameter fits: {opt.n_hyper_fits}")
    print(f"Best chi-square: {f_best:.6g} (evaluation {i_best + 1}, {opt.phase[i_best]} phase)")
    state = opt.describe_state()
    if state:
        print(f"Final state: {state}")
    print(f"Time: optimizer {sum(opt.opt_seconds):.1f}s | simulations {sum(opt.eval_seconds):.1f}s")
    print(f"Saved: {run_id}_final.pkl (+ .npz), {run_id}_history.csv", flush=True)
    return opt