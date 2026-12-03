# turbo.py
"""
TuRBO-1 - Trust-Region Bayesian Optimization with a single trust region
Eriksson, Pearce, Gardner, Turner & Poloczek, "Scalable Global Optimization via Local Bayesian
Optimization", Advances in Neural Information Processing Systems 32 (NeurIPS 2019), arXiv:1910.01739.

Own implementation on top of hdbo_core.py, written from the paper (arXiv v4, Section 2 and
Appendices C-D) with the MIT-licensed BoTorch TuRBO-1 tutorial as implementation guidance. The
authors' reference code (github.com/uber-research/TuRBO, turbo/turbo_1.py, turbo/gp.py,
turbo/utils.py; Uber Non-Commercial License) was only read to verify defaults; no code was copied.
Where paper and reference code differ, the paper is followed unless it is silent.

TuRBO works in the full D-dimensional box (no embedding): x = u in [0, 1]^D (the paper rescales
the domain to the unit cube), and the evaluated point is z = 2 u - 1 in [-1, 1]^D.

What follows the publication
  * GP (paper App. C): Matern-5/2 kernel with ARD, constant mean, Gaussian noise, hyperparameters
    by maximum marginal likelihood without priors; bounds lengthscale [0.005, 2.0], signal variance
    [0.05, 20.0], noise variance [0.005, 0.1] (paper; the reference code uses noise [5e-4, 0.2])
  * hyperparameter fit (paper silent; reference code turbo/gp.py): 50 Adam steps with lr 0.1 from
    fixed starting values at every fit (no warm start): signal variance 1.0, lengthscales 0.5, mean 0,
    noise variance 0.01 (the reference code's 0.005 is the paper's lower bound, where the interval
    parameterization is degenerate)
  * trust region (paper Sec. 2): hyperrectangle centred at the best observation of the current
    trust region (noise-free case), side lengths L_i = lambda_i L / (prod_j lambda_j)^(1/D)
    (lambda = ARD lengthscales), clipped to the unit cube; L_init = 0.8, L_min = 2^-7,
    L_max = 1.6 (paper App. D, reference code)
  * success = the new value improves on the trust region's best value by more than 1e-3 |best|
    (paper: "improves upon x*", no tolerance given; the tolerance is the reference code's);
    tau_succ = 3 consecutive successes double L (capped at L_max), tau_fail = ceil(D/q) consecutive
    failures halve L (paper App. D; reference code ceil(max(4/q, D/q)), equal for D >= 4); q = 1.
    Success, failure and the centre use the raw chi^2 values; a failed simulation (inf) is a failure
  * restart (paper Sec. 2): when L < L_min the trust region and its data are discarded (for the
    model) and a new one starts from a fresh space-filling design with L = L_init and freshly fit
    hyperparameters; all evaluations stay in the global history
  * candidates (paper App. D): min(100 D, 5000) scrambled-Sobol points in the trust region; each
    coordinate takes the Sobol value with probability min(1, 20/D), otherwise the centre's value
  * Thompson sampling (paper Sec. 2): one exact joint draw of the latent function f over the
    candidates from the GP posterior (Cholesky); the candidate with the lowest sampled value is
    evaluated (the paper draws "a realization of the posterior function"; the reference code draws
    f plus observation noise)

Deviations (details and expected effects in README_turbo.md)
  * shared benchmark settings: initial and restart designs of n_init = 100 scrambled-Sobol points
    (paper: Latin hypercube, 20-200 points depending on the experiment; reference code docstring:
    2 D recommended); GP targets = standardized log(chi^2 + 1e-6) (reference code: raw values,
    median-centred, sd-scaled); GP training set = the trust region's points capped at 800 by the
    shared rule; hyperparameters re-fit on the shared schedule, i.e. on the first GP-based proposal
    of every trust region and then every 5 (paper / reference code: before every proposal)
  * no warm start between refits (shared default: warm start), because the reference code always
    fits from the starting values; --gp-fit lbfgs gives L-BFGS-B warm-started from the previous values
  * noise starting value 0.01 instead of the reference code's 0.005 (see above)
  * a candidate without any perturbed coordinate gets one coordinate drawn from all D (the
    reference code's randint(0, D - 1) never picks the last coordinate)
  * --ts-sampler lanczos (optional): the reference code's sampler, exact up to 2000 candidates and
    GPyTorch's Lanczos root decomposition (rank <= 100) above. Not the default: at 5000 candidates it
    was not faster here and its draws carry only about half of the posterior variance
  * --acqf ei (BoTorch-tutorial variant, not TuRBO as published): analytic log-EI for minimization
    maximized in the trust-region box with the shared optimizer settings
"""
import math
import warnings

import numpy as np
import torch

# Importing GPyTorch/linear_operator with torch 2.x prints a FutureWarning about torch.jit.script;
# it is harmless and would otherwise appear at the top of every SLURM log.
warnings.filterwarnings("ignore", message=r".*torch\.jit\.script.*deprecated", category=FutureWarning)

import gpytorch  # noqa: E402
from gpytorch.constraints import Interval  # noqa: E402
from gpytorch.kernels import MaternKernel, ScaleKernel  # noqa: E402
from gpytorch.likelihoods import GaussianLikelihood  # noqa: E402
from gpytorch.means import ConstantMean  # noqa: E402
from gpytorch.mlls import ExactMarginalLogLikelihood  # noqa: E402
from torch.quasirandom import SobolEngine  # noqa: E402

from botorch.acquisition.analytic import LogExpectedImprovement  # noqa: E402
from botorch.exceptions.errors import ModelFittingError  # noqa: E402
from botorch.exceptions.warnings import (  # noqa: E402
    BadInitialCandidatesWarning, InputDataWarning, OptimizationWarning)
from botorch.fit import DEFAULT_WARNING_HANDLER, fit_gpytorch_mll  # noqa: E402
from botorch.models import SingleTaskGP  # noqa: E402
from botorch.optim import optimize_acqf  # noqa: E402

from hdbo_core import (BaseHDBO, Proposal, DTYPE, common_argparser, run_main,  # noqa: E402
                       sobol_design)

# The core standardizes the GP targets with the population sd (ddof = 0); BoTorch checks with the
# sample sd and warns "not standardized" for small training sets (sd = sqrt(n / (n - 1))). Harmless.
warnings.filterwarnings("ignore", category=InputDataWarning)
# --acqf ei: individual L-BFGS-B restarts of the acquisition optimizer sometimes stop early or start
# from poor raw samples; BoTorch handles both. Keep these out of the SLURM logs.
warnings.filterwarnings("ignore", category=BadInitialCandidatesWarning)
warnings.filterwarnings("ignore", message="Optimization failed", category=RuntimeWarning)

# ---- GP hyperparameter constraints and fresh starting values -------------------------------------
# paper (App. C): lengthscale in [0.005, 2.0], signal variance in [0.05, 20.0], noise variance in
# [0.005, 0.1]. Reference code (turbo/gp.py, use_ard=True): the same lengthscale / signal-variance
# intervals, noise [5e-4, 0.2]; starting values signal variance 1.0, lengthscale 0.5, noise 0.005.
# We follow the paper's intervals and the code's starting values, except the noise start: 0.005 is
# the paper's lower bound (raw parameter -inf, zero gradient), so a fresh fit starts at 0.01.
LENGTHSCALE_BOUNDS = (0.005, 2.0)
OUTPUTSCALE_BOUNDS = (0.05, 20.0)
NOISE_BOUNDS = (0.005, 0.1)
INIT_OUTPUTSCALE = 1.0
INIT_LENGTHSCALE = 0.5
INIT_NOISE = 0.01
SUCCESS_REL_TOL = 1e-3   # reference code: success = improvement by more than 1e-3 |best|
BATCH_SIZE = 1           # q; TuRBO-1 with sequential proposals
TS_MAX_CHOLESKY = 2000   # reference code: max_cholesky_size = 2000 (exact sampling up to this many candidates)
ADAM_STEPS = 50          # reference code: n_training_steps = 50 ...
ADAM_LR = 0.1            # ... of torch.optim.Adam with lr = 0.1, from the starting values above


def _fit_warning_handler(w):
    """Accept an L-BFGS-B result that ends with an OptimizationWarning instead of retrying.

    BoTorch retries a fit that ends with e.g. ABNORMAL_TERMINATION_IN_LNSRCH after resampling the
    hyperparameters from their priors. This GP has no priors (as the paper / reference code), so
    every retry would restart from the identical point and fail identically. L-BFGS-B only accepts
    descent steps, so its final point is kept. Other warnings follow BoTorch's default handling.
    """
    if issubclass(w.category, OptimizationWarning):
        return True
    return DEFAULT_WARNING_HANDLER(w)


class TuRBO1(BaseHDBO):
    """TuRBO-1 with batch size q = 1 on u in [0, 1]^D (z = 2 u - 1)."""

    method = "turbo1"

    def __init__(self, objective, D, settings, seed, acqf="ts", ts_sampler="cholesky", gp_fit="adam",
                 length_init=0.8, length_min=0.5 ** 7, length_max=1.6, success_tol=3, failure_tol=None,
                 n_cand=None):
        super().__init__(objective, D, x_dim=D, settings=settings, seed=seed)
        if acqf not in ("ts", "ei"):
            raise ValueError("acqf must be 'ts' (Thompson sampling, as published) or 'ei'")
        if ts_sampler not in ("lanczos", "cholesky"):
            raise ValueError("ts_sampler must be 'cholesky' (exact) or 'lanczos' (reference code)")
        if gp_fit not in ("adam", "lbfgs"):
            raise ValueError("gp_fit must be 'adam' (reference code) or 'lbfgs'")
        if not (0.0 < length_min <= length_init <= length_max):
            raise ValueError("need 0 < length_min <= length_init <= length_max")
        self.acqf = acqf
        self.ts_sampler = ts_sampler
        self.gp_fit = gp_fit
        # paper (App. D): L_init = 0.8, L_min = 2^-7, L_max = 1.6, tau_succ = 3
        self.length_init = float(length_init)
        self.length_min = float(length_min)
        self.length_max = float(length_max)
        self.success_tol = int(success_tol)
        # paper (App. D): tau_fail = ceil(D / q)   (reference code: ceil(max(4/q, D/q)))
        self.failure_tol = (int(math.ceil(self.D / BATCH_SIZE)) if failure_tol is None else int(failure_tol))
        # paper (App. D): candidate set of size min(100 D, 5000); perturbation probability min(1, 20/D)
        self.n_cand = min(100 * self.D, 5000) if n_cand is None else int(n_cand)
        self.prob_perturb = min(20.0 / self.D, 1.0)
        if self.success_tol < 1 or self.failure_tol < 1 or self.n_cand < 1:
            raise ValueError("success_tol, failure_tol and n_cand must be >= 1")

        # Shared initial design (= the design of the first trust region), drawn once.
        self.init_U = sobol_design(self.s.n_init, torch.zeros(self.D), torch.ones(self.D), seed=self.seed)

        # Trust-region state (changed only in observe(), i.e. after an evaluation is recorded)
        self.length = self.length_init
        self.succ_count = 0
        self.fail_count = 0
        self.n_restarts = 0
        self.tr_start = 0             # evaluation index of the first point of the current trust region
        self.tr_starts = [0]          # ... of every trust region so far (restart boundaries)
        self.tr_length_hist = []      # base side length L used for each evaluation (NaN: design point)

    # ------------------------------------------------------------------------------------------
    # designs
    # ------------------------------------------------------------------------------------------
    def restart_seed(self, restart):
        """Sobol seed of the design of restart number `restart` (1, 2, ...): a function of the seed only."""
        return int(np.random.SeedSequence([self.seed, int(restart)]).generate_state(1, dtype=np.uint32)[0])

    def design_point(self, restart, i):
        """i-th point of the design that starts trust region number restart + 1."""
        if restart == 0:
            return self.init_U[i].clone()
        U = sobol_design(self.s.n_init, torch.zeros(self.D), torch.ones(self.D), seed=self.restart_seed(restart))
        return U[i].clone()

    # ------------------------------------------------------------------------------------------
    # GP: Matern-5/2 ARD + constant mean + Gaussian noise, no priors (paper App. C)
    # ------------------------------------------------------------------------------------------
    def _new_gp(self, X, t):
        likelihood = GaussianLikelihood(noise_constraint=Interval(*NOISE_BOUNDS))
        covar = ScaleKernel(
            MaternKernel(nu=2.5, ard_num_dims=self.D, lengthscale_constraint=Interval(*LENGTHSCALE_BOUNDS)),
            outputscale_constraint=Interval(*OUTPUTSCALE_BOUNDS))
        gp = SingleTaskGP(train_X=X, train_Y=t, likelihood=likelihood, covar_module=covar,
                          mean_module=ConstantMean(), outcome_transform=None)
        return gp.to(DTYPE)

    @staticmethod
    def _set_hypers(gp, hypers):
        with torch.no_grad():
            for name, p in gp.named_parameters():
                p.copy_(torch.as_tensor(hypers[name], dtype=p.dtype).view_as(p))

    @staticmethod
    def _get_hypers(gp):
        """Raw (unconstrained) parameters, which rebuild the model exactly, plus readable values."""
        h = {name: p.detach().clone() for name, p in gp.named_parameters()}
        h["lengthscale"] = gp.covar_module.base_kernel.lengthscale.detach().view(-1).clone()
        h["outputscale"] = float(gp.covar_module.outputscale.detach())
        h["noise"] = float(gp.likelihood.noise.detach().view(-1)[0])
        h["constant"] = float(gp.mean_module.constant.detach())
        return h

    @staticmethod
    def _set_start(gp):
        """Starting values of a fresh fit (reference code, noise moved inside the paper's interval)."""
        gp.covar_module.outputscale = INIT_OUTPUTSCALE
        gp.covar_module.base_kernel.lengthscale = INIT_LENGTHSCALE
        gp.likelihood.noise = INIT_NOISE
        gp.mean_module.constant = 0.0

    def fit_hypers(self, X, t, init):
        """Maximize the exact marginal likelihood (paper App. C).

        gp_fit = "adam" (default, reference code turbo/gp.py): 50 Adam steps with lr 0.1 from the fixed
        starting values at every fit, i.e. no warm start (the reference code refits like this before
        every proposal; here on the shared schedule).
        gp_fit = "lbfgs": BoTorch's fit_gpytorch_mll (L-BFGS-B to convergence), warm-started from the
        previous values (shared-settings default), from the starting values after a restart.
        """
        gp = self._new_gp(X, t)
        if self.gp_fit == "adam" or init is None:
            self._set_start(gp)
        else:
            self._set_hypers(gp, init)
        mll = ExactMarginalLogLikelihood(gp.likelihood, gp)
        with gpytorch.settings.max_cholesky_size(float("inf")):
            if self.gp_fit == "adam":
                start = self._get_hypers(gp)
                try:
                    gp.train()
                    optimizer = torch.optim.Adam(gp.parameters(), lr=ADAM_LR)
                    for _ in range(ADAM_STEPS):
                        optimizer.zero_grad()
                        loss = -mll(gp(*gp.train_inputs), gp.train_targets)
                        loss.backward()
                        optimizer.step()
                    if not all(bool(torch.isfinite(p).all()) for p in gp.parameters()):
                        raise FloatingPointError("non-finite hyperparameters")
                except Exception as e:   # e.g. NotPSDError: keep the starting values
                    print(f"[warn] GP hyperparameter fit failed ({type(e).__name__}: {e}); keeping the "
                          f"starting values", flush=True)
                    self._set_hypers(gp, start)
            else:
                try:
                    fit_gpytorch_mll(mll, warning_handler=_fit_warning_handler)
                except ModelFittingError as e:
                    # every attempt raised (e.g. NotPSDError); BoTorch has restored the starting values
                    print(f"[warn] GP hyperparameter fit failed ({e}); keeping the starting values", flush=True)
        gp.eval()
        return self._get_hypers(gp)

    def build_model(self, X, t, hypers):
        gp = self._new_gp(X, t)
        self._set_hypers(gp, hypers)
        gp.eval()
        return gp

    # ------------------------------------------------------------------------------------------
    # trust region
    # ------------------------------------------------------------------------------------------
    def data_pool(self):
        # the GP only sees the current trust region's points (paper: a restart discards the TR data)
        return np.arange(self.tr_start, self.n_evals)

    def tr_box(self, center, lengthscale):
        """paper: L_i = lambda_i L / (prod_j lambda_j)^(1/D); box centred at x*, clipped to [0, 1]^D."""
        w = lengthscale.detach().view(-1).to(DTYPE)
        w = w / w.mean()                               # (as the reference code / tutorial, for stability)
        w = w / torch.prod(w.pow(1.0 / len(w)))        # geometric mean 1 -> volume L^D before clipping
        lb = torch.clamp(center - w * self.length / 2.0, 0.0, 1.0)
        ub = torch.clamp(center + w * self.length / 2.0, 0.0, 1.0)
        return lb, ub

    def candidates(self, center, lb, ub):
        """paper (App. D): scrambled Sobol points in the TR; each coordinate is taken from the Sobol
        point with probability min(1, 20/D), otherwise from the centre."""
        n, D = self.n_cand, self.D
        # Sobol seed from the global torch RNG -> reproducible and resumable (an unseeded engine is not)
        seed = int(torch.randint(0, 2 ** 31 - 1, (1,)).item())
        pert = SobolEngine(D, scramble=True, seed=seed).draw(n, dtype=DTYPE)
        pert = lb + (ub - lb) * pert
        mask = torch.rand(n, D, dtype=DTYPE) <= self.prob_perturb
        # reference code / tutorial: a candidate with no perturbed coordinate gets one at random.
        # deviation (bug fix): drawn from all D coordinates (reference: randint(0, D - 1) skips the last)
        empty = torch.nonzero(mask.sum(dim=1) == 0).view(-1)
        if len(empty):
            mask[empty, torch.randint(0, D, (len(empty),))] = True
        X_cand = center.expand(n, D).clone()
        X_cand[mask] = pert[mask]
        return X_cand

    def ts_draw(self, model, X_cand):
        """One joint draw of the latent f over X_cand from the GP posterior (paper Sec. 2).

        ts_sampler = "cholesky" (default): exact for any number of candidates (psd_safe_cholesky adds
        jitter 1e-8 ... 1e-6 if the latent covariance is numerically singular).
        ts_sampler = "lanczos" (reference code): GPyTorch chooses the root decomposition of the
        posterior covariance: Cholesky up to TS_MAX_CHOLESKY candidates, Lanczos (rank <= 100,
        GPyTorch's max_root_decomposition_size) above.
        """
        exact = self.ts_sampler == "cholesky"
        max_chol = float("inf") if exact else TS_MAX_CHOLESKY
        with torch.no_grad(), gpytorch.settings.max_cholesky_size(max_chol), \
                gpytorch.settings.fast_computations(covar_root_decomposition=not exact):
            mvn = model(X_cand)                      # latent posterior (no observation noise)
            y = mvn.rsample(torch.Size([1])).view(-1)
        return torch.nan_to_num(y, nan=float("inf"))   # a NaN draw is never selected

    def thompson_sample(self, model, X_cand):
        """Index of the candidate with the LOWEST sampled value (we minimize the standardized log chi^2)."""
        return int(torch.argmin(self.ts_draw(model, X_cand)))

    def maximize_ei(self, gps, lb, ub):
        """--acqf ei (BoTorch-tutorial variant): analytic log-EI for MINIMIZATION in the TR box."""
        acq = LogExpectedImprovement(gps.model, best_f=gps.best_t, maximize=False)
        with gpytorch.settings.max_cholesky_size(float("inf")):
            x, _ = optimize_acqf(acq, bounds=torch.stack([lb, ub]), q=1,
                                 num_restarts=self.s.acq_restarts, raw_samples=self.s.acq_raw_samples)
        return torch.minimum(torch.maximum(x.detach().view(-1).to(DTYPE), lb), ub)

    # ------------------------------------------------------------------------------------------
    # one proposal (does not modify self)
    # ------------------------------------------------------------------------------------------
    def suggest(self):
        n_tr = self.n_evals - self.tr_start
        if n_tr < self.s.n_init:
            # space-filling design that starts a trust region: the shared initial design for the
            # first one, a new Sobol design after every restart (counts against the same budget)
            u = self.design_point(self.n_restarts, n_tr)
            if self.n_restarts == 0:
                return Proposal(x=u, z=(2.0 * u - 1.0).numpy(), phase="init")
            return Proposal(x=u, z=(2.0 * u - 1.0).numpy(), phase="restart",
                            info=f"TR #{self.n_restarts + 1} design {n_tr + 1}/{self.s.n_init}")

        gps = self.prepare_model()
        # paper: the TR is centred at the best observation (noise-free case) of the current TR,
        # chosen on the raw chi^2 values (inf = failed simulation is never chosen over a finite value)
        i_c, _ = self.best(self.data_pool())
        center = torch.as_tensor(self.X[i_c], dtype=DTYPE)
        lb, ub = self.tr_box(center, gps.model.covar_module.base_kernel.lengthscale)
        if self.acqf == "ts":
            X_cand = self.candidates(center, lb, ub)
            x = X_cand[self.thompson_sample(gps.model, X_cand)].clone()
        else:
            x = self.maximize_ei(gps, lb, ub)
        x = x.clamp(0.0, 1.0)
        info = (f"TR length={self.length:.4g} (TR #{self.n_restarts + 1}, succ {self.succ_count}/"
                f"{self.success_tol}, fail {self.fail_count}/{self.failure_tol})")
        return Proposal(x=x, z=(2.0 * x - 1.0).numpy(), phase="bo", gp_based=True, refit=gps.refit,
                        commit={"hypers": gps.hypers, "model": gps.model}, info=info)

    # ------------------------------------------------------------------------------------------
    # trust-region update after an evaluation
    # ------------------------------------------------------------------------------------------
    def observe(self, prop, f):
        if prop.phase != "bo":
            self.tr_length_hist.append(float("nan"))
            return
        self.tr_length_hist.append(self.length)
        i_new = self.n_evals - 1
        prev = np.asarray(self.f[self.tr_start:i_new], dtype=float)
        best_tr = float(prev.min()) if len(prev) else float("inf")   # best raw chi^2 of this TR so far
        if np.isfinite(best_tr):
            success = f < best_tr - SUCCESS_REL_TOL * abs(best_tr)    # a failed simulation (inf) fails
        else:
            success = bool(np.isfinite(f))                            # only failures so far in this TR
        # paper: tau_succ consecutive successes / tau_fail consecutive failures
        if success:
            self.succ_count += 1
            self.fail_count = 0
        else:
            self.succ_count = 0
            self.fail_count += 1
        if self.succ_count >= self.success_tol:        # expand: L <- min(L_max, 2 L)
            self.length = min(2.0 * self.length, self.length_max)
            self.succ_count = 0
        elif self.fail_count >= self.failure_tol:      # shrink: L <- L / 2
            self.length /= 2.0
            self.fail_count = 0
        if self.length < self.length_min:
            # paper: discard the TR and start a new one with L_init (from a fresh design)
            self.n_restarts += 1
            print(f"[TuRBO-1] trust region #{self.n_restarts} collapsed (L < {self.length_min:.4g}) after "
                  f"{self.n_evals - self.tr_start} points, best chi2 in it {min(best_tr, f):.6g}; "
                  f"restart #{self.n_restarts}: new Sobol design of {self.s.n_init} points", flush=True)
            self.tr_start = self.n_evals
            self.tr_starts.append(self.tr_start)
            self.length = self.length_init
            self.succ_count = 0
            self.fail_count = 0
            # the first fit of the new TR starts from the starting values (no warm start from the old TR)
            self.hypers = None
            self.force_refit = True
            self.model = None

    # ------------------------------------------------------------------------------------------
    # reporting
    # ------------------------------------------------------------------------------------------
    def config(self):
        return {"D": self.D, "seed": self.seed, "acqf": self.acqf, "ts_sampler": self.ts_sampler,
                "gp_fit": self.gp_fit, "adam_steps": ADAM_STEPS, "adam_lr": ADAM_LR,
                "ts_max_cholesky": TS_MAX_CHOLESKY, "batch_size": BATCH_SIZE,
                "length_init": self.length_init, "length_min": self.length_min, "length_max": self.length_max,
                "success_tol": self.success_tol, "failure_tol": self.failure_tol,
                "success_rel_tol": SUCCESS_REL_TOL, "n_cand": self.n_cand, "prob_perturb": self.prob_perturb,
                "kernel": "Matern-5/2 ARD + constant mean + Gaussian noise",
                "lengthscale_bounds": LENGTHSCALE_BOUNDS, "outputscale_bounds": OUTPUTSCALE_BOUNDS,
                "noise_bounds": NOISE_BOUNDS,
                "init_hypers": {"outputscale": INIT_OUTPUTSCALE, "lengthscale": INIT_LENGTHSCALE,
                                "noise": INIT_NOISE}}

    def mapping(self):
        # results["map_tr_starts"]: 0-based index of the first evaluation of every trust region
        # results["map_tr_length"]: base side length L used for each evaluation (NaN: design point)
        return {"tr_starts": np.asarray(self.tr_starts, dtype=np.int64),
                "tr_length": np.asarray(self.tr_length_hist, dtype=float)}

    def describe_state(self):
        return (f"TR length={self.length:.4g}, succ={self.succ_count}, fail={self.fail_count}, "
                f"restarts={self.n_restarts}, TR points={self.n_evals - self.tr_start}")


def main():
    ap = common_argparser("TuRBO-1 (Eriksson et al. 2019) for A/Ci parameter fitting")
    g = ap.add_argument_group("TuRBO-1 settings")
    g.add_argument("--acqf", choices=["ts", "ei"], default="ts",
                   help="ts: Thompson sampling on candidates (TuRBO as published); ei: log-EI in the TR "
                        "(BoTorch-tutorial variant)")
    g.add_argument("--ts-sampler", choices=["cholesky", "lanczos"], default="cholesky",
                   help="cholesky: exact joint posterior sample (paper); lanczos: as the reference code "
                        "(exact up to 2000 candidates, GPyTorch Lanczos root of rank <= 100 above)")
    g.add_argument("--gp-fit", choices=["adam", "lbfgs"], default="adam",
                   help="adam: 50 Adam steps (lr 0.1) from the fixed starting values at every fit (reference "
                        "code); lbfgs: L-BFGS-B to convergence, warm-started from the previous values")
    g.add_argument("--length-init", type=float, default=0.8, help="initial TR base side length (paper)")
    g.add_argument("--length-min", type=float, default=0.5 ** 7, help="restart when L falls below (paper: 2^-7)")
    g.add_argument("--length-max", type=float, default=1.6, help="maximum TR base side length (paper)")
    g.add_argument("--success-tol", type=int, default=3,
                   help="consecutive successes that double L (paper: 3; BoTorch tutorial: 10)")
    g.add_argument("--failure-tol", type=int, default=None,
                   help="consecutive failures that halve L (default: paper, ceil(D))")
    g.add_argument("--n-cand", type=int, default=None, help="Thompson-sampling candidates (default min(100 D, 5000))")
    args = ap.parse_args()

    def make(problem, settings, a):
        return TuRBO1(problem, problem.D, settings, a.seed, acqf=a.acqf, ts_sampler=a.ts_sampler, gp_fit=a.gp_fit,
                      length_init=a.length_init, length_min=a.length_min, length_max=a.length_max,
                      success_tol=a.success_tol, failure_tol=a.failure_tol, n_cand=a.n_cand)

    tag = (f"turbo1_{args.acqf}" + ("_lanczos" if args.acqf == "ts" and args.ts_sampler == "lanczos" else "")
           + ("_lbfgs" if args.gp_fit == "lbfgs" else ""))
    run_main(args, method_label="TuRBO-1 (Eriksson et al. 2019)", run_tag=tag, make_optimizer=make)


if __name__ == "__main__":
    import turbo as _module   # saved objects are recorded as turbo.TuRBO1 (load_workspace works anywhere)
    _module.main()
