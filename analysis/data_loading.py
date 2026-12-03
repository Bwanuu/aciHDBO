"""
Loading the benchmark runs.

    from config import run_files, TOP_N, FIRST_N
    from data_loading import load_all
    METHOD_DATA, all_results = load_all(run_files(), top_n=TOP_N, first_n=FIRST_N)

METHOD_DATA   {run key: results dict of the run} with every evaluation (initial design first): k_samples, chi2,
              anet_curves (A/Ci curve of every evaluation), targetACi, sigma_array, co2_range, true_k, ref_k,
              param_bounds, param_names, active_mask, perturbed_mask, phase, opt_seconds, eval_seconds, ...
all_results   {run key: MethodResults}: the evaluations after the initial design, their chi^2, the best set and
              the near-optimal selection (sig_idx = the top_n lowest-chi^2 evaluations among the first first_n).

Every run file <run-id>_latest.pkl has a twin <run-id>_latest.npz with the same results as plain numpy arrays;
load_run reads the .npz, so neither torch nor the benchmark code is needed. If only the .pkl exists, its
ws["results"] is read with stand-ins for the benchmark classes.
"""
import os
import pickle
import sys
from dataclasses import dataclass

import numpy as np

# Pickles written with numpy >= 2 refer to numpy._core; map it for older numpy versions
if "numpy._core.numeric" not in sys.modules and hasattr(np, "core"):
    sys.modules["numpy._core.numeric"] = np.core.numeric

# Modules of the benchmark code that a .pkl may refer to (optimizer, problem, settings)
CODE_MODULES = {"hdbo_core", "aci_problem", "c3cn_problem", "rembo", "hesbo", "alebo", "turbo", "sobol_search",
                "__main__"}


class _Stub:
    """Stands in for a benchmark class when reading a .pkl; only ws["results"] is used."""
    def __init__(self, *args, **kwargs):
        pass

    def __setstate__(self, state):
        if isinstance(state, tuple) and len(state) == 2:          # (dict, slots)
            state = {**(state[0] or {}), **(state[1] or {})}
        if isinstance(state, dict):
            self.__dict__.update(state)


class _ResultsUnpickler(pickle.Unpickler):
    """Reads a workspace .pkl without the benchmark code."""
    def find_class(self, module, name):
        if module.split(".")[0] in CODE_MODULES:
            return type(name, (_Stub,), {})
        return super().find_class(module, name)


def _add_keys(r):
    """Adds the derived keys used by the analysis to the results dict of a run."""
    d = dict(r)
    for k, v in d.items():
        if isinstance(v, np.ndarray) and v.ndim == 0:
            d[k] = v.item()
    pb = np.asarray(d["param_bounds"], dtype=float)
    d["n_init"] = int(np.sum(np.asarray(d["phase"]).astype(str) == "init"))   # the initial design comes first
    d["embedding_dim"] = int(np.shape(d["x_samples"])[1])                      # d (TuRBO: D)
    d["k_dim"] = int(np.shape(d["z_samples"])[1])                              # D, the number of searched parameters
    d["x_bounds_log"] = np.where(pb > 0, np.log10(np.where(pb > 0, pb, 1.0)), np.nan)
    if "anet_curves" in d:
        d["anet_arrays"] = d["anet_curves"]
    if "rmse" in d:
        d["rmse_values"] = d["rmse"]
    return d


def load_run(path):
    """Results dict of one run from its .npz (preferred) or .pkl."""
    npz = path[:-4] + ".npz" if path.endswith(".pkl") else path
    if os.path.exists(npz):
        with np.load(npz, allow_pickle=False) as fh:
            r = {k: fh[k] for k in fh.files}
    elif os.path.exists(path):
        with open(path, "rb") as fh:
            r = _ResultsUnpickler(fh).load()["results"]
    else:
        raise FileNotFoundError(f"neither {npz} nor {path} exists")
    return _add_keys(r)


def chi_square(observed, predicted, std=None):
    """The objective minimized by the runs: sum(((target - A) / sigma)^2), sigma = max(1, 0.1 |target|).
    inf for a failed simulation (non-finite or missing curve)."""
    observed = np.asarray(observed, dtype=float)
    predicted = np.asarray(predicted, dtype=float)
    if std is None:
        std = np.maximum(1.0, 0.1 * np.abs(observed))
    if predicted.shape != observed.shape or not np.all(np.isfinite(predicted)):
        return np.inf
    return float(np.sum(((observed - predicted) / std) ** 2))


@dataclass
class MethodResults:
    """One run, evaluations after the initial design only (index 0 = first optimizer evaluation)."""
    k_samples: np.ndarray            # parameter sets
    chi_square_values: np.ndarray    # chi^2 of every set (inf = failed simulation)
    anet_arrays: np.ndarray          # A/Ci curve of every set
    co2_range: np.ndarray            # CO2 levels of the A/Ci curve
    best_idx: int                    # best set among the first first_n evaluations
    best_chi_square_value: float
    best_rmse_value: float
    best_k_main: np.ndarray
    best_anet_curve: np.ndarray
    sig_idx: np.ndarray              # the top_n lowest-chi^2 sets among the first first_n evaluations, best first
    sig_chi_square_values: np.ndarray


def process_run(md, top_n=50, first_n=1000):
    """MethodResults of one run (md = results dict from load_run). chi^2 is recomputed from the stored curves with
    the run's own target and sigma (identical to the stored chi^2)."""
    n_init = int(md["n_init"])
    target = np.asarray(md["targetACi"], dtype=float)
    std = np.asarray(md["sigma_array"], dtype=float)
    k_samples = np.asarray(md["k_samples"], dtype=float)[n_init:]
    anet = np.asarray(md["anet_arrays"], dtype=float)[n_init:]
    chi = np.array([chi_square(target, a, std) for a in anet], dtype=float)
    chi = np.where(np.isfinite(chi), chi, np.inf)
    rmse = np.asarray(md["rmse_values"], dtype=float)[n_init:] if "rmse_values" in md else \
        np.sqrt(np.mean((anet - target) ** 2, axis=1))

    first = chi[:min(first_n, len(chi))]                           # only the first first_n evaluations
    best = int(np.argmin(first))
    sig_idx = np.argsort(first, kind="stable")[:min(top_n, len(first))]
    return MethodResults(k_samples=k_samples, chi_square_values=chi, anet_arrays=anet,
                         co2_range=np.asarray(md["co2_range"], dtype=float), best_idx=best,
                         best_chi_square_value=float(chi[best]), best_rmse_value=float(rmse[best]),
                         best_k_main=k_samples[best], best_anet_curve=anet[best],
                         sig_idx=sig_idx, sig_chi_square_values=chi[sig_idx])


def load_all(files, top_n=50, first_n=1000):
    """Loads every run of {run key: path}. Returns (METHOD_DATA, all_results). Missing runs are skipped with a
    warning listing them."""
    METHOD_DATA, missing = {}, []
    for key, path in files.items():
        try:
            METHOD_DATA[key] = load_run(path)
        except FileNotFoundError:
            missing.append(key)
    if missing:
        import warnings
        warnings.warn(f"{len(missing)} run(s) not found and skipped: {', '.join(missing)}")
    all_results = {key: process_run(md, top_n=top_n, first_n=first_n) for key, md in METHOD_DATA.items()}
    return METHOD_DATA, all_results
