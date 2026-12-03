"""
How well the near-optimal parameter sets reproduce the target A/Ci curve.

    from common import load_runs
    from fit_quality import fit_tables, acceptable_fits
    runs = load_runs(METHOD_DATA, models=["MA", "MA_Pert", "C3"])
    fit_tables(runs, METHOD_DATA)
    acceptable_fits(runs, METHOD_DATA, n_top=50)

Near-optimal sets of a run = the 50 lowest-chi^2 evaluations after the initial design (as everywhere).
Per set: chi^2; reduced chi^2 = chi^2 / nu and P = P(chi^2_nu >= chi^2), nu = data points - d (12 - 5 = 7,
12 - 10 = 2; empty for TuRBO); RMSE = sqrt(mean((A - A*)^2)) over the data points (umol m-2 s-1).

fit_tables -> tables/fit_runs (every run: value of its best set, and min / max over its 50 best sets) and
              tables/fit_summary (every method: value of the best set averaged over the runs, and min / max over
              all 50 x runs sets).
acceptable_fits -> tables/acceptable_fits: number of acceptable sets per run, mean and SD over the runs and summed
              over the runs (e.g. 250 of 250):
              acceptable chi^2: chi^2 <= 95th percentile of chi^2_nu (14.07 for d = 5, 5.99 for d = 10); not
              defined for TuRBO;
              acceptable RMSE: RMSE <= sigma_bar = sqrt(mean(sigma_j^2)) of the run's target, the root-mean-square
              measurement error (all methods).
"""
import numpy as np
import pandas as pd
from scipy.stats import chi2 as chi2_dist

from common import (MODEL_NAME, dof, method_label, method_order, models_present, results_of, save_table, seed_order,
                    top_indices)

FIT_KEYS = ("chi2", "chi2_red", "rmse", "p_value")


def _rmse_of(md, target):
    """RMSE of every evaluation (stored, or computed from the A/Ci curves)."""
    if "rmse" in md:
        return np.asarray(md["rmse"], float).reshape(-1)
    A = np.asarray(md.get("anet_curves", md.get("anet_arrays")), float)
    return np.sqrt(np.mean((A - target) ** 2, axis=1))


def _fit_run(r, METHOD_DATA, n_top):
    """chi^2, reduced chi^2, RMSE and P of the best set and of the n_top best sets of one run."""
    md = results_of(METHOD_DATA, r["key"])
    c = np.asarray(r["chi2"], float)
    top = top_indices(c, r["n_init"], n_top)
    best = int(np.argmin(c))
    t = np.asarray(md["targetACi"], float).reshape(-1)
    rm = _rmse_of(md, t)
    nu = dof(r["method"], len(t))
    funcs = {"chi2": lambda i: c[i],
             "chi2_red": lambda i: c[i] / nu if nu else np.nan,
             "rmse": lambda i: rm[i],
             "p_value": lambda i: float(chi2_dist.sf(c[i], nu)) if nu else np.nan}
    out = {}
    for k, f in funcs.items():
        out[k] = float(f(best))
        out[k + "_top"] = np.array([f(i) for i in top], float)
    return out


def _range(v):
    return (np.nanmin(v), np.nanmax(v)) if np.isfinite(v).any() else (np.nan, np.nan)


def fit_tables(runs, METHOD_DATA, models=("MA", "MA_Pert", "C3"), n_top=50):
    """Saves tables/fit_runs and tables/fit_summary (see the top of the file). Returns (summary, runs table)."""
    summ, per = [], []
    for p in models_present(runs, models):
        g = runs[runs["problem"] == p]
        for m in sorted(set(g["method"]), key=method_order):
            h = g[g["method"] == m].sort_values("seed", key=lambda s: s.map(seed_order))
            fits = [(r["seed"], _fit_run(r, METHOD_DATA, n_top)) for _, r in h.iterrows()]
            row = {"model": MODEL_NAME.get(p, p), "method": method_label(m), "runs": len(fits)}
            for k in FIT_KEYS:
                best = np.array([f[k] for _, f in fits])
                row[f"{k}_best_mean"] = np.nanmean(best) if np.isfinite(best).any() else np.nan
                row[f"{k}_min"], row[f"{k}_max"] = _range(np.concatenate([f[k + "_top"] for _, f in fits]))
            summ.append(row)
            for seed, f in fits:
                rr = {"model": MODEL_NAME.get(p, p), "method": method_label(m), "seed": seed}
                for k in FIT_KEYS:
                    rr[f"{k}_best"] = f[k]
                    rr[f"{k}_min"], rr[f"{k}_max"] = _range(f[k + "_top"])
                per.append(rr)
    S, R = pd.DataFrame(summ), pd.DataFrame(per)
    save_table(R, "fit_runs")
    save_table(S, "fit_summary")
    return S, R


def _acceptable_run(r, METHOD_DATA, n_top, include_init, alpha):
    """Number of acceptable sets (chi^2 and RMSE criteria) among the sets counted in one run."""
    md = results_of(METHOD_DATA, r["key"])
    c = np.asarray(r["chi2"], float).reshape(-1)
    t = np.asarray(md["targetACi"], float).reshape(-1)
    s = np.asarray(md["sigma_array"], float).reshape(-1) if "sigma_array" in md else np.maximum(1, 0.1 * np.abs(t))
    sigma_bar = float(np.sqrt(np.mean(s ** 2)))
    rm = _rmse_of(md, t)
    if len(rm) < len(c):                                           # missing curves count as not acceptable
        rm = np.concatenate([rm, np.full(len(c) - len(rm), np.inf)])
    idx = top_indices(c, r["n_init"], n_top) if n_top else np.arange(0 if include_init else int(r["n_init"]), len(c))
    nu = dof(r["method"], len(t))
    chi2_max = float(chi2_dist.ppf(1 - alpha, nu)) if nu else np.nan
    return {"n_sets": len(idx), "chi2_max": chi2_max, "sigma_bar": sigma_bar,
            "chi2_ok": int((np.isfinite(c[idx]) & (c[idx] <= chi2_max)).sum()) if nu else np.nan,
            "rmse_ok": int((np.isfinite(rm[idx]) & (rm[idx] <= sigma_bar)).sum())}


def acceptable_fits(runs, METHOD_DATA, models=("MA", "MA_Pert", "C3"), n_top=50, include_init=False, alpha=0.05):
    """Number of acceptable parameter sets per run (see the top of the file), counted among the n_top best sets of
    each run (n_top=None: among all evaluations after the initial design; include_init=True adds the initial
    design). Saves tables/acceptable_fits: per model and method, the thresholds, mean and SD over the runs, and the
    counts summed over the runs with the number of sets counted. Returns the table."""
    rows = []
    for p in models_present(runs, models):
        g = runs[runs["problem"] == p]
        for m in sorted(set(g["method"]), key=method_order):
            C = pd.DataFrame([_acceptable_run(r, METHOD_DATA, n_top, include_init, alpha)
                              for _, r in g[g["method"] == m].iterrows()])
            rows.append({"model": MODEL_NAME.get(p, p), "method": method_label(m), "runs": len(C),
                         "sets_per_run": C["n_sets"].mean(), "sets_total": int(C["n_sets"].sum()),
                         "chi2_threshold": C["chi2_max"].iloc[0], "rmse_threshold": C["sigma_bar"].mean(),
                         "chi2_ok_mean": C["chi2_ok"].mean(), "chi2_ok_sd": C["chi2_ok"].std(ddof=1),
                         "chi2_ok_total": C["chi2_ok"].sum(min_count=1),
                         "rmse_ok_mean": C["rmse_ok"].mean(), "rmse_ok_sd": C["rmse_ok"].std(ddof=1),
                         "rmse_ok_total": int(C["rmse_ok"].sum())})
    T = pd.DataFrame(rows)
    save_table(T, "acceptable_fits")
    return T
