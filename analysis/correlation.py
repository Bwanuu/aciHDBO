"""
Spearman rank correlation between the true parameter values and the near-optimal parameter sets.

    from common import load_runs
    from correlation import spearman_top_sets
    runs = load_runs(METHOD_DATA, models=["MA", "C3"])
    spearman_top_sets(runs, METHOD_DATA)

Per run: Spearman rho over the estimated parameters between the true values and each of the 50 best sets (the 50
lowest-chi^2 evaluations after the initial design); the 50 values give the run's mean, SD, min and max. The values
are taken on the log10 scale (ranks, and so rho, are the same as on the linear scale).
Chance level: rho between the true values and single random points drawn log-uniformly from the search boxes
(mean over n_chance points). The true values span several decades while every box is one decade wide, so even random
points in the boxes rank the parameters almost like the truth; rho should be read against this chance level, and
excess = rho - chance is the part gained by the optimization.

tables/spearman_runs      every run: rho mean, SD, min, max over its 50 best sets, chance level
tables/spearman_summary   every model and method: rho (mean +- SD over the runs of the run means), SD within a run
                          (mean +- SD over the runs), min and max over all sets of all runs, chance (mean +- SD),
                          excess = rho - chance
tables/spearman_ranges    every model and all models together: lowest and highest method rho, mean chance level,
                          lowest and highest excess and the methods with them
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from common import (MODEL_NAME, as_array, method_label, method_order, models_present, results_of, save_table,
                    top_indices)


def _rho(x, y):
    """Spearman rho over the finite pairs (NaN for fewer than 3 pairs or constant values)."""
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 3 or np.ptp(x[ok]) == 0 or np.ptp(y[ok]) == 0:
        return np.nan
    return float(spearmanr(x[ok], y[ok])[0])


def _top_sets(r, METHOD_DATA, n_top):
    """log10 values of the n_top best sets (sets x estimated parameters), log10 true values and log10 box bounds
    of the estimated parameters of one run."""
    md = results_of(METHOD_DATA, r["key"])
    K = as_array(md["k_samples"])
    kt = as_array(md["true_k"]).reshape(-1)
    act = np.asarray(md.get("active_mask", kt > 0), dtype=bool).reshape(-1) & (kt > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        L = np.log10(K[top_indices(r["chi2"], r["n_init"], n_top)][:, act])
    lb = ub = None
    if md.get("param_bounds") is not None:
        b = as_array(md["param_bounds"])
        lb, ub = np.log10(b[0][act]), np.log10(b[1][act])
    return L, np.log10(kt[act]), lb, ub


def _ranges(summ):
    """Lowest / highest method rho and excess, and the mean chance level, per model and for all models."""
    rows = []
    models = list(dict.fromkeys(summ["model"]))
    for label, sel in [(m, [m]) for m in models] + [("All models", models)]:
        a = summ[summ["model"].isin(sel)]
        rows.append({"model": label, "rho_min": a["rho_mean"].min(), "rho_max": a["rho_mean"].max(),
                     "chance_mean": a["chance"].mean(), "excess_min": a["excess"].min(),
                     "excess_max": a["excess"].max(), "excess_min_method": a.loc[a["excess"].idxmin(), "method"],
                     "excess_max_method": a.loc[a["excess"].idxmax(), "method"]})
    return pd.DataFrame(rows)


def spearman_top_sets(runs, METHOD_DATA, models=("MA", "C3"), n_top=50, n_chance=200, seed=0):
    """Spearman rho between the true values and each of the n_top best sets of every run, with the chance level
    (see the top of the file). Saves tables/spearman_runs, spearman_summary and spearman_ranges.
    Returns (summary, runs table)."""
    rng = np.random.default_rng(seed)
    rows = []
    for _, r in runs[runs["problem"].isin(models)].iterrows():
        L, lt, lb, ub = _top_sets(r, METHOD_DATA, n_top)
        rho = np.array([_rho(lt, s) for s in L])
        ch = np.nan
        if lb is not None:
            ch = np.nanmean([_rho(lt, lb + rng.uniform(size=len(lt)) * (ub - lb)) for _ in range(n_chance)])
        rows.append({"model": r["problem"], "method": r["method"], "seed": r["seed"],
                     "rho_mean": np.nanmean(rho), "rho_sd": np.nanstd(rho, ddof=1), "rho_min": np.nanmin(rho),
                     "rho_max": np.nanmax(rho), "n_sets": int(np.isfinite(rho).sum()), "chance": ch})
    per = pd.DataFrame(rows)
    srows = []
    for p in models_present(per.rename(columns={"model": "problem"}), models):
        g = per[per["model"] == p]
        for m in sorted(set(g["method"]), key=method_order):
            h = g[g["method"] == m]
            srows.append({"model": MODEL_NAME.get(p, p), "method": method_label(m), "runs": len(h),
                          "rho_mean": h["rho_mean"].mean(), "rho_mean_sd": h["rho_mean"].std(ddof=1),
                          "within_sd": h["rho_sd"].mean(), "within_sd_sd": h["rho_sd"].std(ddof=1),
                          "rho_min": h["rho_min"].min(), "rho_max": h["rho_max"].max(),
                          "chance": h["chance"].mean(), "chance_sd": h["chance"].std(ddof=1)})
    summ = pd.DataFrame(srows)
    summ["excess"] = summ["rho_mean"] - summ["chance"]
    per = per.assign(model=per["model"].map(lambda p: MODEL_NAME.get(p, p)),
                     method=per["method"].map(method_label))
    save_table(per, "spearman_runs")
    save_table(summ, "spearman_summary")
    save_table(_ranges(summ), "spearman_ranges")
    return summ, per

