"""
Convergence and computational cost.

    from common import load_runs
    from convergence import add_times, plot_convergence_cost
    runs = add_times(load_runs(METHOD_DATA, models=["MA", "C3"]), METHOD_DATA)
    plot_convergence_cost(runs)

Figure (figures/convergence_cost): 2 x 3 panels, rows = models, columns =
    (1) best chi^2 so far against the number of evaluations,
    (2) best chi^2 so far against the compute time,
    (3) compute time per run, split into optimizer (Gaussian-process fitting and acquisition) and simulation.
Curves (columns 1, 2): geometric mean over the runs of a method, 10^mean(log10 chi^2); band = geometric mean
times / divided by one geometric SD, 10^(mean +- SD of log10 chi^2) (SD with ddof = 1). until="min": a curve
ends where the shortest (column 1) or fastest (column 2) run of the method ends, and in column 2 starts where
the last run has its first evaluation, so every point rests on all runs.
Bars (column 3): mean optimizer time (dark) and mean simulation time (light) per run; error bar = SD of the total
time; text = optimizer share of the mean total time.

Times are the per-evaluation "opt_seconds" (GP fit + acquisition) and "eval_seconds" (simulation) stored in every
run; compute time = their cumulative sum (queueing, saving and restarts are not included).

Tables (CSV):
    convergence_evaluations   geometric mean and band of the best chi^2 per evaluation (column 1)
    convergence_time          the same on the compute-time grid (column 2)
    compute_time_runs         optimizer, simulation and total time of every run (hours) and the optimizer share
    compute_time_summary      the same per method, mean and SD over the runs (column 3)
"""
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter, LogLocator, MultipleLocator

from common import (MODEL_NAME, method_handles, method_label, method_style, methods_present, models_present,
                    results_of, save_figure, save_table)

UNIT = {"s": 1.0, "min": 60.0, "h": 3600.0}


# ----------------------------------------------------------------------------------------------
# compute times
# ----------------------------------------------------------------------------------------------
def add_times(runs, METHOD_DATA):
    """Adds per run: opt_s, sim_s (seconds per evaluation), t_cum_s (cumulative seconds), total_opt_s,
    total_sim_s, total_s. Runs without stored times get NaN and are left out of the time panels."""
    runs = runs.copy()
    cols = {c: [] for c in ("opt_s", "sim_s", "t_cum_s", "total_opt_s", "total_sim_s", "total_s")}
    for _, r in runs.iterrows():
        md = results_of(METHOD_DATA, r["key"])
        opt, sim = md.get("opt_seconds"), md.get("eval_seconds", md.get("sim_seconds"))
        if opt is None or sim is None:
            for c in cols:
                cols[c].append(np.nan)
            continue
        opt, sim = np.asarray(opt, float).reshape(-1), np.asarray(sim, float).reshape(-1)
        n = min(len(opt), len(sim), r["n_evals"])
        opt, sim = np.nan_to_num(opt[:n]), np.nan_to_num(sim[:n])
        cols["opt_s"].append(opt)
        cols["sim_s"].append(sim)
        cols["t_cum_s"].append(np.cumsum(opt + sim))
        cols["total_opt_s"].append(float(opt.sum()))
        cols["total_sim_s"].append(float(sim.sum()))
        cols["total_s"].append(float(opt.sum() + sim.sum()))
    for c, v in cols.items():
        runs[c] = v
    return runs


def _timed(runs):
    return runs[runs["total_s"].notna()] if "total_s" in runs else runs.iloc[0:0]


# ----------------------------------------------------------------------------------------------
# curves (shared by the figure and the tables)
# ----------------------------------------------------------------------------------------------
def _geo_stats(V):
    """V: runs x points (chi^2, NaN = missing) -> geometric mean, mean / SD, mean x SD, number of runs per point."""
    with np.errstate(divide="ignore", invalid="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        L = np.where(V > 0, np.log10(V), np.nan)
        m = np.nanmean(L, 0)
        n = np.sum(np.isfinite(L), 0)
        s = np.where(n > 1, np.nanstd(L, 0, ddof=1), np.nan)
    return 10 ** m, 10 ** (m - s), 10 ** (m + s), n


def _evaluation_curves(g, methods, until):
    """{method: (evaluation numbers, runs x evaluations array of the best chi^2 so far)}."""
    out = {}
    for m in methods_present(g, methods):
        h = g[g["method"] == m]
        lens = [len(b) for b in h["best_so_far"]]
        n = min(lens) if until == "min" else max(lens)
        B = np.full((len(h), n), np.nan)
        for i, b in enumerate(h["best_so_far"]):
            k = min(len(b), n)
            B[i, :k] = b[:k]
        B[~np.isfinite(B)] = np.nan
        out[m] = (np.arange(1, n + 1), B)
    return out


def _time_curves(g, methods, until, unit, log_time, n_grid):
    """{method: (time grid in `unit`, runs x grid array of the best chi^2 so far)}."""
    sc = UNIT[unit]
    out = {}
    for m in methods_present(g, methods):
        h = g[g["method"] == m]
        T = [np.asarray(t) / sc for t in h["t_cum_s"]]
        Bs = [np.asarray(b)[:len(t)] for b, t in zip(h["best_so_far"], T)]
        ends = [t[-1] for t in T if len(t)]
        starts = [t[0] for t in T if len(t)]
        if not ends:
            continue
        t_end = min(ends) if until == "min" else max(ends)
        t_start = max(starts) if until == "min" else min(starts)   # "min": all runs present along the curve
        grid = np.geomspace(max(t_start, 1e-9), t_end, n_grid) if log_time else np.linspace(t_start, t_end, n_grid)
        V = np.full((len(T), n_grid), np.nan)
        for i, (t, b) in enumerate(zip(T, Bs)):
            idx = np.searchsorted(t, grid, side="right") - 1
            ok = (idx >= 0) & (grid <= t[-1])
            V[i, ok] = b[idx[ok]]
        V[~np.isfinite(V)] = np.nan
        out[m] = (grid, V)
    return out


def _curve_table(curves, model, xname):
    rows = []
    for m, (x, V) in curves.items():
        gm, lo, hi, n = _geo_stats(V)
        rows.append(pd.DataFrame({"model": MODEL_NAME.get(model, model), "method": method_label(m), xname: x,
                                  "geometric_mean": gm, "band_lower": lo, "band_upper": hi, "runs": n}))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


# ----------------------------------------------------------------------------------------------
# panels
# ----------------------------------------------------------------------------------------------
def _draw_curve(ax, x, V, m, band):
    gm, lo, hi, _ = _geo_stats(V)
    col, ls = method_style(m)
    ax.plot(x, gm, color=col, ls=ls, lw=1.5, zorder=3)
    if band and V.shape[0] > 1:
        ax.fill_between(x, lo, hi, color=col, alpha=0.12, lw=0, zorder=2)


def _even_decades(ax):
    """A tick at every decade, numbers only at even powers: 10^-2, 10^0, 10^2, ..."""
    def fmt(v, _):
        e = int(round(np.log10(v))) if v > 0 else 1
        return rf"$10^{{{e}}}$" if e % 2 == 0 and np.isclose(v, 10.0 ** e) else ""
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=40))
    ax.yaxis.set_major_formatter(FuncFormatter(fmt))


def _panel_time_split(ax, g, methods, unit, fs):
    """Horizontal bars: mean optimizer + simulation time per run, SD of the total, optimizer share."""
    sc = UNIT[unit]
    meths = methods_present(g, methods)
    for i, m in enumerate(meths):
        h = g[g["method"] == m]
        o, s = h["total_opt_s"].to_numpy(float) / sc, h["total_sim_s"].to_numpy(float) / sc
        mo, ms = o.mean(), s.mean()
        sd = (o + s).std(ddof=1) if len(o) > 1 else 0.0
        col = method_style(m)[0]
        ax.barh(i, mo, color=col, height=0.6, edgecolor="white", lw=0.5)
        ax.barh(i, ms, left=mo, color=col, alpha=0.35, height=0.6, edgecolor="white", lw=0.5)
        if sd > 0:
            ax.errorbar(mo + ms, i, xerr=sd, fmt="none", ecolor="#111111", elinewidth=1.0, capsize=3, zorder=4)
        share = 100 * mo / (mo + ms) if (mo + ms) > 0 else np.nan
        ax.text(1.01, i, f"{share:.0f} %", transform=ax.get_yaxis_transform(), va="center", fontsize=fs - 1)
    ax.set_yticks(range(len(meths)))
    ax.set_yticklabels([method_label(m) for m in meths], fontsize=fs)
    ax.set_ylim(len(meths) - 0.5, -0.5)
    ax.set_xlim(left=0)
    ax.set_xlabel(f"Compute time per run ({unit})")


# ----------------------------------------------------------------------------------------------
# figure and tables
# ----------------------------------------------------------------------------------------------
def plot_convergence_cost(runs, models=("MA", "C3"), methods=None, unit="h", log_time=True, band=True,
                          until="min", n_grid=400, panel=(5.2, 4.3), font=14, c_xstep=5,
                          out="convergence_cost", show=False):
    """2 x 3 figure (rows = models; columns = chi^2 vs evaluations, chi^2 vs time, time split) and its tables.
    font = tick labels, method names and legend (axis labels +1, model names +2, panel letters +7).
    c_xstep: x-tick spacing of the time-split panel of the first row (None = automatic). Returns the axes."""
    timed = _timed(runs)
    models = models_present(runs, models)
    rc = {"font.size": font, "axes.labelsize": font + 1, "xtick.labelsize": font, "ytick.labelsize": font,
          "legend.fontsize": font, "axes.linewidth": 1.1, "xtick.major.width": 1.1, "ytick.major.width": 1.1,
          "axes.grid": False}
    t_eval, t_time = [], []
    with plt.rc_context(rc):
        fig, axes = plt.subplots(len(models), 3, figsize=(3 * panel[0], len(models) * panel[1] + 1.2), squeeze=False)
        used = []
        for r, p in enumerate(models):
            g, gt = runs[runs["problem"] == p], timed[timed["problem"] == p]
            a1, a2, a3 = axes[r]

            # (1) best chi^2 vs evaluations
            ce = _evaluation_curves(g, methods, until)
            for m, (x, V) in ce.items():
                _draw_curve(a1, x, V, m, band)
            used += list(ce)
            t_eval.append(_curve_table(ce, p, "evaluation"))
            n_init = int(np.median(g["n_init"]))
            if n_init:                                             # end of the initial design
                a1.axvline(n_init + 0.5, color="#999999", ls=":", lw=0.9, zorder=1)
            a1.set_yscale("log")
            _even_decades(a1)
            a1.set_xlabel("Evaluations")
            a1.set_ylabel(r"Best $\chi^2$ so far")

            # (2) best chi^2 vs compute time, (3) time split
            if len(gt):
                ct = _time_curves(gt, methods, until, unit, log_time, n_grid)
                for m, (x, V) in ct.items():
                    _draw_curve(a2, x, V, m, band)
                used += list(ct)
                t_time.append(_curve_table(ct, p, f"time_{unit}"))
                a2.set_yscale("log")
                _even_decades(a2)
                if log_time:
                    a2.set_xscale("log")
                a2.set_xlabel(f"Compute time ({unit})")
                a2.set_ylabel(r"Best $\chi^2$ so far")
                _panel_time_split(a3, gt, methods, unit, font)
            else:
                for ax in (a2, a3):
                    ax.text(0.5, 0.5, "no times", transform=ax.transAxes, ha="center", va="center", color="#777777")

            a1.annotate(MODEL_NAME.get(p, p), xy=(0, 0.5), xycoords="axes fraction", xytext=(-6.0 * font, 0),
                        textcoords="offset points", rotation=90, ha="center", va="center", fontsize=font + 2,
                        fontweight="bold")
            for ax in axes[r]:
                for sp in ("top", "right"):
                    ax.spines[sp].set_visible(False)
        for ax in axes[:-1].ravel():                               # x-axis labels on the last row only
            ax.set_xlabel("")
        if c_xstep:
            axes[0, 2].xaxis.set_major_locator(MultipleLocator(c_xstep))
        for ax, letter in zip(axes.ravel(), "abcdefghijkl"):
            ax.annotate(letter, xy=(0, 1), xycoords="axes fraction", xytext=(-3.0 * font, 10),
                        textcoords="offset points", fontsize=font + 7, fontweight="bold", ha="left", va="bottom")
        fig.tight_layout(h_pad=2.5, w_pad=2.5)
        handles = method_handles(used, lw=2.0) + [
            Patch(color="#555555", label="optimizer (GP fit + acquisition)"),
            Patch(color="#555555", alpha=0.35, label="simulation"),
            Line2D([], [], color="#111111", marker="|", ms=9, lw=1.2, label=r"$\pm$ SD of the total"),
            Line2D([], [], ls="", label="% = optimizer share")]
        fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=6, frameon=False,
                   fontsize=font)
    save_figure(fig, out, show)

    save_table(pd.concat(t_eval, ignore_index=True), "convergence_evaluations")
    if t_time:
        save_table(pd.concat(t_time, ignore_index=True), "convergence_time")
    compute_time_tables(runs, models, methods)
    return axes


def compute_time_tables(runs, models=("MA", "C3"), methods=None):
    """compute_time_runs (every run) and compute_time_summary (mean and SD per method), in hours."""
    t = _timed(runs)
    t = t[t["problem"].isin(models)]
    per = pd.DataFrame({"model": [MODEL_NAME.get(p, p) for p in t["problem"]],
                        "method": [method_label(m) for m in t["method"]], "seed": t["seed"],
                        "total_h": t["total_s"] / 3600, "optimizer_h": t["total_opt_s"] / 3600,
                        "simulation_h": t["total_sim_s"] / 3600,
                        "optimizer_share_pct": 100 * t["total_opt_s"] / t["total_s"]})
    rows = []
    for p in models:
        g = t[t["problem"] == p]
        for m in methods_present(g, methods):
            h = per[(per["model"] == MODEL_NAME.get(p, p)) & (per["method"] == method_label(m))]
            r = {"model": MODEL_NAME.get(p, p), "method": method_label(m), "runs": len(h)}
            for c in ("total_h", "optimizer_h", "simulation_h", "optimizer_share_pct"):
                r[f"{c}_mean"], r[f"{c}_sd"] = h[c].mean(), h[c].std(ddof=1)
            rows.append(r)
    save_table(per, "compute_time_runs")
    save_table(pd.DataFrame(rows), "compute_time_summary")
    return per, pd.DataFrame(rows)
