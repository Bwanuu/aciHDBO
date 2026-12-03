"""
A/Ci curves: the target curve against the curves of the near-optimal parameter sets, one figure per model, and the
target curves of the Mass Action Model before and after the perturbation.

    from common import load_runs
    from aci_curves import plot_aci_curves, plot_target_curves
    runs = load_runs(METHOD_DATA, models=["MA", "MA_Pert", "C3"])
    plot_aci_curves(runs, METHOD_DATA)        # figures/aci_curves_<model>, tables/aci_curves
    plot_target_curves(METHOD_DATA)           # figures/target_aci_curves, tables/target_aci_curves

plot_aci_curves: 2 x 4 panels per model; columns REMBO, HeSBO, ALEBO, TuRBO; row 1 d = 5 (and TuRBO), row 2
d = 10; the free panel under TuRBO holds the legend. Each panel: target curve (black, +- sigma), light band = range
of the 50 best curves of all runs pooled (50 x runs), bold line = best set over all runs (lowest chi^2). Panel text:
chi^2, reduced chi^2 (chi^2 / nu, nu = data points - d; N/A for TuRBO) and RMSE of the best set, mean over the runs,
and in brackets the range over all 50 x runs best sets. These numbers are the same as in tables/fit_summary (mean
over the runs) and tables/fit_runs (each run), made by fit_quality.fit_tables.
tables/aci_curves (long format) holds the plotted curves and the curves of every run: columns model, method, run
("all runs" or the seed), curve (target, target_sd, best, top_min, top_max), point, co2, value.
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MultipleLocator

from common import (MODEL_NAME, as_array, method_family, method_label, method_order, method_style, models_present,
                    results_of, save_figure, save_table, seed_order, split_name)
from fit_quality import _fit_run

COLUMNS = ["rembo", "hesbo", "alebo", "turbo"]
X_LABEL = r"CO$_2$"
Y_LABEL = r"$A_{net}$ ($\mu$mol m$^{-2}$ s$^{-1}$)"


# ----------------------------------------------------------------------------------------------
# curves of one run
# ----------------------------------------------------------------------------------------------
def _curve_array(A, n):
    """Evaluations x points float array from the stored curves (evaluations without a curve = NaN)."""
    try:
        A = np.asarray(A, dtype=float)
        if A.ndim == 2:
            return A
    except (TypeError, ValueError):
        pass
    width = max((len(np.asarray(a).reshape(-1)) for a in A if a is not None), default=0)
    out = np.full((n, width), np.nan)
    for i, a in enumerate(A):
        if a is not None and len(np.asarray(a).reshape(-1)) == width:
            out[i] = np.asarray(a, dtype=float).reshape(-1)
    return out


def _run_curves(r, METHOD_DATA, n_top):
    """Target, sigma, CO2 levels, best curve (lowest chi^2 of the run) and the n_top best curves after the initial
    design (finite curves only) of one run; None if the run has no stored curves."""
    md = results_of(METHOD_DATA, r["key"])
    A = md.get("anet_curves", md.get("anet_arrays"))
    if A is None:
        return None
    c = np.asarray(r["chi2"], float)
    A = _curve_array(A, len(c))
    start = int(r["n_init"])
    order = start + np.argsort(c[start:], kind="stable")
    top = [i for i in order if np.isfinite(c[i]) and np.all(np.isfinite(A[i]))][:n_top]
    t = as_array(md["targetACi"]).reshape(-1)
    s = as_array(md["sigma_array"]).reshape(-1) if "sigma_array" in md else np.maximum(1, 0.1 * np.abs(t))
    x = as_array(md["co2_range"]).reshape(-1) if "co2_range" in md else np.arange(len(t), dtype=float)
    return {"target": t, "sigma": s, "co2": x, "best": A[int(np.argmin(c))], "top": A[top]}


def _slot(method):
    """(row, column) of a method in the 2 x 4 grid; None for methods without a panel."""
    fam, d = method_family(method)
    if fam not in COLUMNS:
        return None
    return (0 if (fam == "turbo" or d == "5") else 1), COLUMNS.index(fam)


# ----------------------------------------------------------------------------------------------
# numbers in the panels, with the '=' signs aligned
# ----------------------------------------------------------------------------------------------
def _stat_lines(ax, lines, font):
    """Numbers at the bottom right of a panel: label ('... =') and value of every line as separate texts, so that
    the '=' signs can be put on one vertical line (_align_stats)."""
    step = 1.45 * (font - 2)                                       # baseline to baseline, points
    kw = dict(xycoords="axes fraction", textcoords="offset points", va="baseline", fontsize=font - 2, zorder=6,
              bbox=dict(fc="white", ec="none", alpha=0.75, pad=0.8))
    return [(ax.annotate(lab, xy=(0.6, 0.03), xytext=(0, 3 + k * step), ha="right", **kw),
             ax.annotate(val, xy=(0.6, 0.03), xytext=(0, 3 + k * step), ha="left", **kw))
            for k, (lab, val) in enumerate(reversed(lines))]


def _align_stats(fig, stat_text, right=0.97):
    """Puts the '=' signs of each panel on one vertical line, the longest value ending at `right` (axes fraction)."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    for ax, pairs in stat_text:
        w = max(v.get_window_extent(r).width for _, v in pairs) / ax.get_window_extent(r).width
        for lab, val in pairs:
            lab.xy = val.xy = (right - w, 0.03)


def _panel_lines(h, METHOD_DATA, n_top):
    """Panel text of one method: value of the best set (mean over the runs) and range over all best sets."""
    fits = [_fit_run(r, METHOD_DATA, n_top) for _, r in h.iterrows()]
    lines = []
    for key, lab in (("chi2", r"$\chi^2$"), ("chi2_red", r"$\chi^2_{red}$"), ("rmse", "RMSE")):
        best = np.array([f[key] for f in fits], float)
        top = np.concatenate([f[key + "_top"] for f in fits])
        if not np.isfinite(best).any():                            # reduced chi^2 of TuRBO
            lines.append((f"{lab} =", " N/A"))
            continue
        lines.append((f"{lab} =", f" {np.nanmean(best):.3g} ({np.nanmin(top):.3g}–{np.nanmax(top):.3g})"))
    return lines


# ----------------------------------------------------------------------------------------------
# figure per model
# ----------------------------------------------------------------------------------------------
def plot_aci_curves(runs, METHOD_DATA, models=("MA", "MA_Pert", "C3"), n_top=50, target_sd=True, panel=4.5,
                    font=None, col_gap=0.3, x_label=X_LABEL, y_label=Y_LABEL, show=False):
    """One figure per model (figures/aci_curves_<model>) and the curves of all models in tables/aci_curves (see the
    top of the file). target_sd: error bars of +- sigma on the target points.
    panel: size of the square panels (inches). Fonts, lines, markers, ticks and margins grow with it (factor
    panel / 3.2; 3.2 inches with font 12 is the reference). font: base font size (default 12 x panel / 3.2).
    col_gap: inches between the columns (the y axis is shared). Returns the curves table."""
    k = panel / 3.2                                                # size factor
    font = font if font is not None else round(12 * k)
    rc = {"axes.linewidth": 0.8 * k, "xtick.major.size": 3.5 * k, "ytick.major.size": 3.5 * k,
          "xtick.major.width": 0.8 * k, "ytick.major.width": 0.8 * k, "xtick.major.pad": 3.5 * k,
          "ytick.major.pad": 3.5 * k, "axes.grid": False}
    rows = []
    with plt.rc_context(rc):                                       # tick and axis line sizes
        for p in models_present(runs, models):
            g = runs[runs["problem"] == p]
            cur = {r["key"]: _run_curves(r, METHOD_DATA, n_top) for _, r in g.iterrows()}
            g = g[[cur[k] is not None for k in g["key"]]]
            if g.empty:
                continue
            ref = cur[g.iloc[0]["key"]]
            o = np.argsort(ref["co2"])                                 # CO2 levels in increasing order
            xs, t, s = ref["co2"][o], ref["target"][o], ref["sigma"][o]
            name = MODEL_NAME.get(p, p)
            rows += [{"model": name, "method": "", "run": "", "curve": "target", "point": j + 1, "co2": xs[j],
                      "value": t[j]} for j in range(len(xs))]
            rows += [{"model": name, "method": "", "run": "", "curve": "target_sd", "point": j + 1, "co2": xs[j],
                      "value": s[j]} for j in range(len(xs))]

            left, right, bottom, top = 1.0 * k, 0.15, 0.85 * k, 0.15   # margins (inches)
            row_gap = 1.0 * k                                          # room for the x axis of the TuRBO panel
            W = left + 4 * panel + 3 * col_gap + right
            H = bottom + 2 * panel + row_gap + top
            fig, axes = plt.subplots(2, 4, figsize=(W, H), sharex=True, sharey=True,
                                     gridspec_kw=dict(left=left / W, right=1 - right / W, bottom=bottom / H,
                                                      top=1 - top / H, wspace=col_gap / panel, hspace=row_gap / panel))
            filled, stat_text = set(), []
            for m in sorted(set(g["method"]), key=method_order):
                slot = _slot(m)
                if slot is None:
                    continue
                ax = axes[slot]
                filled.add(slot)
                h = g[g["method"] == m].sort_values("seed", key=lambda v: v.map(seed_order))
                col = method_style(m)[0]
                ib = int(np.argmin(h["best_chi2"].to_numpy(float)))
                best_all = cur[h.iloc[ib]["key"]]["best"][o]
                P = np.vstack([cur[k]["top"][:, o] for k in h["key"]])

                ax.plot(xs, t, color="#111111", lw=1.0 * k, marker="o", ms=3.5 * k, zorder=5)
                if target_sd:
                    ax.errorbar(xs, t, yerr=s, fmt="none", ecolor="#111111", elinewidth=0.9 * k, capsize=2.5 * k,
                                capthick=0.9 * k, zorder=5)
                ax.fill_between(xs, P.min(0), P.max(0), color=col, alpha=0.25, lw=0, zorder=2)
                ax.plot(xs, best_all, color=col, lw=2.2 * k, zorder=4)
                stat_text.append((ax, _stat_lines(ax, _panel_lines(h, METHOD_DATA, n_top), font)))
                ax.text(0.04, 0.96, method_label(m), transform=ax.transAxes, ha="left", va="top", fontsize=font + 1,
                        fontweight="bold", color=col, zorder=6)

                # curves for the table: pooled band and best over all runs, then every run
                lab = method_label(m)
                curves = [("all runs", "best", best_all), ("all runs", "top_min", P.min(0)),
                          ("all runs", "top_max", P.max(0))]
                for _, r in h.iterrows():
                    c = cur[r["key"]]
                    curves += [(r["seed"], "best", c["best"][o]), (r["seed"], "top_min", c["top"][:, o].min(0)),
                               (r["seed"], "top_max", c["top"][:, o].max(0))]
                rows += [{"model": name, "method": lab, "run": run, "curve": kind, "point": j + 1, "co2": xs[j],
                          "value": v[j]} for run, kind, v in curves for j in range(len(xs))]

            for r_ in range(2):                                        # panels without runs
                for c_ in range(4):
                    if (r_, c_) != (1, 3) and (r_, c_) not in filled:
                        axes[r_, c_].text(0.5, 0.5, "no runs", transform=axes[r_, c_].transAxes, ha="center",
                                          va="center", color="#999999")
            lax = axes[1, 3]                                           # legend panel
            lax.axis("off")
            if target_sd:
                target_h = lax.errorbar([], [], yerr=[], fmt="-o", ms=4 * k, lw=1.0 * k, color="#111111",
                                        elinewidth=0.9 * k, capsize=2.5 * k, capthick=0.9 * k,
                                        label=r"Target $AC_i$ curve")
            else:
                target_h = Line2D([], [], marker="o", ms=4 * k, lw=1.0 * k, color="#111111",
                                  label=r"Target $AC_i$ curve")
            handles = [target_h, Patch(color="#777777", alpha=0.3, label=f"Top {n_top}: range, all runs pooled"),
                       Line2D([], [], color="#777777", lw=2.2 * k, label="Best over all runs")]
            lax.legend(handles=handles, loc="upper left", frameon=False, fontsize=font - 1)
            for ax in axes.ravel():
                ax.tick_params(labelsize=font)
                ax.grid(False)
            axes[0, 0].yaxis.set_major_locator(MultipleLocator(5))     # y ticks every 5 (shared y axis)
            for c_ in range(4):
                axes[1, c_].set_xlabel(x_label, fontsize=font + 1)
            axes[0, 3].tick_params(labelbottom=True)                   # TuRBO panel: x axis (legend below it)
            axes[0, 3].set_xlabel(x_label, fontsize=font + 1)
            axes[0, 0].set_ylabel(y_label, fontsize=font + 1)
            axes[1, 0].set_ylabel(y_label, fontsize=font + 1)
            _align_stats(fig, stat_text)
            save_figure(fig, f"aci_curves_{p}", show)
    table = pd.DataFrame(rows)
    save_table(table, "aci_curves")
    return table


# ----------------------------------------------------------------------------------------------
# target curves before and after the perturbation
# ----------------------------------------------------------------------------------------------
def _target_of(METHOD_DATA, model):
    """(CO2 levels, target A/Ci curve, sigma) of the first run of a model."""
    for key in METHOD_DATA:
        if split_name(key)[1] == model:
            md = results_of(METHOD_DATA, key)
            t = as_array(md["targetACi"]).reshape(-1)
            s = as_array(md["sigma_array"]).reshape(-1) if "sigma_array" in md else np.maximum(1, 0.1 * np.abs(t))
            x = as_array(md["co2_range"]).reshape(-1) if "co2_range" in md else np.arange(len(t), dtype=float)
            return x, t, s
    raise ValueError(f"no run of model '{model}'")


def plot_target_curves(METHOD_DATA, models=("MA", "MA_Pert"), labels=("True ACi", "Perturbed ACi"),
                       colors=("b", "green"), font=20, show=False):
    """Target A/Ci curves of the Mass Action Model before and after the perturbation in one plot
    (figures/target_aci_curves) and their values (tables/target_aci_curves: co2, target and sigma per model)."""
    fig, ax = plt.subplots(figsize=(8, 7))
    table = None
    for model, lab, col in zip(models, labels, colors):
        x, t, s = _target_of(METHOD_DATA, model)
        ax.plot(x, t, "-o", color=col, label=lab)
        part = pd.DataFrame({"co2": x, f"target_{model}": t, f"sigma_{model}": s})
        table = part if table is None else table.merge(part, on="co2", how="outer")
    ax.set_xlabel(r"$C_i ~ (mM)$", fontsize=font)
    ax.set_ylabel(r"$A\left(\mu mol ~m^{-2} ~s^{-1}\right)$", fontsize=font)
    ax.tick_params(axis="both", labelsize=font)
    ax.grid(False)
    ax.legend()
    save_figure(fig, "target_aci_curves", show)
    save_table(table, "target_aci_curves")
    return table
