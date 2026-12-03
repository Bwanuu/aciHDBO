"""
Overview of the four parameter groups: what each group means (illustration) and how many parameters each method
put in it, for the Mass Action Model and the Michaelis-Menten Model.

    from group_overview import plot_group_overview
    plot_group_overview([pat_ma, pat_c3])          # outputs of parameter_groups.analyse_patterns

Figure (figures/group_overview), 3 x 4 panels, columns = Recovered | Precise but biased | Broad | Multimodal:
    row 1  illustration in the style of the parameter histograms (fixed example shapes, not data)
    row 2  Mass Action Model: one bar per method, mean number of parameters over the runs
    row 3  Michaelis-Menten Model: the same
Counts: per run, the number of parameters in each group; then mean and SD over the runs of a method. Parameters
with "too few sets" are left out. Rows 2 and 3 share the y-axis within a column, so the models can be compared.
Table (CSV, tables/group_overview_counts): model, method, runs, and per group the mean and SD.
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.legend_handler import HandlerBase
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
from scipy.stats import norm

from common import GROUPS, GROUP_KEYS, MODEL_NAME, method_label, method_order, save_figure, save_table, split_seed

# Illustration: search box on the axis log10(k / k_true), true value at 0
LO, HI, MARGIN, BINS = -0.42, 0.58, 0.12, 30
TRUE_C, BEST_C = "#1f4e9c", "#c0392b"
ILLUSTRATION = [  # (50 best sets, all evaluated sets, best set, uniform share of all evaluated sets)
    ([(0.0, 0.10, 1.0)], [(0.0, 0.16, 1.0)], 0.012, 0.35),                                    # recovered
    ([(0.31, 0.09, 1.0)], [(0.30, 0.15, 1.0)], 0.30, 0.35),                                   # precise but biased
    ([(0.06, 0.30, 1.0)], [(0.06, 0.35, 1.0)], 0.21, 0.60),                                   # broad
    ([(-0.25, 0.04, 0.5), (0.32, 0.04, 0.5)], [(-0.25, 0.08, 0.5), (0.32, 0.08, 0.5)], 0.315, 0.35)]  # multimodal


# ----------------------------------------------------------------------------------------------
# counts
# ----------------------------------------------------------------------------------------------
def group_counts(pats, models=("MA", "C3")):
    """{model: DataFrame (index: methods; columns: <group>_mean, <group>_sd)} of the number of parameters per
    group, over the runs of each method."""
    pats = pats if isinstance(pats, (list, tuple)) else [pats]
    per = pd.concat([p["per_parameter"] for p in pats], ignore_index=True)
    per = per[per["category"] != "too few sets"]
    cs = [split_seed(m) for m in per["method"]]
    per = per.assign(meth=[c.split("_", 1)[0].lower() for c, _ in cs],
                     prob=[c.split("_", 1)[1] if "_" in c else "all" for c, _ in cs], seed=[s for _, s in cs])
    sg = pd.to_numeric(per["subgroup_id"], errors="coerce")
    per["group"] = ""
    for key, _, ids, _ in GROUPS:
        per.loc[sg.isin(ids), "group"] = key
    out = {}
    for model in models:
        g = per[per["prob"] == model]
        if g.empty:
            continue
        runs = pd.DataFrame([{"method": meth, "seed": seed, **{k: int((h["group"] == k).sum()) for k in GROUP_KEYS}}
                             for (meth, seed), h in g.groupby(["meth", "seed"])])
        agg = runs.groupby("method")[GROUP_KEYS].agg(["mean", "std"])
        agg.columns = [f"{k}_{'sd' if s == 'std' else s}" for k, s in agg.columns]
        agg["runs"] = runs.groupby("method").size()
        out[model] = agg.loc[sorted(agg.index, key=method_order)]
    if not out:
        raise ValueError("no runs for any of the models")
    return out


# ----------------------------------------------------------------------------------------------
# drawing
# ----------------------------------------------------------------------------------------------
class _Bracket:
    """Legend placeholder for the |--| symbol of the central 80 % interval."""
    def __init__(self, color="#555555", lw=2.6):
        self.color, self.lw = color, lw


class _BracketHandler(HandlerBase):
    def create_artists(self, legend, orig, xd, yd, width, height, fontsize, trans):
        y, h = yd + height / 2, height * 0.45
        kw = dict(color=orig.color, lw=orig.lw, transform=trans, solid_capstyle="butt")
        return [Line2D([xd, xd + width], [y, y], **kw), Line2D([xd, xd], [y - h, y + h], **kw),
                Line2D([xd + width, xd + width], [y - h, y + h], **kw)]


def _density(x, comps, unif=0.0):
    """Mixture of normal densities plus a uniform share over the box."""
    return sum(w * norm.pdf(x, m, sd) for m, sd, w in comps) + unif / (HI - LO)


def _illustration(ax, spec, col, font):
    """Histogram shaped like a density: all evaluated sets (grey), 50 best sets (group colour), central 80 %
    interval (bracket), best set and true value (dashed), outside the search range (hatched)."""
    top, grey, best, unif = spec
    span = HI - LO
    x0, x1 = LO - MARGIN * span, HI + MARGIN * span
    for a0, a1 in ((x0, LO), (HI, x1)):
        ax.axvspan(a0, a1, fc="#f2f2f2", ec="#c4c4c4", hatch="////", lw=0, zorder=0)
    ax.axvline(LO, color="#6b7480", lw=1.0, zorder=1)
    ax.axvline(HI, color="#6b7480", lw=1.0, zorder=1)
    edges = np.linspace(LO, HI, BINS + 1)
    mid = (edges[:-1] + edges[1:]) / 2
    g = _density(mid, grey, unif)
    g = g / g.max()
    t = _density(mid, top)
    t = np.minimum(0.5 * t / t.max(), g)                           # the best sets are part of all evaluated sets
    ax.stairs(g, edges, fill=True, color="#b8bec6", alpha=0.75, zorder=2)
    ax.stairs(t, edges, fill=True, color=col, alpha=0.75, zorder=3)
    ax.stairs(t, edges, color=col, lw=1.2, zorder=4)
    smp = np.concatenate([np.random.default_rng(1).normal(m, sd, int(4000 * w)) for m, sd, w in top])
    q10, q90 = np.percentile(np.clip(smp, LO, HI), [10, 90])
    yb = 1.14
    ax.plot([q10, q90], [yb, yb], color=col, lw=3, solid_capstyle="butt", zorder=6)
    for q in (q10, q90):
        ax.plot([q, q], [yb - 0.06, yb + 0.06], color=col, lw=3, zorder=6)
    ax.axvline(best, color=BEST_C, lw=1.4, ls="--", zorder=5)
    ax.axvline(0.0, color=TRUE_C, lw=1.4, ls="--", zorder=5)
    ax.set_xlim(x0, x1)
    ax.set_ylim(0, 1.42)
    ax.set_yticks([])
    ax.set_xticks([LO, 0, HI])
    ax.set_xticklabels(["", "0", ""], fontsize=font)
    ax.set_xlabel("log$_{10}$(k / k$_{true}$)", fontsize=font)
    ax.grid(False)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)


def _bars(ax, counts, key, col, top, font, ylabel):
    """One bar per method: mean number of parameters in the group (value written above the bar)."""
    meths = list(counts.index)
    x = np.arange(len(meths))
    v = counts[f"{key}_mean"].to_numpy(float)
    ax.bar(x, v, color=col, width=0.7, edgecolor="white")
    for xi, vi in zip(x, v):
        ax.text(xi, vi + 0.015 * top, f"{vi:.1f}", ha="center", va="bottom", fontsize=font - 4, fontweight="bold")
    ax.set_ylim(0, top)
    ax.set_xticks(x)
    ax.set_xticklabels([method_label(m) for m in meths], rotation=45, ha="right", fontsize=font - 2)
    ax.tick_params(axis="y", labelsize=font - 1)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))
    ax.grid(False)                                                 # no grid lines
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    if ylabel:
        ax.set_ylabel("Number of Parameters", fontsize=font - 1)


def _legend(fig, y, size):
    handles = [Patch(fc="#f2f2f2", ec="#c4c4c4", hatch="////"), Patch(fc="#b8bec6"), Patch(fc="#777777", alpha=0.7),
               _Bracket(), Line2D([], [], color=BEST_C, ls="--", lw=1.4), Line2D([], [], color=TRUE_C, ls="--", lw=1.4)]
    labels = ["outside search range", "all evaluated sets", "50 best sets (group colour)",
              "central 80 % of the 50 best sets", "best set", "true value"]
    fig.legend(handles, labels, handler_map={_Bracket: _BracketHandler()}, loc="upper center",
               bbox_to_anchor=(0.53, y), ncol=3, frameon=False, fontsize=size, handlelength=2.4)


# ----------------------------------------------------------------------------------------------
# figure
# ----------------------------------------------------------------------------------------------
def plot_group_overview(pats, models=("MA", "C3"), font=13, legend_font=None, row_height=2.5, bar_gap=0.35,
                        out="group_overview", show=False):
    """Figure with 3 x 4 panels (a-l) and its table. All panels have the same size. legend_font: legend of row 1
    (default font + 2); row_height: height of every panel row (inches); bar_gap: space between the bar rows
    (fraction of a row's height). Returns {model: counts table}."""
    counts = group_counts(pats, models)
    models = [m for m in models if m in counts]
    tops = {k: max(float(c[f"{k}_mean"].max()) for c in counts.values()) * 1.18 + 1.0 for k in GROUP_KEYS}
    n = len(models)
    rc = {"font.size": font, "font.weight": "bold", "axes.labelweight": "bold", "axes.titleweight": "bold",
          "axes.linewidth": 1.2, "axes.grid": False}
    with plt.rc_context(rc):
        legend_in = 2.6                                            # room for the x labels of row 1 and the legend
        H = (row_height * (1 + n + bar_gap * (n - 1)) + legend_in) / (0.95 - 0.08)
        fig = plt.figure(figsize=(17, H))
        rest = n + bar_gap * (n - 1)                               # bar rows: n panels as tall as row 1
        outer = fig.add_gridspec(2, 1, height_ratios=[1.0, rest], hspace=legend_in / (row_height * (1 + rest) / 2))
        g_top = outer[0].subgridspec(1, 4, wspace=0.18)
        g_bar = outer[1].subgridspec(n, 4, hspace=bar_gap, wspace=0.18)
        axes = [[fig.add_subplot(g_top[0, c]) for c in range(4)]] + \
               [[fig.add_subplot(g_bar[r, c]) for c in range(4)] for r in range(n)]
        for c, (key, name, _, col) in enumerate(GROUPS):
            _illustration(axes[0][c], ILLUSTRATION[c], col, font)
            axes[0][c].set_title(name, fontsize=font + 3, pad=8)
        for r, model in enumerate(models, start=1):
            for c, (key, _, _, col) in enumerate(GROUPS):
                _bars(axes[r][c], counts[model], key, col, tops[key], font, ylabel=(c == 0))
                if r < n:                                          # method names on the last row only
                    axes[r][c].tick_params(axis="x", which="both", bottom=False, labelbottom=False)
        letters = iter("abcdefghijklmnop")
        for r, row in enumerate(axes):
            for ax in row:
                ax.annotate(next(letters), xy=(0, 1), xycoords="axes fraction", xytext=(-18 if r == 0 else -30, 8),
                            textcoords="offset points", fontsize=font + 6, fontweight="bold", va="bottom")
        fig.subplots_adjust(left=0.09, right=0.985, top=0.95, bottom=0.08)
        for row, title in zip(axes, ["Count"] + [MODEL_NAME.get(m, m) for m in models]):
            bb = row[0].get_position()
            fig.text(0.035, (bb.y0 + bb.y1) / 2, title, rotation=90, ha="center", va="center", fontsize=font + 2,
                     fontweight="bold")
        _legend(fig, axes[0][0].get_position().y0 - 0.85 / fig.get_figheight(),
                font + 2 if legend_font is None else legend_font)
    save_figure(fig, out, show)

    table = pd.concat([c.reset_index().assign(model=MODEL_NAME.get(m, m)) for m, c in counts.items()],
                      ignore_index=True)
    table["method"] = table["method"].map(method_label)
    cols = ["model", "method", "runs"] + [f"{k}_{s}" for k in GROUP_KEYS for s in ("mean", "sd")]
    save_table(table[cols], "group_overview_counts")
    return counts
