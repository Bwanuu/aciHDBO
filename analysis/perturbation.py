"""
Response of the estimates to a known change in the kinetics: the Mass Action Model (before) against the Mass
Action Model with perturbation (after), in which the rate constants of three pathways (Calvin-Benson cycle,
photorespiration, sucrose synthesis; 68 parameters) were increased by 50 % and re-estimated with all other
parameters fixed at their true values.

    from common import load_runs
    from perturbation import (perturbation_groups, shift_analysis, plot_shift, shift_by_group,
                              plot_shift_by_group)
    runs = load_runs(METHOD_DATA, models=["MA", "MA_Pert"])
    perturbation_groups(pat_ma)                                  # groups before (A) and after (B)
    plot_shift(shift_analysis(runs, METHOD_DATA))                # shift of all perturbed parameters
    tb = shift_by_group(runs, METHOD_DATA, pat_ma, reference="before")
    ta = shift_by_group(runs, METHOD_DATA, pat_ma, reference="after")
    plot_shift_by_group([tb, ta])                                # the same per group (2 x 2 panels)

Shift. The run before (MA) and the run after (MA_Pert) with the same optimizer seed form a pair. The estimate of a
parameter in a run is the median of its 50 best sets. The ratio after / before decides: right shift if
>= 1 + threshold (1.1), wrong shift if <= 1 / (1 + threshold), no clear shift otherwise (also when an estimate
is missing). Each class is split by whether the estimate after lies within 10 % of the new true value
(0.9 <= k / k_true <= 1.1). Counts per pair, then mean and SD over the pairs, and the mean as % of the perturbed
parameters. Chance levels in the table (estimates before and after independent log-uniform values in the box,
width W decades): right shift (1 - log10(1 + threshold) / W)^2 / 2 (46 % for 10 % and one decade); within 10 %
log10(1.1 / 0.9) / W (8.7 %).

Tables (CSV): perturbation_groups, perturbation_shift, shift_by_group_before, shift_by_group_after.
Figures: perturbation_shift, shift_by_group_before, shift_by_group_after.
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

from common import (GROUPS, GROUP_COLOR, GROUP_KEYS, GROUP_LABEL, MODEL_NAME, as_array, method_label, method_order,
                    results_of, save_figure, save_table, seed_order, split_seed, top_indices)

SHIFT_COLORS = {"right": "#0072B2", "none": "#8C8C8C", "wrong": "#D55E00"}
SHIFT_LABELS = {"right": "Right shift", "none": "No clear shift", "wrong": "Wrong shift"}
SHIFT_CLASSES = ("right", "none", "wrong")
LIGHT = 0.42                                                       # transparency of "outside 10 %"


# ----------------------------------------------------------------------------------------------
# groups before and after the perturbation
# ----------------------------------------------------------------------------------------------
def _groups_per_parameter(pats):
    """One row per run and parameter with its group key ("not classified" for too few sets)."""
    pats = pats if isinstance(pats, (list, tuple)) else [pats]
    per = pd.concat([p["per_parameter"] for p in pats], ignore_index=True)
    cs = [split_seed(m) for m in per["method"]]
    per = per.assign(seed=[s for _, s in cs], meth=[c.split("_", 1)[0].lower() for c, _ in cs],
                     prob=[c.split("_", 1)[1] if "_" in c else "all" for c, _ in cs])
    sg = pd.to_numeric(per["subgroup_id"], errors="coerce")
    per["group"] = "not classified"
    for key, _, ids, _ in GROUPS:
        per.loc[sg.isin(ids), "group"] = key
    per.loc[per["category"] == "too few sets", "group"] = "not classified"
    return per


def _group_table(per, D):
    """Per method: number of parameters per group, mean and SD over the runs, and the mean as % of D."""
    keys = GROUP_KEYS + (["not classified"] if (per["group"] == "not classified").any() else [])
    rows = []
    for meth in sorted(set(per["meth"]), key=method_order):
        h = per[per["meth"] == meth]
        cnt = pd.DataFrame([{k: int((g["group"] == k).sum()) for k in keys} for _, g in h.groupby("seed")])
        row = {"method": method_label(meth), "runs": len(cnt)}
        for k in keys:
            lab = GROUP_LABEL.get(k, "Not classified")
            row[f"{lab} mean"], row[f"{lab} sd"] = cnt[k].mean(), cnt[k].std(ddof=1)
            row[f"{lab} pct"] = 100 * cnt[k].mean() / D
        rows.append(row)
    return pd.DataFrame(rows)


def perturbation_groups(pat_ma, before="MA", after="MA_Pert"):
    """Classification of the perturbed parameters before (A: the Mass Action runs, counting only the parameters
    estimated in the perturbed runs) and after (B: the perturbed runs) the perturbation: number of parameters per
    group, mean and SD over the runs, and the mean as % of the perturbed parameters.
    pat_ma = analyse_patterns output that holds the MA and MA_Pert runs. Saves tables/perturbation_groups."""
    per = _groups_per_parameter(pat_ma)
    pb, pa = per[per["prob"] == after], per[per["prob"] == before]
    if pb.empty or pa.empty:
        raise ValueError(f"no '{before}' or no '{after}' runs in the analyse_patterns output")
    names = set(pb["parameter"])
    D = len(names)
    A = _group_table(pa[pa["parameter"].isin(names)], D)
    B = _group_table(pb, D)
    table = pd.concat([A.assign(part=f"A: before ({MODEL_NAME[before]})"),
                       B.assign(part=f"B: after ({MODEL_NAME[after]})")], ignore_index=True)
    table.insert(1, "n_parameters", D)
    table = table[["part"] + [c for c in table.columns if c != "part"]]
    save_table(table, "perturbation_groups")
    return table


# ----------------------------------------------------------------------------------------------
# shift of the estimates
# ----------------------------------------------------------------------------------------------
def _runs_of(runs, model):
    g = runs[runs["problem"] == model]
    return g, sorted(set(g["method"]), key=method_order)


def _estimate(r, METHOD_DATA, n_top, names=None):
    """Median (log10) of the n_top best sets per parameter, true values (log10) and box widths (decades), for the
    estimated parameters of the run (or for `names`)."""
    md = results_of(METHOD_DATA, r["key"])
    K = as_array(md["k_samples"])
    kt = as_array(md["true_k"]).reshape(-1)
    act = np.asarray(md.get("active_mask", kt > 0), dtype=bool).reshape(-1) & (kt > 0)
    pn = np.asarray(md["param_names"]).astype(str) if md.get("param_names") is not None \
        else np.array([f"k{j + 1}" for j in range(len(kt))])
    with np.errstate(divide="ignore", invalid="ignore"):
        L = np.nanmedian(np.log10(K[top_indices(r["chi2"], r["n_init"], n_top)]), axis=0)
        lt = np.log10(kt)
    idx = pn[act] if names is None else names
    W = None
    if md.get("param_bounds") is not None:
        b = as_array(md["param_bounds"])
        with np.errstate(divide="ignore", invalid="ignore"):      # fixed parameters have bounds 0 / 0
            W = pd.Series(np.log10(b[1] / b[0]), index=pn).reindex(idx)
    return pd.Series(L, index=pn).reindex(idx), pd.Series(lt, index=pn).reindex(idx), W


def _shift_classes(la, lb, lt, step, lo_ok, hi_ok):
    """Shift class of every parameter ('right' / 'none' / 'wrong') and whether the estimate after is within the
    deviation of the new true value."""
    d = (la - lb).to_numpy()
    e = (la - lt).to_numpy()                                       # log10(estimate after / new true value)
    ok = np.isfinite(d)
    cls = np.where(ok & (d >= step), "right", np.where(ok & (d <= -step), "wrong", "none"))
    within = np.isfinite(e) & (e >= lo_ok) & (e <= hi_ok)
    return cls, within


def shift_analysis(runs, METHOD_DATA, before="MA", after="MA_Pert", threshold=0.10, deviation=0.10, n_top=50):
    """Right / no clear / wrong shift of the perturbed parameters, each within / outside `deviation` of the new true
    value, per method (mean and SD over the run pairs, and % of the perturbed parameters); the column "within" is
    all parameters within `deviation` of the new value (accurately recovered), whatever their shift.
    Saves tables/perturbation_shift, with the chance levels as the last columns. Returns the summary table."""
    step = np.log10(1 + threshold)
    lo_ok, hi_ok = np.log10(1 - deviation), np.log10(1 + deviation)
    gb, _ = _runs_of(runs, before)
    ga, meths = _runs_of(runs, after)
    rows, ch_shift, ch_within = [], [], []
    for m in meths:
        for _, ra in ga[ga["method"] == m].sort_values("seed", key=lambda s: s.map(seed_order)).iterrows():
            rb = gb[(gb["method"] == m) & (gb["seed"] == ra["seed"])]
            if rb.empty:                                           # no partner run: pair skipped
                continue
            la, lt, W = _estimate(ra, METHOD_DATA, n_top)
            lb, _, _ = _estimate(rb.iloc[0], METHOD_DATA, n_top, names=la.index)
            cls, within = _shift_classes(la, lb, lt, step, lo_ok, hi_ok)
            row = {"method": m, "seed": ra["seed"], "n": len(cls)}
            for k in SHIFT_CLASSES:
                row[f"{k}_within"] = int(np.sum((cls == k) & within))
                row[f"{k}_outside"] = int(np.sum((cls == k) & ~within))
                row[k] = row[f"{k}_within"] + row[f"{k}_outside"]
            row["within"] = int(np.sum(within))
            rows.append(row)
            if W is not None:
                w = W.to_numpy()
                ch_shift.append(np.nanmean(np.where(w > step, (1 - step / w) ** 2 / 2, 0.0)))
                ch_within.append(np.nanmean(np.minimum((hi_ok - lo_ok) / w, 1.0)))
    per = pd.DataFrame(rows)
    cols = [f"{k}_{w}" for k in SHIFT_CLASSES for w in ("within", "outside")] + list(SHIFT_CLASSES) + ["within"]
    summ = []
    for m in sorted(set(per["method"]), key=method_order):
        h = per[per["method"] == m]
        row = {"method": m, "label": method_label(m), "pairs": len(h), "n": int(h["n"].iloc[0])}
        for c in cols:
            row[c + "_mean"], row[c + "_sd"] = h[c].mean(), h[c].std(ddof=1)
            row[c + "_pct"] = 100 * row[c + "_mean"] / row["n"]
        summ.append(row)
    S = pd.DataFrame(summ)
    chance_shift = float(np.nanmean(ch_shift)) if ch_shift else (1 - step) ** 2 / 2
    chance_within = float(np.nanmean(ch_within)) if ch_within else hi_ok - lo_ok
    S.attrs.update(threshold=threshold, deviation=deviation, chance_shift=chance_shift, chance_within=chance_within)
    csv = S.drop(columns="method").rename(columns={"label": "method", "n": "n_parameters"})
    csv["chance_right_shift_pct"] = 100 * chance_shift
    csv["chance_within_pct"] = 100 * chance_within
    save_table(csv, "perturbation_shift")
    return S


def plot_shift(summary, font=13, min_label=5, out="perturbation_shift", show=False):
    """Horizontal stacked bars, one per method: right / no clear / wrong shift as % of the perturbed parameters
    (mean over the run pairs); dark = estimate after the perturbation within 10 % of the new true value, light =
    outside. Numbers on the segments of at least `min_label` %. summary = shift_analysis output.
    Saves figures/perturbation_shift."""
    S = summary
    y = np.arange(len(S))
    n = S["n"].to_numpy(float)
    dv = 100 * S.attrs.get("deviation", 0.1)
    rc = {"font.size": font, "axes.labelsize": font + 1, "xtick.labelsize": font, "ytick.labelsize": font,
          "legend.fontsize": font, "axes.grid": False}
    with plt.rc_context(rc):
        fig, ax = plt.subplots(figsize=(9.5, 0.62 * len(S) + 2.6))
        left = np.zeros(len(S))
        for k in SHIFT_CLASSES:
            for part, alpha in (("within", 1.0), ("outside", LIGHT)):
                v = 100 * S[f"{k}_{part}_mean"].to_numpy() / n
                ax.barh(y, v, left=left, height=0.66, color=SHIFT_COLORS[k], alpha=alpha, edgecolor="white", lw=1)
                for yi, l, vi in zip(y, left, v):
                    if vi >= min_label:
                        ax.text(l + vi / 2, yi, f"{vi:.0f}", ha="center", va="center", fontsize=font - 2,
                                fontweight="bold", color="white" if alpha == 1.0 else "#222222")
                left += v
        ax.set_yticks(y)
        ax.set_yticklabels(S["label"])
        ax.set_ylim(len(S) - 0.5, -0.5)
        ax.set_xlim(0, 100)
        ax.set_xlabel("Perturbed parameters (%)")
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        handles = []
        for k in SHIFT_CLASSES:                                    # one legend column per class
            handles += [Patch(color=SHIFT_COLORS[k], label=f"{SHIFT_LABELS[k]}, within {dv:g} %"),
                        Patch(color=SHIFT_COLORS[k], alpha=LIGHT, label=f"{SHIFT_LABELS[k]}, outside {dv:g} %")]
        ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.45, -0.16), ncol=len(SHIFT_CLASSES),
                  frameon=False, fontsize=font - 2, columnspacing=1.5)
        fig.tight_layout()
    save_figure(fig, out, show)
    return ax


# ----------------------------------------------------------------------------------------------
# shift per group
# ----------------------------------------------------------------------------------------------
def _seed_str(s):
    s = str(s).strip()
    return str(int(float(s))) if s.replace(".", "", 1).isdigit() else s


def shift_per_parameter(runs, METHOD_DATA, before="MA", after="MA_Pert", threshold=0.10, deviation=0.10, n_top=50):
    """Shift class of every perturbed parameter in every run pair (same rules as shift_analysis): columns method,
    seed, parameter, shift ('right' / 'none' / 'wrong'), within."""
    step = np.log10(1 + threshold)
    lo_ok, hi_ok = np.log10(1 - deviation), np.log10(1 + deviation)
    gb, _ = _runs_of(runs, before)
    ga, meths = _runs_of(runs, after)
    out = []
    for m in meths:
        for _, ra in ga[ga["method"] == m].iterrows():
            rb = gb[(gb["method"] == m) & (gb["seed"] == ra["seed"])]
            if rb.empty:
                continue
            la, lt, _ = _estimate(ra, METHOD_DATA, n_top)
            lb, _, _ = _estimate(rb.iloc[0], METHOD_DATA, n_top, names=la.index)
            cls, within = _shift_classes(la, lb, lt, step, lo_ok, hi_ok)
            out.append(pd.DataFrame({"method": str(m).lower(), "seed": _seed_str(ra["seed"]),
                                     "parameter": la.index.astype(str), "shift": cls, "within": within}))
    return pd.concat(out, ignore_index=True)


def shift_by_group(runs, METHOD_DATA, pat_ma, reference="before", before="MA", after="MA_Pert", threshold=0.10,
                   deviation=0.10, n_top=50):
    """How often a parameter of each group shifted right / not / wrong. reference='before': the group of the
    parameter in the run before the perturbation; 'after': in the perturbed run. Counts per run pair, averaged over
    the pairs (a pair with no parameter in a group counts 0). Per method and group: n_mean, n_sd (parameters in
    the group per pair), and per shift class k: k_mean, k_sd, k_within_mean, k_pct = 100 k_mean / n_mean.
    Saves tables/shift_by_group_<reference>. Returns the table."""
    sh = shift_per_parameter(runs, METHOD_DATA, before, after, threshold, deviation, n_top)
    per = _groups_per_parameter(pat_ma)
    per = per[per["prob"] == (before if reference == "before" else after)]
    if per.empty:
        raise ValueError(f"no '{before if reference == 'before' else after}' runs in the analyse_patterns output")
    per = per.assign(meth=per["meth"].str.lower(), seed=[_seed_str(s) for s in per["seed"]],
                     parameter=per["parameter"].astype(str))[["meth", "seed", "parameter", "group"]]
    M = sh.merge(per, left_on=["method", "seed", "parameter"], right_on=["meth", "seed", "parameter"], how="left")
    M = M.dropna(subset=["group"])
    M = M[M["group"].isin(GROUP_KEYS)]                             # not classified parameters are left out
    rows = []
    for m in sorted(set(M["method"]), key=method_order):
        seeds = sorted(set(sh.loc[sh["method"] == m, "seed"]), key=seed_order)
        h = M[M["method"] == m]
        for g in GROUP_KEYS:
            cnt = []                                               # counts of one run pair
            for sd in seeds:
                hs = h[(h["seed"] == sd) & (h["group"] == g)]
                c = {"n": len(hs)}
                for k in SHIFT_CLASSES:
                    c[k] = int((hs["shift"] == k).sum())
                    c[k + "_within"] = int(((hs["shift"] == k) & hs["within"]).sum())
                cnt.append(c)
            C = pd.DataFrame(cnt)
            row = {"method": m, "label": method_label(m), "group": g, "pairs": len(C),
                   "n_mean": C["n"].mean(), "n_sd": C["n"].std(ddof=1)}
            for k in SHIFT_CLASSES:
                row[k + "_mean"], row[k + "_sd"] = C[k].mean(), C[k].std(ddof=1)
                row[k + "_within_mean"] = C[k + "_within"].mean()
                row[k + "_pct"] = 100 * row[k + "_mean"] / row["n_mean"] if row["n_mean"] > 0 else np.nan
            rows.append(row)
    T = pd.DataFrame(rows)
    T.attrs.update(reference=reference, threshold=threshold, deviation=deviation)
    csv = T.drop(columns="method").rename(columns={"label": "method", "n_mean": "n_parameters_mean",
                                                    "n_sd": "n_parameters_sd"})
    csv["group"] = csv["group"].map(GROUP_LABEL)
    csv.insert(0, "group_in", MODEL_NAME.get(before if reference == "before" else after, reference))
    save_table(csv, f"shift_by_group_{reference}")
    return T


def plot_shift_by_group(tables, font=12, min_label=8, combined=False, out=None, show=False):
    """Stacked horizontal bars in a 2 x 2 grid of panels: Recovered, Precise but biased (top), Broad, Multimodal
    (bottom); one bar per method, stacked by right / no clear / wrong shift as % of the parameters of that group
    (mean over the run pairs). Right of each bar: parameters in the group per run pair, mean ± SD.
    tables: one table of shift_by_group or a list [before, after]: one figure per table
    (figures/shift_by_group_before, _after); combined=True: one figure, a 2 x 2 block per table (a above b)."""
    if isinstance(tables, (list, tuple)) and len(tables) > 1 and not combined:
        return [plot_shift_by_group(T, font=font, min_label=min_label, show=show,
                                    out=None if out is None else f"{out}_{T.attrs.get('reference', i)}")
                for i, T in enumerate(tables)]
    tables = tables if isinstance(tables, (list, tuple)) else [tables]
    meths = sorted(set().union(*[set(T["method"]) for T in tables]), key=method_order)
    labels = [method_label(m) for m in meths]
    y = np.arange(len(meths))
    ref_title = {"before": f"Group before the perturbation ({MODEL_NAME['MA']})",
                 "after": f"Group after the perturbation ({MODEL_NAME['MA_Pert']})"}
    rc = {"font.size": font, "axes.labelsize": font, "xtick.labelsize": font - 1, "ytick.labelsize": font,
          "legend.fontsize": font - 1, "axes.grid": False}
    with plt.rc_context(rc):
        nb = len(tables)
        row_h = 0.42 * len(meths)                                  # inches per panel row
        gap_in, spacer_in = 0.85, 0.1                              # between panel rows; extra row between blocks
        top_in, bot_in = (1.05 if nb > 1 else 0.6), 1.1
        left_in, right_in, panel_w, wgap_in = 1.35, 1.0, 3.6, 1.5
        heights = []
        for b in range(nb):
            heights += [row_h, row_h] + ([spacer_in] if b < nb - 1 else [])
        W = 2 * panel_w + wgap_in + left_in + right_in
        H = sum(heights) + (len(heights) - 1) * gap_in + top_in + bot_in
        fig = plt.figure(figsize=(W, H))
        gs = fig.add_gridspec(len(heights), 2, height_ratios=heights, hspace=gap_in / np.mean(heights),
                              wspace=wgap_in / panel_w, left=left_in / W, right=1 - right_in / W,
                              top=1 - top_in / H, bottom=bot_in / H)
        axes = np.empty((2 * nb, 2), dtype=object)
        first = None
        for b in range(nb):
            for i in range(2):
                for j in range(2):
                    ax = fig.add_subplot(gs[3 * b + i, j], sharey=first)
                    first = first or ax
                    axes[2 * b + i, j] = ax
        for b, T in enumerate(tables):
            for c, g in enumerate(GROUP_KEYS):
                ax = axes[2 * b + c // 2, c % 2]
                h = T[T["group"] == g].set_index("method").reindex(meths)
                left = np.zeros(len(meths))
                for k in SHIFT_CLASSES:
                    v = np.nan_to_num(h[k + "_pct"].to_numpy(float))
                    ax.barh(y, v, left=left, height=0.68, color=SHIFT_COLORS[k], edgecolor="white", lw=0.8)
                    for yi, l, vi in zip(y, left, v):
                        if vi >= min_label:
                            ax.text(l + vi / 2, yi, f"{vi:.0f}", ha="center", va="center", fontsize=font - 3,
                                    color="white", fontweight="bold")
                    left += v
                for yi, nm, ns in zip(y, h["n_mean"].fillna(0), h["n_sd"].fillna(0)):
                    ax.text(101.5, yi, f"{nm:.1f} ± {ns:.1f}", ha="left", va="center", fontsize=font - 3,
                            color="#555555", clip_on=False)
                ax.text(101.5, -0.6, "n per run", ha="left", va="bottom", fontsize=font - 3, color="#555555",
                        clip_on=False)
                ax.set_xlim(0, 100)
                ax.set_xticks([0, 50, 100])
                ax.set_ylim(len(meths) - 0.5, -0.5)
                ax.set_yticks(y)
                ax.set_yticklabels(labels)
                ax.tick_params(axis="y", labelleft=(c % 2 == 0))   # method names in the left column only
                for sp in ("top", "right"):
                    ax.spines[sp].set_visible(False)
                ax.set_title(GROUP_LABEL[g], color=GROUP_COLOR[g], fontweight="bold", fontsize=font + 1, pad=14)
            if nb > 1:
                y_lab = axes[2 * b, 0].get_position().y1 + 0.55 / H
                fig.text(0.012, y_lab, "ab"[b], fontsize=font + 3, fontweight="bold", va="bottom")
                fig.text(0.012 + 0.28 / W, y_lab, ref_title[T.attrs.get("reference", "before")], fontsize=font,
                         va="bottom")
        for ax in axes[-1]:
            ax.set_xlabel("Parameters of the group (%, mean)")
        handles = [Patch(color=SHIFT_COLORS[k], label=SHIFT_LABELS[k]) for k in SHIFT_CLASSES]
        fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False,
                   bbox_to_anchor=(0.5, 0.06 / H))
    if out is None:
        out = "shift_by_group_" + "_".join(T.attrs.get("reference", "before") for T in tables)
    save_figure(fig, out, show)
    return axes
