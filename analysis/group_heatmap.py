"""
Heat map of the four parameter groups per parameter and run: rows = the estimated parameters (grouped by pathway,
not named), columns = the methods (and their runs); one heat map per model, side by side. The models and the
pathway passed decide what is shown.

    from group_heatmap import plot_group_heatmap, group_shares
    pats = [pat_ma, pat_c3]                                     # outputs of parameter_groups.analyse_patterns

    plot_group_heatmap(pats, option="b", merge=PATHWAY_MERGE)                         # all pathways, MA and C3
    plot_group_heatmap(pat_ma, models=("MA", "MA_Pert"), option="b")                  # before / after perturbation
    plot_group_heatmap(pats, "Calvin-Benson cycle", option="b", merge=PATHWAY_MERGE)  # one pathway (or a list)
    tabs = plot_group_heatmap(pats, option="b", merge=PATHWAY_MERGE)
    group_shares(tabs)                                          # share of the parameters per group

Options (what one box shows; every method has five runs):
  a  majority group: the group found in most of the runs; full colour if 5/5 runs agree, lighter for 4/5, 3/5,
     2/5. Two groups tied (e.g. 2/2/1): white box with an x (no majority)
  b  one thin column per run (5 per method, seeds in the same order for every method); nothing aggregated
  c  majority group as in a, flat colour (agreement not shown); ties white with an x

Models: with both "MA" and "MA_Pert" (pert_rows=True), the Mass Action panel shows only the parameters estimated
in the perturbed runs and both panels use the same rows, in the order of `order_by` ("MA" = before, "MA_Pert" =
after).
Pathways (parameter_groups.assign_pathways): Mass Action Model = the last tag_len (3) letters of the parameter
name; Michaelis-Menten Model = the pathway groups stored by analyse_patterns; then `merge`, and `names` for the
labels (default MA_PATHWAY_NAMES). Pathways are ordered largest first unless pathway_order= is given. A parameter
in several pathways: multi="first" shows it once, in its first pathway; multi="all" repeats its row in every
pathway. A selected pathway is matched in each model on its own (key or label, case-insensitive; else a key or
label that contains it), so "Sucrose" finds the Mass Action "SUC" and the Michaelis-Menten "Cytosolic Sucrose".
Rows within a pathway: by the share of all runs in which the parameter was recovered, then precise but biased,
broad. Parameters with "too few sets" in a run are not classified in that run (light grey in b; left out of the
majority in a and c). Boxes of a selected pathway have the same size as in the all-pathway figure.

Output (figures/ and tables/, same name): group_heatmap_<models>[_<pathway>]_<option>[_vertical], e.g.
group_heatmap_MA-C3_b, group_heatmap_MA-MA_Pert_b, group_heatmap_MA-C3_sucrose_b. The table has one row per
heat-map row (model, parameter, pathway) and, per method, the group of every run (b) or the majority group and the
number of runs in it (a, c).
group_shares: tables/group_shares_per_method (share of the classified parameters per group, mean and SD over the
runs) and tables/group_shares_summary (average over the methods, and lowest-highest method mean).
"""

import re
import textwrap
import warnings
from collections import Counter

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.collections import PatchCollection

from common import (GROUPS, MODEL_NAME, file_safe, method_label, method_order, save_figure, save_table,
                    split_seed)
from parameter_groups import MA_PATHWAY_NAMES, assign_pathways

NOT_CLASSIFIED = "#E3E3E3"
TIE_MARK = "#555555"
STRIP = ("#5A5A5A", "#A9A9A9")              # alternating pathway blocks


# ----------------------------------------------------------------------------------------------
# data
# ----------------------------------------------------------------------------------------------
def _gh_runs(pats, exclude=()):
    """One row per parameter and run: model, method, seed, parameter id, group key (None = not classified)."""
    pats = pats if isinstance(pats, (list, tuple)) else [pats]
    per = pd.concat([p["per_parameter"] if isinstance(p, dict) else p for p in pats], ignore_index=True)
    cs = [split_seed(m) for m in per["method"]]
    per = per.assign(config=[c for c, _ in cs], seed=[s for _, s in cs])
    per["meth"] = [c.split("_", 1)[0].lower() for c in per["config"]]
    per["prob"] = [c.split("_", 1)[1] if "_" in c else "all" for c in per["config"]]
    per = per[~per["meth"].str.startswith(tuple(exclude))].copy() if exclude else per.copy()
    sg = pd.to_numeric(per["subgroup_id"], errors="coerce")
    per["group"] = None
    for key, _, ids, _ in GROUPS:
        per.loc[sg.isin(ids), "group"] = key
    if "category" in per:
        per.loc[per["category"] == "too few sets", "group"] = None
    per["pid"] = per["param_index"] if "param_index" in per else per["parameter"]
    return per


def _gh_rows(g, model, merge, tag_len, name_models, pathway_order, multi):
    """Heat-map rows: (pid, parameter, pathway) in plot order, pathways assigned as in the pathway heat map."""
    u = g.drop_duplicates("pid")[["pid", "parameter"] + (["pathway"] if "pathway" in g else [])].copy()
    u["problem"] = model
    if "pathway" not in u:
        u["pathway"] = ""
    u["pathway"] = u["pathway"].fillna("").astype(str)
    u.loc[u["pathway"].isin(["", "nan", "None"]), "pathway"] = "other"     # keep parameters without a group
    a = assign_pathways(u, tag_len, name_models, merge)[["pid", "parameter", "pathway"]]
    a.loc[a["pathway"].isin(["", "nan", "None"]), "pathway"] = "other"
    size = a.groupby("pathway")["pid"].nunique()
    order = [p for p in (pathway_order or size.sort_values(ascending=False, kind="stable").index.tolist())
             if p in size.index]
    order += [p for p in size.index if p not in order]
    rank = {p: i for i, p in enumerate(order)}
    a["pw_rank"] = a["pathway"].map(rank)
    if multi == "first":
        a = a.drop_duplicates("pid", keep="first")
    keys = [k for k, _, _, _ in GROUPS]
    share = pd.DataFrame({k: g.assign(x=(g["group"] == k)).groupby("pid")["x"].mean() for k in keys})
    a = a.join(share, on="pid")
    a = a.sort_values(["pw_rank", keys[0], keys[1], keys[2]], ascending=[True, False, False, False])
    return a.drop(columns="pw_rank").reset_index(drop=True)


def _gh_cells(g, rows, meths, option):
    """RGB image, tie positions and the table for one model."""
    col = {k: np.array(to_rgb(c)) for k, _, _, c in GROUPS}
    grey, white = np.array(to_rgb(NOT_CLASSIFIED)), np.ones(3)
    cell = {(p, m, s): grp for p, m, s, grp in g[["pid", "meth", "seed", "group"]].itertuples(index=False)}
    seeds = {m: sorted(set(g.loc[g["meth"] == m, "seed"]), key=lambda v: (len(v), v)) for m in meths}
    table = rows[["parameter", "pathway"]].copy()
    pids = rows["pid"].tolist()
    ties = []
    if option == "b":
        img = np.ones((len(rows), sum(len(seeds[m]) for m in meths), 3))
        j = 0
        for m in meths:
            for s in seeds[m]:
                vals = [cell.get((p, m, s), "missing") for p in pids]
                img[:, j] = [white if v == "missing" else grey if v is None else col[v] for v in vals]
                table[f"{method_label(m)} seed {s}"] = [None if v == "missing" else v for v in vals]
                j += 1
        return img, ties, table
    img = np.ones((len(rows), len(meths), 3))
    for j, m in enumerate(meths):
        maj, agree = [], []
        for i, p in enumerate(pids):
            got = [cell[(p, m, s)] for s in seeds[m] if cell.get((p, m, s)) is not None]
            if not got:
                img[i, j], top, n = grey, None, 0
            else:
                (top, n), *rest = Counter(got).most_common()
                if rest and rest[0][1] == n:                  # tie: no majority
                    img[i, j], top = white, "tie"
                    ties.append((j, i))
                else:
                    t = 1.0 if option == "c" else 0.2 + 0.8 * (n - 1) / max(len(seeds[m]) - 1, 1)
                    img[i, j] = white - t * (white - col[top])
            maj.append(top)
            agree.append(n)
        table[method_label(m)] = maj
        table[f"{method_label(m)} seeds"] = agree
    return img, ties, table


# ----------------------------------------------------------------------------------------------
# figure
# ----------------------------------------------------------------------------------------------
def _gh_label(pw, names, wrap, whole_words=False):
    """Pathway label broken into lines of at most `wrap` characters (whole_words: never split a word)."""
    return "\n".join(textwrap.wrap(str(names.get(pw, pw)), wrap, break_long_words=not whole_words)) or str(pw)


def _gh_strip(ax, rows, names, wrap, font, vertical=False):
    """Grey strip per pathway with its label to the left (vertical=True: label rotated by 90 degrees)."""
    pws = list(dict.fromkeys(rows["pathway"]))
    code = rows["pathway"].map({pw: i % 2 for i, pw in enumerate(pws)}).to_numpy()
    ax.imshow(np.array([to_rgb(STRIP[c]) for c in code])[:, None, :], aspect="auto", interpolation="nearest")
    y = np.arange(len(rows))
    for pw in pws:
        idx = y[rows["pathway"].to_numpy() == pw]
        ax.text(-0.4, idx.mean(), _gh_label(pw, names, wrap, whole_words=vertical), transform=ax.get_yaxis_transform(),
                ha="right",
                va="center", fontsize=font - 1, fontweight="bold", linespacing=1.0,
                rotation=90 if vertical else 0, multialignment="center")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)


def _gh_boxes(ax, img):
    """Option b: one box per parameter and seed, drawn as vector rectangles (an image of 35 pixels per row gets
    smoothed by some PDF viewers, so that neighbouring boxes blend and look like extra columns)."""
    n_rows, n_col = img.shape[:2]
    rects = [Rectangle((j - 0.5, i - 0.5), 1, 1) for i in range(n_rows) for j in range(n_col)]
    ax.add_collection(PatchCollection(rects, facecolors=img.reshape(-1, 3), edgecolors="none", antialiased=False))
    ax.set_xlim(-0.5, n_col - 0.5)
    ax.set_ylim(n_rows - 0.5, -0.5)


def _gh_heat(ax, img, ties, rows, meths, n_seeds, option, font):
    n_rows, n_col = img.shape[:2]
    if option == "b":
        _gh_boxes(ax, img)
    else:
        ax.imshow(img, aspect="auto", interpolation="nearest")
    for i in range(1, n_rows):                                     # hairlines between parameters
        ax.axhline(i - 0.5, color="white", lw=0.25)
    pw = rows["pathway"].to_numpy()
    for i in np.where(pw[1:] != pw[:-1])[0]:                       # pathway boundaries
        ax.axhline(i + 0.5, color="white", lw=2.0)
    if option == "b":
        widths = np.array([n_seeds[m] for m in meths])
        edges = np.cumsum(widths)
        centres = edges - widths / 2 - 0.5
        for j in range(1, n_col):                                  # between seeds
            ax.axvline(j - 0.5, color="white", lw=0.6)
        for e in edges[:-1]:                                       # between methods
            ax.axvline(e - 0.5, color="white", lw=3.0)
    else:
        centres = np.arange(len(meths))
        for j in range(1, n_col):
            ax.axvline(j - 0.5, color="white", lw=2.0)
    if ties:
        tx, ty = zip(*ties)
        ax.scatter(tx, ty, marker="x", s=10, lw=0.7, color=TIE_MARK, zorder=3)
    ax.set_xticks(centres)
    ax.set_xticklabels([method_label(m) for m in meths], rotation=45, ha="right", rotation_mode="anchor",
                       fontsize=font, fontweight="bold")
    ax.set_yticks([])
    ax.tick_params(axis="x", length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)


def _gh_legend(fig, option, any_tie, any_nc, font, height):
    h = [Patch(color=c, label=label) for _, label, _, c in GROUPS]
    if option != "b" and any_tie:
        h.append(Line2D([], [], marker="x", ls="none", color=TIE_MARK, ms=7, mew=1.2, label="no majority (tie)"))
    if any_nc:
        h.append(Patch(color=NOT_CLASSIFIED, label="not classified"))
    y1 = (0.95 if option == "a" else 0.45) / height                # legend positions in inches from the bottom
    fig.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, y1), ncol=len(h), frameon=False,
               prop={"size": font, "weight": "bold"}, handlelength=1.4, columnspacing=1.6)
    if option == "a":
        grey = np.array(to_rgb("#333333"))
        h2 = [Patch(color=tuple(1 - (0.2 + 0.8 * (n - 1) / 4) * (1 - grey)), label=f"{n}/5") for n in (2, 3, 4, 5)]
        fig.legend(handles=h2, loc="upper center", bbox_to_anchor=(0.5, 0.5 / height), ncol=4, frameon=False,
                   title="seeds in the majority group (colour strength)", title_fontsize=font - 1,
                   prop={"size": font - 1}, handlelength=1.4)


def _gh_prepare(pats, models, merge, tag_len, name_models, pathway_order, multi, exclude, restrict, shared_rows,
                share=None):
    """Runs per model and the heat-map rows per model (restrict / shared_rows applied). shared_rows: the models in
    `share` (default: all) use the parameters and row order of that model. Returns models, sub, rows."""
    per = _gh_runs(pats, exclude)
    models = [m for m in models if (per["prob"] == m).any()]
    if not models:
        raise ValueError("no runs for the given models")
    sub, row_sets = {}, {}
    for model in models:
        g = per[per["prob"] == model]
        if restrict and model in restrict:
            keep = set(per.loc[per["prob"] == restrict[model], "parameter"])
            g = g[g["parameter"].isin(keep)]
        sub[model] = g
        row_sets[model] = _gh_rows(g, model, merge, tag_len, name_models, pathway_order, multi)
    if shared_rows is not None and shared_rows in row_sets:
        ref = row_sets[shared_rows]
        share = [m for m in (share or models) if m in row_sets]
        for model in share:
            if model != shared_rows:                               # same parameters, same order, own ids
                own = row_sets[model].drop_duplicates("parameter").set_index("parameter")
                common = [p for p in ref["parameter"] if p in own.index]
                r = own.loc[common].reset_index()
                r["pathway"] = ref.set_index("parameter").loc[common, "pathway"].to_numpy()
                row_sets[model] = r
        row_sets[shared_rows] = ref[ref["parameter"].isin(
            set.intersection(*[set(row_sets[m]["parameter"]) for m in share]))].reset_index(drop=True)
    return models, sub, row_sets


def _gh_model_data(g, rows, option):
    """(rows, methods, image, ties, table, seeds per method) for one model."""
    meths = sorted(set(g["meth"]), key=method_order)
    img, ties, table = _gh_cells(g, rows, meths, option)
    n_seeds = {m: g.loc[g["meth"] == m, "seed"].nunique() for m in meths}
    return rows, meths, img, ties, table, n_seeds


def _gh_find_pathway(rows, pathway, names):
    """Pathway keys of ONE model that match `pathway`: the key or its label equal to it (case-insensitive); if none,
    the keys or labels that contain it (e.g. 'Sucrose' -> 'Cytosolic Sucrose'). Each model is matched on its own,
    because the same pathway has different keys in the two models (e.g. MA 'SUC', C3 'cytosolic_sucrose_core')."""
    keys = list(dict.fromkeys(rows["pathway"]))
    want = str(pathway).strip().lower()
    lab = lambda k: str(names.get(k, k)).strip().lower()
    hit = [k for k in keys if str(k).strip().lower() == want or lab(k) == want]
    if not hit:
        hit = [k for k in keys if want in str(k).strip().lower() or want in lab(k)]
    return hit


def _gh_pathway_list(rows, names):
    return "; ".join(f"{k}" + (f" ({names[k]})" if k in names and names[k] != k else "")
                     for k in dict.fromkeys(rows["pathway"]))


def plot_group_heatmap(pats, pathway=None, option="b", models=("MA", "C3"), names=None, merge=None, tag_len=3,
                       name_models=("MA", "MA_Pert"), pathway_order=None, multi=None, wrap=22, exclude=(),
                       font=None, row_height=None, pert_rows=True, order_by="MA", label="horizontal", out=None,
                       show=False):
    """The group heat map, one panel per model.
    font:       base font size (default 12 for all pathways, 15 for selected pathways). For selected pathways the
                panel letters and model titles stand on one line, even when the panels differ in height.
    pathway:    None = all pathways; a name or a list of names = only those pathways (key or label, matched in each
                model on its own). The rows are not named; the pathway label stands next to the strip, as for all
                pathways.
    label:      for selected pathways, the pathway name 'horizontal' (default) or 'vertical' (rotated by 90 degrees,
                broken into lines that fit the panel height);
                for all pathways the names are always horizontal.
    models:     the panels, e.g. ("MA", "C3"), ("MA",), ("C3",), ("MA", "MA_Pert"). With "MA" and "MA_Pert" both
                selected (pert_rows=True): MA shows only the parameters estimated in MA_Pert and both panels use the
                same rows, in the order of `order_by` ("MA" = before, "MA_Pert" = after).
    option:     'a', 'b' or 'c' (see the top of the file); multi: 'first' or 'all' (default 'first' for all
                pathways, 'all' for selected ones); wrap: characters per line of the pathway labels.
    row_height: inches per parameter row. Default: 0.105 for all pathways; for selected pathways the boxes get the
                same size as in the all-pathway figure of the same models and option (same width and height).
    exclude:    method names (or their start) to leave out.
    out:        name of the figure and table (default group_heatmap_<models>[_<pathway>]_<option>, plus
                _vertical for label="vertical").
    Returns {model: table} (also saved as one CSV with a model column)."""
    option = str(option).lower()
    if option not in ("a", "b", "c"):
        raise ValueError("option must be 'a', 'b' or 'c'")
    multi = multi or ("first" if pathway is None else "all")
    font = font if font is not None else (12 if pathway is None else 15)
    if multi not in ("first", "all"):
        raise ValueError("multi must be 'first' or 'all'")
    names = {**MA_PATHWAY_NAMES, **(names or {})}
    models = list(models)
    pert = bool(pert_rows) and "MA" in models and "MA_Pert" in models
    models, sub, row_sets = _gh_prepare(pats, models, merge, tag_len, name_models, pathway_order, multi, exclude,
                                        restrict={"MA": "MA_Pert"} if pert else None,
                                        shared_rows=order_by if pert else None,
                                        share=["MA", "MA_Pert"] if pert else None)
    wanted = None if pathway is None else ([pathway] if isinstance(pathway, str) else list(pathway))
    data = {}
    for model in models:
        rows = row_sets[model]
        if wanted is not None:
            keys = list(dict.fromkeys(k for w in wanted for k in _gh_find_pathway(rows, w, names)))
            rows = rows[rows["pathway"].isin(keys)].drop_duplicates("pid").reset_index(drop=True)
            if rows.empty:
                warnings.warn(f"{model}: no pathway matches {wanted}; panel skipped. Its pathways: "
                              + _gh_pathway_list(row_sets[model], names))
                continue
        data[model] = _gh_model_data(sub[model], rows, option)
    if not data:
        raise ValueError(f"no pathway matches {wanted} in the given models")
    models = list(data)

    if str(label).lower() not in ("horizontal", "vertical"):
        raise ValueError("label must be 'horizontal' or 'vertical'")
    vertical = wanted is not None and str(label).lower() == "vertical"
    n_rows = max(len(d[0]) for d in data.values())
    bottom_in = 1.95 if option == "a" else 1.45                   # x labels + legend, in inches
    if row_height is not None:
        height = row_height * n_rows + 0.5 + bottom_in
    elif wanted is None:
        height = 0.105 * n_rows + 2.6                              # all pathways: as before
    else:                                                          # boxes as tall as in the all-pathway figure
        n_all = max(row_sets[m]["pid"].nunique() for m in data)
        box_h = (0.105 * n_all + 2.6 - 0.5 - bottom_in) / n_all
        height = box_h * n_rows + 0.5 + bottom_in
    char_w = 0.075 * (font - 1) / 9                                # inches per character of a label
    wraps = {}
    for m, d in data.items():                                      # vertical: break lines to fit the panel height
        panel_h = (height - 0.5 - bottom_in) * (len(d[0]) / n_rows if wanted is not None else 1.0)
        wraps[m] = max(6, int(panel_h / char_w)) if vertical else wrap
    lines = [_gh_label(pw, names, wraps[m], whole_words=vertical).split("\n")
             for m, d in data.items() for pw in set(d[0]["pathway"])]
    if vertical:                                                   # inches: lines of the rotated label
        lab_w = max(len(ls) for ls in lines) * 1.15 * (font - 1) / 72 + 0.2
    else:                                                          # inches: longest line of the label
        lab_w = char_w * max(len(x) for ls in lines for x in ls) + 0.2
    heat_w = 3.4 if option != "b" else 6.6
    ratios = []
    for _ in models:
        ratios += [lab_w, 0.18, heat_w]
    fig = plt.figure(figsize=(sum(ratios) + 0.6, height))
    gs = fig.add_gridspec(1, len(ratios), width_ratios=ratios, wspace=0.03, left=0.01, right=0.99,
                          top=1 - 0.5 / height, bottom=bottom_in / height)
    any_tie, any_nc = False, False
    for k, model in enumerate(models):
        rows, meths, img, ties, table, n_seeds = data[model]
        lax = fig.add_subplot(gs[0, 3 * k])
        hax = fig.add_subplot(gs[0, 3 * k + 2])
        sax = fig.add_subplot(gs[0, 3 * k + 1], sharey=hax)
        _gh_heat(hax, img, ties, rows, meths, n_seeds, option, font)
        _gh_strip(sax, rows, names, wraps[model], font, vertical=vertical)
        if wanted is not None and row_height is None and len(rows) < n_rows:
            for ax in (lax, sax, hax):                             # fewer rows: shorter panel, same box height
                p = ax.get_position()
                ax.set_position([p.x0, p.y0, p.width, p.height * len(rows) / n_rows])
        lax.axis("off")
        if wanted is None:                                         # all pathways: as before
            hax.set_title(MODEL_NAME.get(model, model), fontsize=font + 2, fontweight="bold", pad=10)
            lax.annotate(chr(97 + k), xy=(0, 1), xycoords=lax.transAxes, xytext=(0, 6), textcoords="offset points",
                         fontsize=font + 8, fontweight="bold", va="bottom")
        else:                                                      # selected: letters and titles on one line
            y_top = 1 - 0.5 / height + 10 / 72 / height            # 10 pt above the tallest panel
            hb, lb = hax.get_position(), lax.get_position()
            fig.text((hb.x0 + hb.x1) / 2, y_top, MODEL_NAME.get(model, model), ha="center", va="baseline",
                     fontsize=font + 2, fontweight="bold")
            fig.text(lb.x0, y_top, chr(97 + k), ha="left", va="baseline", fontsize=font + 8, fontweight="bold")
        any_tie |= bool(ties)
        any_nc |= bool(np.any(np.all(np.isclose(img, to_rgb(NOT_CLASSIFIED)), axis=2)))
    _gh_legend(fig, option, any_tie, any_nc, font, height)
    if out is None:
        slug = "" if wanted is None else "_" + file_safe("-".join(map(str, wanted)))
        out = f"group_heatmap_{'-'.join(models)}{slug}_{option}" + ("_vertical" if vertical else "")
    save_figure(fig, out, show)
    tables = {m: d[4] for m, d in data.items()}
    save_table(pd.concat([t.assign(model=MODEL_NAME.get(m, m)) for m, t in tables.items()], ignore_index=True)
               .pipe(lambda df: df[["model"] + [c for c in df.columns if c != "model"]]), out)
    return tables

# ----------------------------------------------------------------------------------------------
# share of the parameters per group (from the heat-map tables)
# ----------------------------------------------------------------------------------------------
SHARE_GROUPS = {"Recovered": ("recovered",), "Poorly constrained": ("broad", "multimodal"),
                "Precise but biased": ("biased",)}


def _round_100(values, decimals=0):
    """Round shares that add up to 100 so that the rounded values also add up to exactly 100 (largest remainder)."""
    q = 10 ** decimals
    v = np.asarray(values, float) * q
    base = np.floor(v)
    rest = int(round(v.sum())) - int(base.sum())
    base[np.argsort(-(v - base))[:max(rest, 0)]] += 1
    return list(base / q)


def group_shares(tables, decimals=0, classified_only=True):
    """Share of the parameters per group, from the tables of plot_group_heatmap(..., option="b"), all pathways.
    Per run: parameters in the group / classified parameters x 100, so the three groups add up to 100 %
    (classified_only=False: / all estimated parameters). Groups: Recovered; Poorly constrained = Broad +
    Multimodal; Precise but biased. Per method: mean and SD over its runs.
    Saves tables/group_shares_per_method and tables/group_shares_summary (per model and over all models: average
    of the method means, rounded so that the three groups add up to 100, and the lowest-highest method mean with the
    methods giving them). Returns (per_method, summary)."""
    rows = []
    for model, T in tables.items():
        for col in T.columns:
            m = re.match(r"^(.*) seed (\S+)$", str(col))
            if not m:
                continue
            v = T[col]
            D = int(v.isin([k for ks in SHARE_GROUPS.values() for k in ks]).sum()) if classified_only else len(T)
            r = {"model": model, "method": m.group(1), "seed": m.group(2), "n_parameters": D}
            for g, keys in SHARE_GROUPS.items():
                r[g] = 100 * v.isin(keys).sum() / D
            rows.append(r)
    if not rows:
        raise ValueError("no run columns found: use the tables of option 'b'")
    runs = pd.DataFrame(rows)
    per_method = runs.groupby(["model", "method"], sort=False)[list(SHARE_GROUPS)].agg(["mean", "std"]).reset_index()
    per_method.columns = ["model", "method"] + [f"{g} {'sd' if s == 'std' else s}" for g in SHARE_GROUPS
                                                for s in ("mean", "std")]
    per_method.insert(2, "runs", runs.groupby(["model", "method"], sort=False).size().to_numpy())

    def summary_row(df, label):
        out = {"models": label}
        means = [df[f"{g} mean"].mean() for g in SHARE_GROUPS]
        avg = _round_100(means, decimals) if classified_only else [round(x, decimals) for x in means]
        for g, a in zip(SHARE_GROUPS, avg):
            out[f"{g} average"] = a
            out[f"{g} lowest"], out[f"{g} highest"] = df[f"{g} mean"].min(), df[f"{g} mean"].max()
            out[f"{g} lowest method"] = df.loc[df[f"{g} mean"].idxmin(), "method"]
            out[f"{g} highest method"] = df.loc[df[f"{g} mean"].idxmax(), "method"]
        return out

    summary = pd.DataFrame([summary_row(per_method[per_method["model"] == p], MODEL_NAME.get(p, p)) for p in tables]
                           + [summary_row(per_method, "all models")])
    per_method["model"] = per_method["model"].map(lambda p: MODEL_NAME.get(p, p))
    save_table(per_method, "group_shares_per_method")
    save_table(summary, "group_shares_summary")
    return per_method, summary
