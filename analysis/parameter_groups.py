"""
Classification of every estimated parameter of every run into four groups, from its near-optimal sets, and the
pathway of each parameter.

    from parameter_groups import analyse_patterns
    pat_ma = analyse_patterns(runs_ma, METHOD_DATA, name="MA")          # runs_ma: {run key: MethodResults}

Axis: x = log10(k / k_true), so the true value is at 0 and the search box is [lo, hi] (width W, one decade).
For each parameter, the near-optimal sets of a run (sig_idx of MethodResults, the 50 best) give:
    precision  width of the central interval (percentiles `interval`, default 10-90): narrow if
               width <= narrow_width x W, else broad
    accuracy   accurate        true value inside the interval and the median within `deviation` (linear, 10 %)
               truth-covering  true value inside the interval, median further off
               biased          true value outside the interval
    shape      multimodal: >= 2 peaks of the kernel density with a real dip between them, each holding at least
               min_mode_mass of the sets
Decision order: multimodal, then narrow / broad, then accuracy. Nine sub-groups, four groups:
    Recovered           1 accurate, narrow;  2 truth-covering, narrow
    Precise but biased  3 biased, narrow;    4 biased, narrow, bound-pinned (>= pile_frac of the sets within
                                             edge_tol x W of a bound)
    Broad               5 accurate, broad;   6 truth-covering, broad;   7 biased, broad
    Multimodal          8 true value inside the central interval of one peak;  9 true value in no peak
Parameters with fewer than min_n finite near-optimal values are "too few sets" (not classified).

Tables (CSV, tables/parameter_groups_<name>_*.csv): per_parameter (one row per run and parameter, with all
measures), group_counts and subgroup_counts (one row per run), settings (the thresholds used).
"""
from dataclasses import dataclass, asdict

import numpy as np
import pandas as pd
from scipy.signal import find_peaks
from scipy.stats import gaussian_kde

from common import as_array, split_seed, save_table

CATEGORIES = ["recovered", "biased", "broad", "multimodal", "too few sets"]
CATEGORY_LABEL = {"recovered": "Recovered", "biased": "Precise but biased", "broad": "Broad",
                  "multimodal": "Multimodal", "too few sets": "Too few sets"}
SUBGROUPS = {1: ("Accurate - narrow", "recovered"), 2: ("Truth-covering - narrow", "recovered"),
             3: ("Biased - narrow", "biased"), 4: ("Biased - narrow, bound-pinned", "biased"),
             5: ("Accurate - broad", "broad"), 6: ("Truth-covering - broad", "broad"), 7: ("Biased - broad", "broad"),
             8: ("Multimodal - truth in a peak", "multimodal"), 9: ("Multimodal - truth absent", "multimodal")}

# Mass Action Model: pathway tag at the end of the parameter name -> pathway name
MA_PATHWAY_NAMES = {
    "CBC": "Calvin-Benson cycle",
    "TPT": "Triose phosphate transport",
    "SUC": "Sucrose",
    "STA": "Starch",
    "RES": "Photorespiration",
    "ATP": "ATP-Synthase",
    "ETC": "Photosynthetic electron transport chain",
    "TRX": "Thioredoxin redox-regulation",
    "CP12": "Thioredoxin redox-regulation",
    "EXP": "Export reactions",
}


def subgroup_label(i):
    return f"{i} {SUBGROUPS[i][0]}"


@dataclass
class PatternSettings:
    deviation: float = 0.10          # linear: within if (1 - deviation) <= k / k_true <= (1 + deviation)
    narrow_width: float = 0.30       # central-interval width <= this x box width = narrow
    interval: tuple = (10, 90)       # percentiles of the near-optimal sets that define the central interval
    edge_tol: float = 0.05           # edge zone = this fraction of the box width at each bound
    pile_frac: float = 0.30          # this share of the sets in one edge zone = bound-pinned (uniform: 0.05)
    mode_bw: object = None           # kernel-density bandwidth for finding peaks (None = Scott's rule)
    n_grid: int = 400
    peak_prominence: float = 0.20    # a peak must stand this high above its valley (density scaled to max 1)
    dip_ratio: float = 0.60          # the valley between two peaks must drop below this x the lower peak
    min_peak_sep: float = 0.15       # peaks closer than this fraction of W are merged
    min_mode_mass: float = 0.15      # each peak must hold at least this share of the sets
    min_n: int = 5                   # fewer finite values than this: "too few sets"

    def window(self):
        if not 0 < self.deviation < 1:
            raise ValueError("deviation must be between 0 and 1 (e.g. 0.10 for 10 %)")
        return float(np.log10(1 - self.deviation)), float(np.log10(1 + self.deviation))


# ----------------------------------------------------------------------------------------------
# pathways
# ----------------------------------------------------------------------------------------------
def _ma_pathway_of(name):
    """Mass Action names end with the pathway tag ('..._CBC' or '...CBC')."""
    s = str(name)
    if "_" in s:
        return s.rsplit("_", 1)[1]
    tail = ""
    for ch in reversed(s):
        if ch.isupper():
            tail = ch + tail
        else:
            break
    return tail or "unassigned"


def _pathway_function(pathway_of):
    if pathway_of is None:
        return _ma_pathway_of
    if callable(pathway_of):
        return pathway_of
    if isinstance(pathway_of, dict):
        return lambda n: pathway_of.get(str(n), "unassigned")
    tags = list(pathway_of)                                        # list of tags: the name ends with the tag
    return lambda n: next((t for t in tags if str(n).endswith(t)), "unassigned")


def pathways_from_c3cn_table(csv_path):
    """{parameter name: pathway groups ('a|b' if several)} from a C3-CN run's <run-id>_parameters.csv."""
    t = pd.read_csv(csv_path)
    t = t[t["selected"] == 1]
    out = {}
    for n, g in zip(t["name"].astype(str), t["groups"].astype(str)):
        out[n] = g if n not in out or out[n] == g else f"{out[n]}|{g}"
    return out


def assign_pathways(per, tag_len=3, name_models=("MA", "MA_Pert"), merge=None):
    """One row per (run, parameter, pathway): Mass Action models take the last tag_len letters of the parameter
    name, the Michaelis-Menten Model the groups stored by analyse_patterns; `merge` = {combined name: [tags or
    groups]} combines pathways. A parameter in several pathways gets one row per pathway."""
    lookup = {}
    for combined, members in (merge or {}).items():
        for m in members:
            lookup.setdefault(str(m), []).append(combined)
    out = []
    for _, r in per.iterrows():
        raw = [str(r["parameter"])[-tag_len:]] if r["problem"] in name_models else \
            [g for g in str(r["pathway"]).split("|") if g]
        mapped = []
        for g in raw:
            mapped.extend(lookup.get(g, [g]))
        for p in dict.fromkeys(mapped):
            d = r.to_dict()
            d["pathway"] = p
            out.append(d)
    return pd.DataFrame(out)


# ----------------------------------------------------------------------------------------------
# classification
# ----------------------------------------------------------------------------------------------
def _dev_pct(x):
    """log10(k / k_true) -> signed linear deviation in %."""
    return 100.0 * (10.0 ** np.asarray(x, dtype=float) - 1.0)


def _kde_in_range(x, lo, hi, n, bw):
    """Kernel density of x on [lo, hi], reflected at both bounds."""
    xx = np.linspace(lo, hi, n)
    if x.size < 2 or np.ptp(x) < 1e-10:
        return xx, None
    try:
        kde = gaussian_kde(x, bw_method=bw)
    except (np.linalg.LinAlgError, ValueError):
        return xx, None
    return xx, kde(xx) + kde(2 * lo - xx) + kde(2 * hi - xx)


def _modes(t, lo, hi, s):
    """Positions, masses and segments of the separated peaks of the density of t."""
    W = hi - lo
    xx, yy = _kde_in_range(t, lo, hi, s.n_grid, s.mode_bw)
    if yy is None:
        return [float(np.median(t))], [1.0], [(-np.inf, np.inf)]
    yy = yy / yy.max()
    pk, _ = find_peaks(np.r_[0.0, yy, 0.0], prominence=s.peak_prominence)   # padded: a peak at a bound counts
    pk = pk - 1
    if len(pk) == 0:
        pk = np.array([int(np.argmax(yy))])
    kept = []
    for p in sorted(pk, key=lambda i: -yy[i]):                     # merge peaks closer than min_peak_sep x W
        if all(abs(xx[p] - xx[q]) >= s.min_peak_sep * W for q in kept):
            kept.append(p)
    kept = sorted(kept)
    changed = True                                                 # neighbouring peaks need a real dip between them
    while changed and len(kept) > 1:
        changed = False
        for a, b in zip(kept[:-1], kept[1:]):
            if yy[a:b + 1].min() > s.dip_ratio * min(yy[a], yy[b]):
                kept.remove(a if yy[a] < yy[b] else b)
                changed = True
                break
    cuts = [xx[a + int(np.argmin(yy[a:b + 1]))] for a, b in zip(kept[:-1], kept[1:])]
    edges = np.r_[-np.inf, cuts, np.inf]
    mass = [float(np.mean((t > edges[i]) & (t <= edges[i + 1]))) for i in range(len(kept))]
    segs = [(float(edges[i]), float(edges[i + 1])) for i in range(len(kept))]
    return [float(xx[p]) for p in kept], mass, segs


def chance_coverage(width, lo, hi):
    """P(an interval of this width, placed uniformly at random inside [lo, hi], contains 0)."""
    W = hi - lo
    if width >= W:
        return 1.0
    a, b = max(lo, -width), min(hi - width, 0.0)
    return float(max(b - a, 0.0) / (W - width))


def classify_parameter(t, lo, hi, s):
    """Measures, group ("category") and sub-group of one parameter; t = near-optimal values of log10(k/k_true)."""
    t = t[np.isfinite(t)]
    W = hi - lo
    w_lo, w_hi = s.window()
    r = {"n_top": int(t.size)}
    if t.size < s.min_n:
        r.update(category="too few sets", group="Too few sets", subgroup="too few sets", subgroup_id=0, at_bound="no")
        return r
    med = float(np.median(t))
    qlo, qhi = (float(v) for v in np.percentile(t, s.interval))
    width = qhi - qlo
    pos, mass, segs = _modes(t, lo, hi, s)
    big = [(p, m, sg) for p, m, sg in zip(pos, mass, segs) if m >= s.min_mode_mass]
    f_lo = float(np.mean(t <= lo + s.edge_tol * W))
    f_hi = float(np.mean(t >= hi - s.edge_tol * W))
    narrow = width <= s.narrow_width * W
    inside = qlo <= 0.0 <= qhi
    med_ok = w_lo <= med <= w_hi
    r.update(median_dev_pct=float(_dev_pct(med)), median_log10_ratio=med, median_within=bool(med_ok),
             interval_lo_log10_ratio=qlo, interval_hi_log10_ratio=qhi, interval_width_decades=width,
             interval_width_rel=width / W, precision="narrow" if narrow else "broad", truth_inside=bool(inside),
             chance_coverage=chance_coverage(width, lo, hi), frac_within=float(np.mean((t >= w_lo) & (t <= w_hi))),
             frac_at_lower=f_lo, frac_at_upper=f_hi,
             at_bound=("lower" if f_lo >= s.pile_frac and f_lo >= f_hi else "upper" if f_hi >= s.pile_frac else "no"),
             n_peaks=len(big), peak_dev_pct=";".join(f"{_dev_pct(p):+.0f}" for p, _, _ in big),
             peak_masses=";".join(f"{m:.2f}" for _, m, _ in big))
    if len(big) >= 2:                                              # multimodal
        in_peak = False
        for _, _, (a, b) in big:                                   # true value inside the central interval of a peak?
            seg = t[(t > a) & (t <= b)]
            if seg.size >= 2:
                plo, phi = np.percentile(seg, s.interval)
                in_peak = in_peak or (plo <= 0.0 <= phi)
        sub = 8 if in_peak else 9
    elif narrow:
        sub = (1 if med_ok else 2) if inside else (4 if r["at_bound"] != "no" else 3)
    else:
        sub = (5 if med_ok else 6) if inside else 7
    cat = SUBGROUPS[sub][1]
    r.update(category=cat, group=CATEGORY_LABEL[cat], subgroup=subgroup_label(sub), subgroup_id=sub)
    return r


def _run_arrays(res, md):
    """Near-optimal and best values of the estimated parameters of one run, on x = log10(k / k_true)."""
    true_all = as_array(md["true_k"])
    active = np.asarray(md.get("active_mask", np.ones(true_all.shape, bool)), dtype=bool)
    idx = np.flatnonzero(active)
    true_k = true_all[idx]
    lb, ub = (as_array(md["param_bounds"])[r, idx] for r in (0, 1))
    n_init = int(md.get("n_init", 0))
    names_all = md.get("param_names")
    names = ([str(n) for n in np.asarray(names_all)[idx]]
             if names_all is not None and len(names_all) == len(active) else [f"k{j + 1}" for j in idx])
    pmask = md.get("perturbed_mask")
    k_main = as_array(md["k_samples"])[n_init:]
    if len(k_main) != len(res.k_samples):
        k_main = as_array(res.k_samples)
    with np.errstate(divide="ignore", invalid="ignore"):
        tf = lambda K: np.log10(as_array(K)[..., idx] / true_k)
        return {"idx": idx, "names": names, "lo": np.log10(lb / true_k), "hi": np.log10(ub / true_k),
                "top": tf(k_main[np.asarray(res.sig_idx).astype(int)]), "best": tf(as_array(res.best_k_main)),
                "perturbed": (np.asarray(pmask, bool)[idx] if pmask is not None else np.zeros(len(idx), bool))}


def analyse_patterns(all_results, METHOD_DATA, *, name=None, deviation=0.10, narrow_width=0.30, interval=(10, 90),
                     edge_tol=0.05, pile_frac=0.30, mode_bw=None, peak_prominence=0.20, dip_ratio=0.60,
                     min_peak_sep=0.15, min_mode_mass=0.15, min_n=5, pathway_of=None):
    """
    Classifies every estimated parameter of every run in all_results ({run key: MethodResults}).
    name:        label of the output files (tables/parameter_groups_<name>_*.csv); None = no files
    pathway_of:  None (Mass Action: tag at the end of the name), dict {name: pathway} (Michaelis-Menten:
                 pathways_from_c3cn_table), list of tags, or a function name -> pathway
    Other arguments: thresholds, see PatternSettings.
    Returns {"per_parameter", "group_counts", "subgroup_counts", "settings"} (DataFrames).
    """
    s = PatternSettings(deviation=deviation, narrow_width=narrow_width, interval=tuple(interval), edge_tol=edge_tol,
                        pile_frac=pile_frac, mode_bw=mode_bw, peak_prominence=peak_prominence, dip_ratio=dip_ratio,
                        min_peak_sep=min_peak_sep, min_mode_mass=min_mode_mass, min_n=min_n)
    w_lo, w_hi = s.window()
    path_fn = _pathway_function(pathway_of)
    keys = list(all_results)
    rows = []
    for m in keys:
        res, md = all_results[m], METHOD_DATA[m]
        cfg, seed = split_seed(m)
        a = _run_arrays(res, md)
        for j, pname in enumerate(a["names"]):
            r = {"method": m, "config": cfg, "seed": seed, "problem": cfg.split("_", 1)[1] if "_" in cfg else "all",
                 "param_index": int(a["idx"][j]), "parameter": pname, "pathway": path_fn(pname),
                 "perturbed": bool(a["perturbed"][j])}
            r.update(classify_parameter(a["top"][:, j], a["lo"][j], a["hi"][j], s))
            bj = a["best"][j]
            if np.isfinite(bj):                                    # the single best set, for reference
                r.update(best_dev_pct=float(_dev_pct(bj)), best_within=bool(w_lo <= bj <= w_hi))
            rows.append(r)

    per = pd.DataFrame(rows)
    cats = [c for c in CATEGORIES if c in set(per["category"])]
    counts = (per.pivot_table(index="method", columns="category", values="parameter", aggfunc="count", fill_value=0)
              .reindex(index=keys, columns=cats, fill_value=0))
    counts["total"] = counts.sum(axis=1)
    counts = counts.reset_index().rename(columns={c: CATEGORY_LABEL[c] for c in cats})
    subs = [subgroup_label(i) for i in SUBGROUPS if subgroup_label(i) in set(per["subgroup"])]
    sub_counts = (per.pivot_table(index="method", columns="subgroup", values="parameter", aggfunc="count",
                                  fill_value=0).reindex(index=keys, columns=subs, fill_value=0).reset_index())
    for df in (counts, sub_counts):                                # method without the seed, and the seed
        df.insert(1, "config", [split_seed(k)[0] for k in df["method"]])
        df.insert(2, "seed", [split_seed(k)[1] for k in df["method"]])
    settings = pd.DataFrame([{**asdict(s), "deviation_window": f"{1 - deviation:.3g}-{1 + deviation:.3g} x truth"}])

    tables = {"per_parameter": per, "group_counts": counts, "subgroup_counts": sub_counts, "settings": settings}
    if name:
        for k, df in tables.items():
            save_table(df, f"parameter_groups_{name}_{k}")
    return tables


def find_c3_parameter_table(folder):
    """The first <run-id>_parameters.csv under `folder` (written by every C3-CN run)."""
    import glob
    import os
    found = sorted(glob.glob(os.path.join(folder, "**", "*_parameters.csv"), recursive=True))
    if not found:
        raise FileNotFoundError(f"no *_parameters.csv under {folder}; set config.C3_PARAMETER_TABLE")
    return found[0]
