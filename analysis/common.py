"""
Shared definitions used by every analysis module: names, colours and order of the methods and models, the
parameter groups, the run table, degrees of freedom, and saving figures and tables.

Run keys have the form "<method>_<model>_<seed>", e.g. "rembo5_MA_123", "rembo5_MA_Pert_123", "turbo1_C3_246":
    method  rembo5, rembo10, hesbo5, hesbo10, alebo5, alebo10 (method + embedding dimension d), turbo1 (TuRBO-1)
    model   MA (Mass Action Model), MA_Pert (Mass Action Model with perturbation), C3 (Michaelis-Menten Model)
    seed    the optimizer seed (last three digits)
"""
import os
import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import config

# ----------------------------------------------------------------------------------------------
# methods and models
# ----------------------------------------------------------------------------------------------
FAMILY = {"rembo": ("REMBO", "#0072B2"), "hesbo": ("HeSBO", "#D55E00"), "alebo": ("ALEBO", "#009E73"),
          "turbo": ("TuRBO", "#AA4499")}                     # display name and colour of each method family
METHOD_ORDER = ["rembo5", "rembo10", "hesbo5", "hesbo10", "alebo5", "alebo10", "turbo1"]
MODEL_NAME = {"MA": "Mass Action Model", "MA_Pert": "Mass Action Model with perturbation",
              "C3": "Michaelis–Menten Model"}

# The four parameter groups: key, label, sub-groups of the classification (parameter_groups), colour
GROUPS = [("recovered", "Recovered", (1, 2), "#009E73"),
          ("biased", "Precise but biased", (3, 4), "#5C6BC0"),
          ("broad", "Broad", (5, 6, 7), "#6B8E23"),
          ("multimodal", "Multimodal", (8, 9), "#CC79A7")]
GROUP_KEYS = [k for k, _, _, _ in GROUPS]
GROUP_LABEL = {k: lab for k, lab, _, _ in GROUPS}
GROUP_COLOR = {k: c for k, _, _, c in GROUPS}


def split_seed(key):
    """'rembo5_MA_Pert_123' -> ('rembo5_MA_Pert', '123'): the last three digits of a run key are the seed."""
    m = re.match(r"^(.*?)(?:[_\-]?seed)?[_\-]?(\d{3})$", str(key))
    return (m.group(1), m.group(2)) if m else (str(key), "")


def split_name(key):
    """'rembo5_MA_Pert_123' -> ('rembo5', 'MA_Pert', '123'): method, model, seed."""
    base, seed = split_seed(key)
    method, _, model = base.partition("_")
    return method.lower(), model, seed


def method_family(method):
    """'rembo5' -> ('rembo', '5'), 'turbo1' -> ('turbo', '1'): method family and the number after it."""
    m = re.match(r"^([a-z]+?)(\d*)$", str(method).lower())
    fam, d = (m.group(1), m.group(2)) if m else (str(method).lower(), "")
    for f in FAMILY:
        if fam.startswith(f):
            return f, d
    return fam, d


def method_label(method):
    """'rembo5' -> 'REMBO-5', 'alebo10' -> 'ALEBO-10', 'turbo1' -> 'TuRBO'."""
    fam, d = method_family(method)
    name = FAMILY.get(fam, (str(method), None))[0]
    return f"{name}-{d}" if fam in ("rembo", "hesbo", "alebo") and d else name


def method_style(method):
    """(colour, line style): one colour per method family; d = 5 dashed, d = 10 and TuRBO solid."""
    fam, d = method_family(method)
    return FAMILY.get(fam, (None, "#333333"))[1], ((0, (4, 2)) if d == "5" else "-")


def method_handles(methods, lw=1.5):
    """Legend entries (coloured lines) for the given methods, in the standard order."""
    return [Line2D([], [], color=method_style(m)[0], ls=method_style(m)[1], lw=lw, label=method_label(m))
            for m in sorted(dict.fromkeys(methods), key=method_order)]


def method_order(method):
    """Sort key: REMBO-5, REMBO-10, HeSBO-5, HeSBO-10, ALEBO-5, ALEBO-10, TuRBO."""
    m = str(method).lower()
    return (METHOD_ORDER.index(m) if m in METHOD_ORDER else len(METHOD_ORDER), m)


def seed_order(seed):
    return (len(str(seed)), str(seed))


def dof(method, n_points):
    """Degrees of freedom of the chi^2 test: data points - embedding dimension d (12 - 5 = 7, 12 - 10 = 2);
    None for TuRBO, which has no embedding."""
    fam, d = method_family(method)
    return n_points - int(d) if fam in ("rembo", "hesbo", "alebo") and d else None


def models_present(runs, models=None):
    """The models of the run table, in the order given (or MA, MA_Pert, C3)."""
    present = list(dict.fromkeys(runs["problem"]))
    order = list(models) if models is not None else list(MODEL_NAME)
    return [p for p in order if p in present] + ([] if models is not None else
                                                [p for p in present if p not in order])


def methods_present(g, methods=None):
    """The methods of a run table (or of `methods`), in the standard order."""
    return [m for m in sorted(set(g["method"]), key=method_order) if methods is None or m in methods]


# ----------------------------------------------------------------------------------------------
# run data
# ----------------------------------------------------------------------------------------------
def results_of(METHOD_DATA, key):
    """Results dict of one run (also accepts a full workspace with a 'results' entry)."""
    md = METHOD_DATA[key]
    return md["results"] if isinstance(md, dict) and isinstance(md.get("results"), dict) else md


def as_array(a):
    """numpy float array from a list, an array or a torch tensor."""
    if hasattr(a, "detach"):
        a = a.detach().cpu().double().numpy()
    return np.asarray(a, dtype=float)


def top_indices(chi2, n_init, n_top):
    """Indices of the n_top lowest-chi^2 evaluations after the initial design (finite values only), best first."""
    c = np.asarray(chi2, float)
    idx = np.arange(int(n_init), len(c))
    idx = idx[np.isfinite(c[idx])]
    return idx[np.argsort(c[idx], kind="stable")[:n_top]]


def _chi2_all(md):
    """(chi^2 of every evaluation, n_init, number of data points) of one run. chi^2 is read from the run
    ("chi2" or "chi_square_values") or, if missing, recomputed from the stored A/Ci curves. Failed simulations
    count as chi^2 = inf."""
    n_k = len(md["k_samples"]) if "k_samples" in md else None
    c = None
    for name in ("chi2", "chi_square_values"):
        if name in md:
            c = np.asarray(md[name], dtype=float).reshape(-1)
            break
    if c is None or (n_k is not None and len(c) != n_k):
        A = np.asarray(md.get("anet_curves", md.get("anet_arrays")), dtype=float)
        t = np.asarray(md["targetACi"], dtype=float).reshape(-1)
        s = np.asarray(md["sigma_array"], dtype=float).reshape(-1)
        with np.errstate(invalid="ignore", over="ignore"):
            c = np.sum(((t - A) / s) ** 2, axis=1)
        c[~np.all(np.isfinite(A), axis=1)] = np.inf
    c = np.where(np.isnan(c), np.inf, c)
    if "n_init" in md:
        n_init = int(md["n_init"])
    elif "phase" in md:
        n_init = int(np.sum(np.asarray(md["phase"]).astype(str) == "init"))
    else:
        n_init = 0
    n_points = len(np.asarray(md["targetACi"]).reshape(-1)) if "targetACi" in md else 12
    return c, n_init, n_points


def load_runs(METHOD_DATA, models=None, methods=None):
    """Run table, one row per run: key, method, problem (model), seed, n_init, n_evals, n_points, chi2 (array of
    every evaluation), best_so_far (array), best_chi2. models / methods: lists of the names used in the keys."""
    rows = []
    for key in METHOD_DATA:
        method, model, seed = split_name(key)
        if (models is not None and model not in models) or (methods is not None and method not in methods):
            continue
        c, n_init, n_points = _chi2_all(results_of(METHOD_DATA, key))
        best = np.minimum.accumulate(c) if len(c) else c
        rows.append({"key": key, "method": method, "problem": model, "seed": seed, "n_init": n_init,
                     "n_evals": len(c), "n_points": n_points, "chi2": c, "best_so_far": best,
                     "best_chi2": float(best[-1]) if len(best) else np.inf})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------------
# output
# ----------------------------------------------------------------------------------------------
def save_figure(fig, name, show=False):
    """Save a figure as figures/<name>.pdf and .png (300 dpi) and close it (or show it)."""
    path = os.path.join(config.FIGURE_DIR, name)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path + ".pdf", bbox_inches="tight")
    fig.savefig(path + ".png", dpi=300, bbox_inches="tight")
    if show:
        plt.show()
    else:
        plt.close(fig)
    return path


def save_table(df, name):
    """Save a table as tables/<name>.csv (UTF-8 with BOM, so that Excel shows the characters correctly)."""
    path = os.path.join(config.TABLE_DIR, name + ".csv")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    df.to_csv(path, index=False, float_format="%.6g", encoding="utf-8-sig")
    return path


def file_safe(text):
    """'Calvin-Benson cycle' -> 'calvin_benson_cycle' (for file names)."""
    return "".join(c if c.isalnum() else "_" for c in str(text)).strip("_").lower()
