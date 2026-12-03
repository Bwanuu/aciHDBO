"""
Summary of the C3-CN parameters per pathway group and class: how many there are, and how many are
active (actually change the model).

Jupyter (notebook started in the benchmark folder, next to c3cn_problem.py):

    from c3cn_param_summary import parameter_summary
    res = parameter_summary("/path/to/C3_CN_model_folder")      # MATLAB is used if available
    res["pivot"]          # group x class, cells "total / active"
    res["long"]           # the same as a long table (one row per group and class)
    res["detail"]         # one row per parameter: name, class, reaction, groups, value, active, reason
    res["detail"].query("groups.str.contains('starch_core') and `class` == 'KM'", engine="python")

Command line:

    python c3cn_param_summary.py --matlab-model-dir /path/to/model [--static] [--out c3cn_parameter_summary.csv]

"active" means:
  - with MATLAB: the numerical probe (each entry x0.5 and x2, does dx/dt or A_net change?). The static
    reading of C3_CN_MB.m is shown next to it ("active_static") as a cross-check;
  - without MATLAB (--static, or matlab.engine not importable): the static reading of C3_CN_MB.m only
    ("used" in a rate law; not "read but never used", "overwritten by a constant" or "shadowed").
    Values are then read from C3_CN_Ini.m; entries whose value is an expression are counted as positive
    and flagged (value_known = False). The GA scaling of Vmax in C3_CN_Drive.m is not applied.

A parameter can belong to more than one group (a few Vmax entries); the "ALL" row counts every
parameter once.
"""
import argparse
import os
import re

import numpy as np
import pandas as pd

from c3cn_problem import (BASE_GROUPS, COMBINED_GROUPS, GROUP_K_ROWS, PARAM_CLASSES, _code_lines,
                          build_parameter_table, check_row_anchors, parse_model_code, select_parameters)

_NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"


# ------------------------------------------------------------------------------------------
# Static table (no MATLAB)
# ------------------------------------------------------------------------------------------
def _ini_values(model_dir):
    """name -> numeric value for 'name = number;' (and 'name = other_name;') lines in C3_CN_Ini.m."""
    lines = _code_lines(os.path.join(model_dir, "C3_CN_Ini.m"))
    values, aliases = {}, {}
    for line in lines:
        m = re.match(rf"\s*([A-Za-z_]\w*)\s*=\s*({_NUM})\s*;", line)
        if m:
            values[m.group(1)] = float(m.group(2))
            aliases.pop(m.group(1), None)
            continue
        m = re.match(r"\s*([A-Za-z_]\w*)\s*=\s*([A-Za-z_]\w*)\s*;", line)
        if m and m.group(1) not in ("K", "Vmax"):
            aliases[m.group(1)] = m.group(2)
    for name, other in aliases.items():
        if name not in values and other in values:
            values[name] = values[other]
    return values


def _ini_vmax_names(model_dir):
    out = {}
    for line in _code_lines(os.path.join(model_dir, "C3_CN_Ini.m")):
        m = re.match(r"\s*Vmax\(\s*(\d+)\s*\)\s*=\s*([A-Za-z_]\w*)\s*;", line)
        if m:
            out[int(m.group(1))] = m.group(2)
    return out


def static_table(model_dir):
    code = parse_model_code(model_dir)
    check_row_anchors(code)
    values = _ini_values(model_dir)
    vnames = _ini_vmax_names(model_dir)

    nrows = max([140] + [r for r, _ in code["ini_k_name"]])
    ncols = max([11] + [c for _, c in code["ini_k_name"]])
    K = np.zeros((nrows, ncols))
    k_eff = np.zeros((nrows, ncols), dtype=bool)
    unknown_k = set()
    for (r, c), name in code["ini_k_name"].items():
        v = values.get(name)
        if v is None:
            unknown_k.add((r, c))
            v = 1.0
        K[r - 1, c - 1] = v
        k_eff[r - 1, c - 1] = code["k_reason"].get((r, c)) == "used"

    nv = max([140] + list(vnames))
    Vmax = np.zeros(nv)
    v_eff = np.zeros(nv, dtype=bool)
    unknown_v = set()
    for i, name in vnames.items():
        v = values.get(name)
        if v is None:
            unknown_v.add(i)
            v = 1.0
        Vmax[i - 1] = v
        v_eff[i - 1] = code["v_reason"].get(i) == "used"

    table = build_parameter_table(K, Vmax, k_eff, v_eff, code)
    for p in table:
        unknown = ((p["row"], p["col"]) in unknown_k) if p["source"] == "K" else (p["vmax_index"] in unknown_v)
        p["value_known"] = not unknown
        if unknown:
            p["value"] = float("nan")
    return table


# ------------------------------------------------------------------------------------------
# Table with MATLAB (numerical probe)
# ------------------------------------------------------------------------------------------
def matlab_table(model_dir, co2_ppm=400.0, o2_chl_mM=0.2640, light=1500.0, pathway=5):
    from c3cn_problem import inspect_model
    bridge, table = inspect_model(model_dir, co2_ppm, o2_chl_mM, light, pathway)
    try:
        for p in table:
            p["value_known"] = True
        return table
    finally:
        bridge.close()


# ------------------------------------------------------------------------------------------
# Summary
# ------------------------------------------------------------------------------------------
def _cell(total, active):
    return f"{total} / {active}"


def summarize_table(table, with_static=False):
    """(pivot, long): counts per base group and class; 'ALL' column = all classes, 'ALL' row = all groups."""
    rows = []
    for g in BASE_GROUPS:
        for cls in PARAM_CLASSES:
            ps = [p for p in table if g in p["groups"].split("|") and p["class"] == cls]
            if ps:
                row = {"group": g, "class": cls, "total": len(ps), "active": sum(bool(p["effective"]) for p in ps)}
                if with_static:
                    row["active_static"] = sum(bool(p["static_used"]) for p in ps)
                rows.append(row)
    long = pd.DataFrame(rows)

    groups = [g for g in BASE_GROUPS if g in set(long["group"])]
    classes = [c for c in PARAM_CLASSES if c in set(long["class"])]
    pivot = pd.DataFrame("-", index=groups + ["ALL"], columns=classes + ["ALL"])
    for _, r in long.iterrows():
        pivot.loc[r["group"], r["class"]] = _cell(r["total"], r["active"])
    for g in groups:
        ps = [p for p in table if g in p["groups"].split("|")]
        pivot.loc[g, "ALL"] = _cell(len(ps), sum(bool(p["effective"]) for p in ps))
    for cls in classes:
        ps = [p for p in table if p["class"] == cls]
        pivot.loc["ALL", cls] = _cell(len(ps), sum(bool(p["effective"]) for p in ps))
    pivot.loc["ALL", "ALL"] = _cell(len(table), sum(bool(p["effective"]) for p in table))
    pivot.index.name = "group"
    pivot.columns.name = "total / active"
    return pivot, long


def detail_frame(table, with_static=False):
    cols = ["name", "class", "source", "row", "col", "vmax_index", "reaction", "groups", "value", "value_known",
            "effective", "static_reason"]
    df = pd.DataFrame([{c: p.get(c) for c in cols} for p in table]).rename(columns={"effective": "active"})
    if with_static:
        df["active_static"] = [bool(p["static_used"]) for p in table]
    return df


def selection_size(table, groups, classes="KM", mode="effective"):
    """D of a selection (groups may be base or combined groups), e.g. selection_size(t, 'chloroplast_carbon_core')."""
    try:
        return len(select_parameters(table, groups, classes, mode))
    except ValueError:          # nothing selected
        return 0


def parameter_summary(model_dir, use_matlab="auto", co2_ppm=400.0, o2_chl_mM=0.2640, light=1500.0, pathway=5,
                      csv=None):
    """
    use_matlab: "auto" (MATLAB if matlab.engine can be imported and started, else static), True, or False.
    Returns {"pivot", "long", "detail", "table", "mode"}; writes the detail table to csv if given.
    """
    mode = "static"
    table = None
    if use_matlab in ("auto", True):
        try:
            import matlab.engine  # noqa: F401
            table = matlab_table(model_dir, co2_ppm, o2_chl_mM, light, pathway)
            mode = "matlab"
        except Exception as e:                          # noqa: BLE001
            if use_matlab is True:
                raise
            print(f"[info] MATLAB not used ({type(e).__name__}: {e}); static reading of C3_CN_MB.m instead")
    if table is None:
        table = static_table(model_dir)

    with_static = mode == "matlab"
    pivot, long = summarize_table(table, with_static)
    detail = detail_frame(table, with_static)
    n_unknown = int((~detail["value_known"]).sum())
    print(f"[info] mode: {mode} | parameters: {len(detail)} "
          f"(K {int((detail['source'] == 'K').sum())}, Vmax {int((detail['source'] == 'Vmax').sum())}) | "
          f"active: {int(detail['active'].sum())}"
          + (f" | {n_unknown} values not readable from C3_CN_Ini.m (counted as positive)" if n_unknown else ""))
    if with_static:
        dis = detail[detail["active"] != detail["active_static"]]
        if len(dis):
            print(f"[info] {len(dis)} entries where the probe and the static reading disagree: "
                  + ", ".join(dis["name"].head(15)) + (" ..." if len(dis) > 15 else ""))
    if csv:
        detail.to_csv(csv, index=False)
        print(f"[info] per-parameter table written to {csv}")
    return {"pivot": pivot, "long": long, "detail": detail, "table": table, "mode": mode}


def main():
    ap = argparse.ArgumentParser(description="C3-CN parameters per pathway group and class: total / active")
    ap.add_argument("--matlab-model-dir", required=True, help="folder with C3_CN_MB.m, C3_CN_Ini.m, ...")
    ap.add_argument("--static", action="store_true", help="do not start MATLAB; static reading only")
    ap.add_argument("--out", default="c3cn_parameter_summary.csv", help="per-parameter table (CSV)")
    a = ap.parse_args()
    res = parameter_summary(a.matlab_model_dir, use_matlab=False if a.static else "auto", csv=a.out)
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print()
        print(res["pivot"].to_string())
        print("\nCombined groups (D of KM / all classes, active only):")
        for g in COMBINED_GROUPS:
            print(f"  {g:30s} KM {selection_size(res['table'], g, 'KM'):4d} | all classes "
                  f"{selection_size(res['table'], g, ','.join(PARAM_CLASSES)):4d}")


if __name__ == "__main__":
    main()
