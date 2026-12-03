# c3cn_problem.py
"""
The C3-CN A/Ci fitting problem (the published MATLAB model C3_CN_*.m) for the HDBO benchmark.

It has the same interface as aci_problem.ACiProblem, so REMBO, HeSBO, ALEBO, TuRBO-1 and the
shared core run on it unchanged (select it with --model c3cn):
    z in [-1, 1]^D  ->  theta (the selected K / Vmax values, log scale inside their boxes)
                    ->  MATLAB simulates the A/Ci curve  ->  chi-square against the target

Parameter selection is built from the model itself, not from hand-made tables:
  * every positive K entry and Vmax entry of the base model is a candidate parameter;
  * its NAME is the variable it is assigned to in C3_CN_MB.m (fallback: the name in
    C3_CN_Ini.m), and its CLASS follows from that name:
    KM (Km...), KI (Ki...), KE (Ke.../Keq), KA (Ka...), OTHER (e.g. MaxCoeff); Vmax entries are VMAX;
  * its REACTION is the Vmax index of the rate law it belongs to. K rows 1-73 share the
    Vmax index; from row 76 on they are shifted by 1-2 (ROW_TO_VMAX below, verified against
    the variable names in C3_CN_MB.m and checked again at start-up);
  * its PATHWAY GROUPS come from the reaction (GROUP_K_ROWS / GROUP_VMAX below: the user's
    catalog, with Vmax entries mapped through the reactions, plus the Vmax-only reactions);
  * EFFECTIVE = changing it changes the model equations. This is measured numerically in
    MATLAB (py_c3cn_probe_effective: each parameter x0.5 and x2, dx/dt and A_net compared at
    several states). A static reading of C3_CN_MB.m ("static_reason") is kept for cross-checking.

Selection = groups x classes x mode:
    mode "all"        every positive entry matching the groups and classes (as before)
    mode "effective"  only the entries that change the model equations
The full table is written to <run-id>_parameters.csv, with the selected entries marked.

Target (no perturbation): the A/Ci curve simulated at the base parameter values (the truth),
at 12 CO2 levels from 1400 to 80 ppm. Boxes: one decade wide around the true values, shifted
at random by up to 0.4 decades (aci_problem.make_param_bounds, fixed by --problem-seed).
The steady-state A/Ci simulation is the user's (py_c3cn_simulate_aci_curve_from_ctx.m) with
the user's settings; every candidate is evaluated with the same settings (is_initial = False),
the target with is_initial = True, as before.

List the parameters and group sizes without running an optimizer:
    python c3cn_problem.py --matlab-model-dir /path/to/model --groups cbc_core,pr_core \
        --classes KM,KI,KA --selection effective --out c3cn_parameters.csv
"""
import argparse
import csv
import hashlib
import json
import os
import re
from collections import defaultdict

import numpy as np

from aci_problem import ACiProblem, make_param_bounds

DEFAULT_CO2_RANGE = tuple(float(v) for v in np.linspace(1400.0, 80.0, 12))

# MATLAB bridge files shipped with this package, and every MATLAB function the problem needs
BRIDGE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "matlab_bridge")
REQUIRED_MATLAB_FUNCTIONS = ("C3_CN_Ini", "C3_CN_MB", "C3_CN_coef_list", "py_c3cn_init", "py_c3cn_set_selection",
                             "py_c3cn_probe_effective", "py_c3cn_simulate_aci_curve_from_ctx",
                             "py_c3cn_rhs_anet", "py_c3cn_jpattern")
PARAM_CLASSES = ("KM", "KI", "KE", "KA", "OTHER", "VMAX")

# The user's steady-state settings (unchanged from the previous ALEBO bridge)
STEADY_STATE_OPTS = {
    "dA_dt_thresh": 1e-3,
    "rel_dx_thresh": 5e-1,
    "dt_check_first": 180.0,
    "required_passes_first": 1.0,
    "warmup_first": 360.0,
    "chunk_first": 600.0,
    "tmax_first": 1200.0,
    "dt_check_other": 60.0,
    "required_passes_other": 1.0,
    "warmup_other": 0.0,
    "chunk_other": 1200.0,
    "tmax_other": 420.0,
    "max_step": 15.0,
    "rtol": 1e-6,
    "atol": 1e-9,
}


# ======================================================================================
# Reactions and pathway groups
# ======================================================================================
def _build_row_to_vmax():
    """K row -> Vmax index of the same reaction (None: no Vmax, e.g. row 135 = K_f1 of vf1)."""
    m = {r: r for r in range(1, 74)}          # rows 1-73: same index (rows 74, 75 have no K entries)
    m.update({
        76: 74, 77: 75, 78: 76, 79: 77, 80: 78, 81: 79, 82: 80, 83: 81, 84: 82, 85: 83,    # cytosolic glycolysis
        86: 84, 87: 85, 88: 86, 89: 87, 90: 88, 91: 89,
        92: 90, 93: 91, 94: 92, 95: 93, 96: 94, 97: 95, 98: 96, 99: 97, 100: 98,            # TCA / respiration
        101: 99, 102: 100, 103: 101, 104: 102, 105: 103, 106: 104, 107: 105,
        108: 106, 109: 107, 110: 108, 111: 109, 112: 110, 113: 112, 114: 113,               # sinks, TCA transport
        115: 114, 116: 115, 117: 116, 118: 117, 119: 118, 120: 119, 121: 120, 122: 121,    # nitrogen
        123: 122, 124: 123, 125: 124, 126: 125, 127: 126, 128: 127, 129: 128, 130: 129,
        131: 130, 132: 131, 133: 132,
        134: 133, 135: None, 136: 134, 137: 135, 138: 136, 139: 137,                         # SHMT / formate
        140: 140,                                                                            # NO3 sink
    })
    return m


ROW_TO_VMAX = _build_row_to_vmax()

# Checked at start-up: (K row, name of K(row, 1), name of the Vmax variable of that reaction).
# If the model files differ from the published ones, the start-up stops instead of mapping wrongly.
ROW_ANCHORS = [
    (1, "KM11", "V1"), (34, "KM112", "V112"), (55, "KE_g3_cyt", "Vmg3_cyt"),
    (76, "KE_g41_cyt", "Vmg41_cyt"), (92, "KMT1_PYR_mit", "Vm_T1"), (110, "KM_TCAT_PYR_cyt", "Vm_TCAT_PYR"),
    (113, "KM_TCAT_CIT_mit", "Vm_TCAT_CIT"), (115, "KM_NR_NO3_cyt", "Vm_NR_cyt"),
    (127, "KM_GPT_GLU_cyt", "VmGPT_cyt"), (133, "KM_NO2_sink", "VmNO2_sink"),
    (134, "KM132_mtlTHF", "V132"), (140, "KE_NO3T_sink_cyt", "V_NO3T_sink_cyt"),
]

# Base groups on K rows: the user's catalog (get_c3cn_pathway_catalog.m), unchanged.
GROUP_K_ROWS = {
    "cbc_core": list(range(1, 14)) + [16, 17],
    "cbc_transport": [31, 32, 33],
    "starch_core": [21, 22, 23, 24, 25],
    "pr_core": list(range(34, 45)) + [134],
    "pr_sinks": [45, 46],
    "pr_formate": [135, 136, 137, 138, 139],
    "pga_branch_core": list(range(47, 55)),
    "cytosolic_sucrose_core": list(range(55, 68)),
    "cytosolic_sucrose_optional": list(range(68, 74)),
    "cytosolic_glycolysis_core": list(range(76, 92)),
    "tca_core": list(range(92, 108)),
    "tca_transport": list(range(108, 115)),
    "nitrogen_core": list(range(115, 134)),
    "no3_sink": [140],
    "light_energy": [],        # Vmax-only reactions (no K entries)
    "unassigned": [],          # Vmax-only reactions not used by C3_CN_MB.m
}

# Reactions that have a Vmax but no K row, added to the group they belong to.
VMAX_ONLY = {
    "tca_transport": [111],                        # Vm_TCAT_ATP
    "light_energy": [18, 138, 139],                # V18 (FD -> NADPH), ATP_yield, NADPH_yield
    "unassigned": [14, 15, 19, 20, 26, 27, 28, 29, 30],   # read by C3_CN_MB.m but never used
}


def _group_vmax():
    out = {}
    for g, rows in GROUP_K_ROWS.items():
        s = {ROW_TO_VMAX[r] for r in rows if ROW_TO_VMAX.get(r) is not None}
        s |= set(VMAX_ONLY.get(g, []))
        out[g] = sorted(s)
    return out


GROUP_VMAX = _group_vmax()
BASE_GROUPS = tuple(GROUP_K_ROWS)

# Combinations, as in the user's catalog; full_all = every base group.
COMBINED_GROUPS = {
    "chloroplast_carbon_core": ["cbc_core", "starch_core"],
    "chloroplast_carbon_extended": ["cbc_core", "starch_core", "cbc_transport"],
    "pr_extended": ["pr_core", "pr_sinks"],
    "pr_full": ["pr_core", "pr_sinks", "pr_formate"],
    "cytosolic_sucrose_extended": ["cytosolic_sucrose_core", "cytosolic_sucrose_optional"],
    "tca_extended": ["tca_core", "tca_transport"],
    "cbc_pr_core": ["cbc_core", "pr_core"],
    "cbc_pr_extended": ["cbc_core", "pr_core", "cbc_transport", "pr_sinks"],
    "cbc_pr_full": ["cbc_core", "pr_core", "cbc_transport", "pr_sinks", "pr_formate"],
    "carbon_core": ["cbc_core", "starch_core", "pr_core", "pga_branch_core", "cytosolic_sucrose_core",
                    "cytosolic_glycolysis_core", "tca_core"],
    "carbon_extended": ["cbc_core", "starch_core", "pr_core", "pga_branch_core", "cytosolic_sucrose_core",
                        "cytosolic_glycolysis_core", "tca_core", "cbc_transport", "pr_sinks",
                        "cytosolic_sucrose_optional", "tca_transport"],
    "carbon_full": ["cbc_core", "starch_core", "pr_core", "pga_branch_core", "cytosolic_sucrose_core",
                    "cytosolic_glycolysis_core", "tca_core", "cbc_transport", "pr_sinks",
                    "cytosolic_sucrose_optional", "tca_transport", "pr_formate"],
    "full_core": ["cbc_core", "starch_core", "pr_core", "pga_branch_core", "cytosolic_sucrose_core",
                  "cytosolic_glycolysis_core", "tca_core", "nitrogen_core"],
    "full_extended": ["cbc_core", "starch_core", "pr_core", "pga_branch_core", "cytosolic_sucrose_core",
                      "cytosolic_glycolysis_core", "tca_core", "cbc_transport", "pr_sinks",
                      "cytosolic_sucrose_optional", "tca_transport", "nitrogen_core", "no3_sink"],
    "full_all": list(BASE_GROUPS),
}


def expand_groups(groups):
    """Group names (base or combined) -> sorted list of base group names."""
    if isinstance(groups, str):
        groups = [g for g in groups.split(",")]
    out = set()
    for g in groups:
        g = g.strip()
        if not g:
            continue
        if g in GROUP_K_ROWS:
            out.add(g)
        elif g in COMBINED_GROUPS:
            out.update(COMBINED_GROUPS[g])
        else:
            known = sorted(list(GROUP_K_ROWS) + list(COMBINED_GROUPS))
            raise ValueError(f"Unknown pathway group '{g}'. Known groups: {', '.join(known)}")
    if not out:
        raise ValueError("No pathway group given")
    return sorted(out)


def param_class(name):
    """Class from the model's variable name: KE / KM / KI / KA by prefix (any case), else OTHER."""
    u = name.upper()
    for prefix in ("KE", "KM", "KI", "KA"):
        if u.startswith(prefix):
            return prefix
    return "OTHER"


# ======================================================================================
# Reading the model code (names, and a static check of which entries are used)
# ======================================================================================
_ASSIGN = re.compile(r"\s*([A-Za-z_]\w*)\s*=(?!=)")


def _code_lines(path):
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        return [line.split("%", 1)[0] for line in fh.read().splitlines()]


def parse_model_code(model_dir):
    """
    From C3_CN_MB.m / C3_CN_Ini.m: the variable name of every K(r,c) and Vmax(i), and a static
    reason whether C3_CN_MB.m uses it ("used", "not read by C3_CN_MB", "read but never used",
    "overwritten by a constant", "shadowed by K(r,c)").
    """
    mb = _code_lines(os.path.join(model_dir, "C3_CN_MB.m"))
    ini = _code_lines(os.path.join(model_dir, "C3_CN_Ini.m"))

    k_def, v_def = {}, {}
    assign_lines, ref_lines = defaultdict(list), defaultdict(list)
    for i, line in enumerate(mb):
        m = re.match(r"\s*([A-Za-z_]\w*)\s*=\s*K\(\s*(\d+)\s*,\s*(\d+)\s*\)", line)
        if m:
            k_def[(int(m.group(2)), int(m.group(3)))] = (m.group(1), i)
        m = re.match(r"\s*([A-Za-z_]\w*)\s*=\s*Vmax\(\s*(\d+)\s*\)", line)
        if m:
            v_def[int(m.group(2))] = (m.group(1), i)
        m = _ASSIGN.match(line)
        rhs = line
        if m:
            assign_lines[m.group(1)].append(i)
            rhs = line[m.end():]
        for tok in set(re.findall(r"\b[A-Za-z_]\w*\b", rhs)):
            ref_lines[tok].append(i)

    ini_k = {}
    for line in ini:
        m = re.match(r"\s*K\(\s*(\d+)\s*,\s*(\d+)\s*\)\s*=\s*([A-Za-z_]\w*)\s*;", line)
        if m:
            ini_k[(int(m.group(1)), int(m.group(2)))] = m.group(3)

    def reason(name, d):
        later = [a for a in assign_lines[name] if a > d]
        nxt = min(later) if later else float("inf")
        used = any(d < r <= nxt for r in ref_lines[name])
        if used:
            return "used"
        if later:
            return "overwritten by a constant"
        return "read but never used"

    # a later K(...) assignment to the same variable name shadows the earlier one
    by_name = defaultdict(list)
    for rc, (name, d) in k_def.items():
        by_name[name].append((d, rc))
    k_reason = {}
    for rc, (name, d) in k_def.items():
        later_k = [rc2 for d2, rc2 in by_name[name] if d2 > d]
        if later_k:
            k_reason[rc] = f"shadowed by K({later_k[0][0]},{later_k[0][1]})"
        else:
            k_reason[rc] = reason(name, d)
    v_reason = {i: reason(name, d) for i, (name, d) in v_def.items()}

    return {"k_name": {rc: v[0] for rc, v in k_def.items()}, "k_reason": k_reason,
            "ini_k_name": ini_k, "v_name": {i: v[0] for i, v in v_def.items()}, "v_reason": v_reason}


def check_row_anchors(code):
    bad = []
    for row, kname, vname in ROW_ANCHORS:
        got_k = code["k_name"].get((row, 1)) or code["ini_k_name"].get((row, 1))
        got_v = code["v_name"].get(ROW_TO_VMAX[row])
        if got_k != kname or got_v != vname:
            bad.append((row, kname, got_k, vname, got_v))
    if bad:
        raise RuntimeError(
            "The model files differ from the published C3-CN model the K-row -> reaction map was verified "
            "against (row, expected K name, found, expected Vmax name, found): " + repr(bad))


# ======================================================================================
# Parameter table and selection
# ======================================================================================
def build_parameter_table(K, Vmax, k_effective, vmax_effective, code, eps_nonzero=1e-12):
    """
    One row per positive K entry (ordered by MATLAB linear index, column-major) followed by one
    row per positive Vmax entry. This is also the order of theta.
    """
    K = np.asarray(K, dtype=float)
    Vmax = np.asarray(Vmax, dtype=float).reshape(-1)
    k_eff = np.asarray(k_effective, dtype=bool).reshape(K.shape)
    v_eff = np.asarray(vmax_effective, dtype=bool).reshape(-1)
    nrows = K.shape[0]
    rows_to_groups = defaultdict(list)
    for g, rows in GROUP_K_ROWS.items():
        for r in rows:
            rows_to_groups[r].append(g)
    vmax_to_groups = defaultdict(list)
    for g, idx in GROUP_VMAX.items():
        for i in idx:
            vmax_to_groups[i].append(g)

    table = []
    lin = np.flatnonzero(K.reshape(-1, order="F") > eps_nonzero)       # 0-based, column-major
    for li in lin:
        r, c = int(li % nrows) + 1, int(li // nrows) + 1
        name = code["k_name"].get((r, c)) or code["ini_k_name"].get((r, c)) or f"K_r{r}_c{c}"
        v_idx = ROW_TO_VMAX.get(r)
        reaction = code["v_name"].get(v_idx, "") if v_idx is not None else ("vf1 (no Vmax)" if r == 135 else "")
        table.append({
            "source": "K", "row": r, "col": c, "matlab_index": int(li) + 1, "vmax_index": v_idx,
            "name": name, "class": param_class(name), "reaction": reaction,
            "groups": "|".join(rows_to_groups.get(r, [])) or "unassigned",
            "value": float(K[r - 1, c - 1]),
            "static_reason": code["k_reason"].get((r, c), "not read by C3_CN_MB"),
            "effective": bool(k_eff[r - 1, c - 1]),
        })
    for i in np.flatnonzero(Vmax > eps_nonzero):
        i = int(i) + 1
        table.append({
            "source": "Vmax", "row": None, "col": None, "matlab_index": i, "vmax_index": i,
            "name": code["v_name"].get(i, f"Vmax_{i}"), "class": "VMAX",
            "reaction": code["v_name"].get(i, f"Vmax_{i}"),
            "groups": "|".join(vmax_to_groups.get(i, [])) or "unassigned",
            "value": float(Vmax[i - 1]),
            "static_reason": code["v_reason"].get(i, "not read by C3_CN_MB"),
            "effective": bool(v_eff[i - 1]),
        })
    for pid, p in enumerate(table):
        p["pid"] = pid
        p["static_used"] = p["static_reason"] == "used"
    return table


def select_parameters(table, groups, classes, mode):
    """Rows of the table selected by groups x classes x mode ("all" or "effective")."""
    base = expand_groups(groups)
    if isinstance(classes, str):
        classes = classes.split(",")
    classes = {c.strip().upper() for c in classes if c.strip()}
    bad = classes - set(PARAM_CLASSES)
    if bad or not classes:
        raise ValueError(f"Unknown or empty parameter classes {sorted(bad)}; use {', '.join(PARAM_CLASSES)}")
    if mode not in ("all", "effective"):
        raise ValueError("selection mode must be 'all' or 'effective'")
    rows = set().union(*(GROUP_K_ROWS[g] for g in base))
    vmax = set().union(*(GROUP_VMAX[g] for g in base))
    out = []
    for p in table:
        if p["source"] == "K":
            ok = p["row"] in rows and p["class"] in classes
        else:
            ok = "VMAX" in classes and p["vmax_index"] in vmax
        if ok and (mode == "all" or p["effective"]):
            out.append(p)
    if not out:
        raise ValueError(f"No parameters selected (groups {groups}, classes {sorted(classes)}, mode {mode})")
    return out


def summarize(table, groups=None):
    """Counts per base group and class, all vs effective (for choosing a selection)."""
    lines = [f"{'group':28s} {'class':6s} {'all':>5s} {'effective':>9s}"]
    for g in (expand_groups(groups) if groups else BASE_GROUPS):
        for cls in PARAM_CLASSES:
            rows = [p for p in table if g in p["groups"].split("|") and p["class"] == cls]
            if rows:
                lines.append(f"{g:28s} {cls:6s} {len(rows):5d} {sum(p['effective'] for p in rows):9d}")
    k_all = [p for p in table if p["source"] == "K"]
    v_all = [p for p in table if p["source"] == "Vmax"]
    lines.append(f"TOTAL: K {len(k_all)} (effective {sum(p['effective'] for p in k_all)}), "
                 f"Vmax {len(v_all)} (effective {sum(p['effective'] for p in v_all)})")
    disagree = [p for p in table if p["effective"] != p["static_used"]]
    if disagree:
        lines.append(f"note: {len(disagree)} entries where the numerical probe and the static reading of "
                     f"C3_CN_MB.m disagree (see columns 'effective' and 'static_reason'): "
                     + ", ".join(f"{p['name']}" for p in disagree[:15]) + (" ..." if len(disagree) > 15 else ""))
    return "\n".join(lines)


TABLE_COLUMNS = ["pid", "selected", "source", "row", "col", "matlab_index", "vmax_index", "name", "class",
                 "reaction", "groups", "value", "effective", "static_used", "static_reason", "box_lb", "box_ub"]


def write_table_csv(path, table, selected_pids=(), bounds=None):
    sel = {pid: j for j, pid in enumerate(selected_pids)}
    tmp = path + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(TABLE_COLUMNS)
        for p in table:
            j = sel.get(p["pid"])
            lb = ub = ""
            if j is not None and bounds is not None:
                lb, ub = repr(float(bounds[0, j])), repr(float(bounds[1, j]))
            w.writerow([p["pid"], int(j is not None), p["source"], p["row"] or "", p["col"] or "",
                        p["matlab_index"], "" if p["vmax_index"] is None else p["vmax_index"], p["name"],
                        p["class"], p["reaction"], p["groups"], repr(p["value"]), int(p["effective"]),
                        int(p["static_used"]), p["static_reason"], lb, ub])
    os.replace(tmp, path)


# ======================================================================================
# MATLAB bridge
# ======================================================================================
class MatlabC3CN:
    """MATLAB engine holding the C3-CN model (context kept in MATLAB, only theta is sent)."""

    def __init__(self, model_dir, co2_ppm, o2_chl_mM, light, pathway):
        try:
            import matlab.engine  # noqa: F401
        except ImportError as e:
            raise ImportError("matlab.engine not found. Install the MATLAB Engine for Python from your MATLAB "
                              "installation (<MATLAB>/extern/engines/python: python -m pip install .)") from e
        import matlab.engine
        self.eng = matlab.engine.start_matlab()
        self.eng.addpath(os.path.abspath(model_dir), nargout=0)
        # The py_c3cn_*.m bridge files shipped in matlab_bridge/ (next to this file) are added after the
        # model folder; addpath puts them first, so they take precedence over older copies there.
        if os.path.isdir(BRIDGE_DIR):
            self.eng.addpath(BRIDGE_DIR, nargout=0)
        missing, where = [], {}
        for fn in REQUIRED_MATLAB_FUNCTIONS:
            path = str(self.eng.which(fn, nargout=1))
            if not path:
                missing.append(fn)
            where[fn] = path
        if missing:
            raise RuntimeError(
                f"MATLAB cannot find {', '.join(missing)}. The model files (C3_CN_*.m) must be in "
                f"--matlab-model-dir ({os.path.abspath(model_dir)}) and the bridge files (py_c3cn_*.m) in "
                f"{BRIDGE_DIR} or in the model folder.")
        print("[info] MATLAB functions used:", flush=True)
        for fn in REQUIRED_MATLAB_FUNCTIONS:
            print(f"         {fn:40s} {where[fn]}", flush=True)
        info = self.eng.py_c3cn_init(float(co2_ppm), float(o2_chl_mM), float(light), float(pathway), nargout=1)
        self.K = np.array(info["K"], dtype=float)
        self.Vmax = np.array(info["Vmax"], dtype=float).reshape(-1)
        self.Sub0 = np.array(info["Sub0"], dtype=float).reshape(-1)

    @staticmethod
    def _col(x):
        import matlab
        return matlab.double(np.asarray(x, dtype=float).reshape(-1, 1).tolist())

    @staticmethod
    def _row(x):
        import matlab
        return matlab.double(np.asarray(x, dtype=float).reshape(1, -1).tolist())

    def probe_effective(self, factors=(0.5, 2.0), n_random=4, seed=0, co2_levels=(80.0, 400.0, 1400.0)):
        out = self.eng.py_c3cn_probe_effective(self._row(factors), float(n_random), float(seed),
                                               self._row(co2_levels), 1e-9, nargout=1)
        k_eff = np.array(out["k_effective"], dtype=bool).reshape(self.K.shape)
        v_eff = np.array(out["vmax_effective"], dtype=bool).reshape(-1)
        return k_eff, v_eff

    def set_selection(self, k_lin_idx, vmax_idx):
        import matlab
        k = self._col(k_lin_idx) if len(k_lin_idx) else matlab.double([])
        v = self._col(vmax_idx) if len(vmax_idx) else matlab.double([])
        return int(self.eng.py_c3cn_set_selection(k, v, nargout=1))

    def simulate(self, theta, co2_range, is_initial, time_limit_s=0.0, use_jpattern=False):
        import matlab
        opts = {k: float(v) for k, v in STEADY_STATE_OPTS.items()}
        opts["is_initial"] = bool(is_initial)
        opts["max_wall_seconds"] = float(time_limit_s) if time_limit_s and time_limit_s > 0 else float("inf")
        opts["use_jpattern"] = bool(use_jpattern)
        res = self.eng.py_c3cn_simulate_aci_curve_from_ctx(
            matlab.double([]), self._col(theta), self._row(co2_range), opts, nargout=1)
        return {
            "success": bool(res["success"]),
            "anet_curve": np.array(res["anet_curve"], dtype=float).reshape(-1),
            "steady_flags": np.array(res["steady_flags"], dtype=bool).reshape(-1),
            "t_reached": np.array(res["t_reached"], dtype=float).reshape(-1),
            "msg": str(res["msg"]) if "msg" in res else "",
            "fail_index": int(res["fail_index"]) if "fail_index" in res else 0,
        }

    def close(self):
        try:
            self.eng.quit()
        except Exception:
            pass


def inspect_model(model_dir, co2_ppm=400.0, o2_chl_mM=0.2640, light=1500.0, pathway=5, eps_nonzero=1e-12,
                  probe_seed=0, bridge=None):
    """(bridge, full parameter table): start MATLAB, read the model code, probe the parameters."""
    code = parse_model_code(model_dir)
    check_row_anchors(code)
    bridge = bridge or MatlabC3CN(model_dir, co2_ppm, o2_chl_mM, light, pathway)
    k_eff, v_eff = bridge.probe_effective(seed=probe_seed)
    table = build_parameter_table(bridge.K, bridge.Vmax, k_eff, v_eff, code, eps_nonzero)
    return bridge, table


# ======================================================================================
# The problem seen by the optimizers
# ======================================================================================
class C3CNProblem(ACiProblem):
    """
    f(z) = chi-square of the simulated C3-CN A/Ci curve at theta(z), for z in [-1, 1]^D.
    Same interface as aci_problem.ACiProblem (z_to_k returns theta, the selected parameter values).
    """

    def __init__(self, matlab_model_dir, groups=("chloroplast_carbon_core", "nitrogen_core", "pr_core"),
                 classes=("KM",), selection="effective", co2_ppm=400.0, o2_chl_mM=0.2640, light=1500.0,
                 pathway=5, co2_range=DEFAULT_CO2_RANGE, half_width_decades=0.5, max_shift_decades=0.4,
                 margin_decades=0.1, problem_seed=0, eps_nonzero=1e-12, time_limit_s=0.0,
                 use_jpattern=False, probe_seed=0):
        self.cfg = {"matlab_model_dir": os.path.abspath(matlab_model_dir), "co2_ppm": float(co2_ppm),
                    "o2_chl_mM": float(o2_chl_mM), "light": float(light), "pathway": int(pathway),
                    "eps_nonzero": float(eps_nonzero), "probe_seed": int(probe_seed)}
        self.time_limit_s = float(time_limit_s)
        self.use_jpattern = bool(use_jpattern)
        self.groups = expand_groups(groups)
        self.group_request = list(groups) if not isinstance(groups, str) else groups.split(",")
        self.classes = sorted({c.strip().upper() for c in (classes.split(",") if isinstance(classes, str) else classes)})
        self.selection_mode = selection

        self._bridge, self.table = inspect_model(
            self.cfg["matlab_model_dir"], self.cfg["co2_ppm"], self.cfg["o2_chl_mM"], self.cfg["light"],
            self.cfg["pathway"], self.cfg["eps_nonzero"], self.cfg["probe_seed"])
        self.selected = select_parameters(self.table, self.group_request, self.classes, selection)
        self.k_lin_idx = [p["matlab_index"] for p in self.selected if p["source"] == "K"]
        self.vmax_idx = [p["matlab_index"] for p in self.selected if p["source"] == "Vmax"]
        n = self._bridge.set_selection(self.k_lin_idx, self.vmax_idx)
        if n != len(self.selected):
            raise RuntimeError(f"MATLAB selected {n} parameters, Python {len(self.selected)}")

        true_theta = np.array([p["value"] for p in self.selected], dtype=float)
        names = np.array([p["name"] for p in self.selected], dtype=str)
        co2_range = np.asarray(co2_range, dtype=float).reshape(-1)

        # target: the curve at the true (base) values, generated with is_initial = True as before
        sim = self._bridge.simulate(true_theta, co2_range, is_initial=True, time_limit_s=0.0,
                                    use_jpattern=self.use_jpattern)
        if (not sim["success"]) or not np.all(np.isfinite(sim["anet_curve"])):
            raise RuntimeError(f"The target A/Ci curve at the true parameter values failed: {sim['msg']}")
        target = sim["anet_curve"].astype(float)

        model_ctx = {
            "true_k": true_theta.copy(), "ref_k": true_theta.copy(), "param_names": names,
            "perturbed_mask": np.zeros(len(true_theta), dtype=bool),
            "perturbation": {"pathways": [], "counts": {}, "factor": 1.0, "sigma": 0.0, "seed": 0, "n_perturbed": 0},
            "param_table": self.table, "selected_pids": [p["pid"] for p in self.selected],
        }
        target_ctx = {
            "co2_range": co2_range, "targetACi": target, "sigma_array": np.maximum(1.0, 0.1 * np.abs(target)),
            "true_k": true_theta.copy(), "steady_flags": sim["steady_flags"], "t_reached": sim["t_reached"],
            "meta": {"source": "C3-CN MATLAB model at the base parameter values", "n_points": int(len(target))},
        }
        param_bounds = make_param_bounds(true_theta, true_theta, half_width_decades, max_shift_decades,
                                         margin_decades, problem_seed)
        super().__init__(model_ctx, target_ctx, param_bounds)
        if not sim["steady_flags"].all():
            print(f"[info] target A/Ci: {int((~sim['steady_flags']).sum())} of {len(target)} CO2 points "
                  f"did not reach the steady-state criterion (their A_net is taken at the time limit)", flush=True)

    # ---------- reporting ----------
    def selection_info(self):
        names = "|".join(self.model_ctx["param_names"])
        return {"groups_requested": self.group_request, "base_groups": self.groups, "classes": self.classes,
                "mode": self.selection_mode, "D": int(self.D), "n_K": len(self.k_lin_idx),
                "n_Vmax": len(self.vmax_idx), "names_sha1": hashlib.sha1(names.encode()).hexdigest()[:12]}

    def write_parameter_table(self, path):
        write_table_csv(path, self.table, self.model_ctx["selected_pids"], self.param_bounds)

    # ---------- MATLAB connection (not pickled; re-created after --resume) ----------
    def _bridge_ready(self):
        if self._bridge is None:
            br = MatlabC3CN(self.cfg["matlab_model_dir"], self.cfg["co2_ppm"], self.cfg["o2_chl_mM"],
                            self.cfg["light"], self.cfg["pathway"])
            br.set_selection(self.k_lin_idx, self.vmax_idx)
            vals = np.concatenate([br.K.reshape(-1, order="F")[np.asarray(self.k_lin_idx, dtype=int) - 1],
                                   br.Vmax[np.asarray(self.vmax_idx, dtype=int) - 1]])
            if not np.allclose(vals, self.model_ctx["true_k"], rtol=1e-12, atol=0):
                raise RuntimeError("The MATLAB model's base values differ from the ones this run started with "
                                   "(model files changed?)")
            self._bridge = br
        return self._bridge

    def __getstate__(self):
        state = self.__dict__.copy()
        state["_bridge"] = None
        return state

    def __setstate__(self, state):
        self.__dict__.update(state)

    def close(self):
        if self._bridge is not None:
            self._bridge.close()
            self._bridge = None

    # ---------- evaluation ----------
    def simulate_theta(self, theta, is_initial=False):
        return self._bridge_ready().simulate(theta, self.target_ctx["co2_range"], is_initial,
                                             self.time_limit_s, self.use_jpattern)

    def _chi2(self, sim):
        anet = sim["anet_curve"]
        if (not sim["success"]) or anet.shape != self.target_ctx["targetACi"].shape or not np.all(np.isfinite(anet)):
            return float("inf")
        r = (self.target_ctx["targetACi"] - anet) / self.target_ctx["sigma_array"]
        return float(np.dot(r, r))

    def evaluate(self, z):
        """(chi-square, simulated A/Ci curve, extras). Every candidate uses is_initial = False."""
        sim = self.simulate_theta(self.z_to_k(z), is_initial=False)
        extras = {"steady_flags": sim["steady_flags"].astype(float), "t_reached": sim["t_reached"],
                  "fail_index": np.array([sim["fail_index"]], dtype=float)}
        if sim["msg"] and not sim["success"]:
            print(f"[info] simulation failed: {sim['msg']}", flush=True)
        return self._chi2(sim), sim["anet_curve"], extras

    def chi_square(self, k_full):
        return self._chi2(self.simulate_theta(np.asarray(k_full, dtype=float), is_initial=False))

    def __call__(self, z):
        return self.evaluate(z)[0]


# ======================================================================================
# Command line: list parameters / group sizes without running an optimizer
# ======================================================================================
def main():
    ap = argparse.ArgumentParser(description="List the C3-CN parameters and the size of a selection")
    ap.add_argument("--matlab-model-dir", required=True)
    ap.add_argument("--groups", default="full_all", help="comma-separated pathway groups (base or combined)")
    ap.add_argument("--classes", default="KM,KI,KE,KA,OTHER,VMAX", help="comma-separated: " + ",".join(PARAM_CLASSES))
    ap.add_argument("--selection", choices=["all", "effective"], default="effective")
    ap.add_argument("--co2-ppm", type=float, default=400.0)
    ap.add_argument("--o2-chl-mM", type=float, default=0.2640)
    ap.add_argument("--light", type=float, default=1500.0)
    ap.add_argument("--pathway", type=int, default=5)
    ap.add_argument("--out", default="c3cn_parameters.csv")
    args = ap.parse_args()

    bridge, table = inspect_model(args.matlab_model_dir, args.co2_ppm, args.o2_chl_mM, args.light, args.pathway)
    try:
        sel = select_parameters(table, args.groups, args.classes, args.selection)
        print(summarize(table, args.groups))
        print(f"\nSelection groups={args.groups} classes={args.classes} mode={args.selection}: D = {len(sel)} "
              f"({sum(p['source'] == 'K' for p in sel)} K, {sum(p['source'] == 'Vmax' for p in sel)} Vmax)")
        write_table_csv(args.out, table, [p["pid"] for p in sel])
        print(f"Full parameter table (selected entries marked): {args.out}")
        print("Groups:", ", ".join(list(GROUP_K_ROWS) + list(COMBINED_GROUPS)))
    finally:
        bridge.close()


if __name__ == "__main__":
    main()
