# C3-CN model in the HDBO benchmark

The published C3-CN MATLAB model (`C3_CN_Drive.m`, `C3_CN_MB.m`, `C3_CN_Ini.m`, `C3_CN_Title.m`,
`C3_CN_coef_list.m`, `field_name.m`, all unchanged) as a second benchmark problem. REMBO, HeSBO,
ALEBO, TuRBO-1 and Sobol search run on it unchanged, with the same shared settings as on the
A/Ci model: add `--model c3cn`.

No perturbation: the target is the A/Ci curve at the model's own base parameter values, and the
boxes are one decade wide around those values with the usual random shift (`--problem-seed`).
The steady-state A/Ci simulation is yours, with your settings. It will be revised for both
models in a separate step.

## Files

| File | Status | What it does |
|---|---|---|
| `py_c3cn_init.m` | yours, rewritten | Builds the base model exactly as `C3_CN_Drive.m` does and keeps it in MATLAB (global `C3CN_CTX`). It no longer selects parameters |
| `py_c3cn_set_selection.m` | new | Sets theta = [K(k_lin_idx); Vmax(vmax_idx)] from the indices chosen in Python |
| `py_c3cn_probe_effective.m` | new | Measures which K / Vmax entries actually change the model (see "Effective parameters") |
| `py_c3cn_simulate_aci_curve_from_ctx.m` | yours, minimal changes | Unchanged steady-state procedure. The context now comes from MATLAB memory (`ctx = []`). Two options were added, both off by default: a time limit and a Jacobian sparsity pattern |
| `py_c3cn_jpattern.m` | new | The sparsity pattern (only used with `--c3cn-jpattern`) |
| `py_c3cn_rhs_anet.m` | yours, unchanged | [dx/dt; A_net] from `C3_CN_MB` |
| `build_idx_c3cn.m`, `build_c3cn_param_type_map.m`, `get_c3cn_pathway_catalog.m`, `get_c3cn_rows.m` | yours, no longer used | Replaced by the parameter table built from the model (below). They can stay in the folder |
| `c3cn_problem.py` | new | Parameter table and selection, the MATLAB bridge, and the problem class with the same interface as `aci_problem.ACiProblem` |
| `hdbo_core.py` | extended | `--model c3cn` and the `--c3cn-*` options, per-evaluation steady flags, the parameter table written with each run |
| `run_c3cn.slurm` | new | One SLURM script for all methods (your MATLAB environment lines) |

Where the files go:
- the model files (`C3_CN_*.m`, `field_name.m`) stay in your model folder, passed as `--matlab-model-dir`;
- the `py_c3cn_*.m` files stay in `matlab_bridge/`, next to `c3cn_problem.py`. `c3cn_problem.py` adds that
  folder to the MATLAB path itself, ahead of the model folder, so older `py_c3cn_*.m` copies in the model
  folder are ignored.

At start-up the run prints which file each MATLAB function comes from, and stops with a clear message if one
is missing.

## Before the first run: inspect the parameters

```bash
python c3cn_problem.py --matlab-model-dir /path/to/model \
    --groups chloroplast_carbon_core,nitrogen_core,pr_core --classes KM --selection effective \
    --out c3cn_parameters.csv
```

This starts MATLAB, reads the model code and runs the probe (seconds, no A/Ci simulation). It then prints,
for each group and class, how many parameters there are in `all` and `effective` mode, and the D of your
selection. It also writes the full parameter table as a CSV, with the selected entries marked.

## Running

```bash
# short check (a few minutes, depending on the simulation time)
python hesbo.py --model c3cn --matlab-model-dir /path/to/model --d 5 --n-init 5 --max-evals 5 --out-dir test_c3cn

# on the cluster: edit the settings block of run_c3cn.slurm, then
sbatch run_c3cn.slurm rembo     # and hesbo, alebo, turbo, sobol
```

Each job starts its own MATLAB, so each running job uses one MATLAB license.

## Parameter selection

Selection = **groups × classes × mode**:
- `--c3cn-groups` (default `chloroplast_carbon_core,nitrogen_core,pr_core`, your previous run)
- `--c3cn-classes` (default `KM`)
- `--c3cn-selection` (default `effective`)

Everything comes from a parameter table built from the model itself:

| Column | How it is determined |
|---|---|
| name | The variable the entry is assigned to in `C3_CN_MB.m` (e.g. `KM11`, `KI2_ADP`, `Vm_T1`) |
| class | From the name: KE…, KM…, KI…, KA… (any case); anything else is OTHER (`MaxCoeff`). Vmax entries are VMAX |
| reaction | The Vmax index of the rate law the entry belongs to (see "K rows and reactions") |
| groups | The pathway groups of that reaction |
| effective | Measured in MATLAB: does the entry change the model equations? |
| static_reason | A reading of `C3_CN_MB.m`, kept as a cross-check: used, read but never used, overwritten by a constant, or shadowed |

**Classes:** KM, KI, KE, KA, OTHER and VMAX can be combined freely.

**Modes:**
- `all`: every positive entry of the chosen groups and classes, as before. Entries that have no effect on the model are included.
- `effective`: only entries that change the model equations.

### Effective parameters

`py_c3cn_probe_effective` does the following:
1. It multiplies each positive K and Vmax entry by 0.5 and by 2, one at a time.
2. It evaluates `C3_CN_MB` (dx/dt and A_net) at several probe states: the initial state, the same state at 80, 400 and 1400 ppm CO2, and 4 random rescalings of it (seeded).
3. An entry is effective if any output changes.

Using both 0.5 and 2 also catches Vmax values inside `min()`, e.g. `V16` in `min(V16, ATP_yield*J)`.

From reading `C3_CN_MB.m`:
- **K entries:** all 438 are read. 366 are used. 72 have no effect:
  - 58 are read but never used in a rate law (e.g. `KM8`, `KM101`–`KM103`, `KiT6_CIT_mit`, `KMf2_ADP`, `KE_NO3T_sink_cyt`);
  - 13 are overwritten by a constant after reading (e.g. `KE_DiT1_chl = 1`, `KM_GLU_sink = 300`, the `KMg15_*` entries);
  - `K(111,1)` is shadowed: rows 111 and 112 both assign `KM_TCAT_OAA_cyt`, and the second assignment wins.
- **Vmax entries:** 129 are defined and 116 are used.

The probe decides. The table shows both columns, and `c3cn_problem.py` prints any disagreement.

**Your previous default** (the three groups above, KM only) selects 104 entries. About 16 of them do not affect the model, so `effective` gives D ≈ 88; the probe gives the exact number.

### K rows and reactions (why your Vmax selection needed a fix)

Your catalog used the K row number as the Vmax index. That holds for rows 1–73. K rows 74 and 75 are empty, and from row 76 on the K rows are shifted by 1–2 against the Vmax list. For example:

| K row | Reaction | Correct Vmax | Vmax at the row number |
|---|---|---|---|
| 76 | cytosolic GAPDH (`KE_g41_cyt`) | 74 `Vmg41_cyt` | 76 `Vmg5_cyt` |
| 92 | PDC (`KMT1_PYR_mit`) | 90 `Vm_T1` | 92 `Vm_T3` |
| 113 | TCAT-CIT | 112 `Vm_TCAT_CIT` | 113 `Vm_TCAT_OG` |
| 115 | nitrate reductase | 114 `Vm_NR_cyt` | 115 `V_NiR_chl` |
| 134 | SHMT (`KM132_mtlTHF`) | 133 `V132` | 134 `VT_FOA` |

The full map is `ROW_TO_VMAX` in `c3cn_problem.py`. It was verified against the variable names in `C3_CN_MB.m`, and it is checked again at every start-up against 12 anchor rows. If the model files differ, the start-up stops rather than mapping wrongly.

### Pathway groups

The base groups are your catalog (the same K rows):
- **Carbon:** `cbc_core`, `cbc_transport`, `starch_core`, `pga_branch_core`
- **Photorespiration:** `pr_core`, `pr_sinks`, `pr_formate`
- **Cytosol:** `cytosolic_sucrose_core`, `cytosolic_sucrose_optional`, `cytosolic_glycolysis_core`
- **Mitochondria:** `tca_core`, `tca_transport`
- **Nitrogen:** `nitrogen_core`, `no3_sink`

Their Vmax entries are found through the reactions. Reactions with a Vmax but no K row are added:
- `Vm_TCAT_ATP` → `tca_transport`;
- the new group `light_energy`: `V18` (FD → NADPH), `ATP_yield`, `NADPH_yield`;
- `unassigned`: `V14`, `V15`, `V19`, `V20`, `V26`–`V30`, which the model reads but never uses.

The combined groups are also yours: `chloroplast_carbon_core`, `cbc_pr_core`, `carbon_extended`, `full_extended`, and so on. `full_all` is every base group.

### Other corrections relative to your manual tables

- `KiT6_OAA_mit` (K(98,10)) is an inhibition constant (KI); your type map had KA.
- The Python bridge built `k0` from the K entries only. With Vmax selected, theta had the wrong length. Now theta = [K entries; Vmax entries], in the same order as in MATLAB.

## Simulation and objective

- **Steady state.** Your procedure is unchanged, with your settings (`STEADY_STATE_OPTS` in `c3cn_problem.py`).
- **Target.** The curve at the true values, with `is_initial = True` as before.
- **Candidates.** Every candidate, from the initial design as well as the BO phase, is evaluated with `is_initial = False`, so the objective is the same in every phase. Before, the initial samples skipped the screening of the first CO2 point.
- **Context.** It stays in MATLAB; Python sends only theta for each evaluation.
- **Steady-state record.** The flags and times reached are saved for every evaluation.
- **Options (off by default, so results are unchanged):**
  - `--c3cn-time-limit S`: an evaluation that takes longer than S seconds is recorded as failed (χ² = inf). This protects long runs from one stuck solve, but it makes results depend on machine speed.
  - `--c3cn-jpattern`: gives ode15s the Jacobian sparsity pattern, so it needs fewer model calls per Jacobian. The results then differ only within the solver tolerances. Worth testing together with the steady-state revision.

## Output

Everything from the shared core (README.md), plus:
- `<run-id>_parameters.csv`: the full parameter table, with the selected entries and their boxes;
- `.npz`:
  - `k_samples`, `true_k`, `ref_k` hold theta, the selected parameter values;
  - `param_names` holds their names;
  - `sim_steady_flags`, `sim_t_reached` and `sim_fail_index` hold the steady-state record per evaluation.

The run id ends in `_c3cn`, e.g. `hesbo_d5_seed123_ps0_c3cn`.

## What was and was not checked

MATLAB is not available where this was written, so none of the MATLAB code or the model was run.
- **Checked:**
  - the Python files compile;
  - the parser, the K-row → reaction map (anchor rows) and the table / selection logic, against the model code with placeholder values: 438 K entries, the counts above, and the nitrogen and TCA Vmax entries landing on the right enzymes.
- **On the first run, please check:**
  - `python c3cn_problem.py …` runs;
  - the probe's effective counts are close to the static ones (366 K and 116 Vmax);
  - a short `--max-evals 5` run completes and writes `_parameters.csv`.
