# HDBO benchmark for kinetic parameter estimation: analysis

Analysis code for the benchmark of high-dimensional Bayesian optimization (HDBO) methods for estimating kinetic
parameters of photosynthesis models from A/Ci curves. Compared methods: REMBO, HeSBO and ALEBO with embedding
dimension d = 5 and d = 10 (REMBO-5, REMBO-10, HeSBO-5, ...), and TuRBO-1 with LogEI (TuRBO).

Models:

| Key       | Name                                   | Estimated parameters                                    |
|-----------|----------------------------------------|---------------------------------------------------------|
| `MA`      | Mass Action Model                      | 101 rate constants                                      |
| `MA_Pert` | Mass Action Model with perturbation    | 68 rate constants of CBC, RES and SUC, all × 1.5        |
| `C3`      | Michaelis–Menten Model                 | K_m of the CBC, sucrose, photorespiration and starch    |

Benchmark setup: synthetic, noise-free A/Ci curves at 12 CO2 levels; σ = max(1, 0.1 |A|); 5 optimizer seeds;
100 Sobol points (initial design) + 1,000 optimizer evaluations per run. The near-optimal sets of a run are the
50 lowest-χ² evaluations after the initial design.

## Files

| File                  | Content                                                                                   |
|-----------------------|-------------------------------------------------------------------------------------------|
| `config.py`           | Folders of the runs, seeds, methods, file names, analysis settings, output folders        |
| `run_analysis.py`     | Runs the whole analysis: every figure and table                                           |
| `data_loading.py`     | Reads the run files (`.npz`, or `.pkl` without the benchmark code)                        |
| `common.py`           | Names, colours and order of methods and models; run table; saving figures and tables     |
| `parameter_groups.py` | Classification of every parameter into Recovered, Precise but biased, Broad, Multimodal; pathways |
| `convergence.py`      | Best χ² against evaluations and compute time; compute time per run                        |
| `fit_quality.py`      | χ², reduced χ², P value and RMSE of the near-optimal sets; acceptable fits                |
| `aci_curves.py`       | A/Ci curves of the near-optimal sets against the target; target curves before / after the perturbation |
| `group_overview.py`   | Illustration of the four groups and the number of parameters per group                    |
| `group_heatmap.py`    | Group of every parameter in every run (heat map), all pathways or selected ones; group shares |
| `perturbation.py`     | Groups before and after the perturbation; shift of the estimates (right / no clear / wrong) |
| `correlation.py`      | Spearman correlation between true values and near-optimal sets, with chance level         |

## How to run

1. Set the run folders in `config.py` (`RUN_DIRS`, and `C3_PARAMETER_TABLE` if the Michaelis–Menten parameter
   table is not inside `RUN_DIRS["C3"]`).
2. Run

   ```
   python run_analysis.py
   ```

Figures are written to `figures/` (PDF and PNG, 300 dpi), tables to `tables/` (CSV). Every step in
`run_analysis.py` can also be run on its own after the loading step, e.g. in a notebook:

```python
import config
from data_loading import load_all
from common import load_runs
from aci_curves import plot_aci_curves

METHOD_DATA, all_results = load_all(config.run_files(), top_n=config.TOP_N, first_n=config.FIRST_N)
runs = load_runs(METHOD_DATA, models=["MA", "MA_Pert", "C3"])
plot_aci_curves(runs, METHOD_DATA)
```

Requirements: Python 3.9+, numpy, pandas, scipy, matplotlib.

## Output

### Figures (`figures/`)

| Figure                                         | Content                                                         |
|------------------------------------------------|-----------------------------------------------------------------|
| `convergence_cost`                             | Best χ² vs evaluations and vs compute time; compute time per run |
| `aci_curves_MA`, `aci_curves_MA_Pert`, `aci_curves_C3` | Target A/Ci curve, range of the 50 best curves (all runs pooled), best curve |
| `target_aci_curves`                            | Target A/Ci curves of the Mass Action Model before and after the perturbation |
| `group_overview`                               | Illustration of the four groups; parameters per group and method |
| `group_heatmap_MA-C3_b`                        | Group of every parameter and run, all pathways                  |
| `group_heatmap_MA-C3_calvin_benson_cycle_b_vertical` | The same for the Calvin-Benson cycle only                  |
| `group_heatmap_MA-MA_Pert_b`                   | Perturbed parameters before and after the perturbation          |
| `perturbation_shift`                           | Right / no clear / wrong shift of the 68 perturbed parameters, within / outside 10 % of the new value |
| `shift_by_group_before`, `shift_by_group_after` | Shift per group (2 × 2 panels), group before / after the perturbation |

### Tables (`tables/`)

| Table                                          | Content                                                         |
|------------------------------------------------|-----------------------------------------------------------------|
| `convergence_evaluations`, `convergence_time`  | Curves of `convergence_cost` (geometric mean and band)          |
| `compute_time_runs`, `compute_time_summary`    | Optimizer, simulation and total time (h) per run; mean and SD per method |
| `fit_runs`, `fit_summary`                      | χ², reduced χ², RMSE, P value: per run; mean over the runs and range (the numbers in the A/Ci panels) |
| `acceptable_fits`                              | Acceptable χ² and RMSE among the 50 best sets: mean, SD and total over the runs |
| `aci_curves`                                   | Curves of the A/Ci figures: pooled range and best overall, and per run |
| `target_aci_curves`                            | Target curves before and after the perturbation                 |
| `parameter_groups_<mass_action/michaelis_menten>_per_parameter` | Measures and group of every parameter and run  |
| `parameter_groups_<...>_group_counts`, `_subgroup_counts`, `_settings` | Counts per run; thresholds used         |
| `group_overview_counts`                        | Parameters per group and method, mean and SD                    |
| `group_heatmap_<...>`                          | Group of every parameter and run (one table per heat map)       |
| `group_shares_per_method`, `group_shares_summary` | Share of Recovered, Poorly constrained and Precise but biased parameters |
| `perturbation_groups`                          | Perturbed parameters per group, before (A) and after (B) the perturbation |
| `perturbation_shift`                           | Right / no clear / wrong shift, each within / outside 10 %; accurately recovered (all within 10 %); chance levels |
| `shift_by_group_before`, `shift_by_group_after` | Shift per group                                                |
| `spearman_runs`, `spearman_summary`, `spearman_ranges` | Spearman ρ per run; per method with chance level and excess; ranges over the methods |

## Definitions

- **χ² acceptance:** χ² ≤ χ²₀.₉₅(ν), with ν = 12 − d (14.07 for d = 5, 5.99 for d = 10). This is not defined
  for TuRBO.
- **RMSE acceptance:** RMSE ≤ σ̄ = √mean(σ_j²) of the target (all methods).
- **Groups:** these are based on the central 80 % interval (10th–90th percentile) of log10(k / k_true) over the
  50 best sets. Narrow means a width of at most 0.5 × the box width.
  - Recovered: narrow, and the true value is inside the interval.
  - Precise but biased: narrow, and the true value is outside the interval.
  - Broad: not narrow.
  - Multimodal: two or more density peaks.
- **Shift:** the median of the 50 best sets is compared before (`MA`) and after (`MA_Pert`) the perturbation,
  with runs paired by seed.
  - Right shift if after / before ≥ 1.1; wrong shift if ≤ 1 / 1.1; no clear shift otherwise
    (`SHIFT_THRESHOLD` in `config.py`).
  - Within 10 %: 0.9 ≤ k / k_true,new ≤ 1.1.
  - Chance of a right shift is about 46 %; chance of being within 10 % is about 8.7 % (one-decade boxes). Both
    are given in `perturbation_shift.csv`.
- **Spearman ρ** is computed between the true values and each of the 50 best sets, over the estimated
  parameters.
  - The chance level uses single random points drawn log-uniformly from the search boxes.
  - Excess = ρ − chance.
- **Summary statistics:** mean ± SD over the 5 runs, unless stated otherwise.
