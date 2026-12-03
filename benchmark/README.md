# HDBO benchmark for A/Ci parameter fitting

REMBO, HeSBO, ALEBO and TuRBO-1, each as close to its publication as possible, on one shared core
so that everything outside the method itself is identical. Sobol random search is included as the floor.

Each method has its own README with what stays as published, every deviation and why, and the tests run:
[README_rembo.md](README_rembo.md), [README_hesbo.md](README_hesbo.md),
[README_alebo.md](README_alebo.md), [README_turbo.md](README_turbo.md).

## Files

| File | Content |
|---|---|
| `aci_problem.py` | The A/Ci problem: Excel loading, ODE / steady-state simulator, synthetic target, parameter boxes, the z -> k map. Unchanged from your version except for two additions (see "Changes to shared files") |
| `hdbo_core.py` | Shared core used by every method: loop, budget, initial-design helper, GP target transform, training-set cap, refit schedule, saving / exact resume, CSV log, command line |
| `rembo.py` | REMBO (Wang et al., JAIR 2016) |
| `hesbo.py` | HeSBO (Nayebi, Munteanu & Poloczek, ICML 2019) |
| `alebo.py` | ALEBO (Letham et al., NeurIPS 2020), ported from Ax 0.3.7 |
| `turbo.py` | TuRBO-1 (Eriksson et al., NeurIPS 2019) |
| `sobol_search.py` | Sobol random search in the full box (benchmark floor) |
| `test_problems.py` | Branin / Hartmann6 hidden in D dimensions (known minimum 0) for checks |
| `run_hdbo.slurm` | One SLURM script for all methods, with the shared settings in one place |
| `c3cn_problem.py`, `run_c3cn.slurm`, `README_c3cn.md` | The C3-CN MATLAB model as a second problem (`--model c3cn`); the `py_c3cn_*.m` files in `matlab_bridge/` go into the model folder |

## Requirements

Python >= 3.10 with numpy, scipy, pandas, openpyxl, torch, gpytorch and botorch. Tested with Python
3.11, torch 2.14, GPyTorch 1.15.2, BoTorch 0.18.1, scipy 1.17 and numpy 2.4. Use the same BoTorch /
GPyTorch versions on the cluster (`pip install botorch==0.18.1 gpytorch==1.15.2`): the ALEBO port uses
BoTorch 0.18 APIs, and every checkpoint records the package versions it was made with.

## Quick start

```bash
# 1. check a method on a synthetic problem (minutes; minimum is 0)
python hesbo.py --test-problem branin --test-D 100 --d 4 --n-init 10 --max-evals 50 --seed 1

# 2. the A/Ci problem with the shared defaults (100 initial points + 10,000 evaluations)
python rembo.py --dataset-xlsx dataset.xlsx --d 10 --seed 246 --problem-seed 0 --out-dir runs/rembo

# 3. resume after a time limit, scancel or crash: the same command plus --resume
python rembo.py --dataset-xlsx dataset.xlsx --d 10 --seed 246 --problem-seed 0 --out-dir runs/rembo --resume

# 4. on the cluster: one script, the method as argument (array task -> d = 5, 10)
sbatch run_hdbo.slurm rembo
sbatch run_hdbo.slurm hesbo
sbatch run_hdbo.slurm alebo
sbatch run_hdbo.slurm turbo     # no embedding dimension: array task 0 only
sbatch run_hdbo.slurm sobol
```

`run_hdbo.slurm` always passes `--resume`, so resubmitting the same command continues a run.
Use several `SEED` values as replicates. Keep `PROBLEM_SEED` and the bound settings identical
for every method you compare.

## Shared settings (identical for every method)

| Setting | Value (flag) |
|---|---|
| Problem | Synthetic truth: the reference k (`ValueDay`) with whole pathways perturbed, by default every parameter whose name ends in CBC, RES or SUC multiplied by 1.5. The target A/Ci curve is simulated from this true k. Every active rate constant is searched on its own log box, one decade wide (`--bound-half-width 0.5`), built around the reference k, with the centre shifted by a random amount of at most 0.4 decades (`--bound-shift 0.4`), fixed by `--problem-seed`. The shift is restricted so the true k is always at least 0.1 decade inside (`--bound-margin 0.1`). Parameters with reference value 0 are held at exactly 0 (see "Perturbation and boxes") |
| Objective | chi^2 of the simulated A/Ci curve against the target (minimized) |
| Initial design | 100 scrambled-Sobol points in the method's own search space (`--n-init 100`) |
| Budget | `--n-init` + `--max-evals` evaluations (default 100 + 10,000). TuRBO's restart designs count against it. `--max-evals` has the same meaning as in your previous `rembo.py` |
| GP target | standardized log(chi^2 + 1e-6). Failed simulations (chi^2 = inf) get the worst finite value |
| New data | every new point is in the GP before the next proposal (the GP is rebuilt every iteration) |
| Hyperparameter re-optimization | on the first GP-based proposal, then every 5 GP-based proposals (`--refit-every 5`), plus forced refits where the method requires one (TuRBO restart, REMBO Algorithm 3). How each fit is started is part of the method's own fitting procedure (next table) |
| GP training set | all points up to 800; beyond that the 200 lowest-chi^2 points plus the 600 most recent (fewer if they overlap) (`--gp-max-points 800 --gp-keep-best 200`). TuRBO: within the current trust region's data |
| Acquisition optimizer effort | 10 local optimizations started from the best of 512 raw samples (`--acq-restarts 10 --acq-raw-samples 512`) wherever a continuous acquisition is optimized |
| EI variant | the three EI methods (REMBO, HeSBO, ALEBO) compute EI in log space (LogEI: same maximizer, no underflow) |
| Saving | the whole workspace every 20 evaluations (`--save-every 20`), on SIGTERM and on Python errors; exact resume with `--resume`; one CSV row per evaluation; the simulated A/Ci curve of every evaluation is stored |

How each method starts a hyperparameter fit (from its publication or reference code):

| Method | Fit | Start |
|---|---|---|
| REMBO | only the length scale l, maximum marginal likelihood on [L, U] | global 1-D search (41-point grid + Brent), the previous l also evaluated |
| HeSBO | L-BFGS-B, as GPy's `m.optimize()` | from the previous values (as GPy) and from the defaults; higher likelihood kept (robustness, see README_hesbo.md) |
| ALEBO | TNC MAP fit, then Laplace samples of the kernel metric | 10 random restarts (as Ax) plus one from the previous MAP |
| TuRBO-1 | 50 Adam steps, lr 0.1 (reference code) | fixed starting values every time (as the reference code) |

## What makes each method distinct (kept as published)

| | REMBO | HeSBO | ALEBO | TuRBO-1 |
|---|---|---|---|---|
| Search space | y in [-sqrt(d), sqrt(d)]^d | y in [-1, 1]^d | polytope {y : -1 <= B^+ y <= 1} | full box u in [0, 1]^D, trust region |
| Evaluated point z in [-1, 1]^D | clip(A y), A Gaussian D x d | z_i = s(i) y_h(i) (count sketch) | z = B^+ y, B columns on the unit sphere | z = 2u - 1 |
| Kernel | squared exponential, one length scale, on clip(A y) (k^D; `--kernel ky` on y) | Matern-5/2 ARD | Mahalanobis (full d x d metric), averaged over Laplace samples | Matern-5/2 ARD |
| Acquisition | EI (log), with Algorithm 3's length-scale control | EI (log) | EI (log) on the moment-matched posterior, SLSQP on the polytope | Thompson sampling on min(100 D, 5000) perturbed candidates |
| Extra state | [L, U], counter C | hash h, signs s | B, Laplace samples | trust-region length, success / failure counters, restarts |

## Perturbation and boxes

The question: if some pathways are shifted away from their reference values, can each optimizer find the shift?

1. **Reference k**: the `ValueDay` column (what one would know from the literature).
2. **True k**: the reference, with every parameter whose name (column `Parameter` of `rxnParams`)
   ends in one of `--perturb-pathways` (default `CBC,RES,SUC`) multiplied by `--perturb-factor`
   (default 1.5, i.e. +50 %). Optional extra log-normal noise: `--perturb-sigma` (default 0 = off),
   seeded by `--perturb-seed`. The target A/Ci curve is simulated from the true k.
3. **Boxes**: one decade wide (centre ÷ 3.16 to centre × 3.16), built around the **reference** k,
   so the box carries no information about the perturbation.
4. **Shift**: each box centre is moved by its own random amount, drawn once from `--problem-seed`
   (the same boxes for every method), so the answer is not at the box centre.

   The general rule: with d = log10(true k / reference k), the shift is drawn uniformly in
   [max(−0.4, d − 0.4), min(0.4, d + 0.4)] decades. This keeps the true k at least 0.1 decade
   inside its box:

   | Parameter | Shift range | Example box, reference = 1 |
   |---|---|---|
   | Unperturbed (d = 0) | ÷2.5 … ×2.5 (as before) | anywhere from 0.13 … 1.26 to 0.79 … 7.9 |
   | Perturbed ×1.5 (d = +0.18, true = 1.5) | ÷1.66 … ×2.5 | anywhere from 0.19 … 1.9 to 0.79 … 7.9 |

   A perturbation larger than about ×2.5 cannot be contained in a one-decade box with this margin.
   The run then stops with a message to increase `--bound-half-width`.
5. **Checks at start-up**:
   - every pathway tag matches at least one parameter;
   - the number of names equals the number of rate constants;
   - every true k lies inside its box by the margin;
   - the target curve is finite.
6. **Saved with every run**:
   - `ref_k` (reference), `true_k` (perturbed) and `perturbed_mask` in the `.npz`;
   - `param_names`;
   - the perturbation settings, in `run_info["problem"]["perturbation"]`.

   `--resume` refuses a checkpoint made with different settings. Recovery can be scored as
   `best_k / ref_k` (target ≈ 1.5 on perturbed parameters, ≈ 1 elsewhere) or `best_k / true_k` (target 1).

No perturbation: `--perturb-factor 1 --perturb-sigma 0` gives exactly the earlier problem, with the
same boxes for the same `--problem-seed`. The toy dataset in `_test_data` has no `Parameter` column,
so use it with `--perturb-factor 1`.

## Bounds

All methods search the same boxes, and every evaluated k lies inside [lb, ub]. Each method only
proposes points z in [-1, 1]^D (the core rejects anything else), and `aci_problem` maps z = -1 / +1
to ln lb / ln ub and clips k to the exact bounds. How each method stays inside:
- REMBO clips A y to the box, as published.
- HeSBO never leaves the box: |s(i) y_h(i)| <= 1.
- ALEBO constrains y to the polytope.
- TuRBO's trust region is clipped to the unit cube.

One consequence of REMBO's published design: 68-85% of the coordinates of clip(A y) sit on a face of
the box for d = 5-10, so most k in REMBO's evaluations are at lb or ub.

## Output files (all methods)

| File | Content |
|---|---|
| `<run-id>_latest.pkl` | whole workspace; rewritten every 20 evaluations, on SIGTERM and on errors; `--resume` continues from it |
| `<run-id>_final.pkl` / `.npz` | the workspace at the end / its plain arrays (numpy only) |
| `<run-id>_history.csv` | `eval, phase, chi2, best_chi2_so_far, rmse, opt_seconds, sim_seconds, hyper_refit, info` |

Common `.npz` keys:
- Evaluations: `z_samples`, `x_samples` (the method's GP inputs), `k_samples`, `chi2`, `best_chi2_so_far`, `phase`.
- Fit quality: `anet_curves`, `rmse`, `wrmse`.
- Timing and refits: `opt_seconds`, `eval_seconds`, `hyper_refit`.
- Best point: `best_index`, `best_chi2`, `best_z`, `best_k`.
- Problem: `param_bounds`, `active_mask`, `true_k`, `co2_range`, `targetACi`, `sigma_array`.

Method-specific arrays start with `map_` (e.g. `map_A` for REMBO, `map_h` / `map_sign` for HeSBO, `map_B` for ALEBO, `map_tr_length` for TuRBO). Load a workspace with
`from hdbo_core import load_workspace; ws = load_workspace("..._final.pkl")` (the method file,
`hdbo_core.py` and `aci_problem.py` must be importable). `ws` has `optimizer`, `problem`, `run_info`,
`rng`, `environment` and `results`.

## Run time

The times below are optimizer time only; simulation time comes on top. They were measured with one
torch thread on a 2-core machine shared with other jobs, so treat them as upper bounds. More CPUs per
task (`--cpus-per-task`) speed up the linear algebra.

| Method | Measured | Rough optimizer time for 10,000 evaluations |
|---|---|---|
| REMBO | Its fit is a 1-D length-scale search, the cheapest fit of the four. It was not timed at 800 points | not measured; expected to be the lowest of the four |
| HeSBO | One refit (two starts) takes about 10-15 s at 800 points, d = 10. That is about 2-3 s per evaluation, plus the acquisition | roughly 0.5-1 day |
| TuRBO-1 | About 4-7 s per proposal at D = 100-200 (Thompson sampling on 5,000 candidates, fit every 5) | about 10-20 h |
| ALEBO | One refit takes about 30 s at 100 points and 6-11 min at 800 points (11 TNC fits); the acquisition takes 5-7 s | about 9-15 days with the default settings |

ALEBO is the bottleneck. Its paper ran at most 200 evaluations, so 10,000 is far outside what it was
designed for. There are three ways to make it affordable:
- Run it with a smaller budget.
- Use `--fit-restarts 2 --fit-maxfun 200`: about 10x cheaper fits (roughly 1-1.5 days), reported as deviations.
- Raise `--refit-every` for all methods.

Before submitting long jobs, run each method for about 50 evaluations on the real model and compare
`opt_seconds` with `sim_seconds` in the history CSV.

## Changes to shared files

`aci_problem.py` is your file with these additions:
- Pathway perturbation (`perturb_parameters`). The target is simulated from the true k; the boxes are built around the reference k with the general shift rule (`make_param_bounds`). The `Parameter` names are read from `rxnParams`. See "Perturbation and boxes".
- `ACiProblem.evaluate(z)` returns the chi^2 and the simulated curve, so every curve is stored without re-simulating. `__call__` and `chi_square` are unchanged.
- `z_to_k` / `z_to_k_many` clip k to the exact `param_bounds`: at z = +-1, exp(centre +- half_width) could otherwise exceed lb or ub by one rounding unit.

The simulator (`compute_rates`, `ode_and_anet`, `simulate_ACi_curve`) is unchanged.

`run_hdbo.slurm` replaces `run_rembo.slurm`: same environment lines and SIGTERM handling, the method as argument, the shared settings written out once.
