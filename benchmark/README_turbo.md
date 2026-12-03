# TuRBO-1

Eriksson, Pearce, Gardner, Turner & Poloczek, "Scalable Global Optimization via Local Bayesian Optimization", NeurIPS 2019 (arXiv:1910.01739).

**Quick start**

```bash
# test problem: Branin hidden in D = 100 (small design, a few minutes)
python turbo.py --test-problem branin --test-D 100 --n-init 10 --max-evals 50 --seed 1

# A/Ci problem with the shared defaults (100-point design + 10,000 evaluations)
python turbo.py --dataset-xlsx dataset.xlsx --seed 123 --problem-seed 0

# resume after a time limit, scancel or crash: the same command plus --resume
# (--max-evals may be raised; every other setting must match the checkpoint)
python turbo.py --dataset-xlsx dataset.xlsx --seed 123 --problem-seed 0 --resume
```

The core sets the number of torch threads from `SLURM_CPUS_PER_TASK` (1 if unset). The Thompson-sampling step is dominated by dense linear algebra (a 5000 x 5000 kernel matrix and its Cholesky factor), so more CPUs per task make TuRBO-1 faster (see Verification).

## What stays as in the publication

Paper = arXiv v4 (Section 2, Appendices C and D). Reference code = github.com/uber-research/TuRBO (`turbo/turbo_1.py`, `turbo/gp.py`, `turbo/utils.py`), read only to check defaults. Where they differ, the paper is followed unless it is silent.

| Component | Publication / reference code | This code | Source |
|---|---|---|---|
| Search space | Full D-dimensional box rescaled to the unit cube, no embedding | u in [0, 1]^D, evaluated at z = 2u - 1 in [-1, 1]^D | App. C; `utils.py` (`to_unit_cube`) |
| Surrogate | GP with Matern-5/2 ARD kernel, constant mean, Gaussian noise | Same (GPyTorch `MaternKernel(nu=2.5)` with ARD in a `ScaleKernel`, `ConstantMean`, `GaussianLikelihood`), no priors | App. C; `gp.py` |
| Hyperparameter bounds | Lengthscale [0.005, 2.0], signal variance [0.05, 20.0], noise variance [0.005, 0.1]. The reference code uses noise [5e-4, 0.2] | Paper's intervals | App. C; `gp.py` (`train_gp`) |
| Hyperparameter fit | Paper: maximize the log marginal likelihood (optimizer not stated). Reference code: 50 Adam steps, lr 0.1, from fixed starting values (signal variance 1.0, lengthscales 0.5, noise 0.005, mean 0) at every fit | 50 Adam steps, lr 0.1, from the same starting values at every fit. Noise starts at 0.01 (see Deviations) | App. C; `gp.py`, `turbo_1.py` (`n_training_steps=50`, `hypers={}`) |
| Data used by the GP | Only the current trust region's observations. A restart discards them | Same (plus the shared cap, see below) | Sec. 2; `turbo_1.py` (`_restart`, `_X`, `_fX`) |
| Trust region (TR) shape | Hyperrectangle centred at x*, side L_i = lambda_i L / (prod_j lambda_j)^(1/d), intersected with the domain | Same, clipped to [0, 1]^D | Sec. 2; `turbo_1.py` (`_create_candidates`) |
| TR centre x* | Noise-free case: the best observation. Reference code: the best point of the current TR's data | Point with the lowest raw chi^2 among the current TR's evaluations (never a failed one if any finite value exists) | Sec. 2; `turbo_1.py` |
| L_init, L_min, L_max | 0.8, 2^-7, 1.6 | Same | App. D; `turbo_1.py` |
| Success / failure | Paper: a success is a candidate that "improves upon x*" (no tolerance given). Reference code: f_new < f* - 1e-3 abs(f*), with f* the best value of the current TR | Reference-code rule, on the raw chi^2 values of the current TR. A failed simulation (inf) is a failure | Sec. 2; `turbo_1.py` (`_adjust_length`) |
| Expand | After tau_succ = 3 consecutive successes: L <- min(L_max, 2L) | Same | Sec. 2, App. D |
| Shrink | After tau_fail consecutive failures: L <- L/2. tau_fail = ceil(d/q) in the paper; ceil(max(4/q, d/q)) in the reference code (the two agree for d >= 4) | tau_fail = ceil(D/q) = D (q = 1) | Sec. 2, App. D; `turbo_1.py` |
| Batch size | q is a user setting | q = 1 (one evaluation per iteration) | Sec. 2 |
| Restart | When L < L_min: discard the TR and start a new one with L_init. Reference code: a new n_init-point design is evaluated, charged to the budget, the GP is fit from the starting values, and the global history is kept | Same, with a Sobol design (see Deviations). Every restart forces a hyperparameter refit | Sec. 2; `turbo_1.py` (`optimize`) |
| Candidate set | min(100 d, 5000) scrambled-Sobol points in the TR. Each coordinate takes the Sobol value with probability min(1, 20/d), otherwise the centre's value. A candidate with no perturbed coordinate gets one | Same | App. D; `turbo_1.py` |
| Acquisition | Thompson sampling: draw "a realization of the posterior function" over the candidates and pick its minimizer | One exact joint draw of the latent f over all candidates (Cholesky), then argmin. The reference code draws f plus noise (see Deviations) | Sec. 2; `turbo_1.py` (`_select_candidates`) |
| Budget | Restart designs count against `max_evals` | Same | `turbo_1.py` |

## Shared benchmark settings

| Setting | Value | TuRBO-1 publication |
|---|---|---|
| Initial design | 100 scrambled-Sobol points in the method's own search space (`--n-init 100`) | Latin hypercube. The size varies by experiment: 20 (synthetic functions), 50 (12-D cosmology, 12-D lunar landing), 100 (14-D robot pushing), 200 (60-D rover, 200-D Ackley). Reference-code docstring: "2*dim is recommended". Each restart uses a new design of the same size |
| Budget | `--n-init` + `--max-evals` evaluations (default 100 + 10,000); TuRBO's restart designs count against it | Same: restart designs are charged to `max_evals` |
| GP target | standardized log(chi^2 + 1e-6); failed simulations (chi^2 = inf) get the worst finite value | Raw function values, standardized (App. C). Reference code: (y - median) / sd over the TR's data. Failed evaluations are not handled |
| New data | every new point is in the GP before the next proposal (GP rebuilt every iteration) | Same: the GP is rebuilt from the TR's data before every batch |
| Hyperparameter re-optimization | on the first GP-based proposal, then every 5 GP-based proposals (`--refit-every 5`); plus forced refits where the method requires one (TuRBO restart, REMBO Algorithm 3). How each fit is started is part of the method's own fitting procedure and follows its publication / reference code (see the method's rows) | Before every proposal (App. C). Reference code: 50 Adam steps from the fixed starting values each time (no warm start) |
| GP training set | all points up to 800; beyond that the 200 lowest-chi^2 points plus the 600 most recent (fewer if they overlap) (`--gp-max-points 800 --gp-keep-best 200`); TuRBO: applied within the current trust region's data | All points of the current TR, with no cap. The reference code switches from Cholesky to conjugate gradients above 2000 training points |
| Acquisition optimizer effort | 10 local optimizations started from the best of 512 raw samples (`--acq-restarts 10 --acq-raw-samples 512`) wherever a continuous acquisition is optimized | Not used. Thompson sampling takes the best of min(100 D, 5000) candidates. This setting only applies to `--acqf ei` |
| Saving | whole workspace every 20 evaluations (`--save-every 20`), on SIGTERM and on Python errors; exact resume with `--resume`; per-evaluation CSV; the A/Ci curve of every evaluation is stored | None. The reference code keeps its history (`X`, `fX`) in memory |

**How a refit is started.** The refit schedule and the training set are the shared ones. How each fit is started belongs to the method's fitting procedure: by default (`--gp-fit adam`) every refit runs the reference code's 50 Adam steps from its fixed starting values. The reasons and measurements are under Deviations and Verification. `--gp-fit lbfgs` gives a warm-started L-BFGS-B fit instead.

**Bounds.** Every point TuRBO-1 evaluates satisfies u in [0, 1]^D:

* Thompson-sampling candidates are built inside the trust region, which is clipped to the unit cube.
* `--acqf ei` is optimized inside the same clipped box.

The point is then evaluated at z = 2u - 1 in [-1, 1]^D. `aci_problem` maps z to ln k in [ln lb, ln ub] for every active k. Fixed-zero k are not part of D and stay exactly 0.

## Deviations from the publication

| What | Publication / reference code | This code | Why | Expected effect |
|---|---|---|---|---|
| Initial and restart designs | Latin hypercube; 20-200 points depending on the experiment (reference code recommends 2D) | 100 scrambled-Sobol points. The first TR uses the shared initial design (Sobol seed = `--seed`). Restart r uses a Sobol seed derived from (`--seed`, r), so it is reproducible | Shared setting | Both are space-filling designs. A restart costs 100 evaluations, fewer than 2D when D > 50 |
| GP target | Raw values, standardized (reference: median-centred) | Standardized log(chi^2 + 1e-6); inf is replaced by the worst finite value | Shared setting | chi^2 spans orders of magnitude, and the log makes it easier to model. The TR centre and the success test still use raw chi^2, as in the reference code, so the TR logic is unchanged |
| Failed simulations | Not handled (an inf would break the standardization) | Worst finite target in the GP. Counted as a failure by the TR counter. Never the centre while a finite value exists | Robustness | None when no simulation fails |
| Refit schedule | Hyperparameters refit before every proposal | Refit on the first GP-based proposal of each TR (forced after a restart), then every 5 GP-based proposals. The GP is still conditioned on all TR data before every proposal | Shared setting; cost (a fit takes about 5 s at n = 800) | The ARD lengthscales, and with them the TR's aspect ratio, can lag up to 4 proposals behind the data. Minor |
| Starting point of a refit | Reference: fixed starting values at every fit | Same as the reference. `--gp-fit lbfgs` gives a warm-started L-BFGS-B variant | The paper does not state the optimizer, so the reference code is followed. Two failures of the alternative were seen. (1) With warm starts, lengthscales that reached an interval bound stayed there, because the sigmoid parameterization has almost no gradient at the bounds: on Branin D = 100, one effective coordinate was stuck at 2.0 and the other at 0.005. (2) On a spread-out design in D = 100, the likelihood is nearly flat at lengthscale 0.5, and L-BFGS-B stopped at the starting values; Adam's steps do not depend on the gradient's scale, so it moved | The ARD fit identifies the relevant coordinates (Verification). A fit is less converged than an L-BFGS-B fit, as in the reference code |
| Noise-variance starting value | 0.005 (reference code) | 0.01 | 0.005 is the paper's lower noise bound. There, GPyTorch's interval parameterization has raw value -inf and zero gradient | Negligible, because the fit moves it |
| Thompson-sampling draw | Paper: a realization of the posterior function f. Reference code: y = f + noise, via GPyTorch's automatic method: Cholesky up to 2000 candidates, Lanczos root of rank <= 100 above | Exact Cholesky draw of the latent f (`--ts-sampler lanczos` gives the reference code's route, still on f) | Follows the paper. The Lanczos route was not clearly faster here (1.2-1.6x at n = 100, 0.9-1.0x at n = 800). Its draws carried about 52 % of the posterior variance and concentrated on the posterior-mean minimizer (Verification) | Exploration as the paper intends. Costs about 3-6 s per proposal on one thread at 5000 candidates |
| Candidate with no perturbed coordinate | Reference code: one coordinate chosen from the first D - 1 (`randint(0, dim - 1)`, so the last coordinate is never chosen) | Chosen from all D coordinates | Off-by-one in the reference code | Negligible |
| Random numbers | numpy RNG, unseeded Sobol engine | Candidate Sobol seeds, masks and draws all come from the global torch RNG, which is saved for exact resume | Exact resume | None |
| TR data cap | All TR points | The shared cap (800 = 200 best + 600 most recent) inside the TR | Shared setting | Only matters in long TRs. With tau_fail = D, a TR needs at least 7 D proposals to collapse (7 halvings from 0.8 to below 2^-7). So for D >= 100 the cap applies late in each TR. The TR's best point (the centre) is always kept |
| `--acqf ei` (option) | Not in the paper (BoTorch-tutorial variant) | Analytic log-EI for minimization, maximized in the TR box with the shared optimizer effort | Comparison only; off by default | n/a |

## Method-specific options

| Flag | Default | Meaning |
|---|---|---|
| `--acqf {ts,ei}` | `ts` | `ts`: Thompson sampling on the candidate set (TuRBO-1 as published). `ei`: analytic log-EI (minimization, best_f = lowest standardized target in the TR) maximized in the TR box with the shared `--acq-restarts / --acq-raw-samples` (BoTorch-tutorial variant) |
| `--ts-sampler {cholesky,lanczos}` | `cholesky` | How the joint posterior draw of f is computed. `cholesky`: exact for any number of candidates. `lanczos`: the reference code's route, exact up to 2000 candidates and GPyTorch's Lanczos root (rank <= 100) above |
| `--gp-fit {adam,lbfgs}` | `adam` | `adam`: 50 Adam steps (lr 0.1) from the fixed starting values at every fit (reference code). `lbfgs`: BoTorch `fit_gpytorch_mll` (L-BFGS-B), warm-started from the previous values; fresh after a restart |
| `--length-init` | 0.8 | Initial TR base side length L_init |
| `--length-min` | 2^-7 = 0.0078125 | Restart when L falls below this |
| `--length-max` | 1.6 | Maximum base side length |
| `--success-tol` | 3 | tau_succ (the BoTorch tutorial uses 10) |
| `--failure-tol` | ceil(D) | tau_fail (paper: ceil(D/q), q = 1) |
| `--n-cand` | min(100 D, 5000) | Thompson-sampling candidates. Fewer is faster but departs from the paper |

Run id: `turbo1_<acqf>[_lanczos][_lbfgs]_seed<seed>_ps<problem-seed>`, plus `_<test-problem><D>` on a test problem. Examples: `turbo1_ts_seed123_ps0`, `turbo1_ts_seed1_ps0_branin100`. The suffixes appear only for non-default `--ts-sampler` / `--gp-fit`.

## Output files

| File | Content |
|---|---|
| `<run-id>_latest.pkl` | Whole workspace, rewritten every `--save-every` evaluations, on SIGTERM and on errors. `--resume` continues from it |
| `<run-id>_final.pkl` | Whole workspace at the end of the run |
| `<run-id>_final.npz` | Plain numpy arrays (= `ws["results"]`) |
| `<run-id>_history.csv` | One row per evaluation |
| `<run-id>_eval_NNNNN.pkl` / `.npz` | Optional snapshots with `--milestone-every N` |

**Workspace pickle keys**

* `optimizer`: the complete `TuRBO1` object, including data, hyperparameters and TR state (`length`, `succ_count`, `fail_count`, `n_restarts`, `tr_start`).
* `problem`: the complete problem object.
* `run_info`: run id, method, arguments, problem settings.
* `rng`: torch and numpy RNG states.
* `environment`: package versions, host, SLURM ids.
* `results`: the same arrays as the `.npz`.

**`_final.npz` keys**

| Key | Content |
|---|---|
| `method` | `"turbo1"` |
| `z_samples` (n, D) | Evaluated points in [-1, 1]^D |
| `x_samples` (n, D) | The same points as u in [0, 1]^D (x = (z + 1) / 2) |
| `chi2`, `best_chi2_so_far` | chi^2 of each evaluation, and the running best over all evaluations |
| `phase` | `init`, `bo` or `restart` (a restart-design point) |
| `opt_seconds`, `eval_seconds` | Optimizer time and simulation time per evaluation |
| `hyper_refit` | True where the hyperparameters were refit |
| `best_index`, `best_chi2`, `best_z` | The best evaluation |
| `map_tr_starts` | 0-based index of the first evaluation of every trust region |
| `map_tr_length` | Base side length L used for each evaluation (NaN for design points) |

The A/Ci problem adds these keys:

* `k_samples` (n, n_parameters), `best_k`
* `param_bounds`, `active_mask`, `true_k`
* `co2_range`, `targetACi`, `sigma_array`
* `anet_curves` (n, 12), `rmse`, `wrmse`

Test problems also have `k_samples` / `best_k` (equal to z), `param_bounds` and `active_mask`.

`_history.csv` columns: `eval, phase, chi2, best_chi2_so_far, rmse, opt_seconds, sim_seconds, hyper_refit, info`. `info` holds the TR state before the proposal (L, TR number, success and failure counters) or the restart-design position.

Loading:

```python
from hdbo_core import load_workspace          # turbo.py, hdbo_core.py, aci_problem.py must be importable
ws = load_workspace("turbo1_ts_seed123_ps0_final.pkl")
opt, res = ws["optimizer"], ws["results"]
res["best_chi2"], res["best_k"], opt.hypers["lengthscale"], opt.length

import numpy as np                            # or, without the code:
r = np.load("turbo1_ts_seed123_ps0_final.npz")
```

## Changes relative to your previous turbo.py

* **Acquisition, sign bug.** The previous code used `qLogExpectedImprovement(gp, best_f=y_norm.min())` with BoTorch's default maximization. It therefore rewarded points predicted to lie above the lowest chi^2, i.e. it pushed toward larger chi^2. It also used EI where the paper uses Thompson sampling. Now: Thompson sampling that takes the argmin of a posterior draw over min(100 D, 5000) candidates. The minimization direction is checked on Branin and Hartmann6. EI remains only as `--acqf ei` (LogEI with `maximize=False`, best_f = minimum).
* **TR shape.** It was an isotropic cube of side L around the centre. Now each side is weighted by the ARD lengthscales, L_i = lambda_i L / (prod lambda_j)^(1/D).
* **TR constants.** tau_fail was 10, L_min 1e-3 and L_max 1.0. Now tau_fail = ceil(D), L_min = 2^-7 and L_max = 1.6 (paper). The previous L was also floored at L_min, so it never went below it.
* **Success test.** Any strict improvement of the global best counted as a success. Now a success is an improvement of the current TR's best by more than 1e-3 abs(best), on raw chi^2.
* **Initial design.** It was i.i.d. uniform (`torch.rand`). Now the shared scrambled-Sobol design (100 points, seeded).
* **Restart.** When L reached L_min, the old code set a random centre and L = 0.8 but kept all data. After the next evaluation the centre was reset to the global best, so the restart changed one proposal and had no lasting effect. Now a real restart: a new TR with a fresh 100-point Sobol design charged to the budget, a GP on the new TR's data only, and hyperparameters fit from the starting values.
* **GP refit.** The whole GP was rebuilt only every 5 iterations, so 4 of 5 proposals used a model without the latest points. Meanwhile `y_samples_normalized` was re-standardized every iteration, so the model's targets and `best_f` were on different scales. Now the GP is conditioned on all TR data before every proposal, and hyperparameters are refit on the shared schedule.
* **Training window.** It was the last 800 points of the whole history, which could drop the best points. Now the shared cap (200 best + 600 most recent) applied within the current TR.
* **GP model.** `SingleTaskGP` defaults (in current BoTorch: RBF ARD kernel with a dimension-scaled log-normal lengthscale prior, log-normal noise prior, Standardize) replaced the paper's GP. Now: Matern-5/2 ARD, constant mean, the paper's hyperparameter intervals, and the reference code's fit.
* **inf values.** A failed simulation put inf into the targets. Their mean and sd became inf/NaN, which broke the GP. Now the shared log transform with worst-finite substitution applies, and inf counts as a TR failure.
* **Reported best.** `optimize()` and the saved `best_*_main` looked only at the BO iterations and ignored the initial design. Now `best_chi2` / `best_index` / `best_k` cover all evaluations, and `best_chi2_so_far` is stored per evaluation.
* **Global `target_ctx`.** `save_turbo_workspace` read a global `target_ctx` that exists only when the file runs as a script (NameError otherwise). Now saving lives in `hdbo_core` and takes the targets from the problem object.
* **`dof_dim = 10`.** This hack for reduced chi^2 (12 - 10 = 2 degrees of freedom, "to compare with d = 10 REMBO/HeSBO") is removed. Every method minimizes the same chi^2 from `aci_problem`, and RMSE / WRMSE are stored.
* **Saving and resume.** There was no resume, RNG states were not saved, arrays were stored as float32, and all RuntimeWarnings were silenced. Now the shared core provides atomic saves, exact resume and float64 storage.

## Verification

All runs used problem seed 0, one torch thread, and 2 CPU cores shared with three other jobs. Times are therefore indicative.

**1. Direction and correctness: Branin hidden in D = 100.** Settings: `--n-init 10 --max-evals 50` (60 evaluations), `sobol_search.py` at the same budget. TuRBO's initial design is the same 10 Sobol points. "median prop." is the median chi^2 of the 50 points after the design (min 0).

| seed | best in design | TuRBO-1 best (median prop.) | Sobol best (median prop.) | `--acqf ei` best | `--gp-fit lbfgs` best |
|---|---|---|---|---|---|
| 1 | 1.650 | **0.175** (0.57) | 1.650 (43.2) | 0.00095 | 0.143 |
| 2 | 0.315 | **0.054** (0.16) | 0.315 (30.1) | 0.0020 | 0.243 |
| 3 | 4.978 | 0.189 (1.52) | **0.082** (40.1) | 1.18 | 0.155 |
| 4 | 0.653 | **0.018** (0.16) | 0.530 (38.8) | - | - |
| 5 | 3.763 | **1.187** (3.76) | 3.763 (37.5) | - | - |
| median | | **0.175** | 0.530 | | |

* TuRBO-1 beat Sobol on 4 of 5 seeds. The geometric mean of the ratio (Sobol best / TuRBO best) is 4.7.
* The direction is unambiguous: the median TuRBO proposal has chi^2 of 0.16-3.8, against 30-43 for Sobol points.
* With 50 proposals and tau_fail = 100, the TR never shrinks (L = 0.8 throughout), so these runs exercise the published algorithm's early phase only.
* In seeds 1-3, 30-31 of the 50 proposals changed neither of the two effective coordinates. Each candidate perturbs about 20 of 100 coordinates, so 64 % of candidates leave both effective coordinates at the centre's values. This is inherent to the paper's candidate scheme on a function with 2 effective dimensions.
* The final ARD fits ranked the two effective coordinates among the 4 shortest lengthscales in all 3 inspected seeds.
* With `--gp-fit lbfgs` (warm start), one effective coordinate ended at the upper bound 2.0 in all 3 seeds.

**Hartmann6 hidden in D = 100** (same budget, value = f - f*, max 3.32):

| seed | TuRBO-1 | Sobol |
|---|---|---|
| 1 | **1.17** | 1.72 |
| 2 | 2.20 | **1.58** |
| 3 | **0.92** | 1.30 |

The median proposal was 1.3-2.9 for TuRBO against 3.2 for Sobol.

**2. Bounds (toy A/Ci).** Run: `--dataset-xlsx _test_data/toy_dataset.xlsx --n-init 10 --max-evals 40 --seed 11`, D = 19 (20 parameters, 1 fixed at 0). In `_final.npz`, all 50 x 19 active k lie within `param_bounds` (smallest margin 0.0047 in ln k), and the fixed-zero k is exactly 0 in every evaluation. `x_samples` lie in [0.002, 0.994], and z = 2x - 1 exactly.

**3. Exact resume** (maximum absolute difference of the chi^2 sequence and of z against an uninterrupted run):

| Case | Run | Result |
|---|---|---|
| Default settings | Branin D = 100, `--n-init 10 --seed 5`. `--max-evals 13` (23 evaluations, 13 GP proposals, between refits), then `--max-evals 25 --resume`, compared with an uninterrupted `--max-evals 25` | 0.0 and 0.0 |
| Across restarts | Branin D = 20, `--n-init 5 --failure-tol 2 --length-min 0.5 --seed 7`, 35 evaluations with 4 restarts (TRs start at 0, 7, 14, 23, 32). A = 6 resumes in the middle of the second TR's restart design (evaluation 11). A = 9 resumes right after the second collapse (evaluation 14, restart state pending) | 0.0 and 0.0 in both; `map_tr_starts` and `map_tr_length` identical |

**4. Toy A/Ci end-to-end** (D = 19, `--n-init 10 --max-evals 60`, best chi^2):

| seed | design best | TuRBO-1 (adam) | `--gp-fit lbfgs` | Sobol |
|---|---|---|---|---|
| 1 | 17.5 | 4.23 | 1.44 | 9.28 |
| 2 | 56.3 | 0.50 | 7.31 | 21.4 |
| 3 | 5.64 | 3.72 | 2.93 | 5.64 |

No simulation failed. Saving, the CSV (with RMSE) and `anet_curves` (50 x 12 in the 50-evaluation run) were checked.

**5. `--acqf ei`.** On Branin D = 100 it reached 0.00095 / 0.0020 / 1.18 (see table 1), at about 1-3 s per proposal. So log-EI with `maximize=False` minimizes.

**6. Thompson-sampling cost.** One proposal = posterior over the candidates + one joint draw; 5000 candidates, one thread, best of 2 repetitions:

| D | n_train | exact Cholesky | reference route (Lanczos, rank <= 100) |
|---|---|---|---|
| 100 | 100 | 4.5 s | 2.8 s |
| 100 | 800 | 5.3 s | 5.7 s |
| 200 | 100 | 4.2 s | 2.6 s |
| 200 | 800 | 5.4 s | 5.2 s |

Sample quality was checked at D = 100 with 15 draws each:

| Measure | n_train | exact | Lanczos |
|---|---|---|---|
| Median ratio of sample variance to posterior variance | 100 | 0.97 | 0.52 |
| | 800 | 0.99 | 0.52 |
| Distinct candidates picked in 15 draws | 800 | 14 | 6 |
| Median posterior-mean rank of the pick | 800 | 0.021 | 0.0002 |

The Lanczos draws are nearly greedy. They are also not clearly faster, because the Lanczos iterations are memory-bound matrix-vector products with the 5000 x 5000 kernel. So the exact draw is the default, and `--ts-sampler lanczos` keeps the reference behaviour.

A hyperparameter fit (50 Adam steps) takes about 5 s at n = 800 (D = 100 or 200) and runs every 5 proposals. Per proposal this adds up to about 4-7 s at D = 100-200 on one thread, so about 10-20 h of optimizer time for 10,000 evaluations. The Cholesky factorizations and matrix products use multithreaded BLAS, so this time falls with more CPUs per task.

## References

* D. Eriksson, M. Pearce, J. R. Gardner, R. Turner, M. Poloczek. Scalable Global Optimization via Local Bayesian Optimization. NeurIPS 2019. https://arxiv.org/abs/1910.01739 ; https://proceedings.neurips.cc/paper/2019/file/6c990b7aca7bc7058f5e98ea909e924b-Paper.pdf
* Authors' reference code (Uber Non-Commercial License; read only, nothing copied): https://github.com/uber-research/TuRBO (`turbo/turbo_1.py`, `turbo/gp.py`, `turbo/utils.py`)
* BoTorch TuRBO-1 tutorial (MIT; implementation guidance; its success tolerance of 10 and its Sobol initial design are not the paper's values): https://botorch.org/docs/tutorials/turbo_1
