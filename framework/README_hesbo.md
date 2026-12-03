# HeSBO

Nayebi, Munteanu & Poloczek, "A Framework for Bayesian Optimization in Embedded Subspaces", ICML 2019, PMLR 97:4752-4761 (HeSBO-EI).

**Quick start** (run from the folder that contains `hesbo.py`, `hdbo_core.py`, `aci_problem.py`, `test_problems.py`):

```bash
# synthetic check: Branin hidden in D = 100 (minimum 0)
python hesbo.py --test-problem branin --test-D 100 --d 4 --n-init 10 --max-evals 60 --seed 1

# A/Ci problem (shared defaults: 100 Sobol points + 10,000 evaluations)
python hesbo.py --dataset-xlsx dataset.xlsx --d 10 --seed 123 --problem-seed 0 --out-dir runs

# resume after a time limit / SIGTERM / crash: the same command plus --resume
# (--max-evals may be raised; the other settings must be unchanged)
python hesbo.py --dataset-xlsx dataset.xlsx --d 10 --seed 123 --problem-seed 0 --out-dir runs --resume
```

The run id defaults to `hesbo_d<d>_seed<seed>_ps<problem-seed>` (plus `_branin100` etc. for test problems).

## What stays as in the publication

"Paper" = main text, "Supp." = supplementary material, "code" = the authors' repository
(`count_sketch.py`, `REMBO.py`, `experiments.py`).

| Component | Publication / reference code | This code | Source |
|---|---|---|---|
| Embedding | a bucket h(i), uniform on {0..d-1} (pairwise-independent family), and a sign s(i), uniform on {-1,+1} (4-wise independent family), for every input coordinate i, drawn once; code: `np.random.choice`, i.e. fully random | h and s drawn once, fully at random (which satisfies both independence requirements), from a private generator seeded with `--seed` only; stored in the workspace | Paper Alg. 2, Sect. 2.2; code `count_sketch.RunMain` |
| Map Y -> X | x_i = s(i) y_h(i) | `z = sign * y[h]` | Paper Alg. 3; code `back_projection` |
| Search space | Y = [-1, 1]^d; every y maps into X = [-1, 1]^D | same; no clipping or projection needed or applied (the clipping in `back_projection` never acts either) | Paper Sect. 2.1; Supp. Table 2 ("Search space [-1,1]^d"); code `experiments.py`: `box_size=1` |
| Surrogate | GP on the low-dimensional y | GP on y (inputs in [-1, 1]^d, not rescaled) | Paper Alg. 1; code `GPRegression(s, f_s)` |
| Kernel | Matern 5/2 with ARD, times a signal variance | `ScaleKernel(MaternKernel(nu=2.5, ard_num_dims=d))`; initial length scales 1 and signal variance 1 (GPy defaults) | Supp. Table 2 ("Matern 5/2- ARD"), Supp. Sect. D; code `GPy.kern.Matern52`, `ARD=True` in `experiments.py` |
| Mean function | paper: constant mean; code: none (GPy's zero mean) | constant mean, learned (paper followed) | Supp. Sect. D |
| Likelihood | Gaussian, noise variance learned, initialized at 1e-3 | same (lower bound 1e-6, see deviations) | code `m.likelihood.variance = 1e-3` |
| Hyperparameter fit | maximum marginal likelihood, no priors, GPy `m.optimize()` = L-BFGS-B (scipy `fmin_l_bfgs_b`, max 1000 iterations and 1000 evaluations, default tolerances) continuing from the current values; any L-BFGS-B exit status accepted | same objective, optimizer, limits and tolerances, warm start, any exit status accepted (plus a start from the defaults, see deviations) | Supp. Table 2 ("GPy package (1.9.2)"); code `count_sketch.py`; GPy/paramz |
| Positivity of hyperparameters | GPy `Logexp` (softplus) transform | GPyTorch softplus constraints | GPy / GPyTorch |
| Posterior update | after every observation, with fixed hyperparameters between re-optimizations | GP rebuilt on the current training set before every proposal | Paper Alg. 1 line 9; code `m.set_XY(s, f_s)` every iteration |
| Acquisition | expected improvement (HeSBO-EI) | expected improvement, computed as log-EI (see deviations) | Paper Sect. 3; code `REMBO.EI` |
| Incumbent | best observed value (`max(f_s)` of the negated objective) | best (lowest) observed standardized target, `maximize=False` | code `count_sketch.py` |
| Acquisition optimizer | "optimized by L-BFGS-B leveraging its gradient" (paper); best of 2000 LHS points (code) | multi-start L-BFGS-B with exact (autograd) gradients over Y, BoTorch `optimize_acqf` (paper followed) | Supp. Sect. D |
| Initial design | space-filling design in Y, evaluated through the embedding | space-filling (scrambled Sobol) design in Y, evaluated through the embedding | Paper Alg. 1 line 4 |
| Result | best observed point (noise-free case) | best over all evaluations, initial design included | Paper Alg. 1 line 11 |
| New embedding per replication | yes (`high_to_low=None` in every `RunMain` call) | one embedding per `--seed` | code `experiments.py` |

## Shared benchmark settings

| Setting | Value | HeSBO publication |
|---|---|---|
| Initial design | 100 scrambled-Sobol points in the method's own search space (`--n-init 100`) | 10 points, Latin hypercube (pyDOE) in Y (Supp. Table 2; code `lhs(low_dim, initial_n)`); paper Alg. 1: "a space filling design" |
| Budget | `--n-init` + `--max-evals` evaluations (default 100 + 10,000); TuRBO's restart designs count against it | `initial_n + total_itr` evaluations (code) |
| GP target | standardized log(chi^2 + 1e-6); failed simulations (chi^2 = inf) get the worst finite value | raw objective values, not standardized (GPy `GPRegression`, no normalizer); failures not handled |
| New data | every new point is in the GP before the next proposal (GP rebuilt every iteration) | same (Alg. 1 line 9; `m.set_XY` every iteration) |
| Hyperparameter re-optimization | on the first GP-based proposal, then every 5 GP-based proposals (`--refit-every 5`); plus forced refits where the method requires one (TuRBO restart, REMBO Algorithm 3). How each fit is started is part of the method's own fitting procedure and follows its publication / reference code (see the method's rows) | paper Alg. 1: estimated from the initial data (line 5), re-estimation not described; code: `m.optimize()` (warm) at iterations i with i % 5 == 0 while i + initial_n <= 25, then every 20 (`hyper_opt_interval=20`). HeSBO here also runs a start from the defaults at each refit (see deviations) |
| GP training set | all points up to 800; beyond that the 200 lowest-chi^2 points plus the 600 most recent (fewer if they overlap) (`--gp-max-points 800 --gp-keep-best 200`); TuRBO: applied within the current trust region's data | all points |
| Acquisition optimizer effort | 10 local optimizations started from the best of 512 raw samples (`--acq-restarts 10 --acq-raw-samples 512`) wherever a continuous acquisition is optimized | paper: L-BFGS-B with gradient, number of starts not given; code: no local optimization, best of 2000 Latin-hypercube points |
| Saving | whole workspace every 20 evaluations (`--save-every 20`), on SIGTERM and on Python errors; exact resume with `--resume`; per-evaluation CSV; the A/Ci curve of every evaluation is stored | results pickled after all replications (`experiments.py`); no resume |

HeSBO keeps every evaluated k inside its bounds by construction: it proposes y in Y = [-1, 1]^d, and
z_i = s(i) y_h(i) satisfies |z_i| <= 1, so z lies in [-1, 1]^D without clipping and
`ACiProblem` maps each z_i into the ln-box [ln lb_i, ln ub_i] of its rate constant.

## Deviations from the publication

| What | Publication / reference code | This code | Why | Expected effect |
|---|---|---|---|---|
| Initial design | 10 Latin-hypercube points in Y | 100 scrambled-Sobol points in Y (`--n-init`) | shared setting | both are space-filling; 90 more points before the first GP proposal |
| GP target | raw objective values | standardized log(chi^2 + 1e-6), failures = worst finite value | shared setting; chi^2 spans orders of magnitude and simulations can fail | better-conditioned GP near good fits; EI works on log chi^2 |
| Re-optimization schedule | code: every 5 iterations while i + initial_n <= 25, then every 20 | first GP-based proposal, then every 5 GP-based proposals | shared setting | better-tracking hyperparameters, about 4x more fits than the reference after the first 25 evaluations |
| Starting points of each re-optimization | warm start only (GPy `m.optimize()`) | warm start (as GPy) **and** a start from the default values (length scales 1, signal variance 1, noise 1e-3, mean 0); the higher marginal likelihood is kept, ties go to the warm start | robustness, demonstrated (Verification, test 6): a warm start alone falls into a white-noise optimum (one or two length scales -> 0, the others -> 1e3..1e5, noise at its bound, likelihood of iid N(0,1) data) where every gradient vanishes, so it never leaves it and EI samples Y at random for the rest of the run | better GP fits (the default start gave the higher likelihood in 45-100 % of warm-only refits); one extra fit per refit (about 10-15 s at 800 points, d = 10, i.e. about 2-3 s per evaluation) |
| GP training set | all points | at most 800 (200 best + 600 most recent) | shared setting; exact GP cost grows as n^3 | none up to 800 points; afterwards old, non-best points are dropped |
| Acquisition value | EI | log-EI (BoTorch `LogExpectedImprovement`) | shared choice for the EI methods; EI underflows to exactly 0 with zero gradient far from the incumbent | same maximizer where EI is representable; the gradient optimizer does not stall on flat zero regions |
| Predictive variance in EI | GPy `predict()` includes the noise variance | variance of the latent function (BoTorch analytic EI) | BoTorch convention | negligible here: the fitted noise variance is ~1e-6 on these deterministic objectives |
| Acquisition optimizer | paper: L-BFGS-B with gradient (starts unspecified); code: best of 2000 LHS points | multi-start L-BFGS-B, 10 starts from the best of 512 raw points | follows the paper; start numbers are the shared effort | finer maximization than 2000 random points in d dimensions |
| Mean function | code: zero mean | constant mean, learned (as the paper says) | paper followed where it differs from the code | small, targets are standardized |
| Noise variance bound | GPy: positive only | >= 1e-6 | numerical safety of the Cholesky factorization | on deterministic simulators the noise sits at the bound instead of going lower |
| Marginal-likelihood scale | GPy: sum over points | GPyTorch: mean over points | library convention | same maximizer; only the L-BFGS-B gradient tolerance 1e-5 applies to the mean; measured effect on the reached log-likelihood <= 5e-5 (test 6) |
| Failed fits | paramz tolerates up to 10 failed objective evaluations, then raises | a start that fails (e.g. Cholesky error) is skipped; if both fail the starting values are kept and the log says so | a 10,000-evaluation run must not stop, and a resume would only repeat the failure | none unless fits fail; failures are visible in the log |
| Software | Python 2.7, GPy 1.9.2, pyDOE | Python 3, GPyTorch / BoTorch, torch Sobol engine | environment of the benchmark | numerical details differ, the model and criterion are the same |

## Method-specific options

| Flag | Default | Meaning |
|---|---|---|
| `--d` | 10 | embedding (target) dimension d = number of hash buckets; the GP and the acquisition work in d dimensions. With D active parameters about d (1 - 1/d)^D buckets receive no coordinate; such a y coordinate changes nothing (harmless; the GP gives it a long length scale). The number of empty buckets is printed at start (`[info] HeSBO: ...`), in `method settings` and in the final state line. The embedding itself is drawn from `--seed` |

All other flags are the shared ones (`python hesbo.py --help`). There are no HeSBO overrides of shared settings.

## Output files

In `--out-dir`, with `<run-id>` as above:

| File | Content |
|---|---|
| `<run-id>_latest.pkl` | whole workspace, rewritten every `--save-every` evaluations, on SIGTERM and on errors; used by `--resume` |
| `<run-id>_final.pkl` | whole workspace at the end of the run |
| `<run-id>_final.npz` | the plain arrays of `ws["results"]` (numpy only) |
| `<run-id>_history.csv` | one row per evaluation: `eval, phase, chi2, best_chi2_so_far, rmse, opt_seconds, sim_seconds, hyper_refit, info` (`phase` is `init` or `bo`; `info` has log-EI of the proposal, which start's fit was kept, and fit failures) |
| `<run-id>_eval_NNNNN.pkl` (+ `.npz`) | optional snapshots with `--milestone-every N` |

Keys of `_final.npz`: `method`, `z_samples` (n x D, evaluated points in [-1,1]^D), `x_samples` (n x d, the y
points), `chi2`, `best_chi2_so_far`, `phase`, `opt_seconds`, `eval_seconds`, `hyper_refit`, `best_index`,
`best_chi2`, `best_z`; for the A/Ci problem also `k_samples`, `best_k`, `param_bounds`, `active_mask`,
`true_k`, `co2_range`, `targetACi`, `sigma_array`, `anet_curves` (n x 12), `rmse`, `wrmse`; HeSBO's embedding:
`map_h` (bucket of each of the D coordinates), `map_sign` (+1/-1), `map_bucket_size` (coordinates per bucket;
0 = empty bucket).

```python
import sys; sys.path.insert(0, "/path/to/hdbo")      # hesbo.py, hdbo_core.py, aci_problem.py must be importable
from hdbo_core import load_workspace
ws = load_workspace("runs/hesbo_d10_seed123_ps0_final.pkl")
opt, res = ws["optimizer"], ws["results"]
res["best_chi2"], res["best_k"]                      # best evaluation over the whole run
opt.h, opt.sign, opt.bucket_size                     # the embedding; z = opt.embed(y)
opt.hypers                                           # last GP hyperparameters (length scales, noise, ...)
ws["run_info"]["args"], ws["environment"]            # command line, package versions, host
```

## Changes relative to your previous hesbo.py

- **Raw ln k with clamping.** `_original/hesbo_prev.py` used ln k = s * y[h] directly, clamped it into each
  parameter's ln-box, and searched y in [-b, b]^d with b = 1.2 * max|ln bound|. On the toy model (b = 18)
  a uniform y put 94 % of the parameters on a bound, and clamping removed HeSBO's defining property (every y
  maps into X without correction). Now: y in Y = [-1, 1]^d, z = s * y[h] in [-1, 1]^D exactly, and
  `ACiProblem` maps z to each parameter's ln-box.
- **Initial design compressed by bucket averaging.** Log-uniform D-dimensional samples were averaged per
  bucket; mapped back they are not log-uniform and cluster together (toy model: spread per parameter 0.06
  instead of 0.67 ln units, 65 % of the values on a bound). Now: scrambled-Sobol points in Y (the paper's
  space-filling design in the low-dimensional space).
- **Sign bug in EI.** `qLogExpectedImprovement(best_f=min(targets))` maximizes by default, so it searched for
  high chi^2. Now: analytic `LogExpectedImprovement(best_f=min, maximize=False)`; the direction is checked on
  Branin with a wrong-sign control (Verification, test 1).
- **Stale GP.** The GP was rebuilt only every `gp_refit_every` iterations, so up to four proposals came from
  a model without the latest points (near-duplicate proposals). Now: the GP is conditioned on every new point
  before the next proposal; only the hyperparameters are re-optimized every 5 GP-based proposals.
- **Training set = last 800 points.** This could drop the best point. Now: the shared cap keeps the 200
  lowest-chi^2 points plus the 600 most recent.
- **inf in the GP.** Failed simulations (chi^2 = inf) entered the targets (inf mean/sd). Now: the shared
  transform gives them the worst finite value.
- **Best result over BO iterations only.** The initial design was ignored when reporting the best point.
  Now: best over all evaluations.
- **Global `target_ctx` in the save function.** `save_hesbo_workspace` read a module-level variable that
  exists only when the file runs as a script. Now: the shared `save_workspace` stores the problem object,
  run info, RNG states and results explicitly, with exact resume.
- Also replaced: BoTorch's default GP (RBF kernel with priors) by the paper's Matern-5/2 ARD GP with
  GPy-like fitting; hash and signs drawn from the global RNG by a private generator seeded with `--seed`;
  acquisition effort 5 restarts / 128 raw samples by the shared 10 / 512.

## Verification

All runs: `--n-init 10`, 2 shared CPU cores. Scripts and logs in the scratch folder `hesbo/t/`.

**1. Direction and correctness, Branin in D = 100** (`--d 4 --max-evals 50`, 60 evaluations, same budget for
`sobol_search.py`):

| seed | HeSBO best | Sobol best | HeSBO median of BO proposals | Sobol median (evals 11-60) |
|---|---|---|---|---|
| 1 | 0.00096 | 1.65 | 2.64 | 43.2 |
| 2 | 0.00017 | 0.315 | 0.234 | 30.1 |
| 3 | 0.527 | 0.082 | 0.527 | 40.1 |
| 4 | 0.0034 | 0.530 | 1.19 | 38.8 |
| 5 | 0.0126 | 3.76 | 1.95 | 37.5 |

HeSBO wins 4 of 5 seeds (median best 0.0034 vs 0.53). Seed 3 hashes both effective coordinates into the same
bucket, so the embedded subspace does not contain a minimizer; 0.527 is the best value on it and HeSBO
converges there (a property of HeSBO: with 2 effective coordinates and d = 4 this happens with probability 1/4).
Wrong-sign control (same runs with `maximize=True`, 40 evaluations):

| seed | init median | delivered (`maximize=False`): BO median / best | wrong sign: BO median / best |
|---|---|---|---|
| 1 | 35.0 | 1.73 / 0.00096 | 308 / 21.2 |
| 2 | 21.2 | 0.387 / 0.00017 | 308 / 7.6 |
| 4 | 62.9 | 0.529 / 0.0096 | 212 / 4.04 |

Hartmann6 in D = 100 (`--d 8 --max-evals 60`): HeSBO 1.996 / 0.125 / 0.0092 vs Sobol 1.716 / 0.511 / 1.299
(seeds 1/2/3). Seed 1 hashes the 6 effective coordinates into only 3 buckets (seed 2: 5, seed 3: 6).

**2. Bounds** (toy A/Ci, `--d 10 --max-evals 40 --seed 7`, 50 evaluations, 19 active + 1 fixed-zero
parameter): all 950 active k are within `param_bounds` (11 values with |z| = 1 exactly first exceeded lb or
ub by one rounding unit of exp(ln lb); `aci_problem` now clips k to the exact bounds, and the lead's final
check found every k inside its bounds exactly); the fixed-zero k is exactly 0 in every evaluation;
max |z| = 1; `z_samples == map_sign * x_samples[:, map_h]` exactly (no clipping).

**3. Exact resume.** Branin D = 100, d = 4: `--max-evals 13`, then `--max-evals 30 --resume` (resumed after 23
evaluations, between the refits at evaluations 21 and 26), vs an uninterrupted `--max-evals 30`: max abs
difference of chi^2 = 0.0 and of z = 0.0 over 40 evaluations, identical refit flags. Toy A/Ci, d = 10:
13 -> 25 with resume vs 25: max abs difference 0.0, identical A/Ci curves.

**4. Toy A/Ci end-to-end** (seed 7, 50 evaluations): best chi^2 4.59 (HeSBO) vs 13.6 (Sobol, same budget);
1 empty bucket reported (19 coordinates in 10 buckets); optimizer 25 s, simulations 19 s.

**5. Embedding.** Same seed -> identical h, s and initial design even after the global RNG was disturbed;
different seed -> different embedding; the embedding regenerated from the seed alone equals the saved one;
|z| <= 1 for 1000 random y. Empty buckets: Branin with D = 6, d = 10 (4 empty buckets, reported at start):
changing only the empty-bucket y coordinates leaves z unchanged; best 0.0054 vs Sobol 0.39 at 40 evaluations.

**6. Hyperparameter fitting.** (a) GPy's summed vs GPyTorch's per-point marginal likelihood, 26 fits along
Branin / Hartmann6 runs (n = 10-110), same starts: the summed log-likelihood reached differs by at most 5e-5,
so the per-point objective is kept. (b) Warm start only (as GPy) vs warm + default start
(delivered), 60 BO evaluations after 10 initial points (last block: 40 after 100):

| problem, d | seed | warm only: best | warm + default: best | warm-only refits where the default start fits better |
|---|---|---|---|---|
| Branin, 4 | 1 / 2 / 3 | 0.00041 / 0.000081 / 0.668 | 0.00096 / 0.00017 / 0.527 | 91 / 64 / 100 % |
| Branin, 10 | 1 / 2 / 3 | 0.000022 / 0.799 / 0.527 | 0.00065 / 0.0018 / 0.527 | 45 / 100 / 100 % |
| Hartmann6, 8 | 1 / 2 / 3 | 2.29 / 1.82 / 1.44 | 2.00 / 0.125 / 0.0092 | 100 / 100 / 100 % |
| Hartmann6, 8, n_init 100 | 1 / 2 / 3 | 1.996 / 1.270 / 0.354 | 1.996 / 1.223 / 0.0038 | 86 / 86 / 71 % |

In the warm-only Hartmann6 runs the model ends in the white-noise optimum (log-likelihood per point
-1.419 = that of iid N(0, 1) data, noise at 1e-6, length scales 1e-4..2e-2 and 3e2..5e4) and stays there:
with 10 initial points the best value never improves on the initial design (seed 1), with 100 initial points
the model falls into it after 25 BO evaluations (seed 3). Cost: one extra fit per refit, about 10-15 s at
800 points and d = 10 on this machine.

## References

- A. Nayebi, A. Munteanu, M. Poloczek. A Framework for Bayesian Optimization in Embedded Subspaces.
  ICML 2019, PMLR 97:4752-4761. https://proceedings.mlr.press/v97/nayebi19a.html
  (paper: http://proceedings.mlr.press/v97/nayebi19a/nayebi19a.pdf, supplement:
  http://proceedings.mlr.press/v97/nayebi19a/nayebi19a-supp.pdf)
- Reference code: https://github.com/aminnayebi/HesBO (`count_sketch.py`, `REMBO.py`, `experiments.py`)
- GPy 1.9.x (`GPRegression`, `Matern52`, paramz L-BFGS-B): https://github.com/SheffieldML/GPy
- S. Ament, S. Daulton, D. Eriksson, M. Balandat, E. Bakshy. Unexpected Improvements to Expected
  Improvement for Bayesian Optimization. NeurIPS 2023 (log-EI).
- BoTorch (`LogExpectedImprovement`, `optimize_acqf`, `fit_gpytorch_mll_scipy`): https://botorch.org
