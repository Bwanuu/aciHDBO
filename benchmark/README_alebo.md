# ALEBO
Letham, Calandra, Rai & Bakshy, "Re-Examining Linear Embeddings for High-Dimensional Bayesian Optimization", NeurIPS 2020 (arXiv 2001.11659). Ported from the authors' reference implementation in Ax 0.3.7 (MIT license; Ax 0.3.7 pins BoTorch 0.10.0) to BoTorch 0.18 / GPyTorch 1.15, on the shared core `hdbo_core.py`.

## Quick start
```bash
# check on a synthetic problem: Branin hidden in D = 100 (paper setting: d_e = 4, 10 initial points, 50 evaluations)
python alebo.py --test-problem branin --test-D 100 --d 4 --n-init 10 --max-evals 40 --seed 1

# A/Ci problem (shared defaults: 100 initial points + 10,000 evaluations)
python alebo.py --dataset-xlsx dataset.xlsx --d 10 --seed 246 --problem-seed 0 --max-evals 10000

# resume after a time limit / SIGTERM: same command plus --resume (--max-evals may be raised)
python alebo.py --dataset-xlsx dataset.xlsx --d 10 --seed 246 --problem-seed 0 --max-evals 10000 --resume
```
Set `SLURM_CPUS_PER_TASK` (or leave it to SLURM) to give torch more than one thread. The GP hyperparameter fit is expensive at 800 training points; read "Run time" under Verification before planning 10,000-evaluation runs.

## What stays as in the publication
| Component | Publication / reference code | This code | Source |
|---|---|---|---|
| Embedding matrix | B (d x D): D points on the hypersphere S^(d-1), i.e. Gaussian columns normalized to unit length | same (drawn from a private generator seeded with `--seed`) | paper Alg. 1 line 1, Sec. 3; Ax `strategies/alebo.py` `gen_projection` |
| Spaces | GP inputs y = B z (project down); evaluated point z = B^+ y (project up, B^+ = pinv(B)) | same; the stored `x_samples` are y = B z of the evaluated z | paper Sec. 5; Ax `ALEBO.fit`, `ALEBO.gen` |
| Search space | polytope -1 <= B^+ y <= 1 (2D linear inequalities), no other bounds; every evaluation lies in range(B^+) | same | paper eq. (1); Ax `ALEBO.gen` (`linear_constraints`), `_to_inequality_constraints` |
| Initial design procedure | rejection sampling in the embedding: ALEBOInitializer draws nsamp = 10,000 points in [-b, b]^D (b = 16), projects them with Q = B^+ B, rejects points outside [-1, 1]^D, halves b until enough survive. In the paper's benchmarks each initial point came from its own `gen(n=1)` call (fresh base sample, b halved until one point survives) | same procedure, point by point (base sample: see deviations) | paper Alg. 1 line 2; Ax `random/alebo_initializer.py`; alebo repo `benchmarks/run_ax_benchmarks.py` (`batch_size=1`) |
| Kernel | s^2 exp(-(y - y')^T Gamma (y - y')), Gamma = U^T U / 2 through its upper Cholesky factor U (`Uvec`, d(d+1)/2 unconstrained parameters); `ScaleKernel`, `ConstantMean`, no priors | same | paper Prop. 1; Ax `ALEBOKernel`, `ALEBOGP` |
| Kernel initialization | each fit starts from U = chol((A B^+)^T (A B^+))^T with A = first d rows of a random orthogonal D x D matrix; mean constant 0, raw output scale 0 | same | Ax `ALEBOKernel.__init__` |
| Noise | fixed `train_Yvar` = observed variance clamped at 1e-7 (noiseless problems: 1e-7; GPyTorch rounds it up to 1e-6) | same: 1e-7 (effective 1e-6) on the standardized scale; the objective is deterministic | Ax `ALEBO.get_and_fit_model`; paper S8.1 ("noiseless") |
| MAP fit | maximize the exact marginal likelihood (divided by n, no priors) with scipy TNC through `fit_gpytorch_mll_scipy(mll, method="tnc")`, default TNC options (maxfun = max(100, 10 x #params)); 10 random restarts; lowest loss kept | same, plus one warm-started fit (see deviations) | Ax `get_map_model`, `ALEBO(fit_restarts=10)` |
| Posterior over the metric | Laplace approximation with a diagonal Hessian over `Uvec` only; mean constant and output scale fixed at the MAP. Hessian diagonal of mll/n by forward finite differences of the autograd gradient (step 1e-4 + 1e-3 abs(x)), nugget -1e-3 I, Sigma = inv(-H); m - 1 draws with `np.random.multivariate_normal`, the MAP prepended; no clipping or validation of the samples | same (Hessian entries of the discarded mean/output-scale coordinates are not computed) | paper S2; Ax `laplace_sample_U` |
| Number of samples m | 25 (`laplace_nsamp`) | 25 (`--laplace-nsamp`) | Ax `ALEBO.__init__` default (the paper gives no value) |
| Integration over samples | batch GP, one member per sample; prediction N(mean_i mu_i, mean_i sigma_i^2 + Var_i[mu_i]) (law of total covariance) | same moments (computed with cached Cholesky factors, see deviations) | paper S2; Ax `get_batch_model`, `ALEBOGP.__call__` |
| Acquisition | analytic EI for a single noiseless objective, minimization: `ExpectedImprovement(maximize=False, best_f=train_targets.min())` | log-EI with the same incumbent and direction (see deviations) | paper S8.1 ("EI ... Hartmann6 and Branin"); Ax `ei_or_nei` |
| Acquisition optimizer | raw start points from the ALEBOInitializer (base sample 10 x raw_samples, one call), EI evaluated on them, `initialize_q_batch_nonneg` picks num_restarts starts, one SLSQP run per start (`batch_limit` 1, BoTorch defaults, maxiter 2000) on the polytope, best result kept; `max_cholesky_size(2000)` | same procedure | paper Sec. 5 ("Scipy's SLSQP"); Ax `alebo_acqf_optimizer` |
| Project up | z = B^+ y, rounding errors clipped to [-1, 1]^D | same | Ax `ALEBO.gen` |
| Embedding dimension | d_e = 2 x (true effective dimension) in the benchmarks (Branin D = 100: 4; Hartmann6: 12); sensitivity study d_e = 2 ... 8 on Branin | `--d` (default 10, the user's previous default; must be < D) | paper Sec. 6; `run_ax_benchmarks.py` |

## Shared benchmark settings
| Setting | Value | ALEBO publication |
|---|---|---|
| Initial design | 100 scrambled-Sobol points in the method's own search space (`--n-init 100`) | 10 points (paper S8.1) from the ALEBOInitializer on uniform random base samples |
| Budget | `--n-init` + `--max-evals` evaluations (default 100 + 10,000); TuRBO's restart designs count against it | 50 evaluations (Branin, Gramacy), 200 (Hartmann6), initial points included (paper S8.2; `run_ax_benchmarks.py`) |
| GP target | standardized log(chi^2 + 1e-6); failed simulations (chi^2 = inf) get the worst finite value | standardized raw objective (Ax `StandardizeY`); no failures |
| New data | every new point is in the GP before the next proposal (GP rebuilt every iteration) | same (Ax refits the model on all data before every proposal) |
| Hyperparameter re-optimization | on the first GP-based proposal, then every 5 GP-based proposals (`--refit-every 5`); plus forced refits where the method requires one (TuRBO restart, REMBO Algorithm 3). How each fit is started is part of the method's own fitting procedure and follows its publication / reference code (see the method's rows) | every iteration, from scratch: 10 fresh random TNC restarts, new Laplace samples (`refit_on_update=True`, `warm_start_refitting=False`) |
| GP training set | all points up to 800; beyond that the 200 lowest-chi^2 points plus the 600 most recent (fewer if they overlap) (`--gp-max-points 800 --gp-keep-best 200`); TuRBO: applied within the current trust region's data | all points (at most 200 in the paper) |
| Acquisition optimizer effort | 10 local optimizations started from the best of 512 raw samples (`--acq-restarts 10 --acq-raw-samples 512`) wherever a continuous acquisition is optimized | 10 SLSQP restarts from 1000 raw samples (`ALEBO.gen` defaults); raw samples from a 10,000-point initializer base |
| Saving | whole workspace every 20 evaluations (`--save-every 20`), on SIGTERM and on Python errors; exact resume with `--resume`; per-evaluation CSV; the A/Ci curve of every evaluation is stored | Ax experiment objects / JSON; no resume |

Bounds: every proposal y satisfies -1 <= B^+ y <= 1 (SLSQP with the 2D linear constraints, BoTorch's feasibility check, starts inside the polytope), so z = B^+ y lies in [-1, 1]^D (rounding-level excess, at most 3.1e-9 in the tests, is clipped as in Ax), and the core maps [-1, 1]^D onto the log boxes of the rate constants.

## Deviations from the publication
| What | Publication / reference code | This code | Why | Expected effect |
|---|---|---|---|---|
| Initial design size | 10 | 100 (`--n-init`) | shared setting | more space-filling data before the first GP; 90 more evaluations spent without a model |
| Initial design base sample | fresh uniform random base sample per initial point | consecutive 10,000-point blocks of one seeded scrambled-Sobol sequence (`SobolEngine(D, scramble=True, seed)`, the generator of the other methods' design), one block per point, same rejection/halving | shared design type, reproducible | negligible: the rejection step keeps about one point per block, so no low-discrepancy structure survives; the design has the same distribution |
| GP target | standardized objective | standardized log(chi^2 + 1e-6), failures = worst finite value | shared setting | chi^2 spans orders of magnitude; the log makes it far easier to model |
| Hyperparameter schedule | full refit (10 random TNC restarts + new Laplace samples) before every proposal | refit on the shared schedule (first GP proposal, then every 5); a refit = one TNC fit warm-started from the previous MAP plus the 10 random restarts; between refits the batch GP is rebuilt on the current data with the stored Laplace samples | shared setting; cost (a refit takes minutes at n = 800) | hyperparameters and Laplace samples are up to 4 proposals old; data are always current |
| Training-set cap | none (n <= 200 in the paper) | 800 points: 200 best + 600 most recent | shared setting; O(n^3) cost | none before 800 evaluations; afterwards the GP forgets mediocre old points |
| Acquisition effort | 10 restarts / 1000 raw samples (initializer base 10,000) | 10 / 512 (base 5,120) | shared setting | slightly fewer candidate starts |
| Acquisition function | analytic EI | log-EI (BoTorch `LogExpectedImprovement`, `maximize=False`, incumbent = lowest standardized training target) on the same moment-matched Gaussian; SLSQP maximizes log-EI | shared choice for the EI methods; EI underflows to 0 far from the incumbent | same maximizer; SLSQP sees informative gradients where EI is flat. No reason was found that breaks ALEBO: the moment-matched posterior is Gaussian, which is all log-EI needs |
| Start selection | `initialize_q_batch_nonneg` on EI | `initialize_q_batch_nonneg` on exp(logEI - max logEI) = EI / max EI | log-EI is negative, the rule needs non-negative values | identical selection (the rule only uses ratios to the maximum), but no all-zero fallback to random starts when EI underflows |
| Prediction numerics | GPyTorch exact prediction re-factorizes the n x n training covariance of all 25 samples on every call | Cholesky factor and weights per sample computed once per model; same exact posterior (difference to the GPyTorch path <= 3e-13 in mean, variance, joint q = 3 covariance and log-EI gradient) | speed: 0.3 ms instead of 11 ms per single-point prediction at n = 100 (40x); the gap grows like n (n^3 factorization vs n^2 solve) | none on results |
| `max_cholesky_size(2000)` | only around the acquisition | also around the MAP fit and the Laplace Hessian | always exact Cholesky, never CG | none for n <= 800 (GPyTorch's default threshold is 800) |
| Random numbers | B, kernel inits, uniform bases from global torch / numpy RNGs of an Ax session | B from a private generator seeded with `--seed`; kernel inits and acquisition base samples from the global torch RNG; Laplace draws from the global numpy RNG (as Ax); both saved for exact resume | reproducibility | none on the distribution of anything |
| Robustness | a numerical error in a TNC restart, in all restarts, or a NaN / exactly zero Hessian entry crashes Ax | a failed restart is skipped; if all fail, the previous MAP values are kept; a NaN or singular curvature entry gets zero variance (MAP value); an SLSQP result outside the polytope by more than 1e-6 would be scaled toward y = 0 onto the boundary (Ax clips into the box) | a crash would end a multi-day HPC run | none observed in the tests (no failed restart, no NaN, max excess 3.1e-9) |
| Library versions | BoTorch 0.10 / GPyTorch 1.11 | BoTorch 0.18 / GPyTorch 1.15: `outcome_transform=None` (0.18 would standardize again), new `initialize_q_batch_nonneg` API, BoTorch 0.18 re-checks SLSQP feasibility | port | none intended |

Kept although it looks odd (reference code followed where the paper gives no formula):
* The Laplace Hessian is that of GPyTorch's `ExactMarginalLogLikelihood`, which is the log marginal likelihood divided by n. The sample covariance is therefore n times wider than a textbook Laplace approximation of the posterior (median sample standard deviation of `Uvec` measured at 30-90 % of the median |Uvec| at n = 100 and 8 % at n = 800, synthetic data, d = 10). The paper says only "Laplace approximation with a diagonal Hessian"; the published results were produced with this code, so it is kept.
* Where a curvature entry is not negative after the nugget, numpy's sampler uses the absolute value of the resulting negative "variance" (counted as `flat` in the log; 1 of 10 coordinates in 4 of the 24 Branin refits, none elsewhere in the tests).
* TNC from a random start does not reach its convergence test within the default `maxfun` (570 evaluations for d = 10): in the timing tests every such fit ended on "Max. number of function evaluations reached" (the same code path as in Ax).

## Method-specific options
| Flag | Default | Meaning |
|---|---|---|
| `--d` | 10 | embedding dimension d_e (< D). The paper uses d_e = 2 x effective dimension |
| `--laplace-nsamp` | 25 | Laplace samples of `Uvec` (MAP included) = batch size of the GP; acquisition cost is proportional to it |
| `--fit-restarts` | 10 | random TNC restarts per hyperparameter fit (Ax default). The warm start from the previous MAP is one extra fit |
| `--fit-maxfun` | 0 | cap on TNC loss evaluations per fit; 0 = scipy default max(100, 10 x #params) as in Ax (570 for d = 10). Cost knob, see Verification |
| `--init-nsamp` | 10000 | base-sample size of the ALEBOInitializer for each initial point (Ax default) |
| `--init-bound` | 16 | starting half-width b of the initializer box [-b, b]^D (Ax default) |

The shared flags (`--seed`, `--n-init`, `--max-evals`, `--refit-every`, `--gp-max-points`, `--gp-keep-best`, `--acq-restarts`, `--acq-raw-samples`, `--save-every`, `--milestone-every`, `--run-id`, `--out-dir`, `--resume`, problem flags) are described by `python alebo.py --help` and must be the same for every method.

## Output files
Run id default: `alebo_d<d>_seed<seed>_ps<problem-seed>[_<test><D>]`.

* `<run-id>_latest.pkl`: whole workspace, rewritten atomically every 20 evaluations, on SIGTERM and on errors; `--resume` continues from it.
* `<run-id>_final.pkl`: the same at the end of the run.
* `<run-id>_final.npz`: plain arrays (numpy only):
  `method`, `z_samples` (n x D, evaluated points), `x_samples` (n x d, GP inputs y = B z), `chi2`, `best_chi2_so_far`, `phase` (`init` / `bo`), `opt_seconds`, `eval_seconds`, `hyper_refit`, `best_index`, `best_chi2`, `best_z`;
  A/Ci problem: `k_samples`, `best_k`, `param_bounds`, `active_mask`, `true_k`, `co2_range`, `targetACi`, `sigma_array`, `anet_curves`, `rmse`, `wrmse` (test problems: `k_samples` = z, bounds -1 / 1);
  ALEBO: `map_B` (d x D), `map_Binv` (D x d, B^+), `map_polytope_max_abs_z` (per evaluation: max |B^+ y| of the SLSQP result before the final clip; NaN for the initial design).
* `<run-id>_history.csv`: `eval, phase, chi2, best_chi2_so_far, rmse, opt_seconds, sim_seconds, hyper_refit, info`. `info` holds the final log-EI and, on refit iterations, the MAP loss (-mll/n), output scale, whether the warm start won, the number of flat curvature entries and failed restarts.

```python
from hdbo_core import load_workspace          # alebo.py, hdbo_core.py, aci_problem.py must be importable
ws = load_workspace("alebo_d10_seed246_ps0_final.pkl")
opt, res = ws["optimizer"], ws["results"]      # opt.B, opt.Binv, opt.Z_init, opt.hypers (MAP + Laplace samples)
model = opt.build_model(*opt.training_data()[:2], opt.hypers)   # batch GP on the final training set
```

## Changes relative to your previous alebo.py
* Initial design: rejection sampling of y ~ N(0, I_d) until B^+ y was in the box (a different, more central distribution than the paper's), evaluated with `is_initial=True` (the simulator skipped its A_net range check for these points). Now: the ALEBOInitializer procedure point by point on Sobol base blocks; every point is evaluated the same way.
* Kernel: `raw_L` lower-triangular with softplus diagonal + 1e-6, initialized at zero, and a `diag=True` branch returning zeros, so whenever GPyTorch asked for the kernel diagonal the prior variance k(y, y) was 0 instead of s^2 (posterior variances wrong, clamped). Now: Ax's `ALEBOKernel` (unconstrained upper Cholesky `Uvec`, GPyTorch distance code for `diag=True`, random orthogonal initialization).
* Likelihood: learned Gaussian noise with BoTorch's default prior and BoTorch's default `Standardize` on top of your own standardization. Now: fixed noise 1e-7 (effective 1e-6), no outcome transform, as in Ax.
* Fit: one L-BFGS-B run (`fit_gpytorch_mll`) from zero. Now: TNC with 10 random restarts plus a warm start.
* No Laplace approximation and no averaging over kernel hyperparameters (a single point estimate). Now: 25 Laplace samples of `Uvec` and moment matching.
* Acquisition: `qLogExpectedImprovement` (MC, 64 samples) with `best_f` = minimum of the standardized chi^2. qLogEI maximizes, so it rewarded points predicted above the minimum: it searched for large chi^2 (sign bug). SLSQP ran on a `no_grad` closure (finite-difference gradients) from 8 random feasible starts. Now: analytic log-EI with `maximize=False` and the lowest target as incumbent, gradient-based SLSQP from 10 starts chosen among 512 initializer points.
* GP refit only every 5 iterations, and the new points were not added in between: the same stale GP (and so the same acquisition surface) was used for 5 proposals. Now: the GP is rebuilt on all current data before every proposal; only the hyperparameters follow the 5-proposal schedule.
* Training set: the last 800 points (the best points were dropped). Now: 200 lowest-chi^2 + 600 most recent (shared).
* Failed simulations: chi^2 = inf entered the standardization (mean / sd inf or NaN, NaN GP targets). Raw chi^2 was modelled without a log. Now: standardized log(chi^2 + 1e-6), failures get the worst finite value.
* The best point was reported over the BO iterations only (initial design ignored). Now: over all evaluations.
* `save_alebo_workspace` read a global `target_ctx` defined only under `__main__` (NameError when imported), saved B, y and k in float32, every 100 iterations, without RNG states. Now: the shared saver (float64, every 20 evaluations, SIGTERM / error saves, exact resume, npz + CSV).

## Verification
All runs: 1 torch thread on a 2-core machine shared with three other builds (timings are therefore upper-ish bounds). Scratch outputs in the builder's scratch folder.

**1. Direction and correctness (Branin hidden in D = 100, d = 4, 10 initial points + 40 BO = the paper's Branin budget of 50).** Best chi^2 (= regret above the Branin minimum) after 50 evaluations:

| seed | ALEBO | Sobol | ALEBO: median chi^2 initial / BO phase | Sobol median |
|---|---|---|---|---|
| 1 | 0.00071 | 1.650 | 25.2 / 4.04 | 42.2 |
| 2 | 0.088 | 0.315 | 26.0 / 7.53 | 28.7 |
| 3 | 0.0027 | 0.082 | 17.4 / 4.24 | 38.0 |

ALEBO beats Sobol on every seed (by 3.6x to 2300x), and its BO proposals are far below its own initial design, so the minimization direction is right. A unit check on a fitted model gives correlation +0.44 between log-EI and minus the posterior mean over 64 random polytope points (log-EI prefers low predicted chi^2).

Hartmann6 hidden in D = 100 (d = 12 = the paper's 2 x 6, 10 initial points + 25 BO; the paper's budget is 200, too long here): ALEBO best 1.79 / 1.97 (seeds 1, 2) against Sobol 2.24 / 2.66 / 1.30 (seeds 1-3). Better than Sobol on the matching seeds but not conclusive at 35 evaluations; the medians of the BO proposals (3.16, 2.92) are still at the level of the initial design (3.09, 2.82), i.e. the 78-parameter metric is not yet learned from 10-35 points.

**2. Bounds (toy A/Ci, `_final.npz`).** Fixed-zero k (1 of 20) are exactly 0; every active k is inside `param_bounds`. (28 of 570 active entries sit at z = +-1; they first exceeded lb or ub by at most 1.6e-16 relative, because k = exp(centre +- half_width) is rounded. `aci_problem` now clips k to the exact bounds, and the lead's final check found every k inside its bounds exactly.) All evaluated z satisfy z = B^+ B z to 3e-9 (they lie in the embedding) and `x_samples` = B z.

**3. Exact resume (Branin, seed 5, 10 initial points).** `--max-evals 13` (resume lands 3 proposals after a hyperparameter fit), then `--max-evals 20 --resume`, versus an uninterrupted `--max-evals 20`: the 30 chi^2 values and z vectors are identical (max abs difference 0.0), refit flags identical.

**4. Toy A/Ci end-to-end** (`--d 10 --n-init 10 --max-evals 20`, seed 7): 30 evaluations, 4 hyperparameter fits, 74 s optimizer time; best chi^2 4.18 (evaluation 16, BO) against 25.5 for the best of the 10 initial points (median initial 740, median BO 448).

**5. Polytope.** Largest max |B^+ y| of any SLSQP result before the final clip, over all test runs: 1 + 3.1e-9 (the core rejects 1 + 1e-6). No result needed the radial fallback.

**6. Prediction path.** The cached-Cholesky moment matching equals the reference-code path (`ALEBOGP.reference_call`, GPyTorch exact prediction) to 3.1e-13 (mean), 2.2e-13 (variance), 4.2e-14 (q = 3 covariance), 5e-12 (log-EI) and 3.4e-12 relative (log-EI gradient); n = 100, d = 10, 25 samples.

**Run time (d = 10, D = 100, synthetic data, 1 thread).**

| Step | n = 100 | n = 800 |
|---|---|---|
| one loss + gradient evaluation | 5 ms | 112 ms |
| one TNC fit from a random start (stops at the default cap of 570 evaluations) | 2.7 s | 32-67 s |
| one hyperparameter fit = 11 TNC fits (10 random + warm start) | about 30 s | about 6-11 min |
| Laplace Hessian (55 gradients) + samples | 0.5 s | 3.4 s |
| batch GP + prediction cache (every proposal) | 0.03 s | 0.7 s |
| one acquisition optimization (10 SLSQP / 512 raw) | 5.0 s | 7.3 s |

For 10,000 evaluations with the shared schedule (about 2,000 hyperparameter fits, about 1,860 of them at n = 800) this is roughly 190-340 h of hyperparameter fitting plus about 20 h of acquisition, i.e. 9-15 days on one core. The hyperparameter fit is the only prohibitive part (the paper reports about 43 s per iteration at n <= 200, Table S1). Knobs, in order of preference:
* `--fit-restarts 2`: 3 TNC fits per refit instead of 11 (about 3.7x faster). In the Branin runs the warm start was the best of the 11 fits in 7 of 21 refits, so the random restarts do find better optima at small n; expect a somewhat worse MAP metric now and then.
* `--fit-maxfun 200`: about 2.9x faster per TNC fit (TNC never converges within the default 570 evaluations anyway, so this truncates earlier).
* More threads (`SLURM_CPUS_PER_TASK`): the n = 800 Cholesky factorizations parallelize.
* Shared knobs (`--refit-every`, `--gp-max-points`) change every method and are not per-method options.
Both method knobs together cut the fit time about 10x (to roughly 1-1.5 days per 10,000-evaluation run). They are recorded in the run's settings and must be reported as deviations if used.

## References
* B. Letham, R. Calandra, A. Rai, E. Bakshy. Re-Examining Linear Embeddings for High-Dimensional Bayesian Optimization. NeurIPS 2020. https://arxiv.org/abs/2001.11659
* Ax 0.3.7 reference implementation (MIT): https://raw.githubusercontent.com/facebook/Ax/0.3.7/ax/models/torch/alebo.py, https://raw.githubusercontent.com/facebook/Ax/0.3.7/ax/models/random/alebo_initializer.py, https://raw.githubusercontent.com/facebook/Ax/0.3.7/ax/modelbridge/strategies/alebo.py
* Paper benchmark code: https://github.com/facebookresearch/alebo (`benchmarks/run_ax_benchmarks.py`)
* S. Ament et al. Unexpected Improvements to Expected Improvement for Bayesian Optimization. NeurIPS 2023 (log-EI). https://arxiv.org/abs/2310.20708
