# REMBO

Wang, Hutter, Zoghi, Matheson & de Freitas, "Bayesian Optimization in a Billion Dimensions via Random Embeddings", *JAIR* 55:361-387 (2016), arXiv:1301.1942. Section numbers below refer to this JAIR version.

## Quick start

```bash
# Check on a synthetic problem (Branin hidden in D = 100; minimum 0). About 30 s.
python rembo.py --test-problem branin --test-D 100 --d 2 --n-init 10 --max-evals 50 --seed 1 --out-dir runs

# A/Ci problem (defaults: --n-init 100 --max-evals 10000 --kernel kx)
python rembo.py --dataset-xlsx dataset.xlsx --d 10 --seed 246 --problem-seed 0 --out-dir runs

# Resume: rerun the same command with --resume (--max-evals may be raised; the other settings must match)
python rembo.py --dataset-xlsx dataset.xlsx --d 10 --seed 246 --problem-seed 0 --out-dir runs --resume
```

On the cluster, use the shared `run_hdbo.slurm` (same for all methods). It resubmits with `--resume` and relies on the SIGTERM save.

## What stays as in the publication

| Component | Publication / reference code | This code | Source |
|---|---|---|---|
| Random embedding | A in R^{D x d}, entries i.i.d. N(0, 1), drawn once | Same. Drawn from `--seed` with a private generator (`seeded_generator`), so A depends on the seed only | Sec. 3; Algorithm 2 line 1; `highdim_opt.m` (`A = randn(high_dim, dim)`) |
| Low-dimensional search space | Y = [-sqrt(d), sqrt(d)]^d (epsilon = log(d)/sqrt(d)) | Same (`--y-box-scale` default sqrt(d)). The reference code uses half-width max(1.5 log d, 1.5); the paper is followed | Sec. 3 (paragraph after the theorem on Y) |
| Point evaluated | f(p_X(A y)), where p_X is the Euclidean projection onto the box X | X = [-1, 1]^D, so p_X(A y) = clip(A y, -1, 1); `aci_problem` maps z = -1 / +1 to ln lb / ln ub | Sec. 3; `highdim_opt.m` (`generic_map`: clip to [-1, 1], then rescale, log for log-scaled parameters) |
| Kernel | Squared exponential with unit amplitude and one length scale l. Two variants: k^d on y, and k^D on p_X(A y) (distances between clipped points in X). k^D was used for the applied experiments | Same. Default `--kernel kx` = k^D; `--kernel ky` = k^d | Sec. 3.2; k^D in Sec. 4.4 and 4.5; `highdim_opt.m` (`covSEard` with all length scales tied, signal sd 1) |
| GP prior mean | Zero | Zero (on the standardized targets, see Shared settings) | Sec. 2; `init_model.m` (`prior_mean = 0`) |
| Acquisition | Expected improvement over the best observation (the paper maximizes f) | Expected improvement for minimization: improvement = best_t - mu, `LogExpectedImprovement(maximize=False, best_f=min t)`. The reference code's default is GP-UCB; the paper is followed | Sec. 2; `sparse_opt.m`, `acq.m` |
| Hyperparameters | Only l is learned, by maximizing the log marginal likelihood on [L, U]; [L, U] starts at [0.01, 50] | Same | Sec. 3.3, Algorithm 3; `init_model.m` (`hyper_bound = log([0.01, 50])`) |
| Exploitation test | After proposing y_{t+1}: C = C + 1 if the posterior std at y_{t+1} is < t_sigma = 0.002, else C = 0. The std is of the latent function; the paper's predictive variance has no noise term | Same, with the std from the model that proposed y_{t+1} and no observation noise. The comparison is on the standardized scale, where the prior sd is 1, as with the paper's unit-amplitude kernel. The reference code tests sqrt(var) <= 2 sqrt(noise); the paper is followed | Algorithm 3 lines 3-8; `update_model.m` |
| Upper-bound update | When C = 5: U = max(0.9 l, L), C = 0, and l is re-learned (with the new point in the data) before the next proposal. U never increases | Same. `observe()` sets U and C and forces a refit for the next proposal. The reference code omits the max with L; the paper is followed | Algorithm 3 lines 9-15 |
| Data | The GP is conditioned on every new observation | Same: every new point is in the GP before the next proposal | Algorithm 2 line 6 |

A consequence of the paper's Y worth knowing when reading results: for y uniform in Y, most coordinates of A y are outside [-1, 1] and get clipped. We measured 68% for d = 5 and 85% for d = 10 (D = 100), and 65% for d = 5, D = 19. So most evaluated k sit on a face of their box. In the toy A/Ci run, 70% of the active k in the evaluated points were exactly at lb or ub. This is REMBO as published, not a bug. It is also why a larger d is not automatically better (see Verification).

## Shared benchmark settings

| Setting | Value | REMBO publication |
|---|---|---|
| Initial design | 100 scrambled-Sobol points in the method's own search space (`--n-init 100`) | Not specified in the paper. The reference code starts from one point (uniform in [-1, 1]^d in `highdim_opt.m`; y = 0 in the Branin demo) |
| Budget | `--n-init` + `--max-evals` evaluations (default 100 + 10,000); TuRBO's restart designs count against it | Fixed per experiment, e.g. 500 evaluations split over k interleaved runs (Sec. 4.2) |
| GP target | standardized log(chi^2 + 1e-6); failed simulations (chi^2 = inf) get the worst finite value | Raw function values: no transform, no standardization (paper silent; the reference code models raw f) |
| New data | every new point is in the GP before the next proposal (GP rebuilt every iteration) | Same (Algorithm 2 line 6; the reference code updates the Cholesky factor by one row) |
| Hyperparameter re-optimization | on the first GP-based proposal, then every 5 GP-based proposals (`--refit-every 5`); plus forced refits where the method requires one (TuRBO restart, REMBO Algorithm 3). How each fit is started is part of the method's own fitting procedure and follows its publication / reference code (see the method's rows) | l starts at a given value. It is re-learned at every t with t mod 20 = 0 (first at t = 20) and whenever Algorithm 3 fires, by a global search (DIRECT and CMA-ES) |
| GP training set | all points up to 800; beyond that the 200 lowest-chi^2 points plus the 600 most recent (fewer if they overlap) (`--gp-max-points 800 --gp-keep-best 200`); TuRBO: applied within the current trust region's data | All points |
| Acquisition optimizer effort | 10 local optimizations started from the best of 512 raw samples (`--acq-restarts 10 --acq-raw-samples 512`) wherever a continuous acquisition is optimized | DIRECT and CMA-ES, best of the two (the reference code uses DIRECT followed by `fminsearch`) |
| Saving | whole workspace every 20 evaluations (`--save-every 20`), on SIGTERM and on Python errors; exact resume with `--resume`; per-evaluation CSV; the A/Ci curve of every evaluation is stored | Not part of the method (the reference code saves A and the model every 5 iterations, plus a text log) |

Every evaluated k stays inside its bounds because REMBO evaluates p_X(A y) = clip(A y, -1, 1) in [-1, 1]^D, which `aci_problem` maps into [ln lb, ln ub] (the core also checks every proposal). Parameters fixed at 0 are not part of D.

## Deviations from the publication

| What | Publication / reference code | This code | Why | Expected effect |
|---|---|---|---|---|
| Number of embeddings | Several independent embeddings, run interleaved, guard against an embedding that misses the optimum (Sec. 3.1). k in {1, 2, 4, 5, 10} interleaved runs sharing 500 evaluations were studied (Sec. 4.2, Table 1); k = 4 was used in Sec. 4.4 and 4.5 | One embedding per run; seeds are the replicates | Same one-run structure for every method in the benchmark. The interleaved result can be formed afterwards (k seeds with budget/k each; take the best) | A single run fails when its embedding does not contain a good point (paper, Branin d = 2: 13 of 50 runs). Larger spread between seeds than with interleaving |
| When l is re-learned (shared) | First at t = 20 from a given initial l, then when t mod 20 = 0 (absolute count), plus Algorithm 3 | First GP-based proposal, then every 5 GP-based proposals counted from the last fit; a forced Algorithm-3 refit restarts the count | Shared refit schedule | l tracks the data more closely (more fits, slightly more time); no fixed initial l is needed |
| GP target (shared) | Raw f with a unit-amplitude kernel | Standardized log(chi^2 + 1e-6) | Shared; chi^2 spans orders of magnitude | Unit amplitude and t_sigma keep their meaning relative to prior sd 1. On problems with a zero minimum (Branin), the log creates a sharp funnel, and the fitted l shrinks as points cluster there. Proposals then have high posterior sd (median about 0.9), so Algorithm 3 rarely fires |
| Training-set cap (shared) | All points | 200 best + 600 most recent beyond 800 points | Shared; bounds the O(n^3) cost over 10,000 evaluations | Only matters after 800 evaluations |
| Initial design (shared) | Not specified; the reference code uses one point | 100 scrambled-Sobol points in Y | Shared | Better first GP; 100 evaluations not chosen by EI |
| EI computed in log space (shared) | EI | BoTorch `LogExpectedImprovement` | Numerically stable where EI underflows | Same maximizer |
| Acquisition optimizer (shared effort) | DIRECT and CMA-ES, best of the two | BoTorch `optimize_acqf`: 512 raw samples, 10 L-BFGS-B restarts (gradients pass through the clip; the k^D surface is piecewise smooth) | Shared effort setting | The EI maximum is sometimes missed. At 6 saved run states the returned log EI was below the best of 200,000 random y by 0.0-0.6 for k^D (5 states) and by 2.4 for k^d with a very short l (a needle-shaped EI) |
| Length-scale optimizer | DIRECT and CMA-ES (the reference code uses DIRECT only) | 41-point grid in log l on [L, U], bounded Brent search around the best grid point, and the previous l as a further candidate (warm start); the best is kept | 1-D problem; deterministic and cheap | Checked within 0.5% of a 4001-point scan; negligible |
| Observation noise | Paper: not specified (noise-free formulas). Reference code: a fixed configured value (1e-5 for lpsolve, 1e-10 in the Branin demo) | Fixed variance 1e-6 on the standardized targets | Numerical stability; the simulator is deterministic | Negligible. The latent posterior sd at an evaluated point is then about 0.001, so t_sigma = 0.002 flags proposals essentially on top of existing data. This equals the reference code's own threshold 2 sqrt(noise) at this noise level |

## Method-specific options

| Flag | Default | Meaning |
|---|---|---|
| `--d` | 10 | Embedding dimension d (1 <= d <= D) |
| `--kernel` | `kx` | `kx`: high-dimensional kernel k^D on p_X(A y) (distances in X). `ky`: low-dimensional kernel k^d on y |
| `--y-box-scale` | sqrt(d) | Half-width of Y. The default is the paper's; change it only for experiments |
| `--t-sigma` | 0.002 | Algorithm 3 threshold on the latent posterior sd at the proposed point (standardized scale) |
| `--c-max` | 5 | Algorithm 3: consecutive proposals below `--t-sigma` before U = max(0.9 l, L) and a forced refit |

Fixed constants (class attributes of `REMBO`): L = 0.01, starting U = 50, noise variance 1e-6, 41 grid points for the length-scale search. All shared flags are listed by `python rembo.py --help`.

## Output files

The run id is `rembo_<kernel>_d<d>_seed<seed>_ps<problem-seed>`, plus `_<test-problem><D>` for test problems, or `--run-id`.

* `<run-id>_latest.pkl`: the whole workspace. Written every `--save-every` evaluations, on SIGTERM and on Python errors; `--resume` reads it.
* `<run-id>_final.pkl`: the same at the end of the run. `<run-id>_final.npz` holds `ws["results"]` as plain arrays (numpy only). With `--milestone-every N`, also `<run-id>_eval_NNNNN.pkl` / `.npz`.
* `.npz` / `ws["results"]` keys:
  * `method`, `z_samples` (n x D: evaluated points in [-1, 1]^D), `x_samples` (n x d: the GP inputs y)
  * `chi2`, `best_chi2_so_far`, `phase` (`init` / `bo`), `opt_seconds`, `eval_seconds`, `hyper_refit`
  * `best_index`, `best_chi2`, `best_z`, `k_samples`, `best_k`, `param_bounds`, `active_mask`
  * A/Ci only: `true_k`, `co2_range`, `targetACi`, `sigma_array`, `anet_curves` (n x 12), `rmse`, `wrmse`
  * REMBO: `map_A` (D x d), `map_Y_bounds` (2 x d), and per evaluation (NaN / False for design points) `map_ell` (length scale used), `map_U` (upper bound in force), `map_sigma` (latent posterior sd at the proposed point, standardized scale), `map_U_cut` (Algorithm 3 cut U after this evaluation)
* `<run-id>_history.csv` columns: `eval, phase, chi2, best_chi2_so_far, rmse, opt_seconds, sim_seconds, hyper_refit, info`. For REMBO, `info` is `l=... U=... sigma=...`.

Loading (`rembo.py`, `hdbo_core.py` and `aci_problem.py` must be importable):

```python
from hdbo_core import load_workspace
ws = load_workspace("runs/rembo_kx_d10_seed246_ps0_final.pkl")
opt, res = ws["optimizer"], ws["results"]      # also ws["problem"], ws["run_info"], ws["rng"], ws["environment"]
opt.A, opt.hypers["ell"], opt.U, opt.C, opt.trace  # trace: (eval index, t, l, U, sigma, refit, U cut) per BO step
X, t, *_ = opt.training_data(); gp = opt.build_model(X, t, opt.hypers)   # rebuild the last GP
import numpy as np; r = np.load("runs/rembo_kx_d10_seed246_ps0_final.npz")  # without the code
```

## Changes relative to your previous rembo.py

* **Shared core.** Moved onto `hdbo_core.py`, so the loop, budget, target transform, training-set cap, saving/resume, logging and CSV are the same code for all methods; `rembo.py` now contains only the method. Renamed outputs: workspace key `ws["rembo"]` is now `ws["optimizer"]`; results `y_samples` are now `x_samples`, and `A` is now `map_A`. Milestones are named by evaluation (`_eval_NNNNN`) instead of BO iteration (`_iter_NNNNN`).
* **Refit schedule.** `--gp-refit-every 20` (re-learn at every BO iteration t with t mod 20 = 0) is replaced by the shared `--refit-every 5` (every 5 GP-based proposals counted from the last fit). Algorithm 3 is kept unchanged; its extra re-learning is now a forced refit (`force_refit`). The previous handling of that, `_pending_relearn`, is no longer needed.
* **A/Ci curves.** The curve of every evaluation is now stored (`anet_curves`, `rmse`, `wrmse`; `rmse` also in the CSV). The CSV now also records optimizer and simulation time separately, the refit flag, and l / U / sigma.
* **SLURM.** `run_rembo_prev.slurm` is replaced by the shared `run_hdbo.slurm` written by the lead.
* **Budget.** Meaning unchanged: `--max-evals` = evaluations after the initial design.
* **Resume check.** Stricter: every argument except `--max-evals`, the saving options, `--out-dir`, `--dataset-xlsx` and `--run-id` must match the checkpoint (previously only d, seed, kernel and n_init were checked).
* **Fixed or added in this build:**
  * The length-scale search also evaluates the previous l (warm start), so a refit never returns a worse l than the current one.
  * The Algorithm 3 state is saved per evaluation (`map_ell`, `map_U`, `map_sigma`, `map_U_cut`), and the embedding box as `map_Y_bounds`.
  * `d <= D` is checked.
  * The docstring now gives section references and states where the reference code differs from the paper (Y half-width, GP-UCB, exploitation test, U without the max with L).
  * The single-embedding deviation (no interleaving) is now documented.
  * The previous file's Algorithm 3 logic and EI sign were correct and are unchanged.

## Verification

All runs: 2 shared CPU cores, one torch thread. Scripts and logs are in the scratch folder `rembo/`.

**1. Unit checks** (`unit_checks.py`, all passed):

* The GP's kernel matrix equals exp(-||p - q||^2 / 2l^2):
  * on p = clip(A y) for `kx`: max difference 1.4e-14 (61% of coordinates clipped in the test points)
  * on p = y for `ky`: max difference 1.8e-15
* Posterior mean and variance equal the zero-mean formulas with noise 1e-6. The variance is the latent one: sd at a training point is 1.0e-3, below t_sigma.
* Two y far apart that clip to the same point of X have k^D = 1.
* The EI direction is right: `LogEI(maximize=False)` is larger next to the lowest target than next to the highest (kx: -2.46 vs -69.96; ky: -1.96 vs -502.2).
* The l search is within 0.5% of a 4001-point scan (kx 2.308 vs 2.310; ky 0.8924 vs 0.8918), and returns l = U when U is below the optimum.
* `suggest()` leaves the pickled state byte-identical in 20 calls per kernel. The calls cover design, refit, non-refit and forced-refit proposals.

**2. Sign / direction and correctness: Branin in D = 100** (`--n-init 10 --max-evals 50`, 60 evaluations; best chi^2, minimum 0):

| Seed | REMBO kx, d = 2 | Sobol | REMBO kx, d = 4 | REMBO kx d = 2, sign deliberately flipped |
|---|---|---|---|---|
| 1 | 0.00157 | 1.65 | 1.55 | 2.09 |
| 2 | 0.000357 | 0.315 | 3.19 | 1.12 |
| 3 | 0.00511 | 0.0822 | 1.55 | 3.73 |
| 4 | 0.0112 | 0.530 | 1.57 | - |
| 5 | 0.592 | 3.76 | 0.0066 | - |
| median | **0.0051** | 0.53 | 1.55 | 2.09 |

* **REMBO d = 2 vs Sobol.** d = 2 = d_e is the paper's Branin setting. It beats Sobol in 5 of 5 seeds, and the median is 100 times lower. The median chi^2 of its BO evaluations is 0.13-6.9, against 30-43 for Sobol.
* **Flipped-sign control.** Monkey-patched to `maximize=True`, the run never improves on its initial design. The median chi^2 of its BO evaluations rises to 63-147. The sign is therefore right.
* **`--kernel ky`** (d = 2, seed 1): 0.00064.
* **d = 4 is not a code error; the embedding is the limit.**
  * With d = 4 only 7-26% of Y maps both Branin coordinates inside the box (d = 2: 33-99%).
  * Three of five runs stall at 1.545-1.566. The minimum of Branin along the edge x1 = 10 is 1.5453, so these runs sit on that edge.
  * Random search inside the same embeddings reaches a median best of 1.6-1.9 in 60 evaluations, so REMBO still does better than random search within its embedding.
  * At 160 evaluations: seed 1 still 1.545 (Sobol 0.203), seed 3 0.0158 (Sobol 0.082).
  * Diagnosis for seed 1: at the true good region the GP posterior stays at the prior (mean about 0, sd 0.4-0.9). The nearest evaluated points are 1.2-3 away in X, against l = 2.1, so EI favours unexplored corners.

**3. Hartmann6 in D = 100** (d = 6, 60 evaluations, seeds 1-3):

| | Seed 1 | Seed 2 | Seed 3 |
|---|---|---|---|
| REMBO | 0.807 | 1.70 | 3.01 |
| Sobol | 1.72 | 1.58 | 1.30 |

No clear winner. With d = 6 only 0.02-0.05% of Y keeps all six effective coordinates inside the box, and the best of 30,000 random y in these embeddings is 0.62-0.68. Random search inside the same embeddings reaches a median of 2.6-2.9 in 60 evaluations.

**4. Algorithm 3** (`check_alg3.py` replays C, U, the cut flags and the refit flags from the saved trace; the shared schedule plus forced refits):

* Paper settings on Branin: no cut, since no proposal had sd < 0.002 (median 0.95). Replay consistent.
* `--t-sigma 1.01` (every proposal counts), 40 BO steps: 8 cuts. U went 50 -> 0.659 -> 0.340 -> 0.0885 -> 0.0708 -> ... -> 0.0464. Every cut was followed by a forced refit with l <= new U.
* `--t-sigma 0.95`: 3 cuts, 9 fits, with cuts mixed into the periodic schedule.
* The replay matched exactly in all runs.

**5. Bounds** (toy A/Ci, D = 19 active, 1 fixed at 0, d = 5, 40 evaluations; from `_final.npz`):

* Every active k is within `param_bounds`, and the fixed k is exactly 0.
* Max |z| = 1.0; 69% of z coordinates are at ±1.

**6. Exact resume.** Four cases. In each, the resumed run matches the uninterrupted run: max |chi^2 difference| = 0, and z, refit flags, Algorithm 3 trace, U, C and the number of fits are identical.

| Case | Setup | Checkpoint |
|---|---|---|
| (a) | Branin d = 2 seed 4; `--max-evals 13`, then `30 --resume`, vs `30` | Between fits (last fit at GP proposal 11, next due at 16) |
| (b) | As (a) with `--t-sigma 1.01 --c-max 3`, A = 12 | Taken right after a U cut, with a forced refit pending (`force_refit=True`, `since_refit=3`) |
| (c) | Toy A/Ci d = 5; 13, then 22 | Standard |
| (d) | Branin; SIGTERM, then `--resume` | Saved after evaluation 37, resumed to 40 |

**7. Toy A/Ci end-to-end** (d = 5, seed 1, 10 + 30 evaluations):

* Best chi^2 10.70; the best initial-design point was 97.9. Sobol at the same budget: 17.4.
* Optimizer 32 s, simulations 10.5 s.
* 6 hyperparameter fits, no Algorithm 3 cut.

## References

* Z. Wang, F. Hutter, M. Zoghi, D. Matheson, N. de Freitas. Bayesian Optimization in a Billion Dimensions via Random Embeddings. *Journal of Artificial Intelligence Research* 55:361-387, 2016. arXiv:1301.1942, https://arxiv.org/abs/1301.1942 (conference version: IJCAI 2013).
* Reference MATLAB code: https://github.com/ziyuw/rembo (files cited: `src/highdim_opt.m`, `src/init_model.m`, `src/update_model.m`, `src/sparse_opt.m`, `src/acq.m`, `demos/branin/testBranin.m`).
* S. Ament, S. Daulton, D. Eriksson, M. Balandat, E. Bakshy. Unexpected Improvements to Expected Improvement for Bayesian Optimization. NeurIPS 2023 (LogEI, used via BoTorch `LogExpectedImprovement`).
* BoTorch: https://botorch.org; GPyTorch: https://gpytorch.ai
