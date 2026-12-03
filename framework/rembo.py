# rembo.py
"""
REMBO - Random EMbedding Bayesian Optimization
Wang, Hutter, Zoghi, Matheson & de Freitas, "Bayesian Optimization in a Billion Dimensions
via Random Embeddings", JAIR 55:361-387 (2016); arXiv 1301.1942 (first version IJCAI 2013).
Reference MATLAB code: https://github.com/ziyuw/rembo
Python / BoTorch re-implementation on the shared benchmark core (hdbo_core.py), applied to the
A/Ci fitting problem in aci_problem.py. Section numbers below refer to the JAIR paper.

What follows the paper
  * A in R^{D x d} with i.i.d. N(0, 1) entries, drawn once per run from --seed  (Sec. 3, Alg. 2)
  * Bayesian optimization over Y = [-sqrt(d), sqrt(d)]^d, i.e. epsilon = log(d)/sqrt(d) (Sec. 3)
  * f evaluated at p_X(A y). The problem is rescaled to X = [-1, 1]^D, where the Euclidean
    projection p_X onto the box is coordinate-wise clipping                        (Sec. 3)
  * squared-exponential kernel with unit amplitude and a single length scale l (Sec. 3.2).
    Default: the high-dimensional kernel k^D, distances between the clipped
    points p_X(A y), used by the paper for its applied experiments (Sec. 4.4, 4.5);
    --kernel ky gives the low-dimensional kernel k^d on y
  * zero prior mean; expected improvement (Sec. 2), written here for minimization
  * only l is learned: maximum marginal likelihood on [L, U], starting from [0.01, 50]
    (Sec. 3.3, Algorithm 3). Algorithm 3 is followed line by line: after each GP-based
    proposal y_{t+1}, C = C + 1 if the posterior std of the latent function at y_{t+1} is
    < t_sigma = 0.002, else C = 0; when C reaches 5, U = max(0.9 l, L), C = 0 and l is re-learned
    (with the new point in the data) before the next proposal. U only ever decreases
  * the GP is conditioned on every new observation                         (Algorithm 2)
Where the reference code differs from the paper, the paper is followed: the code uses
Y half-width max(1.5 log d, 1.5), GP-UCB as the default acquisition (sparse_opt.m), the
exploitation test sqrt(var) <= 2 sqrt(noise) and U = 0.9 l without the max with L (update_model.m).

Shared benchmark settings (hdbo_core.py; identical for all methods, see README_rembo.md)
  * l is re-learned on the first GP-based proposal and then every --refit-every (default 5)
    GP-based proposals counted from the last fit; Algorithm 3's extra re-learning is a forced
    refit (self.force_refit = True), after which the count restarts. Paper: first fit at t = 20,
    then at every t with t mod 20 = 0, plus Algorithm 3's re-learning
  * GP targets: log(chi^2 + 1e-6), standardized over the training set, minimized. t_sigma is
    therefore compared on the standardized scale, where the prior std is 1, as it is for the
    paper's unit-amplitude kernel
  * training set capped at 800 points (200 lowest chi^2 + most recent); initial design:
    n_init scrambled-Sobol points in Y (paper: not specified; reference code: one random point)

Other deviations
  * one embedding per run (seeds are the replicates); the paper recommends several independent
    embeddings, run interleaved (Sec. 3.1; k = 4 interleaved runs in Sec. 4.4 and 4.5)
  * EI is maximized in log space (BoTorch LogEI, same maximizer) with multi-start L-BFGS-B
    (paper: DIRECT and CMA-ES, best of the two)
  * the length-scale marginal likelihood is maximized by a 41-point grid in log l on [L, U],
    a bounded Brent search around the best grid point, and the previous l as a further
    candidate (warm start); the best of these is kept (paper: DIRECT and CMA-ES)
  * fixed noise variance 1e-6 on the standardized targets (paper: not specified; reference
    code: a fixed value from its configuration)
"""
import math
import warnings

import numpy as np
import torch
import gpytorch
from scipy.optimize import minimize_scalar

from botorch.models import SingleTaskGP
from botorch.acquisition.analytic import LogExpectedImprovement
from botorch.optim import optimize_acqf
from botorch.exceptions.warnings import InputDataWarning, OptimizationWarning, BadInitialCandidatesWarning
from gpytorch.means import ZeroMean

from hdbo_core import (BaseHDBO, Proposal, DTYPE, seeded_generator, sobol_design,
                       common_argparser, run_main)

# Y is the paper's [-sqrt(d), sqrt(d)]^d on purpose (the length-scale bounds refer to it),
# so BoTorch's advice to rescale inputs to the unit cube does not apply here.
warnings.filterwarnings("ignore", category=InputDataWarning)
# The clipping in p_X makes the acquisition surface piecewise smooth, so individual L-BFGS-B
# restarts sometimes stop early; BoTorch retries automatically. Keep these out of SLURM logs.
warnings.filterwarnings("ignore", category=OptimizationWarning)
warnings.filterwarnings("ignore", category=BadInitialCandidatesWarning)
warnings.filterwarnings("ignore", message="Optimization failed", category=RuntimeWarning)


# ------------------------------------------------------------------
# Kernel
# ------------------------------------------------------------------
class SEKernel(gpytorch.kernels.Kernel):
    """k(a, b) = exp(-||a - b||^2 / (2 l^2)): unit amplitude, one length scale l (paper, Sec. 3.2).

    With A given this is the paper's high-dimensional kernel k^D: the GP inputs are y in Y and
    distances are measured between p_X(A y) = clip(A y, -1, 1). Without A it is k^d on y.
    """

    has_lengthscale = True

    def __init__(self, A=None, **kwargs):
        super().__init__(**kwargs)
        self.register_buffer("A", A)

    def embed(self, y):
        return y if self.A is None else torch.clamp(y @ self.A.T, -1.0, 1.0)

    def forward(self, x1, x2, diag=False, **params):
        a = self.embed(x1).div(self.lengthscale)
        b = self.embed(x2).div(self.lengthscale)
        return torch.exp(-0.5 * self.covar_dist(a, b, square_dist=True, diag=diag, **params))


# ------------------------------------------------------------------
# REMBO
# ------------------------------------------------------------------
class REMBO(BaseHDBO):
    """Minimizes objective(z), z in [-1, 1]^D, by Bayesian optimization in y in Y, z = p_X(A y).

    GP inputs are y (x_dim = d). hypers = {"ell": length scale}.
    Algorithm-3 state (changed only in observe(), after an evaluation): U (current upper bound
    on l), C (consecutive GP-based proposals with posterior std < t_sigma), trace (one tuple per
    GP-based proposal: eval index, t, l, U, sigma, l re-learned for it, U cut after it).
    """

    method = "rembo"
    L_BOUND = 0.01    # paper, Sec. 3.3: [L, U] = [0.01, 50]
    U_START = 50.0
    N_GRID = 41       # grid points in log l for the length-scale search

    def __init__(self, objective, D, d, settings, seed, kernel="kx", y_box_scale=None,
                 t_sigma=0.002, c_max=5, noise_var=1e-6):
        if kernel not in ("kx", "ky"):
            raise ValueError("kernel must be 'kx' (high-dimensional k^D) or 'ky' (low-dimensional k^d)")
        if not 1 <= int(d) <= int(D):
            raise ValueError(f"need 1 <= d <= D (got d={d}, D={D})")
        if int(c_max) < 1 or float(t_sigma) <= 0:
            raise ValueError("need c_max >= 1 and t_sigma > 0")
        super().__init__(objective, D, x_dim=int(d), settings=settings, seed=seed)
        self.d = int(d)
        self.kernel = kernel
        # paper (Sec. 3): Y = [-sqrt(d), sqrt(d)]^d (epsilon = log(d)/sqrt(d))
        self.b = math.sqrt(self.d) if y_box_scale is None else float(y_box_scale)
        if not self.b > 0:
            raise ValueError("y_box_scale must be > 0")
        self.bounds = torch.tensor([[-self.b] * self.d, [self.b] * self.d], dtype=DTYPE)
        self.t_sigma, self.c_max = float(t_sigma), int(c_max)
        self.noise_var = float(noise_var)

        # paper (Sec. 3, Algorithm 2 line 1): A with i.i.d. N(0, 1) entries, drawn once from the seed
        self.A = torch.randn(self.D, self.d, generator=seeded_generator(self.seed), dtype=DTYPE)
        # shared setting: initial design = n_init scrambled-Sobol points in Y
        self.init_Y = sobol_design(self.s.n_init, self.bounds[0], self.bounds[1], seed=self.seed)

        # paper (Algorithm 3) state
        self.U = self.U_START      # current upper bound on the length scale
        self.C = 0                 # consecutive GP-based proposals with posterior std < t_sigma
        self.last_sigma = None     # posterior std at the last GP-based proposal (committed)
        self.n_U_cuts = 0
        self.trace = []            # per GP-based proposal: (i_eval, t, ell, U_used, sigma, refit, U_cut)

    # ---------------- mapping ----------------
    def y_to_z(self, Y):
        """paper: p_X(A y) on X = [-1, 1]^D (Euclidean projection onto a box = clipping)."""
        return torch.clamp(torch.as_tensor(Y, dtype=DTYPE) @ self.A.T, -1.0, 1.0)

    def _kernel_inputs(self, Y):
        """Points between which the kernel measures distances: p_X(A y) for k^D, y for k^d."""
        return self.y_to_z(Y) if self.kernel == "kx" else torch.as_tensor(Y, dtype=DTYPE)

    # ---------------- proposal (must not modify self) ----------------
    def suggest(self):
        if self.n_evals < self.s.n_init:
            y = self.init_Y[self.n_evals]
            return Proposal(x=y, z=self.y_to_z(y.view(1, -1)).view(-1).numpy(), phase="init")

        gps = self.prepare_model()
        # paper: expected improvement. Minimization: improvement = best_t - mu, i.e.
        # LogEI(maximize=False) with the lowest standardized target as incumbent.
        acq = LogExpectedImprovement(gps.model, best_f=gps.best_t, maximize=False)
        cand, _ = optimize_acqf(acq, bounds=self.bounds, q=1,
                                num_restarts=self.s.acq_restarts, raw_samples=self.s.acq_raw_samples)
        y = cand.detach().view(-1).to(DTYPE)
        # paper (Algorithm 3, line 4): posterior std of the latent function (no observation
        # noise) at the chosen point, under the model that proposed it; standardized scale
        with torch.no_grad():
            sigma = float(gps.model.posterior(y.view(1, -1)).variance.clamp_min(0).sqrt())
        ell = float(gps.hypers["ell"])
        return Proposal(
            x=y, z=self.y_to_z(y.view(1, -1)).view(-1).numpy(), phase="bo", gp_based=True,
            refit=gps.refit,
            commit={"hypers": gps.hypers, "model": gps.model, "last_sigma": sigma},
            info=f"l={ell:.4g} U={self.U:.4g} sigma={sigma:.3g}",
        )

    def observe(self, proposal, f):
        """paper (Algorithm 3, lines 4-14), applied after the evaluation has been recorded.

        Runs after the core has committed the proposal (self.hypers = the l used for it) and
        updated since_refit / force_refit, so a force_refit set here survives to the next proposal.
        """
        if not proposal.gp_based:
            return
        sigma = float(self.last_sigma)
        ell = float(self.hypers["ell"])
        U_used = self.U
        self.C = self.C + 1 if sigma < self.t_sigma else 0          # lines 4-8
        u_cut = self.C >= self.c_max                                # line 11 (C = c_max)
        if u_cut:
            self.U = max(0.9 * ell, self.L_BOUND)                   # line 12
            self.C = 0                                              # line 13
            self.n_U_cuts += 1
            self.force_refit = True     # line 15: re-learn l under the new U before the next proposal
        self.trace.append((self.n_evals - 1, self.n_gp_proposals, ell, U_used, sigma,
                           bool(proposal.refit), bool(u_cut)))

    # ---------------- GP ----------------
    def fit_hypers(self, X, t, init):
        """paper (Algorithm 3, line 15): l = argmax_{l in [L, U]} log p(t | X, l), U as it is now.

        deviation: the paper uses DIRECT and CMA-ES. Here: a 41-point grid in log l on [L, U],
        a bounded Brent search between the neighbours of the best grid point, and the previous l
        (clipped to [L, U]) as a further candidate; the candidate with the highest marginal
        likelihood is returned. Same model as build_model: zero mean, unit amplitude, fixed noise.
        """
        P = self._kernel_inputs(X)
        d2 = torch.cdist(P, P, compute_mode="donot_use_mm_for_euclid_dist").pow(2)
        n = P.shape[0]
        eye = torch.eye(n, dtype=DTYPE)

        def neg_mll(log_ell):
            K = torch.exp(-0.5 * d2 / math.exp(2.0 * log_ell)) + self.noise_var * eye
            for jitter in (0.0, 1e-8, 1e-6, 1e-4):
                Lc, info = torch.linalg.cholesky_ex(K + jitter * eye if jitter else K)
                if int(info) == 0:
                    break
            else:
                return float("inf")
            alpha = torch.cholesky_solve(t, Lc)
            return float(0.5 * (t * alpha).sum() + torch.log(torch.diagonal(Lc)).sum()
                         + 0.5 * n * math.log(2.0 * math.pi))

        lo, hi = math.log(self.L_BOUND), math.log(self.U)
        if hi <= lo:
            return {"ell": float(self.L_BOUND)}
        grid = np.linspace(lo, hi, self.N_GRID)
        vals = np.array([neg_mll(g) for g in grid])
        i = int(np.argmin(vals))
        cands = [(float(vals[i]), float(grid[i]))]
        a, b = grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]
        if b > a:
            res = minimize_scalar(neg_mll, bounds=(a, b), method="bounded", options={"xatol": 1e-3})
            if np.isfinite(res.fun):
                cands.append((float(res.fun), float(res.x)))
        if init is not None:   # warm start: never return a worse l than the current one
            g0 = min(max(math.log(float(init["ell"])), lo), hi)
            cands.append((neg_mll(g0), g0))
        best = min(cands)[1]
        return {"ell": float(math.exp(best))}

    def build_model(self, X, t, hypers):
        """Zero-mean GP, SE kernel with length scale hypers["ell"], signal variance 1, noise 1e-6."""
        kern = SEKernel(A=self.A if self.kernel == "kx" else None).to(DTYPE)
        kern.lengthscale = torch.tensor(float(hypers["ell"]), dtype=DTYPE)
        gp = SingleTaskGP(
            train_X=X,
            train_Y=t,
            train_Yvar=torch.full_like(t, self.noise_var),
            covar_module=kern,
            mean_module=ZeroMean(),
            outcome_transform=None,
        ).to(DTYPE)
        gp.eval()
        return gp

    # ---------------- reporting ----------------
    def config(self):
        return {"D": self.D, "d": self.d, "seed": self.seed, "kernel": self.kernel,
                "y_box_half_width": self.b, "L": self.L_BOUND, "U_start": self.U_START,
                "t_sigma": self.t_sigma, "c_max": self.c_max, "noise_var": self.noise_var}

    def mapping(self):
        """Saved as results["map_<key>"]. Per-evaluation arrays are NaN / 0 for design points."""
        n = self.n_evals
        ell, U, sigma = np.full(n, np.nan), np.full(n, np.nan), np.full(n, np.nan)
        cut = np.zeros(n, dtype=bool)
        for (i, _t, l_, u_, s_, _r, c_) in self.trace:
            ell[i], U[i], sigma[i], cut[i] = l_, u_, s_, c_
        return {"A": self.A.numpy().copy(), "Y_bounds": self.bounds.numpy().copy(),
                "ell": ell, "U": U, "sigma": sigma, "U_cut": cut}

    def describe_state(self):
        ell = float("nan") if self.hypers is None else float(self.hypers["ell"])
        return f"l={ell:.4g} U={self.U:.4g} C={self.C} U-cuts={self.n_U_cuts}"


# ------------------------------------------------------------------
# Command line
# ------------------------------------------------------------------
def main():
    ap = common_argparser("REMBO (Wang et al. 2016) for A/Ci parameter fitting")
    g = ap.add_argument_group("REMBO (method-specific)")
    g.add_argument("--d", type=int, default=10, help="embedding dimension")
    g.add_argument("--kernel", choices=["kx", "ky"], default="kx",
                   help="kx: high-dimensional kernel k^D on p_X(Ay) (paper, Sec. 3.2); ky: low-dimensional kernel k^d on y")
    g.add_argument("--y-box-scale", type=float, default=None,
                   help="half-width of Y (default sqrt(d), as in the paper)")
    g.add_argument("--t-sigma", type=float, default=0.002,
                   help="Algorithm 3: posterior-std threshold (standardized scale) that counts as exploiting (paper: 0.002)")
    g.add_argument("--c-max", type=int, default=5,
                   help="Algorithm 3: consecutive exploiting proposals before U = max(0.9 l, L) (paper: 5)")
    args = ap.parse_args()

    def make(problem, settings, a):
        return REMBO(problem, D=problem.D, d=a.d, settings=settings, seed=a.seed, kernel=a.kernel,
                     y_box_scale=a.y_box_scale, t_sigma=a.t_sigma, c_max=a.c_max)

    run_main(args, method_label="REMBO (Wang et al. 2016)", run_tag=f"rembo_{args.kernel}_d{args.d}",
             make_optimizer=make)


if __name__ == "__main__":
    # Run through the importable module, so saved objects are recorded as rembo.REMBO rather than
    # __main__.REMBO and load_workspace() works from any script or notebook.
    import rembo as _module
    _module.main()
