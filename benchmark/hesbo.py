# hesbo.py
"""
HeSBO - Hashing-enhanced Subspace Bayesian Optimization (HeSBO-EI)
Nayebi, Munteanu & Poloczek, "A Framework for Bayesian Optimization in Embedded Subspaces",
Proceedings of the 36th International Conference on Machine Learning (ICML 2019), PMLR 97:4752-4761,
https://proceedings.mlr.press/v97/nayebi19a.html (paper + supplementary material).
Reference code by the authors: https://github.com/aminnayebi/HesBO (count_sketch.py = HeSBO main loop,
REMBO.py = EI, experiments.py = settings of the HeSBO experiments).
Python / BoTorch re-implementation on the shared benchmark core (hdbo_core.py), applied to the
A/Ci fitting problem in aci_problem.py. README_hesbo.md has the full comparison.

As in the publication
  * count-sketch embedding (paper, Algorithm 2): every coordinate i of X gets a bucket h(i), uniform in
    {0, ..., d-1}, and a sign s(i), uniform in {-1, +1}, drawn once. Here they are drawn independently
    (fully random, which includes the paper's pairwise / 4-wise independence) from the seed alone, as
    the reference code draws them fully at random (np.random.choice)
  * x_i = s(i) * y_h(i)  (paper, Algorithm 3; reference code: back_projection)
  * search box Y = [-1, 1]^d (paper, Sect. 2.1 and supplement Table 2; reference code: box_size = 1).
    Every y in Y maps into X = [-1, 1]^D, so no clipping or projection is ever needed
  * GP on y (paper, Algorithm 1): Matern-5/2 kernel with ARD length scales (supplement Table 2
    "Matern 5/2-ARD"; reference code: GPy Matern52, ARD=True in experiments.py) times a learned signal
    variance, Gaussian noise variance learned and initialized at 1e-3 (reference code:
    m.likelihood.variance = 1e-3), constant mean (supplement Sect. D; the reference code has a zero
    mean: the paper is followed)
  * hyperparameters by maximum marginal likelihood without priors: L-BFGS-B warm-started from the
    current values, at most 1000 iterations and 1000 function evaluations, scipy's default
    tolerances, whatever L-BFGS-B returns is kept (reference code: GPy m.optimize(); supplement
    Table 2: GPy 1.9.2). Default (first-fit) values are GPy's (length scales 1, signal variance 1)
    and the reference code's noise 1e-3
  * the GP is conditioned on every new observation (paper, Algorithm 1; reference code: m.set_XY)
  * expected improvement (paper Sect. 3: HeSBO-EI), optimized by L-BFGS-B using its gradient
    (supplement Sect. D; the reference code takes the best of 2000 Latin-hypercube points instead:
    the paper is followed)

Deviations (reasons and expected effects in README_hesbo.md)
  * shared benchmark settings: initial design = n_init scrambled-Sobol points in Y, also a
    space-filling design as Algorithm 1 asks (supplement Table 2: 10 Latin-hypercube points), GP targets = standardized log(chi^2 + 1e-6) (reference code:
    raw objective values), training set capped at 800 points, hyperparameters re-optimized on the
    first GP-based proposal and then every 5 GP-based proposals (reference code: every 5 iterations
    while i + initial_n <= 25, then every 20; the paper does not say)
  * EI is computed as log-EI (BoTorch LogExpectedImprovement) on the latent function (reference code:
    EI with the predictive variance including the noise variance); the L-BFGS-B maximization uses
    the shared effort, 10 starts chosen from 512 raw points (the paper gives no number)
  * noise variance bounded below by 1e-6 (GPy: positive only) for numerical safety
  * the marginal likelihood is GPyTorch's (divided by the number of points; GPy uses the sum): same
    maximizer, only the L-BFGS-B gradient tolerance 1e-5 applies to the averaged value (in 26 test
    fits the summed log-likelihood reached differed by at most 5e-5)
  * every hyperparameter re-optimization runs L-BFGS-B from the previous values (as GPy, and the
    shared warm-start rule) AND from the default values, and keeps the higher marginal likelihood
    (reference code: warm start only). A warm start alone can be trapped for good in a degenerate
    white-noise optimum (seen on Hartmann6 and Branin in D = 100; README_hesbo.md, Verification)
  * a hyperparameter fit that fails numerically is skipped; if both fail, the starting values are
    kept (logged) instead of ending the run
"""
import math
import warnings

# linear_operator (imported by gpytorch) triggers a torch.jit deprecation notice at import time.
warnings.filterwarnings("ignore", message=r".*torch\.jit\.script.*deprecated", category=FutureWarning)

import numpy as np
import torch
import gpytorch
from gpytorch.constraints import GreaterThan
from gpytorch.kernels import MaternKernel, ScaleKernel
from gpytorch.likelihoods import GaussianLikelihood
from gpytorch.means import ConstantMean
from gpytorch.mlls import ExactMarginalLogLikelihood

from botorch.models import SingleTaskGP
from botorch.optim.fit import fit_gpytorch_mll_scipy
from botorch.acquisition.analytic import LogExpectedImprovement
from botorch.optim import optimize_acqf
from botorch.exceptions.warnings import InputDataWarning, OptimizationWarning

from hdbo_core import BaseHDBO, Proposal, DTYPE, common_argparser, run_main, seeded_generator, sobol_design

# ------------------------------------------------------------------
# Constants of the method
# ------------------------------------------------------------------
BOX = 1.0                 # paper / reference code (box_size = 1): Y = [-1, 1]^d
NOISE_INIT = 1e-3         # reference code: m.likelihood.variance = 1e-3 before the first optimize()
NOISE_LOWER = 1e-6        # deviation: lower bound on the noise variance for numerical safety (GPy: > 0)
LENGTHSCALE_INIT = 1.0    # GPy Matern52 default (lengthscale=None -> ones(input_dim))
OUTPUTSCALE_INIT = 1.0    # GPy Matern52 default (variance=1.)
# GPy m.optimize() = paramz opt_lbfgsb = scipy fmin_l_bfgs_b(maxfun=1000, maxiter=1000) with scipy's
# default tolerances (factr = 1e7, pgtol = 1e-5), which are also scipy.optimize.minimize's defaults.
LBFGSB_OPTIONS = {"maxiter": 1000, "maxfun": 1000}
# Exact (Cholesky) GP linear algebra at any training-set size, as in GPy. (GPyTorch would switch to
# iterative solvers above 800 points; that only matters if --gp-max-points is raised.)
MAX_CHOLESKY = 1_000_000


# ------------------------------------------------------------------
# HeSBO
# ------------------------------------------------------------------
class HeSBO(BaseHDBO):
    """HeSBO-EI. GP inputs x = y in [-1, 1]^d; evaluated point z = sign * y[h] in [-1, 1]^D."""

    method = "hesbo"

    def __init__(self, objective, D, d, settings, seed):
        super().__init__(objective, D, x_dim=d, settings=settings, seed=seed)
        self.d = int(d)
        if self.d < 1:
            raise ValueError("d must be >= 1")

        # paper, Algorithm 2 / reference code (count_sketch.RunMain): for every coordinate of X a bucket
        # h(i) uniform in {0..d-1} and a sign s(i) uniform in {-1, +1}, drawn once. A private generator
        # seeded with the optimizer seed alone makes the embedding reproducible and independent of
        # anything else that uses the global random state.
        g = seeded_generator(self.seed)
        self.h = torch.randint(0, self.d, (self.D,), generator=g).numpy().astype(np.int64)
        self.sign = (2 * torch.randint(0, 2, (self.D,), generator=g) - 1).to(DTYPE).numpy()
        self.bucket_size = np.bincount(self.h, minlength=self.d)

        self.lower = np.full(self.d, -BOX)
        self.upper = np.full(self.d, BOX)
        # Shared initial design in Y (supplement Table 2 / reference code: Latin hypercube in Y).
        self.Y0 = sobol_design(self.s.n_init, self.lower, self.upper, seed=self.seed).numpy()

        if self.n_empty_buckets:
            # Harmless: such a y coordinate changes no z, so the GP gives it a long length scale and
            # the search effectively runs in d - n_empty dimensions. Reported so that d can be chosen.
            print(f"[info] HeSBO: {self.n_empty_buckets} of d={self.d} buckets receive none of the D={self.D} "
                  f"coordinates (y coordinates {np.flatnonzero(self.bucket_size == 0).tolist()} have no effect)",
                  flush=True)

    # ---------------- embedding ----------------
    def embed(self, y):
        """z = s * y[h]  (paper, Algorithm 3; reference code: back_projection). Works row-wise.

        |z_i| = |y_h(i)| <= 1 for y in Y, so the clipping in back_projection never acts."""
        y = np.asarray(y, dtype=float)
        return self.sign * y[..., self.h]

    @property
    def n_empty_buckets(self):
        return int(np.sum(self.bucket_size == 0))

    # ---------------- GP ----------------
    def _gp(self, X, t, hypers):
        """Matern-5/2 ARD on y x signal variance, constant mean, Gaussian noise; no priors.

        hypers None = fresh start (GPy defaults, noise 1e-3, mean 0); otherwise the stored raw
        (unconstrained) values are loaded exactly, so a resumed run rebuilds the identical model."""
        covar = ScaleKernel(MaternKernel(nu=2.5, ard_num_dims=self.d))
        likelihood = GaussianLikelihood(noise_constraint=GreaterThan(NOISE_LOWER))
        with warnings.catch_warnings():
            # Y = [-1, 1]^d on purpose (paper), so BoTorch's advice to use the unit cube does not apply.
            warnings.simplefilter("ignore", InputDataWarning)
            model = SingleTaskGP(X, t, likelihood=likelihood, covar_module=covar, mean_module=ConstantMean(),
                                 outcome_transform=None)   # targets are already standardized by the core
        with torch.no_grad():
            if hypers is None:
                model.covar_module.base_kernel.lengthscale = torch.full((1, self.d), LENGTHSCALE_INIT, dtype=DTYPE)
                model.covar_module.outputscale = torch.tensor(OUTPUTSCALE_INIT, dtype=DTYPE)
                model.likelihood.noise = torch.tensor([NOISE_INIT], dtype=DTYPE)
                model.mean_module.constant = 0.0
            else:
                model.covar_module.base_kernel.raw_lengthscale.copy_(hypers["raw_lengthscale"])
                model.covar_module.raw_outputscale.copy_(hypers["raw_outputscale"])
                model.likelihood.noise_covar.raw_noise.copy_(hypers["raw_noise"])
                model.mean_module.raw_constant.copy_(hypers["raw_constant"])
        return model

    @staticmethod
    def _read_hypers(model, fit_ok, log_marglik=float("nan"), fresh_start=False):
        k = model.covar_module
        return {
            "raw_lengthscale": k.base_kernel.raw_lengthscale.detach().clone(),
            "raw_outputscale": k.raw_outputscale.detach().clone(),
            "raw_noise": model.likelihood.noise_covar.raw_noise.detach().clone(),
            "raw_constant": model.mean_module.raw_constant.detach().clone(),
            "lengthscale": k.base_kernel.lengthscale.detach().clone().view(-1),
            "outputscale": float(k.outputscale.detach()),
            "noise": float(model.likelihood.noise.detach().view(-1)[0]),
            "mean_constant": float(model.mean_module.constant.detach()),
            "log_marglik": float(log_marglik),   # GPyTorch MLL (per point) after the fit
            "fresh_start": float(fresh_start),   # 1 = these values come from the fit started at the defaults
            "fit_ok": float(fit_ok),
        }

    def _fit_from(self, X, t, start):
        """One L-BFGS-B maximization of the marginal likelihood (no priors) from `start` (None =
        defaults), as GPy's m.optimize(): the L-BFGS-B result is kept whatever its exit status.
        Returns None if the fit fails numerically (e.g. a Cholesky error)."""
        model = self._gp(X, t, start)
        mll = ExactMarginalLogLikelihood(model.likelihood, model)
        mll.train()
        try:
            with warnings.catch_warnings(), gpytorch.settings.max_cholesky_size(MAX_CHOLESKY):
                warnings.simplefilter("ignore", OptimizationWarning)   # GPy keeps any L-BFGS-B exit status
                res = fit_gpytorch_mll_scipy(mll, options=dict(LBFGSB_OPTIONS))
        except Exception as e:
            print(f"[warn] HeSBO hyperparameter fit from {'defaults' if start is None else 'previous values'} "
                  f"failed: {type(e).__name__}: {e}", flush=True)
            return None
        hyp = self._read_hypers(model, True, -float(res.fval), fresh_start=start is None)
        ok = math.isfinite(hyp["log_marglik"]) and all(bool(torch.isfinite(v).all())
                                                        for k, v in hyp.items() if k.startswith("raw_"))
        return hyp if ok else None

    def fit_hypers(self, X, t, init):
        """Warm start from the previous values (shared rule; GPy's m.optimize() in the reference code).

        deviation (robustness, see README_hesbo.md): a second fit from the default values is run as
        well and the higher marginal likelihood is kept (ties: warm start). A warm start alone can get
        trapped for good in a degenerate optimum, a white-noise model (one or two length scales -> 0,
        the others -> 1e3..1e5, noise at its bound, likelihood of iid N(0, 1) data) in which every
        gradient vanishes; EI then samples Y at random for the rest of the run.

        If every fit fails numerically, the starting values are kept (fit_ok = 0, reported in the log):
        a failure must not end a long run, and resuming would only repeat it."""
        fits = [self._fit_from(X, t, s) for s in ([init, None] if init is not None else [None])]
        fits = [h for h in fits if h is not None]
        if not fits:
            return self._read_hypers(self._gp(X, t, init), False, fresh_start=init is None)
        return max(fits, key=lambda h: h["log_marglik"])   # max() keeps the first (warm) one on ties

    def build_model(self, X, t, hypers):
        model = self._gp(X, t, hypers)
        model.eval()
        return model

    # ---------------- proposal ----------------
    def suggest(self):
        n = self.n_evals
        if n < self.s.n_init:
            y = torch.as_tensor(self.Y0[n], dtype=DTYPE)
            return Proposal(x=y, z=self.embed(y.numpy()), phase="init")

        bounds = torch.as_tensor(np.stack([self.lower, self.upper]), dtype=DTYPE)
        with gpytorch.settings.max_cholesky_size(MAX_CHOLESKY):
            gps = self.prepare_model()
            # Minimization: EI of an improvement below the incumbent best_t = min of the standardized
            # log chi^2 (reference code: EI above max(f_s) of the negated objective: the same criterion).
            acq = LogExpectedImprovement(gps.model, best_f=gps.best_t, maximize=False)
            cand, val = optimize_acqf(acq, bounds=bounds, q=1, num_restarts=self.s.acq_restarts,
                                      raw_samples=self.s.acq_raw_samples)
        y = cand.detach().view(-1)
        info = f"logEI={float(val):.3g}"
        if gps.refit:
            if not gps.hypers["fit_ok"]:
                info += " | hyperparameter fit failed, kept starting values"
            elif self.hypers is not None:   # warm and default start were both run: say which one was kept
                info += f" | kept {'default' if gps.hypers['fresh_start'] else 'warm'}-start fit"
        return Proposal(x=y, z=self.embed(y.numpy()), phase="bo", gp_based=True, refit=gps.refit,
                        commit={"hypers": gps.hypers, "model": gps.model}, info=info)

    # ---------------- reporting ----------------
    def config(self):
        return {"D": self.D, "d": self.d, "seed": self.seed, "box_half_width": BOX,
                "empty_buckets": self.n_empty_buckets,
                "kernel": "Matern-5/2 ARD on y (d length scales) x signal variance, constant mean, Gaussian noise",
                "hyper_fit": "max. marginal likelihood, no priors, L-BFGS-B (max 1000 it.) from the previous "
                             "and from the default values, higher likelihood kept",
                "noise_init": NOISE_INIT, "noise_lower_bound": NOISE_LOWER,
                "acquisition": "analytic log-EI (minimization), multi-start L-BFGS-B over [-1,1]^d"}

    def mapping(self):
        return {"h": self.h, "sign": self.sign, "bucket_size": self.bucket_size}

    def describe_state(self):
        s = f"d={self.d} ({self.n_empty_buckets} empty buckets)"
        if self.hypers is not None:
            ls = self.hypers["lengthscale"]
            s += (f" | length scales {float(ls.min()):.3g}..{float(ls.max()):.3g} | signal var "
                  f"{self.hypers['outputscale']:.3g} | noise var {self.hypers['noise']:.3g} | "
                  f"mean {self.hypers['mean_constant']:.3g}")
        return s


def main():
    ap = common_argparser("HeSBO (Nayebi, Munteanu & Poloczek, ICML 2019) for A/Ci parameter fitting")
    g = ap.add_argument_group("HeSBO")
    g.add_argument("--d", type=int, default=10, help="embedding (target) dimension d = number of hash buckets")
    args = ap.parse_args()
    if args.d < 1:
        ap.error("--d must be >= 1")

    def make(problem, settings, a):
        return HeSBO(problem, problem.D, a.d, settings, a.seed)

    run_main(args, method_label="HeSBO (Nayebi et al. 2019)", run_tag=f"hesbo_d{args.d}", make_optimizer=make)


if __name__ == "__main__":
    import hesbo as _module   # saved objects are recorded as hesbo.HeSBO
    _module.main()
