# alebo.py
"""
ALEBO: Adaptive Linear Embedding BO (Letham, Calandra, Rai & Bakshy, "Re-Examining Linear Embeddings
for High-Dimensional Bayesian Optimization", NeurIPS 2020, arXiv 2001.11659), ported from the
authors' reference implementation in Ax 0.3.7 (ax/models/torch/alebo.py,
ax/models/random/alebo_initializer.py, ax/modelbridge/strategies/alebo.py; MIT license; Ax 0.3.7
pins BoTorch 0.10.0) onto BoTorch 0.18 / GPyTorch 1.15, on the shared benchmark core (hdbo_core.py).
README_alebo.md lists every deviation; the comments below mark them "deviation".

What makes ALEBO ALEBO (all kept):
  * B (d x D): D points sampled from the hypersphere S^(d-1) = Gaussian columns normalized to unit
    length (paper Alg. 1 line 1; ALEBOStrategy.gen_projection). GP inputs are y = B z; the
    evaluated point is z = B^+ y (B^+ = pinv(B)).
  * Search space = the polytope {y : -1 <= B^+ y <= 1} (2D linear inequalities, paper eq. (1)), so
    every evaluated point lies in the box AND in the linear subspace range(B^+).
  * Initial design and acquisition start points from the ALEBOInitializer rejection sampler
    (sample in [-b, b]^D with b = 16, project with Q = B^+ B, reject points outside [-1, 1]^D,
    halve b until enough points survive).
  * Mahalanobis kernel k(y, y') = s^2 exp(-(y - y')^T Gamma (y - y')) (paper Prop. 1) with a full
    d x d metric Gamma = U^T U / 2 fitted through its upper Cholesky factor U (Uvec), ScaleKernel,
    constant mean, fixed noise (train_Yvar clamped at 1e-7), no hyperparameter priors.
  * Hyperparameters: maximum marginal likelihood with random restarts (scipy TNC, default options),
    then a Laplace approximation with a diagonal Hessian over Uvec only (paper S2), laplace_nsamp
    samples (the MAP is the first one) and a batch GP over the samples; predictions are
    moment-matched over the samples (law of total variance, paper S2).
  * EI (minimization, incumbent = lowest training target) on that Gaussian, maximized with SLSQP
    under the polytope constraints (paper Sec. 5), starts picked by initialize_q_batch_nonneg
    from ALEBOInitializer points. EI is computed in log space (BoTorch LogEI, same maximizer;
    shared choice of the EI methods).

Shared benchmark settings (hdbo_core.py) replace Ax's: initial design (n_init points, scrambled-Sobol
base sample), log-chi^2 targets, training-set cap, refit schedule (Ax refit from scratch every
iteration), acquisition effort (10 restarts / 512 raw samples; Ax 10 / 1000), log-EI.

    python alebo.py --dataset-xlsx dataset.xlsx --d 10 --seed 246 --problem-seed 0 --max-evals 10000
    python alebo.py --test-problem branin --test-D 100 --d 4 --n-init 10 --max-evals 40
"""
import warnings

import numpy as np
import torch
import gpytorch
from gpytorch.kernels import Kernel, ScaleKernel
from gpytorch.kernels.rbf_kernel import postprocess_rbf
from gpytorch.distributions import MultivariateNormal
from gpytorch.mlls import ExactMarginalLogLikelihood
from linear_operator.utils.cholesky import psd_safe_cholesky
from scipy.optimize import approx_fprime

from botorch.models import SingleTaskGP
from botorch.posteriors.gpytorch import GPyTorchPosterior
from botorch.acquisition.analytic import LogExpectedImprovement
from botorch.optim.fit import fit_gpytorch_mll_scipy
from botorch.optim.initializers import initialize_q_batch_nonneg
from botorch.optim import optimize_acqf
from botorch.exceptions.warnings import OptimizationWarning, InputDataWarning

from hdbo_core import (BaseHDBO, Proposal, common_argparser, run_main, seeded_generator,
                       BOUND_TOL, DTYPE)

# Expected, harmless warnings:
#  - OptimizationWarning / "Optimization failed" RuntimeWarning: TNC or SLSQP stopped on its
#    iteration limit; the result is still used, exactly as in the reference code.
#  - "Very small noise values": GPyTorch rounds the fixed noise 1e-7 up to 1e-6 (see TRAIN_YVAR);
#    the same happened with the GPyTorch 1.11 used by the reference code.
#  - InputDataWarning: GP inputs y = B z are not in the unit cube (by construction, as in Ax).
warnings.filterwarnings("ignore", category=OptimizationWarning)
warnings.filterwarnings("ignore", category=InputDataWarning)
warnings.filterwarnings("ignore", message="Optimization failed", category=RuntimeWarning)
warnings.filterwarnings("ignore", message="Very small noise values detected")

# reference code (ALEBO.get_and_fit_model): Yvar.clamp_min_(1e-7) on the standardized scale; with a
# noiseless objective (Yvar = 0, as in the paper's benchmarks and here) every training point gets
# 1e-7, and ALEBO.gen then treats the problem as noiseless (min Yvar < 1e-5) -> analytic EI.
# GPyTorch's FixedNoiseGaussianLikelihood rounds noise below settings.min_fixed_noise (1e-6 for
# float64) up to 1e-6, so the effective fixed noise variance is 1e-6 in standardized units (same in
# the GPyTorch 1.11 pinned by Ax 0.3.7).
TRAIN_YVAR = 1e-7
MAX_CHOLESKY_SIZE = 2000   # reference code: gpytorch.settings.max_cholesky_size(2000) around the acquisition
RAW_EVAL_CHUNK = 64        # raw acquisition start points evaluated this many at a time (memory only)


# ======================================================================================
# Projection and rejection sampler
# ======================================================================================
def gen_projection(d, D, generator):
    """reference code (ALEBOStrategy.gen_projection): B0 ~ N(0, 1)^(d x D), columns normalized to
    unit length = D points on the hypersphere S^(d-1) (paper, Algorithm 1 line 1).
    deviation (RNG only): drawn from a private generator seeded with --seed."""
    B0 = torch.randn(d, D, dtype=DTYPE, generator=generator)
    return B0 / torch.sqrt((B0 ** 2).sum(dim=0))


def alebo_initializer(B, Binv, X01, n, init_bound=16.0):
    """
    reference code (ALEBOInitializer.gen): points of the linear subspace range(B^+) inside [-1, 1]^D.
    X01 (nsamp x D) in [0, 1]^D is mapped to [-b, b]^D and projected with Q = B^+ B (down to the
    embedding and back up); points outside [-1, 1]^D are rejected; if fewer than n survive, b is
    halved and the same base sample is used again (terminates: for small b every point is inside).
    Returns (the first n survivors, b used). X Q^T is computed as (X B^T) B^+^T (same product,
    O(nsamp D d) instead of O(nsamp D^2)).
    """
    if n > X01.shape[0]:
        raise ValueError("n > nsamp")
    P = ((2.0 * X01 - 1.0) @ B.t()) @ Binv.t()   # projection of the base sample for b = 1
    b = float(init_bound)
    while True:
        X = b * P                                  # = (2 b X01 - b) Q^T
        X = X[((X >= -1.0) & (X <= 1.0)).all(dim=1)]
        if X.shape[0] >= n:
            return X[:n], b
        b = b / 2.0   # constrict the space


def initial_design(B, Binv, n_init, nsamp, init_bound, seed):
    """
    paper (Alg. 1 line 2) / reference code: n_init random points in the polytope by rejection
    sampling. In the paper's benchmarks (ALEBOStrategy + full_benchmark_run, batch_size=1) every
    initial point came from its own ALEBOInitializer.gen(n=1) call on a fresh uniform base sample
    of nsamp = 10,000 points, i.e. b is halved only until ONE point survives. This is reproduced
    point by point.
    deviation (shared design): the base samples are consecutive blocks of nsamp points of one
    seeded scrambled-Sobol sequence (the same SobolEngine(D, scramble=True, seed) as the other
    methods' initial design) instead of uniform random numbers.
    Returns (Z_init (n_init x D), list of the b used for each point).
    """
    D = B.shape[1]
    eng = torch.quasirandom.SobolEngine(dimension=D, scramble=True, seed=int(seed))
    Z, bs = [], []
    for _ in range(int(n_init)):
        X01 = eng.draw(int(nsamp), dtype=DTYPE)
        z, b = alebo_initializer(B, Binv, X01, n=1, init_bound=init_bound)
        Z.append(z)
        bs.append(b)
    return torch.cat(Z, dim=0), bs


# ======================================================================================
# Kernel and GP (reference code: ALEBOKernel, ALEBOGP)
# ======================================================================================
class ALEBOKernel(Kernel):
    """
    paper (Prop. 1) / reference code: Mahalanobis RBF kernel exp(-0.5 ||U (y - y')||^2), i.e.
    Gamma = U^T U / 2, fitted through its upper Cholesky factor U (Uvec = upper triangle of U,
    d(d+1)/2 parameters, unconstrained). A new kernel is initialized as in the reference code:
    A = the first d rows of a random orthogonal D x D matrix (QR of a Gaussian matrix, global torch
    RNG), U = chol((A B^+)^T (A B^+))^T, i.e. the metric of a unit-lengthscale RBF on a random true
    embedding seen through B. Uvec_init skips that random draw (used where the reference code
    overwrites the values right after construction anyway).
    """

    has_lengthscale = False

    def __init__(self, B, batch_shape=torch.Size([]), Uvec_init=None):
        super().__init__(batch_shape=batch_shape)
        self.d, D = B.shape
        if not self.d < D:
            raise ValueError(f"Expected B.shape[0] < B.shape[1], but got {tuple(B.shape)}")
        self.B = B
        self.triu_indx = torch.triu_indices(self.d, self.d)
        if Uvec_init is None:
            Arnd = torch.randn(D, D, dtype=B.dtype)
            Arnd = torch.linalg.qr(Arnd)[0]
            ABinv = Arnd[: self.d, :] @ torch.linalg.pinv(B)
            U = torch.linalg.cholesky(torch.mm(ABinv.t(), ABinv)).t()
            Uvec = U[self.triu_indx[0], self.triu_indx[1]].repeat(*batch_shape, 1)
        else:
            Uvec = torch.as_tensor(Uvec_init, dtype=B.dtype).expand(*batch_shape, self.triu_indx.shape[1]).clone()
        self.register_parameter(name="Uvec", parameter=torch.nn.Parameter(Uvec))

    def U_t(self):
        """U^T (lower triangular), batch shape of Uvec."""
        shapeU = self.Uvec.shape[:-1] + torch.Size([self.d, self.d])
        U_t = torch.zeros(shapeU, dtype=self.B.dtype, device=self.B.device)
        U_t[..., self.triu_indx[1], self.triu_indx[0]] = self.Uvec
        return U_t

    def forward(self, x1, x2, diag=False, **params):
        params.pop("last_dim_is_batch", None)
        U_t = self.U_t()
        z1 = torch.matmul(x1, U_t)
        z2 = torch.matmul(x2, U_t)
        diff = self.covar_dist(z1, z2, square_dist=True, diag=diag, **params)
        return postprocess_rbf(diff)


class ALEBOGP(SingleTaskGP):
    """
    reference code: SingleTaskGP with fixed noise train_Yvar, constant mean and
    ScaleKernel(ALEBOKernel), no priors. With batched training data (b x n x d) each batch member
    holds one Laplace sample of the kernel hyperparameters, and __call__ integrates over them by
    moment matching (paper S2: N(mean_i mu_i, mean_i sigma_i^2 + Var_i[mu_i])), so predictions have
    the same shape as a non-batch model.
    deviation (API only): BoTorch >= 0.12 standardizes Y by default; outcome_transform=None keeps
    the reference behaviour (targets are already standardized by the core).
    deviation (speed only): after build_prediction_cache() the batch model predicts with a Cholesky
    factor per sample computed once. GPyTorch's exact predictive covariance (used by the reference
    code) re-factorizes the n x n training covariance of every sample on every call; the result is
    the same exact posterior (checked against reference_call(), difference ~1e-12).
    """

    def __init__(self, B, train_X, train_Y, train_Yvar, Uvec_init=None):
        batch_shape = train_X.shape[:-2]
        covar = ScaleKernel(base_kernel=ALEBOKernel(B=B, batch_shape=batch_shape, Uvec_init=Uvec_init),
                            batch_shape=batch_shape)
        super().__init__(train_X=train_X, train_Y=train_Y, train_Yvar=train_Yvar, covar_module=covar,
                         outcome_transform=None)
        self.to(train_X)
        self._mm_cache = None

    # ---------------- exact posterior with cached factors (batch model) ----------------
    def build_prediction_cache(self):
        """Per Laplace sample i: L_i = chol(K_i + noise), alpha_i = (K_i + noise)^-1 (y - m_i)."""
        with torch.no_grad():
            X = self.train_inputs[0]                                   # ns x n x d
            m = self.mean_module(X)                                    # ns x n
            K = self.covar_module(X).to_dense()                        # ns x n x n
            K = K + torch.diag_embed(self.likelihood.noise.expand(m.shape))
            L = psd_safe_cholesky(K)
            alpha = torch.cholesky_solve((self.train_targets - m).unsqueeze(-1), L).squeeze(-1)
            U_t = self.covar_module.base_kernel.U_t().detach()        # ns x d x d
            Z = X @ U_t                                                # ns x n x d (whitened inputs)
            c = Z.mean(dim=-2, keepdim=True)                           # centring for stable distances
            Zc = Z - c
            self._mm_cache = {
                "L": L, "alpha": alpha, "U_t": U_t, "c": c, "Zc": Zc, "Zc_sq": (Zc ** 2).sum(-1),
                "s2": self.covar_module.outputscale.detach(),          # ns
                "const": self.mean_module.constant.detach().reshape(-1),  # ns
            }

    def _fast_batch_call(self, x):
        """Same moments as reference_call(x) for x of shape (b) x q x d."""
        cc = self._mm_cache
        ns = cc["L"].shape[0]
        lead = x.shape[:-2]
        q = x.shape[-2]
        zx = x.unsqueeze(-3) @ cc["U_t"] - cc["c"]                     # (b) x ns x q x d
        d2 = ((zx ** 2).sum(-1).unsqueeze(-1) + cc["Zc_sq"].unsqueeze(-2)
              - 2.0 * zx @ cc["Zc"].transpose(-1, -2)).clamp_min(0.0)  # (b) x ns x q x n
        s2 = cc["s2"].view(ns, 1, 1)
        Kxn = s2 * torch.exp(-0.5 * d2)
        mu_i = cc["const"].view(ns, 1) + (Kxn @ cc["alpha"].unsqueeze(-1)).squeeze(-1)   # (b) x ns x q
        # v = L^-1 K(train, x), solved for all (b, q) columns at once
        n = cc["L"].shape[-1]
        rhs = Kxn.movedim(-3, 0).reshape(ns, -1, n).transpose(-1, -2)  # ns x n x (b q)
        v = torch.linalg.solve_triangular(cc["L"], rhs, upper=False)
        v = v.transpose(-1, -2).reshape((ns,) + lead + (q, n)).movedim(0, -3)   # (b) x ns x q x n
        dxx = ((zx.unsqueeze(-2) - zx.unsqueeze(-3)) ** 2).sum(-1)      # (b) x ns x q x q
        cov_i = s2 * torch.exp(-0.5 * dxx) - v @ v.transpose(-1, -2)
        # law of total covariance over the samples (reference: ALEBOGP.__call__)
        mu = mu_i.mean(dim=-2)                                         # (b) x q
        dev = mu_i - mu.unsqueeze(-2)
        C = cov_i.mean(dim=-3) + dev.transpose(-1, -2) @ dev / ns
        return MultivariateNormal(mu, C)

    def reference_call(self, x):
        """reference code (ALEBOGP.__call__, batch mode) through GPyTorch's exact prediction."""
        if x.ndim > 3:
            raise ValueError("Don't know how to predict this shape")
        x = x.unsqueeze(-3).expand(x.shape[:-2] + torch.Size([self._aug_batch_shape[0]]) + x.shape[-2:])
        mvn_b = super().__call__(x)
        mu = mvn_b.mean.mean(dim=-2)
        C = (mvn_b.covariance_matrix.mean(dim=-3)
             + torch.matmul(mvn_b.mean.transpose(-2, -1), mvn_b.mean) / mvn_b.mean.shape[-2]
             - torch.matmul(mu.unsqueeze(-1), mu.unsqueeze(-2)))   # law of total covariance
        return MultivariateNormal(mu, C)

    def __call__(self, x):
        if len(self._aug_batch_shape) == 0 or self.training:
            return super().__call__(x)
        if x.ndim > 3:
            raise ValueError("Don't know how to predict this shape")
        if self._mm_cache is None:
            return self.reference_call(x)
        return self._fast_batch_call(x)

    def posterior(self, X, output_indices=None, observation_noise=False, posterior_transform=None, **kwargs):
        assert output_indices is None
        assert not observation_noise
        posterior = GPyTorchPosterior(self(X))
        if posterior_transform is not None:
            return posterior_transform(posterior)
        return posterior


# ======================================================================================
# Fitting (reference code: get_map_model, laplace_sample_U, get_batch_model)
# ======================================================================================
_PARAM_NAMES = ["model.mean_module.raw_constant", "model.covar_module.raw_outputscale",
                "model.covar_module.base_kernel.Uvec"]


def _set_map_values(model, raw_constant, raw_outputscale, Uvec):
    with torch.no_grad():
        model.mean_module.raw_constant.copy_(torch.as_tensor(raw_constant, dtype=DTYPE))
        model.covar_module.raw_outputscale.copy_(torch.as_tensor(raw_outputscale, dtype=DTYPE))
        model.covar_module.base_kernel.Uvec.copy_(torch.as_tensor(Uvec, dtype=DTYPE))


def _map_values(m):
    return (m.mean_module.raw_constant.detach().clone(), m.covar_module.raw_outputscale.detach().clone(),
            m.covar_module.base_kernel.Uvec.detach().clone())


def get_map_model(B, train_X, train_Y, train_Yvar, restarts, init=None, tnc_options=None):
    """
    reference code: random-restart maximization of the marginal likelihood (no priors) with scipy
    TNC (fit_gpytorch_mll_scipy(mll, method="tnc"), default TNC options); every restart starts from
    a fresh ALEBOGP (random Uvec as in ALEBOKernel, mean constant 0, raw output scale 0); the restart
    with the lowest loss (-mll / n) is kept.
    deviation (shared schedule, warm start): if `init` (the previous MAP values) is given, one
    extra fit starts from it, in addition to the `restarts` random restarts (Ax refit from scratch
    with 10 random restarts at every iteration).
    Returns (MAP mll in train mode, its loss, number of fits that failed numerically, index of the
    winning fit: 0 = warm start if given).
    """
    starts = ([init] if init is not None else []) + [None] * int(restarts)
    f_best, best, n_failed, i_best = 1e8, None, 0, -1
    for r, start in enumerate(starts):
        m = ALEBOGP(B, train_X, train_Y, train_Yvar, Uvec_init=start["Uvec"] if start is not None else None)
        if start is not None:
            _set_map_values(m, start["raw_constant"], start["raw_outputscale"], start["Uvec"])
        mll = ExactMarginalLogLikelihood(m.likelihood, m)
        mll.train()
        try:
            with gpytorch.settings.max_cholesky_size(MAX_CHOLESKY_SIZE):
                result = fit_gpytorch_mll_scipy(mll, method="tnc", options=tnc_options)
        except (RuntimeError, ValueError):
            # deviation (robustness): e.g. NotPSDError. The reference code would crash; this
            # restart is skipped instead.
            n_failed += 1
            continue
        if result.fval < f_best:   # a NaN loss never wins, as in the reference code
            f_best, best, i_best = float(result.fval), _map_values(m), r
    if best is None:
        # deviation (robustness): every fit failed. Keep the previous MAP values (or a fresh
        # model's initial values on the first fit) instead of crashing.
        print("[warn] ALEBO: all MAP fits failed; keeping the previous hyperparameters", flush=True)
        if init is not None:
            best = (init["raw_constant"], init["raw_outputscale"], init["Uvec"])
        else:
            best = _map_values(ALEBOGP(B, train_X, train_Y, train_Yvar))
        f_best = float("nan")
    m = ALEBOGP(B, train_X, train_Y, train_Yvar, Uvec_init=best[2])
    _set_map_values(m, *best)
    mll = ExactMarginalLogLikelihood(m.likelihood, m)
    return mll, f_best, n_failed, i_best


def _loss_grad(mll, params, x):
    """reference code (_scipy_objective_and_grad): set the flattened parameters, return the
    gradient of loss = -mll (ExactMarginalLogLikelihood, i.e. divided by n). NaN on numerical errors."""
    with torch.no_grad():
        i = 0
        for p in params:
            k = p.numel()
            p.copy_(torch.as_tensor(x[i:i + k], dtype=p.dtype).view_as(p))
            i += k
    model = mll.model
    try:
        with gpytorch.settings.max_cholesky_size(MAX_CHOLESKY_SIZE):
            output = model(*model.train_inputs)
            loss = -mll(output, model.train_targets, *model.train_inputs).sum()
            grads = torch.autograd.grad(loss, params)
    except RuntimeError:
        return np.full(len(x), np.nan)
    return torch.cat([g.reshape(-1) for g in grads]).detach().cpu().double().numpy()


def laplace_sample_U(mll, nsamp, nugget=1e-3):
    """
    reference code (laplace_sample_U), paper S2: Laplace approximation of the posterior over Uvec
    only; mean constant and output scale stay at their MAP values (noise is fixed).
      * H = diagonal of the Hessian of mll = (log marginal likelihood) / n (GPyTorch's
        ExactMarginalLogLikelihood divides by n; no prior), each entry by a forward finite
        difference of the autograd gradient (scipy approx_fprime, step 1e-4 + 1e-3 |x|)
      * H - nugget * I (nugget 1e-3, "for inverse stability"), Sigma = inv(-H) (diagonal)
      * nsamp - 1 draws from N(Uvec_MAP, Sigma) with np.random.multivariate_normal (global numpy
        RNG); the MAP is prepended as sample 0. Samples are not clipped or validated. Where H_ii
        - nugget >= 0 (flat or wrong-sign curvature) the "variance" is negative and numpy (warning
        silenced) uses its absolute value; such coordinates are counted in n_flat.
    The first two parameters (mean constant, output scale) are discarded by the reference code right
    after the Hessian loop, so their (independent) diagonal entries are not computed here.
    Returns Uvec_batch (nsamp x P), mean_constant_batch (nsamp), raw_outputscale_batch (nsamp),
    diagnostics dict (n_flat, n_nan, median / max standard deviation of the Uvec samples).
    """
    mll.train()
    named = [(n, p) for n, p in mll.named_parameters() if p.requires_grad]
    names = [n for n, _ in named]
    assert names == _PARAM_NAMES, names
    params = [p for _, p in named]
    x0 = torch.cat([p.detach().reshape(-1) for p in params]).cpu().double().numpy()   # MAP
    g0 = _loss_grad(mll, params, x0)
    P = len(x0)
    Hd = np.zeros(P)
    epsilon = 1e-4 + 1e-3 * np.abs(x0)
    for i in range(2, P):
        def f(x, i=i):
            if x[0] == x0[i]:
                return -g0[i]   # same value the reference code recomputes (deterministic)
            x_all = x0.copy()
            x_all[i] = x[0]
            return -_loss_grad(mll, params, x_all)[i]

        Hd[i] = float(np.squeeze(approx_fprime(np.array([x0[i]]), f, epsilon[i])))
    _loss_grad(mll, params, x0)   # restore the MAP values in the module
    Hd = Hd[2:] - nugget          # nugget for inverse stability
    bad = ~np.isfinite(Hd) | (Hd == 0.0)
    if bad.any():
        # deviation (robustness): a failed gradient evaluation (NaN) or an exactly singular entry
        # would make the reference code crash in np.linalg.inv / multivariate_normal; such
        # coordinates are kept at their MAP value (zero variance).
        Hd[bad] = -np.inf
    n_flat = int(np.sum(Hd >= 0))
    Sigma = np.diag(1.0 / -Hd)   # = np.linalg.inv(-H) for the diagonal H (reference code); 1/inf = 0
    with warnings.catch_warnings():
        # a non-negative curvature gives a negative "variance"; numpy warns and uses |variance|
        warnings.filterwarnings("ignore", message="covariance is not symmetric positive-semidefinite")
        samples = np.random.multivariate_normal(mean=x0[2:], cov=Sigma, size=(nsamp - 1))
    samples = np.vstack((x0[2:], samples))   # include the MAP estimate
    Uvec_batch = torch.tensor(samples, dtype=DTYPE).reshape(nsamp, *params[2].shape)
    mean_constant_batch = mll.model.mean_module.constant.detach().clone().reshape(-1).repeat(nsamp)
    raw_outputscale_batch = mll.model.covar_module.raw_outputscale.detach().clone().reshape(-1).repeat(nsamp)
    sd = np.sqrt(np.abs(np.diag(Sigma)))
    diag = {"n_flat": n_flat, "n_nan": int(bad.sum()), "sd_median": float(np.median(sd)),
            "sd_max": float(np.max(sd)), "uvec_abs_median": float(np.median(np.abs(x0[2:])))}
    return Uvec_batch, mean_constant_batch, raw_outputscale_batch, diag


def get_batch_model(B, train_X, train_Y, train_Yvar, Uvec_batch, mean_constant_batch, raw_outputscale_batch):
    """reference code: batch-mode ALEBOGP, one batch member per Laplace sample (eval mode); plus the
    prediction cache (speed only, see ALEBOGP)."""
    b = Uvec_batch.size(0)
    m_b = ALEBOGP(B=B, train_X=train_X.repeat(b, 1, 1), train_Y=train_Y.repeat(b, 1, 1),
                  train_Yvar=train_Yvar.repeat(b, 1, 1), Uvec_init=Uvec_batch)
    with torch.no_grad():
        m_b.mean_module.raw_constant.copy_(mean_constant_batch.view_as(m_b.mean_module.raw_constant))
        m_b.covar_module.raw_outputscale.copy_(raw_outputscale_batch)
        m_b.covar_module.base_kernel.Uvec.copy_(Uvec_batch)
    m_b.eval()
    m_b.build_prediction_cache()
    return m_b


# ======================================================================================
# Acquisition optimization (reference code: alebo_acqf_optimizer)
# ======================================================================================
def polytope_constraints(Binv):
    """A y <= 1 with A = [B^+; -B^+], as BoTorch constraints sum_i coef_i y_i >= rhs (reference code:
    ALEBO.gen linear_constraints -> Ax _to_inequality_constraints: coefficients -A_i, rhs -1)."""
    A = torch.cat((Binv, -Binv))
    ineq = []
    for i in range(A.shape[0]):
        idx = torch.atleast_1d(A[i, :].nonzero(as_tuple=False).squeeze())
        ineq.append((idx, torch.atleast_1d(-A[i, idx]), -1.0))
    return ineq


def alebo_acqf_optimizer(acq_function, B, Binv, ineq, raw_samples, num_restarts, init_bound=16.0):
    """
    reference code (alebo_acqf_optimizer): raw_samples starting points from the ALEBOInitializer
    (base sample of 10 * raw_samples uniform points in [0, 1]^D, one call with n = raw_samples),
    projected down to the embedding (y = B x); the acquisition is evaluated on them,
    num_restarts starts are picked with initialize_q_batch_nonneg, then one SLSQP run per start
    (batch_limit 1, BoTorch defaults) on the polytope -1 <= B^+ y <= 1 (no other bounds); the best
    result is returned.
    deviation (RNG only): the uniform base sample comes from the global torch RNG (Ax used a
    numpy RandomState with a random seed per call).
    deviation (log-EI): acq_function is log-EI. initialize_q_batch_nonneg is applied to
    exp(logEI - max logEI) = EI / max EI, which selects exactly as the reference code's rule on EI
    (the rule only uses ratios to the maximum) but does not underflow to all-zero EI.
    Returns (y (d), best log-EI, max raw log-EI).
    """
    D = B.shape[1]
    X01 = torch.rand(10 * raw_samples, D, dtype=DTYPE)
    Xrnd, _ = alebo_initializer(B, Binv, X01, n=raw_samples, init_bound=init_bound)
    Yrnd = torch.matmul(Xrnd, B.t()).unsqueeze(1)   # project down to the embedding: raw x 1 x d
    with gpytorch.settings.max_cholesky_size(MAX_CHOLESKY_SIZE):
        with torch.no_grad():
            log_alpha = torch.cat([acq_function(c) for c in Yrnd.split(RAW_EVAL_CHUNK)])
        amax = log_alpha.max()
        if torch.isfinite(amax):
            ratio = torch.exp(log_alpha - amax)
            ratio = torch.where(torch.isfinite(ratio), ratio, torch.zeros_like(ratio))
        else:   # no information at all: random starts (what initialize_q_batch_nonneg does for EI = 0)
            ratio = torch.zeros_like(log_alpha)
        # positional arguments: the 2nd argument is `Y` in BoTorch < 0.12 and `acq_vals` later;
        # older versions return a tensor, newer ones a (X, acq_vals) tuple
        out = initialize_q_batch_nonneg(Yrnd, ratio, num_restarts)
        Yinit = out[0] if isinstance(out, tuple) else out
        inf_bounds = torch.tensor([[-float("inf")], [float("inf")]]).expand(2, Yrnd.shape[-1]).to(Yrnd)
        candidate, acq_value = optimize_acqf(
            acq_function=acq_function, bounds=inf_bounds, q=1, num_restarts=num_restarts,
            raw_samples=0, options={"method": "SLSQP", "batch_limit": 1},
            inequality_constraints=ineq, batch_initial_conditions=Yinit, sequential=False)
    return candidate.detach().reshape(-1), float(acq_value), float(amax)


# ======================================================================================
# The optimizer
# ======================================================================================
class ALEBO(BaseHDBO):
    method = "alebo"
    transient = ("model",)

    def __init__(self, objective, D, settings, seed, d=10, laplace_nsamp=25, fit_restarts=10,
                 init_nsamp=10000, init_bound=16.0, fit_maxfun=0):
        if not int(d) < int(D):
            raise ValueError(f"ALEBO needs d < D (got d={d}, D={D})")
        if laplace_nsamp < 1 or fit_restarts < 1 or init_nsamp < 1:
            raise ValueError("laplace_nsamp, fit_restarts and init_nsamp must be >= 1")
        super().__init__(objective, D, x_dim=int(d), settings=settings, seed=seed)
        self.d = int(d)
        self.laplace_nsamp = int(laplace_nsamp)
        self.fit_restarts = int(fit_restarts)
        self.init_nsamp = int(init_nsamp)
        self.init_bound = float(init_bound)
        self.fit_maxfun = int(fit_maxfun)   # 0 = scipy's TNC default (reference code)

        # paper (Alg. 1 line 1) / reference code: B (d x D) with unit-length Gaussian columns.
        self.B = gen_projection(self.d, self.D, seeded_generator(self.seed))
        self.Binv = torch.linalg.pinv(self.B)   # D x d
        self.ineq = polytope_constraints(self.Binv)

        # paper (Alg. 1 line 2) / reference code: initial points in the polytope (see initial_design).
        self.Z_init, self.init_b = initial_design(self.B, self.Binv, self.s.n_init, self.init_nsamp,
                                                  self.init_bound, self.seed)
        # max |B^+ y| of each BO proposal before the final clip (NaN for the initial design)
        self.polytope_max = []

    # ---------------- proposals ----------------
    def suggest(self):
        n = self.n_evals
        if n < self.s.n_init:
            z = self.Z_init[n]
            return Proposal(x=self.B @ z, z=z.numpy(), phase="init",
                            commit={"polytope_max": self.polytope_max + [float("nan")]})

        gps = self.prepare_model()
        # LogEI(maximize=False): improvement = best_t - f, best_t = lowest standardized target
        # (reference code ei_or_nei: EI(maximize=False, best_f=train_targets.min())).
        acq = LogExpectedImprovement(gps.model, best_f=gps.best_t, maximize=False)
        y, logei, logei_raw = alebo_acqf_optimizer(acq, self.B, self.Binv, self.ineq, self.s.acq_raw_samples,
                                                   self.s.acq_restarts, self.init_bound)
        # reference code (ALEBO.gen): project up; clip rounding errors back into [-1, 1]^D.
        zmax = float((self.Binv @ y).abs().max())
        note = ""
        if zmax > 1.0 + BOUND_TOL:
            # deviation (robustness; never observed in the tests): SLSQP returned a point outside
            # the polytope by more than rounding. Ax would clip it into the box (leaving the
            # embedding); here y is scaled toward the centre (y = 0 is inside) onto the boundary.
            y = y / zmax
            note = f" | infeasible SLSQP result scaled (max|B+y|={zmax:.6g})"
        z = torch.clamp(self.Binv @ y, -1.0, 1.0)
        info = f"logEI={logei:.4g}"
        if gps.refit:
            h = gps.hypers
            info += (f" | MAP loss={h['map_loss']:.4g} os={h['outputscale']:.3g}"
                     f" warm={'won' if h['map_winner'] == 0 and h['warm'] else ('lost' if h['warm'] else '-')}"
                     f" flat={h['n_flat']}/{h['Uvec'].numel()}"
                     + (f" failed={h['n_failed']}" if h["n_failed"] else ""))
        return Proposal(x=self.B @ z, z=z.numpy(), phase="bo", gp_based=True, refit=gps.refit,
                        commit={"hypers": gps.hypers, "model": gps.model,
                                "polytope_max": self.polytope_max + [zmax]},
                        info=info + note)

    # ---------------- GP ----------------
    def _yvar(self, t):
        return torch.full_like(t, TRAIN_YVAR)

    def fit_hypers(self, X, t, init):
        tnc_options = {"maxfun": self.fit_maxfun} if self.fit_maxfun > 0 else None
        mll, f_best, n_failed, i_best = get_map_model(self.B, X, t, self._yvar(t), self.fit_restarts, init,
                                                      tnc_options=tnc_options)
        Uvec_b, mc_b, ros_b, diag = laplace_sample_U(mll, self.laplace_nsamp)
        m = mll.model
        return {
            # MAP values (warm start of the next refit)
            "raw_constant": m.mean_module.raw_constant.detach().clone(),
            "raw_outputscale": m.covar_module.raw_outputscale.detach().clone(),
            "Uvec": m.covar_module.base_kernel.Uvec.detach().clone(),
            # Laplace samples (batch model)
            "Uvec_batch": Uvec_b, "mean_constant_batch": mc_b, "raw_outputscale_batch": ros_b,
            # diagnostics
            "map_loss": float(f_best), "outputscale": float(m.covar_module.outputscale.detach()),
            "n_failed": int(n_failed), "warm": init is not None, "map_winner": int(i_best),
            "n_flat": diag["n_flat"], "n_nan_curv": diag["n_nan"], "laplace_sd_median": diag["sd_median"],
            "laplace_sd_max": diag["sd_max"], "uvec_abs_median": diag["uvec_abs_median"],
        }

    def build_model(self, X, t, hypers):
        return get_batch_model(self.B, X, t, self._yvar(t), hypers["Uvec_batch"],
                               hypers["mean_constant_batch"], hypers["raw_outputscale_batch"])

    # ---------------- bookkeeping ----------------
    def config(self):
        return {"D": self.D, "d": self.d, "seed": self.seed, "laplace_nsamp": self.laplace_nsamp,
                "fit_restarts": self.fit_restarts, "fit_method": "TNC",
                "fit_maxfun": self.fit_maxfun or "scipy default", "init_nsamp": self.init_nsamp,
                "init_bound": self.init_bound, "init_b_used": sorted(set(self.init_b)),
                "train_yvar": TRAIN_YVAR,
                "acquisition": "log-EI on the moment-matched Laplace-sample posterior",
                "acq_optimizer": "SLSQP on -1 <= B^+ y <= 1"}

    def mapping(self):
        return {"B": self.B.numpy(), "Binv": self.Binv.numpy(),
                "polytope_max_abs_z": np.asarray(self.polytope_max, dtype=float)}

    def describe_state(self):
        if not self.hypers:
            return f"d={self.d}, no GP fitted yet"
        h = self.hypers
        pm = np.asarray(self.polytope_max, dtype=float)
        pm = pm[np.isfinite(pm)]
        return (f"d={self.d}, MAP loss (-mll/n)={h['map_loss']:.4g}, outputscale={h['outputscale']:.3g}, "
                f"{self.laplace_nsamp} Laplace samples, {self.n_hyper_fits} hyperparameter fits, "
                f"max |B+ y| of BO proposals={pm.max() if len(pm) else float('nan'):.12g}")


def main():
    ap = common_argparser("ALEBO (Letham et al. 2020) for A/Ci parameter fitting")
    g = ap.add_argument_group("ALEBO (defaults = Ax reference-code defaults, except --d)")
    g.add_argument("--d", type=int, default=10, help="embedding dimension d_e (must be < D)")
    g.add_argument("--laplace-nsamp", type=int, default=25,
                   help="Laplace posterior samples of the kernel metric, MAP included (Ax default)")
    g.add_argument("--fit-restarts", type=int, default=10,
                   help="random restarts of the MAP fit (Ax default); the warm start is an extra fit")
    g.add_argument("--fit-maxfun", type=int, default=0,
                   help="cap on TNC function evaluations per MAP fit; 0 = scipy default "
                        "max(100, 10 * #params) as in the reference code")
    g.add_argument("--init-nsamp", type=int, default=10000,
                   help="base sample size of the ALEBOInitializer for each initial point (Ax default)")
    g.add_argument("--init-bound", type=float, default=16.0,
                   help="initial half-width b of the ALEBOInitializer box [-b, b]^D (Ax default)")
    args = ap.parse_args()

    def make(problem, settings, a):
        return ALEBO(problem, problem.D, settings, a.seed, d=a.d, laplace_nsamp=a.laplace_nsamp,
                     fit_restarts=a.fit_restarts, init_nsamp=a.init_nsamp, init_bound=a.init_bound,
                     fit_maxfun=a.fit_maxfun)

    run_main(args, method_label="ALEBO (Letham et al. 2020)", run_tag=f"alebo_d{args.d}", make_optimizer=make)


if __name__ == "__main__":
    import alebo as _module   # saved objects are recorded as alebo.ALEBO
    _module.main()
