# aci_problem.py
"""
The A/Ci parameter-fitting problem, shared by every optimizer in the benchmark.

Optimizers never see rate constants directly. They propose z in [-1, 1]^D (D = number of
active parameters) and receive chi-square. This module owns everything biological:

  * positivity:   k = exp(x) > 0 for every active parameter
  * log scale:    x = ln k is searched on a per-parameter box [ln lb, ln ub], rescaled to [-1, 1]
                  (a point that is uniform in z is log-uniform in k)
  * fixed zeros:  parameters whose reference value is 0 are held at exactly 0
  * truth:        the reference k (ValueDay) with whole pathways perturbed, e.g. CBC/RES/SUC x 1.5
                  (see perturb_parameters); the target A/Ci curve is simulated from this true k
  * bounds:       one-decade boxes built around the REFERENCE k, shifted by a random amount that
                  always keeps the TRUE k inside with a margin (see make_param_bounds)

The ODE / steady-state A/Ci simulator below is copied unchanged from the original rembo.py
(set aside for a later revision).
"""
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

CO2_RANGE = np.linspace(10, 0.1, 12)


# ------------------------------
# 1. LOAD DATA (Excel)
# ------------------------------
def load_model_from_excel(dataset_xlsx: str):
    stoichiometry = pd.read_excel(dataset_xlsx, sheet_name="S")
    mets_df = pd.read_excel(dataset_xlsx, sheet_name="mets")
    metNames_df = pd.read_excel(dataset_xlsx, sheet_name="metNames")
    rxnNames_df = pd.read_excel(dataset_xlsx, sheet_name="rxnNames")
    rxnParams_df = pd.read_excel(dataset_xlsx, sheet_name="rxnParams")
    initial_concentrations = pd.read_excel(dataset_xlsx, sheet_name="InitialConcentrations")

    S = stoichiometry.values.astype(float)
    mets = mets_df["Metabolites_Abbreviation"].values
    metNames = metNames_df["Metabolites"].values
    rxnNames = rxnNames_df["Reactions"].values
    rxnParams = rxnParams_df["ValueDay"].values
    InitialValuemM = initial_concentrations["InitialValuemM"].values
    ModelingType = initial_concentrations["ModelingType"].values
    Abbreviation = initial_concentrations["Abbreviation"].values

    idx_ode = ModelingType == "ODE"
    idx_fixed = ~idx_ode

    # compute_rates reads x[i] for i < n_x and c_fixed[i - n_x] otherwise, while dx/dt uses
    # the boolean mask. Both agree only if every ODE metabolite comes before every fixed one.
    n_x = int(idx_ode.sum())
    if S.shape[0] != len(ModelingType):
        raise ValueError(f"S has {S.shape[0]} rows but InitialConcentrations has {len(ModelingType)} rows")
    if not (idx_ode[:n_x].all() and not idx_ode[n_x:].any()):
        raise ValueError("Metabolite order: all ODE metabolites must come before all fixed metabolites "
                         "(rows of S and InitialConcentrations), otherwise compute_rates uses wrong concentrations.")
    if S.shape[1] != len(rxnParams):
        raise ValueError(f"S has {S.shape[1]} reactions but rxnParams has {len(rxnParams)} values")

    x0 = InitialValuemM[idx_ode].copy()
    c = InitialValuemM[idx_fixed].copy()
    fixed_abbrevs = Abbreviation[idx_fixed]

    k = np.array(rxnParams, dtype=float)
    true_k = k.copy()   # reference values; build_problem() replaces k / true_k by the perturbed truth

    # Parameter names (column "Parameter" of rxnParams), used to find the pathways (suffix CBC, RES, ...).
    # Row i of rxnParams must belong to reaction i (column i of S).
    if "Parameter" in rxnParams_df.columns:
        param_names = rxnParams_df["Parameter"].astype(str).str.strip().to_numpy()
    else:
        param_names = None

    vc_idx = np.where(rxnNames == "Ribulose15bisphosphateCarboxylase141139")[0][0]
    vo_idx = np.where(rxnNames == "Ribulose15bisphosphateOxygenase41139")[0][0]
    rd_idx = np.where(rxnNames == "darkRespiration")[0][0]

    c_idx = np.where(fixed_abbrevs == "CO_h")[0][0]

    unit_conversion = 3600 * 1e6 * 1100e-6 * 10 / 20

    return {
        "S": S,
        "mets": mets,
        "metNames": metNames,
        "rxnNames": rxnNames,
        "k": k,
        "true_k": true_k,
        "ref_k": k.copy(),
        "param_names": param_names,
        "idx_ode": idx_ode,
        "idx_fixed": idx_fixed,
        "x0": x0,
        "c": c,
        "vc_idx": vc_idx,
        "vo_idx": vo_idx,
        "rd_idx": rd_idx,
        "c_idx": c_idx,
        "unit_conversion": unit_conversion,
    }


# ------------------------------
# 2. RATE FUNCTION + ODE + ANET  (unchanged)
# ------------------------------
def compute_rates(x, c_fixed, k_vec, S_mat):
    """Mass-action-like rate law using only actual substrates."""
    v = np.zeros(S_mat.shape[1], dtype=float)
    n_rxn = S_mat.shape[1]
    n_x = len(x)

    for j in range(n_rxn):
        subs = np.where(S_mat[:, j] < 0)[0]
        if len(subs) == 0:
            v[j] = k_vec[j]
            continue

        rate = k_vec[j]
        for i in subs:
            stoich = -S_mat[i, j]
            if i < n_x:
                conc = x[i]
            else:
                conc = c_fixed[i - n_x]
            if conc <= 0:
                rate = 0.0
                break
            rate *= conc ** stoich
        v[j] = rate

    return v


def ode_and_anet(x, c_fixed, k_vec, S_mat, idx_ode, vc_idx, vo_idx, rd_idx, unit_conversion):
    v = compute_rates(x, c_fixed, k_vec, S_mat)
    dxdt = S_mat[idx_ode, :] @ v
    anet = (v[vc_idx] - 0.5 * v[vo_idx] - v[rd_idx]) * unit_conversion
    return dxdt, anet


# ------------------------------
# 3. STEADY-STATE A/Ci SIMULATION  (unchanged; to be revisited later)
# ------------------------------
def simulate_ACi_curve(
    S,
    x0,
    c_fixed,
    idx_ode,
    vc_idx,
    vo_idx,
    rd_idx,
    co2_range,
    opt,
    k_vec,
    unit_conversion,
    c_idx,
    is_initial=False,
    dA_dt_thresh=5e-2,
    rel_dx_thresh=5e-3,
    dt_check_first=180.0,
    required_passes_first=1,
    warmup_first=360.0,
    chunk_first=600.0,
    tmax_first=1200.0,
    dt_check_other=10.0,
    required_passes_other=1,
    warmup_other=0.0,
    chunk_other=30.0,
    tmax_other=30.0,
    max_step=15.0,
    rtol=1e-6,
    atol=1e-9,
    verbose=False,
):
    if np.any(x0 < 0):
        raise ValueError("x0 contains negative values")

    EPS = 1e-12
    anet_curve = np.full(len(co2_range), np.nan, dtype=float)
    x_current = x0.copy().astype(float)
    c_local = c_fixed.copy().astype(float)

    def compute_anet(x):
        _, anet = ode_and_anet(x, c_local, k_vec, S,idx_ode, vc_idx, vo_idx, rd_idx, unit_conversion)
        return float(anet)

    for i, co2 in enumerate(co2_range):
        c_local[c_idx] = float(co2)

        if i == 0:
            dt_check = float(dt_check_first)
            required_passes = int(required_passes_first)
            warmup = float(warmup_first)
            chunk_i = float(chunk_first)
            t_max = float(tmax_first)
        else:
            dt_check = float(dt_check_other)
            required_passes = int(required_passes_other)
            warmup = float(warmup_other)
            chunk_i = float(chunk_other)
            t_max = float(tmax_other)

        steady_counter = 0
        anet_window = []

        next_sample = dt_check
        prev_x = None
        prev_anet = None
        prev_sample_time = None

        t0 = 0.0
        x = x_current.copy()
        steady_reached = False
        anet_mean_steady = None

        def rhs(t, x_):
            dxdt, _ = ode_and_anet(x_, c_local, k_vec, S,idx_ode, vc_idx, vo_idx, rd_idx, unit_conversion)
            return np.asarray(dxdt, dtype=float)

        while t0 < t_max and not steady_reached:
            t1 = min(t0 + chunk_i, t_max)

            sol = solve_ivp(
                rhs,
                t_span=(t0, t1),
                y0=x,
                method="BDF",
                rtol=rtol,
                atol=atol,
                max_step=max_step,
                dense_output=True,
            )

            if not sol.success:
                x = np.maximum(sol.y[:, -1], EPS)
                t0 = float(sol.t[-1])
                break

            if next_sample < warmup:
                next_sample = np.ceil(warmup / dt_check) * dt_check

            if next_sample <= t1 + 1e-12:
                n_steps = int(np.floor((t1 - next_sample) / dt_check)) + 1
                t_samples = next_sample + dt_check * np.arange(n_steps, dtype=float)

                for ts in t_samples:
                    x_ts = np.maximum(np.asarray(sol.sol(ts), dtype=float), EPS)
                    anet_ts = compute_anet(x_ts)

                    if prev_x is None:
                        prev_x = x_ts.copy()
                        prev_anet = anet_ts
                        prev_sample_time = float(ts)
                    else:
                        dA_dt = abs(anet_ts - prev_anet) / dt_check
                        rel_dx = np.max(np.abs(x_ts - prev_x) / dt_check)

                        if (dA_dt < dA_dt_thresh) and (rel_dx < rel_dx_thresh):
                            steady_counter += 1
                            anet_window.append(anet_ts)
                            if len(anet_window) > required_passes:
                                anet_window.pop(0)
                        else:
                            steady_counter = 0
                            anet_window.clear()

                        prev_x = x_ts.copy()
                        prev_anet = anet_ts
                        prev_sample_time = float(ts)

                        if steady_counter >= required_passes:
                            steady_reached = True
                            anet_mean_steady = float(np.mean(anet_window)) if anet_window else float(anet_ts)
                            break

                next_sample = float(t_samples[-1] + dt_check) if len(t_samples) else next_sample

            x = np.maximum(sol.y[:, -1], EPS)
            t0 = float(sol.t[-1])

        if steady_reached:
            anet_curve[i] = anet_mean_steady
            x_current = prev_x.copy() if prev_x is not None else x.copy()
        else:
            x_current = x.copy()
            anet_curve[i] = compute_anet(x_current)

        if i == 0 and not is_initial:
            if (not np.isfinite(anet_curve[i])) or (anet_curve[i] < -30) or (anet_curve[i] > 1000):
                return np.full_like(co2_range, np.inf, dtype=float)

    return anet_curve


# ------------------------------
# 4. PERTURBED TRUTH + SYNTHETIC TARGET
# ------------------------------
def perturb_parameters(ref_k, param_names, pathways=("CBC", "RES", "SUC"), factor=1.5, sigma=0.0, seed=0):
    """
    The true rate constants of the synthetic problem: the reference values with whole pathways changed.
    A parameter belongs to a pathway if its name ends with the pathway tag (e.g. "...CBC").

      factor  every parameter of the listed pathways is multiplied by it (1.5 = +50 %; 1 = no change)
      sigma   optional extra log-normal noise exp(N(0, sigma^2)) on the same parameters (0 = off)
      seed    seed of that noise, fixed so every method and every resubmission gets the same truth

    Parameters whose reference value is 0 stay 0. Returns (true_k, perturbed_mask, {pathway: count}).
    """
    ref_k = np.asarray(ref_k, dtype=float)
    pathways = [p.strip() for p in pathways if p and p.strip()]
    mask = np.zeros(ref_k.shape, dtype=bool)
    counts = {}
    if pathways and (factor != 1.0 or sigma > 0):
        if param_names is None:
            raise ValueError("rxnParams has no 'Parameter' column, so the pathways cannot be identified. "
                             "Add the column, or run without perturbation (--perturb-factor 1 --perturb-sigma 0).")
        names = np.asarray(param_names, dtype=str)
        if len(names) != len(ref_k):
            raise ValueError(f"'Parameter' has {len(names)} names but there are {len(ref_k)} rate constants")
        for pw in pathways:
            m = np.char.endswith(names, pw)
            if not m.any():
                raise ValueError(f"No parameter name ends with '{pw}' (check --perturb-pathways)")
            counts[pw] = int(m.sum())
            mask |= m
    if factor <= 0:
        raise ValueError("perturb factor must be > 0")
    true_k = ref_k.copy()
    true_k[mask] *= factor
    if sigma > 0:
        rng = np.random.default_rng(np.random.SeedSequence([int(seed), 7]))
        true_k[mask] *= np.exp(rng.normal(0.0, sigma, size=int(mask.sum())))
    return true_k, mask & (ref_k > 0), counts


# SYNTHETIC TARGET (simulated from model_ctx["k"], which build_problem sets to the true k)
def build_target_from_initial_k(model_ctx, co2_range):
    sim = simulate_ACi_curve(
        S=model_ctx["S"],
        x0=model_ctx["x0"],
        c_fixed=model_ctx["c"],
        idx_ode=model_ctx["idx_ode"],
        vc_idx=model_ctx["vc_idx"],
        vo_idx=model_ctx["vo_idx"],
        rd_idx=model_ctx["rd_idx"],
        co2_range=co2_range,
        opt=None,
        k_vec=model_ctx["k"],
        unit_conversion=model_ctx["unit_conversion"],
        c_idx=model_ctx["c_idx"],
        is_initial=False,
        verbose=False,
    )    


    targetACi = sim #sim["anet_curve"].astype(float)
    sigma_array = np.maximum(1, 0.1 * np.abs(targetACi))

    target_ctx = {
        "co2_range": np.asarray(co2_range, dtype=float),
        "targetACi": targetACi,
        "sigma_array": sigma_array,
        "true_k": model_ctx["k"],
        "ref_k": model_ctx.get("ref_k", model_ctx["k"]),
        "meta": {
            "source": "simulate_aci_curve_from_true_k",
            "n_points": int(len(targetACi)),
        },
    }
    return target_ctx


# ------------------------------
# 5. PARAMETER BOUNDS
# ------------------------------
def make_param_bounds(ref_k, true_k=None, half_width_decades=0.5, max_shift_decades=0.4,
                      margin_decades=0.1, problem_seed=0):
    """
    Per-parameter search box on the log10 scale, built around the REFERENCE value (what one would
    know from the literature), one decade wide by default (w = 0.5: from centre / 3.16 to centre x 3.16):

        centre = log10 k_ref + s,   log10 lb = centre - w,   log10 ub = centre + w

    The shift s is random, drawn once per parameter from problem_seed (the same boxes for every
    method and every run with that seed). It keeps the answer from sitting exactly at the box
    centre, where every linear embedding (REMBO, HeSBO, ALEBO) passes through.

    General rule (with or without perturbation): with d = log10(k_true / k_ref),
        s ~ Uniform( max(-S, d - (w - m)),  min(S, d + (w - m)) )
    so |s| <= S (= max_shift) and the true value is always at least m decades (margin) inside its box.
      unperturbed (d = 0):   s in [-S, S]              (identical to the earlier boxes)
      x 1.5 (d = +0.176):    s in [-0.224, +0.4]       (w = 0.5, S = 0.4, m = 0.1)
    A perturbation larger than w - m decades cannot be contained: then this raises an error asking
    for a wider box (larger half-width) instead of silently building a box that misses the truth.

    Parameters with k_ref == 0 get [0, 0] and are held at exactly 0.
    """
    ref_k = np.asarray(ref_k, dtype=float)
    true_k = ref_k.copy() if true_k is None else np.asarray(true_k, dtype=float)
    w, S, m = float(half_width_decades), float(max_shift_decades), float(margin_decades)
    if np.any(ref_k < 0) or np.any(true_k < 0):
        raise ValueError("Rate constants must be non-negative")
    if ref_k.shape != true_k.shape:
        raise ValueError("ref_k and true_k have different lengths")
    if np.any((ref_k == 0) != (true_k == 0)):
        raise ValueError("A parameter is 0 in the reference but not in the truth (or vice versa)")
    if not (w > 0 and 0 <= m < w and S >= 0):
        raise ValueError("Need half_width > 0, 0 <= margin < half_width and max_shift >= 0")

    pos = ref_k > 0
    d = np.zeros_like(ref_k)
    d[pos] = np.log10(true_k[pos] / ref_k[pos])
    reach = w - m                           # the truth may be at most this far from the box centre
    lo = np.maximum(-S, d - reach)
    hi = np.minimum(S, d + reach)
    bad = pos & (lo > hi + 1e-12)
    if np.any(bad):
        raise ValueError(
            f"{int(bad.sum())} parameter(s) are {np.abs(d[bad]).max():.3f} decades from their reference, more than "
            f"half-width - margin = {reach:.3f} (+ max shift {S:.3f}) allows. Increase --bound-half-width "
            f"(or --bound-shift), or reduce the perturbation. Indices: {np.where(bad)[0][:20].tolist()}")
    hi = np.maximum(hi, lo)

    rng = np.random.default_rng(problem_seed)
    u = rng.random(size=ref_k.shape)        # one draw per parameter (d = 0 gives the earlier boxes)
    shift = lo + u * (hi - lo)

    param_bounds = np.zeros((2, len(ref_k)), dtype=float)
    centre = np.log10(ref_k[pos]) + shift[pos]
    param_bounds[0, pos] = 10.0 ** (centre - w)
    param_bounds[1, pos] = 10.0 ** (centre + w)

    # guarantee, checked: every true value inside its box by at least the margin (rounding tolerance)
    lt, lb, ub = np.log10(true_k[pos]), np.log10(param_bounds[0, pos]), np.log10(param_bounds[1, pos])
    if np.any(lt < lb + m - 1e-9) or np.any(lt > ub - m + 1e-9):
        raise RuntimeError("internal check failed: a true value is not inside its box by the margin")
    return param_bounds


# ------------------------------
# 6. THE PROBLEM SEEN BY OPTIMIZERS
# ------------------------------
class ACiProblem:
    """
    f(z) = chi-square of the simulated A/Ci curve at k(z), for z in [-1, 1]^D.

        k_i = exp(c_i + h_i * z_i)   for active parameters (c, h = centre and half-width of the ln-box)
        k_i = 0                      for parameters fixed at zero

    A failed or rejected simulation returns +inf; optimizers decide how to model that.
    """

    def __init__(self, model_ctx, target_ctx, param_bounds):
        self.model_ctx = model_ctx
        self.target_ctx = target_ctx
        self.param_bounds = np.asarray(param_bounds, dtype=float)

        lb, ub = self.param_bounds
        self.fixed_zero_mask = (lb == 0.0) & (ub == 0.0)
        self.active_mask = ~self.fixed_zero_mask
        bad = self.active_mask & ((lb <= 0) | (ub <= lb))
        if np.any(bad):
            raise ValueError(f"Active parameters need 0 < lb < ub; problem indices: {np.where(bad)[0].tolist()}")

        ln_lb, ln_ub = np.log(lb[self.active_mask]), np.log(ub[self.active_mask])
        self.centre = 0.5 * (ln_lb + ln_ub)
        self.half_width = 0.5 * (ln_ub - ln_lb)
        # exp(centre +/- half_width) can differ from lb/ub in the last bit; k is clipped to the exact bounds
        self._lb_active, self._ub_active = lb[self.active_mask].copy(), ub[self.active_mask].copy()

        self.n_total = len(lb)
        self.D = int(self.active_mask.sum())

    def z_to_k(self, z):
        z = np.asarray(z, dtype=float).reshape(-1)
        if z.shape[0] != self.D:
            raise ValueError(f"z has length {z.shape[0]}, expected {self.D}")
        if np.any(np.abs(z) > 1.0 + 1e-9):
            raise ValueError("z must lie in [-1, 1]^D")
        k = np.zeros(self.n_total, dtype=float)          # fixed parameters stay exactly 0
        k[self.active_mask] = np.clip(np.exp(self.centre + self.half_width * np.clip(z, -1.0, 1.0)),
                                      self._lb_active, self._ub_active)
        return k

    def z_to_k_many(self, Z):
        """Row-wise z_to_k for an (n, D) array; returns (n, n_parameters)."""
        Z = np.atleast_2d(np.asarray(Z, dtype=float))
        K = np.zeros((Z.shape[0], self.n_total), dtype=float)
        K[:, self.active_mask] = np.clip(np.exp(self.centre + self.half_width * np.clip(Z, -1.0, 1.0)),
                                         self._lb_active, self._ub_active)
        return K

    def simulate(self, k_full):
        m, t = self.model_ctx, self.target_ctx
        return simulate_ACi_curve(
            S=m["S"],
            x0=m["x0"],
            c_fixed=m["c"],
            idx_ode=m["idx_ode"],
            vc_idx=m["vc_idx"],
            vo_idx=m["vo_idx"],
            rd_idx=m["rd_idx"],
            co2_range=t["co2_range"],
            opt=None,
            k_vec=k_full,
            unit_conversion=m["unit_conversion"],
            c_idx=m["c_idx"],
            is_initial=False,      # same objective in every phase and for every method
            verbose=False,
        )

    def chi_square(self, k_full):
        anet = self.simulate(k_full)
        if not np.all(np.isfinite(anet)):
            return float("inf")
        r = (self.target_ctx["targetACi"] - anet) / self.target_ctx["sigma_array"]
        return float(np.dot(r, r))

    def evaluate(self, z):
        """(chi-square, simulated A/Ci curve) at k(z). Chi-square is +inf if the curve is not finite.
        Used by the benchmark core so every evaluation's curve is saved (RMSE etc. without re-simulating)."""
        anet = np.asarray(self.simulate(self.z_to_k(z)), dtype=float)
        if not np.all(np.isfinite(anet)):
            return float("inf"), anet
        r = (self.target_ctx["targetACi"] - anet) / self.target_ctx["sigma_array"]
        return float(np.dot(r, r)), anet

    def __call__(self, z):
        return self.chi_square(self.z_to_k(z))


def build_problem(dataset_xlsx, half_width_decades=0.5, max_shift_decades=0.4, problem_seed=0,
                  co2_range=CO2_RANGE, perturb_pathways=("CBC", "RES", "SUC"), perturb_factor=1.5,
                  perturb_sigma=0.0, perturb_seed=0, margin_decades=0.1):
    """
    1. load the model; the reference k = ValueDay
    2. true k = reference with the listed pathways perturbed (perturb_parameters)
    3. target A/Ci curve simulated from the true k
    4. boxes built around the reference k, the true k guaranteed inside (make_param_bounds)
    """
    model_ctx = load_model_from_excel(dataset_xlsx)
    ref_k = model_ctx["ref_k"]
    true_k, mask, counts = perturb_parameters(ref_k, model_ctx["param_names"], perturb_pathways,
                                              perturb_factor, perturb_sigma, perturb_seed)
    model_ctx["k"] = true_k.copy()          # simulated for the target
    model_ctx["true_k"] = true_k.copy()     # what the optimizers should recover
    model_ctx["perturbed_mask"] = mask
    model_ctx["perturbation"] = {"pathways": list(counts), "counts": counts, "factor": float(perturb_factor),
                                 "sigma": float(perturb_sigma), "seed": int(perturb_seed),
                                 "n_perturbed": int(mask.sum())}

    target_ctx = build_target_from_initial_k(model_ctx, co2_range=co2_range)
    if not np.all(np.isfinite(target_ctx["targetACi"])):
        raise ValueError("The target A/Ci curve simulated at the true (perturbed) k is not finite "
                         f"({target_ctx['targetACi']}); every chi-square would be inf. "
                         "Try a smaller perturbation.")
    param_bounds = make_param_bounds(ref_k, true_k, half_width_decades, max_shift_decades,
                                     margin_decades, problem_seed)
    return ACiProblem(model_ctx, target_ctx, param_bounds)

