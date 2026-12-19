"""maaqc.pka.montecarlo -- Monte Carlo propagation of pKa uncertainty (single
pKa and the full 5-state chain), Boltzmann protonation states and the
worst-case M3 check."""
from __future__ import annotations

from typing import Optional

from maaqc import core
from maaqc import thermo
from maaqc.pka import calib as pka_calib
from maaqc.pka import cycle as pka_cycle


# ─────────────────────────────────────────────
#  MONTE CARLO — pKa UNCERTAINTY PROPAGATION (PHASE 1)
# ─────────────────────────────────────────────
#
# DERIVATION NOTE (why the noise is applied only to E_aq and G_corr, not to
# E_gas separately, in the "born" method):
#
#   dG_gas       = (G_gas_base − G_gas_acid)·H2K + G_HPLUS_GAS
#   dG_solv_X    = (E_aq_X − E_gas_X)·H2K + DG_CONC_CORR
#   dG_aq(born)  = dG_gas + dG_solv_base + DG_SOLV_HPLUS + DG_CONC_CORR
#                  − dG_solv_acid
#
#   Substituting G_gas_X = E_gas_X + G_corr_X and expanding, ALL the
#   E_gas_acid/E_gas_base terms cancel algebraically (and so does the
#   species' DG_CONC_CORR, which appears once with each sign; the H⁺'s
#   explicit DG_CONC_CORR does NOT cancel: Δn = +1). What remains is
#   identical in form to the direct method:
#
#   dG_aq(born) = (E_aq_base − E_aq_acid + G_corr_base − G_corr_acid)·H2K
#                 + (G_HPLUS_GAS + DG_CONC_CORR + DG_SOLV_HPLUS)  # = G_HPLUS_AQ_BORN
#
#   dG_aq(direct) = (E_aq_base − E_aq_acid + G_corr_base − G_corr_acid)·H2K
#                   + G_HPLUS_AQ_DIRECT                           # (= the same)
#
#   In other words: "born" and "direct" have EXACTLY the same sensitivity to
#   noise in E_aq/G_corr and now also the same G(H⁺,aq) constant. The
#   noise model below is the same for both methods, and only the
#   starting point changes (base_result["dG_aq_kcal"]). If the formula of
#   compute_pka() ever changes (e.g. DG_CONC_CORR stops cancelling), this
#   note and the test_born_and_direct_same_noise_sensitivity() test become
#   invalid and this function needs to be revisited.
#
# MODELED UNCERTAINTY SOURCES:
#   - sigma_elec_kcal  : electronic SP energy (functional/basis), per state,
#                        independent between acid and base.
#   - sigma_gcorr_kcal : thermal correction G_corr (ZPE+TS), per state,
#                        independent between acid and base.
#   - sigma_hplus_kcal : G(H⁺,aq) -- constant shared across the WHOLE pKa
#                        chain. This is why it supports shared_hplus_draw: when
#                        running several pKa's of the same chain (pKa0, pKa1,
#                        pKa2), the SAME sample array must be passed for
#                        this constant, or the uncertainty of
#                        derived quantities (Δ between pKa's, species
#                        fractions) ends up overestimated.

def _calibration_intercept_draw(fit: dict, n_samples: int,
                                rng: core.np.random.Generator) -> Optional[core.np.ndarray]:
    """
    b ~ b̂ + t_{n−1}·s_LOO·√(1+1/n) . None if the
    calibration has n < CALIB_MIN_N or loo_rmse is not finite: that class falls
    back to the raw MC. Note: s_LOO already includes a
    √(n/(n−1)) factor relative to the offsets' sample standard deviation, so
    the additional √(1+1/n) makes the draw somewhat conservative.
    """
    n, s_loo = fit.get("n", 0), fit.get("loo_rmse", float("nan"))
    if n < pka_calib.CALIB_MIN_N or not core.np.isfinite(s_loo):
        return None
    if fit.get("mode") == "linear":
        # linear mode: returns STANDARD t_{n−2}; compute_pka_montecarlo scales it
        # with the prediction error at x0 (depends on each segment's raw pKa).
        return rng.standard_t(n - 2, size=n_samples)
    return (fit["intercept"]
            + rng.standard_t(n - 1, size=n_samples) * s_loo * core.np.sqrt(1.0 + 1.0 / n))


def compute_pka_montecarlo(
    data_acid: dict,
    data_base: dict,
    T: float = core.T_STD,
    method: str = "auto",
    gcorr_source: str = "harmonic",
    n_samples: int = 10_000,
    sigma_elec_kcal: float = 0.5,
    sigma_gcorr_kcal: float = 0.4,
    sigma_hplus_kcal: float = 2.5,
    shared_hplus_draw: Optional[core.np.ndarray] = None,
    rng: Optional[core.np.random.Generator] = None,
    calibration_fit: Optional[dict] = None,
    calib_intercept_draw: Optional[core.np.ndarray] = None,
) -> dict:
    """
    Calibrated mode: if `calibration_fit` (output of
    fit_empirical_correction) and `calib_intercept_draw` (shape (n_samples,),
    draw of the intercept b ~ b̂ + t_{n−1}·s_LOO·√(1+1/n), SHARED across all
    uses of that class, see _calibration_intercept_draw) are passed, the
    sampled pKa is slope·pKa_raw + b_draw. In that mode σ_H⁺ and
    σ_elec/σ_gcorr are NOT sampled (the calibration residual already contains
    them) and `hplus_draw` is left as None. Pending: conformational
    uncertainty (bootstrap over conformers).
    Linear mode: prediction error at x0 (slope included, see below); offset: just b.

    Propagates uncertainty in the pKa of AH → A⁻ + H⁺ via Monte Carlo,
    reusing compute_pka() as the single source of truth for the
    deterministic value (same state mapping, same charge/atom-count
    validation, same born/direct/auto method).

    It does not re-read files nor reimplement the thermodynamic cycle: it takes
    dG_aq_kcal already computed by compute_pka() as the center of the distribution
    and adds Gaussian perturbations on the terms that compute_pka()
    already exposes in its result dict (E_sp_aq_acid/base_Eh -- if
    available -- or, if not, on a combined sigma, see the macrostate
    case below).

    Parameters
    ----------
    data_acid, data_base : dict
        Same dicts that compute_pka() would receive (output of
        collect_mol_data() or compute_tautomer_equilibrium()).
    n_samples : int
        Number of Monte Carlo samples.
    sigma_elec_kcal, sigma_gcorr_kcal : float
        Assumed standard deviation for the electronic SP energy and the
        thermal correction, respectively, per state (kcal/mol).
    sigma_hplus_kcal : float
        Assumed standard deviation for G(H⁺,aq) -- typical spread among
        literature values (Pliego-Riveros, Kelly-Cramer-Truhlar,
        Zhan-Dixon).
    shared_hplus_draw : np.ndarray, optional
        If provided (shape (n_samples,)), used as the G(H⁺,aq) perturbation
        instead of sampling a new one -- to correlate the same
        systematic error across several pKa's of the same chain (see
        run_chain_montecarlo(), phase 2).
    rng : np.random.Generator, optional
        Random number generator; if not provided, uses one without a
        fixed seed (not reproducible across runs).

    Returns
    -------
    dict with:
        ok               : bool
        base_result      : dict -- compute_pka() output (deterministic)
        method_used      : 'born' | 'direct' (resolved, never 'auto')
        pka_samples      : np.ndarray, shape (n_samples,)
        pka_mean         : float
        pka_std          : float (ddof=1)
        pka_median       : float
        pka_ci95         : tuple (lo, hi) -- 2.5/97.5 percentiles
        hplus_draw       : np.ndarray -- the G(H⁺,aq) perturbation used
                            (to reuse as shared_hplus_draw for another pKa)
        warnings         : list[str]
    """
    base_result = pka_cycle.compute_pka(
        data_acid, data_base, T=T, method=method,
        gcorr_source=gcorr_source, verbose=False,
    )

    out: dict = {
        "ok": False,
        "base_result": base_result,
        "method_used": base_result.get("method"),
        "n_samples": n_samples,
        "pka_samples": None,
        "pka_mean": None, "pka_std": None, "pka_median": None,
        "pka_ci95": None,
        "hplus_draw": None,
        "sigma_elec_kcal": sigma_elec_kcal,
        "sigma_gcorr_kcal": sigma_gcorr_kcal,
        "sigma_hplus_kcal": sigma_hplus_kcal,
        "warnings": list(base_result.get("warnings", [])),
    }

    if not base_result.get("ok"):
        out["warnings"].append(
            "Deterministic compute_pka() failed (ok=False); cannot "
            "build a Monte Carlo distribution on top of an invalid "
            "cycle. Check base_result's warnings."
        )
        return out

    if n_samples < 2:
        out["warnings"].append(f"n_samples={n_samples} too low; ≥2 required.")
        return out

    if shared_hplus_draw is not None and len(shared_hplus_draw) != n_samples:
        raise ValueError(
            f"shared_hplus_draw has {len(shared_hplus_draw)} samples, "
            f"but n_samples={n_samples}. They must match so it can be added "
            f"term by term with the rest of the perturbations."
        )

    if rng is None:
        rng = core.np.random.default_rng()

    if calibration_fit is not None:
        if calib_intercept_draw is None or len(calib_intercept_draw) != n_samples:
            raise ValueError("calibration_fit requires calib_intercept_draw with "
                             f"{n_samples} samples.")
        pka_raw = base_result["dG_aq_kcal"] / (core.R_KCAL * T * core.LN10)
        if calibration_fit.get("mode") == "linear":
            # δ ~ t_{n−2}·s_LOO·√(1 + 1/n + (x0−x̄)²/Sxx) (s_LOO instead of s: conservative)
            cx = core.np.asarray(calibration_fit["calib_x"], dtype=float)
            n_c, sxx = len(cx), float(core.np.sum((cx - cx.mean()) ** 2))
            scale = calibration_fit["loo_rmse"] * core.np.sqrt(
                1.0 + 1.0 / n_c + (pka_raw - cx.mean()) ** 2 / sxx)
            pka_samples = (calibration_fit["slope"] * pka_raw + calibration_fit["intercept"]
                           + core.np.asarray(calib_intercept_draw) * scale)
        else:
            pka_samples = calibration_fit["slope"] * pka_raw + core.np.asarray(calib_intercept_draw)
        ci_lo, ci_hi = core.np.percentile(pka_samples, [2.5, 97.5])
        out["warnings"].append(
            "Calibrated MC: no generic σ_H⁺/σ_elec/σ_gcorr (the calibration "
            "residual already contains them); conformational uncertainty NOT included.")
        out.update({
            "ok": True, "calibrated": True,
            "pka_samples": pka_samples,
            "pka_mean":   float(core.np.mean(pka_samples)),
            "pka_std":    float(core.np.std(pka_samples, ddof=1)),
            "pka_median": float(core.np.median(pka_samples)),
            "pka_ci95":   (float(ci_lo), float(ci_hi)),
            "hplus_draw": None,
        })
        return out

    d_hplus = (
        shared_hplus_draw if shared_hplus_draw is not None
        else rng.normal(0.0, sigma_hplus_kcal, size=n_samples)
    )

    base_dG_aq = base_result["dG_aq_kcal"]

    # ── Do we have E_sp_aq separately (normal case) or only combined G_total
    #    (neutral+zwitterion macrostate case, see compute_tautomer_equilibrium)? ──
    have_separate_terms = (
        base_result.get("E_sp_aq_acid_Eh") is not None and
        base_result.get("E_sp_aq_base_Eh") is not None
    )

    if have_separate_terms:
        # Independent noise in electronic energy and thermal correction,
        # per state (acid and base are different calculations → uncorrelated
        # errors between them). See the derivation note above: this
        # is valid for both method_used='born' and 'direct'.
        d_elec_acid  = rng.normal(0.0, sigma_elec_kcal,  size=n_samples)
        d_elec_base  = rng.normal(0.0, sigma_elec_kcal,  size=n_samples)
        d_gcorr_acid = rng.normal(0.0, sigma_gcorr_kcal, size=n_samples)
        d_gcorr_base = rng.normal(0.0, sigma_gcorr_kcal, size=n_samples)

        dG_aq_samples = (
            base_dG_aq
            + (d_elec_base - d_elec_acid)
            + (d_gcorr_base - d_gcorr_acid)
            + d_hplus
        )
    else:
        # Combined macrostate (or, for some reason, no breakdown): there is no
        # way to separate the electronic contribution from the thermal one within
        # G_total_Eh, which is already mixed with internal Boltzmann weights. A
        # combined sigma in quadrature is used as a conservative approximation and
        # is recorded in warnings -- this is a simplification,
        # not a rigorous treatment of the ensemble error.
        out["warnings"].append(
            "No separate E_sp_aq/G_corr breakdown (likely a "
            "neutral+zwitterion macrostate); using a combined sigma "
            "sqrt(sigma_elec² + sigma_gcorr²) per state instead of separating "
            "the two error sources."
        )
        sigma_total = float(core.np.hypot(sigma_elec_kcal, sigma_gcorr_kcal))
        d_total_acid = rng.normal(0.0, sigma_total, size=n_samples)
        d_total_base = rng.normal(0.0, sigma_total, size=n_samples)

        dG_aq_samples = (
            base_dG_aq
            + (d_total_base - d_total_acid)
            + d_hplus
        )

    pka_samples = dG_aq_samples / (core.R_KCAL * T * core.LN10)
    ci_lo, ci_hi = core.np.percentile(pka_samples, [2.5, 97.5])

    out.update({
        "ok": True,
        "pka_samples": pka_samples,
        "pka_mean":   float(core.np.mean(pka_samples)),
        "pka_std":    float(core.np.std(pka_samples, ddof=1)),
        "pka_median": float(core.np.median(pka_samples)),
        "pka_ci95":   (float(ci_lo), float(ci_hi)),
        "hplus_draw": d_hplus,
    })
    return out




# ─────────────────────────────────────────────
#  BOLTZMANN DISTRIBUTION BETWEEN STATES
# ─────────────────────────────────────────────

def boltzmann_protonation_states(
    pKa1: Optional[float],
    pKa2: Optional[float],
    pH_values: list[float],
    T: float = core.T_STD,
) -> core.pd.DataFrame:
    """
    Computes the species distribution between protonation states
    at multiple pH values using chained Henderson-Hasselbalch.

    For a diacid with pKa1 (AH₂ → AH⁻) and pKa2 (AH⁻ → A²⁻):

      f(AH₂) = 1 / D
      f(AH⁻) = 10^(pH − pKa1) / D
      f(A²⁻) = 10^(2·pH − pKa1 − pKa2) / D
      D = 1 + 10^(pH − pKa1) + 10^(2·pH − pKa1 − pKa2)

    If only pKa1 is present (no pKa2 / no dianion):
      f(AH)  = 1 / (1 + 10^(pH − pKa1))
      f(A⁻)  = 10^(pH − pKa1) / (1 + 10^(pH − pKa1))

    Returns a DataFrame with columns:
      pH, f_neutral, f_anion, f_dianion (if pKa2 is available)
    """
    rows = []
    for pH in pH_values:
        if pKa1 is not None and pKa2 is not None:
            a0 = 1.0
            a1 = 10 ** (pH - pKa1)
            a2 = 10 ** (2 * pH - pKa1 - pKa2)
            D  = a0 + a1 + a2
            rows.append({
                "pH":        pH,
                "f_neutral": a0 / D,
                "f_anion":   a1 / D,
                "f_dianion": a2 / D,
            })
        elif pKa1 is not None:
            a0 = 1.0
            a1 = 10 ** (pH - pKa1)
            D  = a0 + a1
            rows.append({
                "pH":        pH,
                "f_neutral": a0 / D,
                "f_anion":   a1 / D,
            })
        else:
            rows.append({"pH": pH})

    return core.pd.DataFrame(rows)


# Worst-case test for pKa(M3) = pKa2 (B⁻ → C²⁻).
WORST_CASE_F_MIN = 0.95          # minimum B⁻ fraction to call the conclusion "robust"
WORST_CASE_DQ    = "−1→−2"       # charge class of the calibrators that bound the bias


def worst_case_bias_m3(gcorr_source: str = "goodvibes") -> dict:
    """Largest error (calc − exp) among calibrators with charge change −1→−2.

    Walks EMPIRICAL_CALIBRATION over the types whose EMPIRICAL_TYPE_META['dq'] is
    WORST_CASE_DQ (today only Glu's −1→−2 step) with a computed pKa available.
    Does not depend on CALIB_MIN_N: it is a bound on the bias, not a calibration.
    """
    calc_key = "calc_goodvibes" if gcorr_source == "goodvibes" else "calc_harmonic"
    pts = []
    for gt, meta in pka_calib.EMPIRICAL_TYPE_META.items():
        if meta.get("dq") != WORST_CASE_DQ or "components" in meta:
            continue
        for pt in pka_calib.EMPIRICAL_CALIBRATION.get(gt, []):
            if pt.get(calc_key) is not None and pt.get("exp") is not None:
                pts.append((pt[calc_key] - pt["exp"], pt["mol"], gt))
    if not pts:
        return {"ok": False, "reason": f"no {WORST_CASE_DQ} calibrators with a computed pKa"}
    bias, mol, gt = max(pts)
    return {"ok": True, "bias": float(bias), "mol": mol, "group_type": gt, "n": len(pts)}


def worst_case_m3_test(pKa0: Optional[float], pKa1: float, pKa2_raw: float,
                       f_R: Optional[float], f_D: Optional[float], bias: Optional[float],
                       pH: float = thermo.PH_ANTARCTIC, f_min: float = WORST_CASE_F_MIN) -> dict:
    """Worst-case speciation test.

    Lowers the UNcalibrated pKa(M3) by `bias` (the largest −1→−2 calibrator error),
    recomputes the speciation at `pH`, and calls the "B⁻ dominates" conclusion robust if
    f(B⁻) ≥ f_min. Also reports b*: the pKa(M3) bias at which f(B⁻) drops
    exactly to f_min, to read the margin regardless of the outcome. pKa0 and
    pKa1 enter as-is (calibrated or raw). One-sided: all calibrated
    classes overestimate the pKa.
    """
    def f_B(pk2: float) -> float:
        row = boltzmann_5state(pKa0, pKa1, pk2, f_R, f_D, [pH])
        return float(row.iloc[0].get("f_anion", float("nan")))

    f_raw = f_B(pKa2_raw)
    out = {"pH": pH, "f_min": f_min, "pKa2_raw": pKa2_raw, "f_B_raw": f_raw,
           "bias": bias, "pKa2_shifted": None, "f_B_shifted": None,
           "robust": None, "bias_star": None}
    # b*: f(B⁻) increases monotonically with pKa2 → bisection over pKa2. None if
    # f(B⁻) does not reach f_min for any pKa2 (bounded by pKa0/pKa1).
    lo, hi = pH - 30.0, pH + 30.0
    if f_B(lo) < f_min <= f_B(hi):
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if f_B(mid) < f_min else (lo, mid)
        out["bias_star"] = pKa2_raw - hi
    if bias is not None:
        out["pKa2_shifted"] = pKa2_raw - bias
        out["f_B_shifted"] = f_B(pKa2_raw - bias)
        out["robust"] = bool(out["f_B_shifted"] >= f_min)
    return out


def _print_worst_case_m3(wc: dict, bias_info: dict) -> None:
    print(f"\n  ── Worst-case test for pKa(M3) (B⁻→C²⁻), pH {wc['pH']} ──")
    print(f"    Uncalibrated pKa(M3) = {wc['pKa2_raw']:.2f}  →  "
          f"f(B⁻) = {wc['f_B_raw']*100:.1f}%")
    if wc.get("bias") is not None:
        print(f"    Bias subtracted = {wc['bias']:+.2f} ({bias_info['mol']}, "
              f"'{bias_info['group_type']}', largest {WORST_CASE_DQ} error)")
        print(f"    Shifted pKa(M3) = {wc['pKa2_shifted']:.2f}  →  "
              f"f(B⁻) = {wc['f_B_shifted']*100:.1f}%")
        verdict = "ROBUST" if wc["robust"] else "NOT robust (report as sensitivity)"
        print(f"    'B⁻ dominates' conclusion (threshold {wc['f_min']*100:.0f}%): {verdict}")
    else:
        print(f"    No {WORST_CASE_DQ} calibrator: {bias_info.get('reason')}")
    if wc.get("bias_star") is not None:
        print(f"    b* (bias at which f(B⁻) drops to {wc['f_min']*100:.0f}%) = "
              f"{wc['bias_star']:.2f} pKa units")


def boltzmann_5state(
    pKa0: Optional[float],
    pKa1: Optional[float],
    pKa2: Optional[float],
    f_R: Optional[float],
    f_D: Optional[float],
    pH_values: list[float],
) -> core.pd.DataFrame:
    """
    Chained Henderson-Hasselbalch distribution for the full chain:

        A⁺ (cation)  ⇌  [R (neutral) ⇌ D (zwitterion)]  ⇌  B⁻ (anion)  ⇌  C²⁻ (dianion)
              pKa0                  (f_R / f_D, no pH)        pKa1          pKa2

    pKa0 = A → neutral/zwitterion + H⁺
    pKa1 = neutral/zwitterion → B + H⁺
    pKa2 = B → C + H⁺

    f_R, f_D: fraction of R and D WITHIN the neutral macrostate (constant
    with pH, comes from compute_tautomer_equilibrium). If not provided,
    f_R = 1, f_D = 0 is assumed (the whole macrostate is reported as "neutral").

    Any pKa that is None is treated as "that state does not exist" (its
    branch of the chain is omitted, same as boltzmann_protonation_states).

    Returns a DataFrame with columns: pH, f_cation, f_R, f_D, f_neutral_macro,
    f_anion, f_dianion (whichever apply).
    """
    if f_R is None or f_D is None:
        f_R, f_D = 1.0, 0.0

    def _pow10(exp):
        # clip to avoid overflow when a pKa is very far from the pH range
        # (with physically reasonable pKa's this never triggers)
        return 10.0 ** core.np.clip(exp, -300.0, 300.0)

    rows = []
    for pH in pH_values:
        r0 = _pow10(pKa0 - pH) if pKa0 is not None else 0.0
        r1 = _pow10(pH - pKa1) if pKa1 is not None else 0.0
        r2 = (_pow10(2 * pH - pKa1 - pKa2)
              if (pKa1 is not None and pKa2 is not None) else 0.0)

        D = 1.0 + r0 + r1 + r2
        f_neutral_macro = 1.0 / D
        row = {
            "pH":               pH,
            "f_neutral_macro":  f_neutral_macro,
            "f_R":              f_neutral_macro * f_R,
            "f_D":              f_neutral_macro * f_D,
        }
        if pKa0 is not None:
            row["f_cation"] = r0 / D
        if pKa1 is not None:
            row["f_anion"] = r1 / D
        if pKa1 is not None and pKa2 is not None:
            row["f_dianion"] = r2 / D
        rows.append(row)

    return core.pd.DataFrame(rows)


# ─────────────────────────────────────────────
#  MONTE CARLO — FULL 5-STATE CHAIN (PHASE 2)
# ─────────────────────────────────────────────

def _boltzmann_5state_vectorized(
    pKa0_samples: Optional[core.np.ndarray],
    pKa1_samples: Optional[core.np.ndarray],
    pKa2_samples: Optional[core.np.ndarray],
    f_R: Optional[float],
    f_D: Optional[float],
    pH_values: list[float],
) -> core.pd.DataFrame:
    """
    Vectorized version of boltzmann_5state() over an additional Monte Carlo
    sample axis. Instead of calling boltzmann_5state() once for
    each of the N samples (with N=10,000 and ~140 pH values that would be
    ~1.4M evaluations in a pure Python loop), it builds 2D arrays
    (n_samples, n_pH) with numpy broadcasting and reduces to percentiles per
    pH column at the end.

    Reproduces exactly the same formula as boltzmann_5state() (same
    r0/r1/r2/D) -- if that function changes, this one must be updated in
    parallel; there is no single source of truth here because a scalar
    version looping over N=10⁴ samples would be too slow for
    interactive use.

    Parameters
    ----------
    pKa0_samples, pKa1_samples, pKa2_samples : np.ndarray or None
        MC sample arrays (same n_samples each, generated with the
        same shared_hplus_draw if from the same chain -- see
        run_chain_montecarlo()). None if that pKa does not exist in the chain
        (same criterion as boltzmann_5state: that branch is omitted).
    f_R, f_D : float, optional
        Same as in boltzmann_5state(); default 1.0/0.0 if not provided.
    pH_values : list[float]

    Returns
    -------
    pd.DataFrame with a 'pH' column and, for each applicable fraction
    (f_neutral_macro, f_R, f_D, f_cation, f_anion, f_dianion), three
    columns: '{frac}_lo' (2.5th percentile), '{frac}_median', '{frac}_hi'
    (97.5th percentile). Empty DataFrame if no sample is available.
    """
    if f_R is None or f_D is None:
        f_R, f_D = 1.0, 0.0

    have_pka0 = pKa0_samples is not None
    have_pka1 = pKa1_samples is not None
    have_pka2 = have_pka1 and (pKa2_samples is not None)

    if not have_pka0 and not have_pka1:
        return core.pd.DataFrame()

    n_samples = (
        len(pKa0_samples) if have_pka0 else
        len(pKa1_samples)
    )
    for name, arr in [("pKa0", pKa0_samples), ("pKa1", pKa1_samples), ("pKa2", pKa2_samples)]:
        if arr is not None and len(arr) != n_samples:
            raise ValueError(
                f"{name}_samples has {len(arr)} samples, expected "
                f"{n_samples} (all branches of the chain must share "
                f"the same n_samples)."
            )

    pH_arr = core.np.asarray(pH_values, dtype=float)             # shape (M,)

    def _pow10_2d(exp_2d):
        return 10.0 ** core.np.clip(exp_2d, -300.0, 300.0)

    zeros_2d = core.np.zeros((n_samples, len(pH_arr)))

    r0 = (_pow10_2d(pKa0_samples[:, None] - pH_arr[None, :])
          if have_pka0 else zeros_2d)
    r1 = (_pow10_2d(pH_arr[None, :] - pKa1_samples[:, None])
          if have_pka1 else zeros_2d)
    r2 = (_pow10_2d(2 * pH_arr[None, :] - pKa1_samples[:, None] - pKa2_samples[:, None])
          if have_pka2 else zeros_2d)

    D = 1.0 + r0 + r1 + r2
    f_neutral_macro = 1.0 / D
    f_R_arr = f_neutral_macro * f_R
    f_D_arr = f_neutral_macro * f_D

    def _summ(arr_2d):
        lo, med, hi = core.np.percentile(arr_2d, [2.5, 50.0, 97.5], axis=0)
        return lo, med, hi

    cols: dict = {"pH": pH_arr}

    for label, arr_2d in [
        ("f_neutral_macro", f_neutral_macro),
        ("f_R", f_R_arr),
        ("f_D", f_D_arr),
    ]:
        lo, med, hi = _summ(arr_2d)
        cols[f"{label}_lo"], cols[f"{label}_median"], cols[f"{label}_hi"] = lo, med, hi

    if have_pka0:
        lo, med, hi = _summ(r0 / D)
        cols["f_cation_lo"], cols["f_cation_median"], cols["f_cation_hi"] = lo, med, hi
    if have_pka1:
        lo, med, hi = _summ(r1 / D)
        cols["f_anion_lo"], cols["f_anion_median"], cols["f_anion_hi"] = lo, med, hi
    if have_pka2:
        lo, med, hi = _summ(r2 / D)
        cols["f_dianion_lo"], cols["f_dianion_median"], cols["f_dianion_hi"] = lo, med, hi

    return core.pd.DataFrame(cols)


def run_chain_montecarlo(
    data_A: Optional[dict],
    data_neutral_macro: Optional[dict],
    data_B: Optional[dict],
    data_C: Optional[dict],
    f_R: Optional[float],
    f_D: Optional[float],
    pH_values: list[float],
    T: float = core.T_STD,
    method: str = "auto",
    gcorr_source: str = "harmonic",
    n_samples: int = 10_000,
    sigma_elec_kcal: float = 0.5,
    sigma_gcorr_kcal: float = 0.4,
    sigma_hplus_kcal: float = 2.5,
    seed: Optional[int] = None,
    calibrations: Optional[dict] = None,
) -> dict:
    """
    `calibrations` = {"pKa0"|"pKa1"|"pKa2": fit_empirical_correction(...)}
    enables the calibrated MC for those segments (see compute_pka_montecarlo). The
    intercept draw is ONE per class (fit's group_type), shared
    across all segments of that class. Segments with no calibration (or with n<CALIB_MIN_N /
    undefined LOO, with a warning) keep the raw MC. Without `calibrations` the
    result is identical to the previous one (same rng flow).

    Propagates uncertainty by Monte Carlo through the ENTIRE 5-state
    chain (A⁺ ⇌ [R⇌D] ⇌ B⁻ ⇌ C²⁻), preserving the physical correlation of
    G(H⁺,aq) between pKa0/pKa1/pKa2, and returns confidence bands for the
    species fractions vs. pH.

    Same acid/base pairs that _run_extended() uses for the
    deterministic chain:
        pKa0 = compute_pka(data_A, data_neutral_macro, ...)
        pKa1 = compute_pka(data_neutral_macro, data_B,  ...)
        pKa2 = compute_pka(data_B, data_C, ...)

    Any pair with a member set to None is omitted (same criterion as
    _run_extended: pKa0 requires data_A, pKa2 requires data_B and data_C).

    Key design point: the G(H⁺,aq) perturbation (shared_hplus_draw)
    is generated ONCE here and passed identically to the three
    compute_pka_montecarlo calls. This makes pKa0/pKa1/pKa2 move in a
    correlated way across the N generated samples when the proton
    constant shifts -- which is physically correct, because it is the SAME
    constant in all three deprotonation steps. The electronic/thermal
    energy noise (sigma_elec_kcal, sigma_gcorr_kcal), on the other hand, uses
    independent generators per segment (rng.spawn), because A, R/D, B and C
    are different ORCA calculations with uncorrelated errors between them.

    Returns
    -------
    dict with:
        ok             : bool
        mc_pka0/1/2    : dict or None -- full compute_pka_montecarlo()
                         output for each present segment
        df_dist_bands  : pd.DataFrame -- output of
                         _boltzmann_5state_vectorized() (columns
                         {frac}_lo/_median/_hi for each applicable fraction)
        warnings       : list[str]
    """
    rng = core.np.random.default_rng(seed)

    # Constant shared by the whole chain -- a single draw, reused in
    # the three compute_pka_montecarlo calls below.
    shared_hplus_draw = rng.normal(0.0, sigma_hplus_kcal, size=n_samples)

    # Independent sub-generators for the E_elec/G_corr noise of each
    # segment (must not be shared between segments: each one involves
    # different ORCA calculations).
    rng_pka0, rng_pka1, rng_pka2 = rng.spawn(3)

    out: dict = {
        "ok": False,
        "n_samples": n_samples,
        "mc_pka0": None, "mc_pka1": None, "mc_pka2": None,
        "df_dist_bands": None,
        "warnings": [],
    }

    mc_pka0 = mc_pka1 = mc_pka2 = None

    cal_kw: dict = {"pKa0": {}, "pKa1": {}, "pKa2": {}}
    if calibrations:
        class_draw: dict = {}
        rng_cal = core.np.random.default_rng(None if seed is None else [seed, 1])
        for slot, fit in calibrations.items():
            if slot not in cal_kw or not fit or not fit.get("ok"):
                continue
            gt = fit.get("group_type", slot)
            if gt not in class_draw:
                class_draw[gt] = _calibration_intercept_draw(fit, n_samples, rng_cal)
            if class_draw[gt] is None:
                out["warnings"].append(
                    f"{slot}: calibration '{gt}' has n<{pka_calib.CALIB_MIN_N} or undefined LOO; "
                    f"using the raw MC for that segment.")
                continue
            cal_kw[slot] = {"calibration_fit": fit, "calib_intercept_draw": class_draw[gt]}

    if data_A is not None and data_neutral_macro is not None:
        mc_pka0 = compute_pka_montecarlo(
            data_A, data_neutral_macro, T=T, method=method, gcorr_source=gcorr_source,
            n_samples=n_samples,
            sigma_elec_kcal=sigma_elec_kcal, sigma_gcorr_kcal=sigma_gcorr_kcal,
            sigma_hplus_kcal=sigma_hplus_kcal,
            shared_hplus_draw=shared_hplus_draw, rng=rng_pka0,
            **cal_kw["pKa0"],
        )
        out["warnings"].extend(mc_pka0["warnings"])

    if data_neutral_macro is not None and data_B is not None:
        mc_pka1 = compute_pka_montecarlo(
            data_neutral_macro, data_B, T=T, method=method, gcorr_source=gcorr_source,
            n_samples=n_samples,
            sigma_elec_kcal=sigma_elec_kcal, sigma_gcorr_kcal=sigma_gcorr_kcal,
            sigma_hplus_kcal=sigma_hplus_kcal,
            shared_hplus_draw=shared_hplus_draw, rng=rng_pka1,
            **cal_kw["pKa1"],
        )
        out["warnings"].extend(mc_pka1["warnings"])

    if data_B is not None and data_C is not None:
        mc_pka2 = compute_pka_montecarlo(
            data_B, data_C, T=T, method=method, gcorr_source=gcorr_source,
            n_samples=n_samples,
            sigma_elec_kcal=sigma_elec_kcal, sigma_gcorr_kcal=sigma_gcorr_kcal,
            sigma_hplus_kcal=sigma_hplus_kcal,
            shared_hplus_draw=shared_hplus_draw, rng=rng_pka2,
            **cal_kw["pKa2"],
        )
        out["warnings"].extend(mc_pka2["warnings"])

    out["mc_pka0"], out["mc_pka1"], out["mc_pka2"] = mc_pka0, mc_pka1, mc_pka2

    if (mc_pka0 is None or not mc_pka0["ok"]) and (mc_pka1 is None or not mc_pka1["ok"]):
        out["warnings"].append(
            "Not enough valid segments to build the MC chain "
            "(at least A+neutral/zwitterion, or neutral/zwitterion+B, "
            "with a successful deterministic compute_pka() is needed)."
        )
        return out

    pKa0_samples = mc_pka0["pka_samples"] if (mc_pka0 and mc_pka0["ok"]) else None
    pKa1_samples = mc_pka1["pka_samples"] if (mc_pka1 and mc_pka1["ok"]) else None
    pKa2_samples = mc_pka2["pka_samples"] if (mc_pka2 and mc_pka2["ok"]) else None

    df_bands = _boltzmann_5state_vectorized(
        pKa0_samples, pKa1_samples, pKa2_samples, f_R, f_D, pH_values,
    )

    out["ok"] = True
    out["df_dist_bands"] = df_bands
    return out


def print_mc_summary(chain_mc: Optional[dict], pka_labels: list) -> None:
    """
    Prints a comparison table of deterministic pKa vs. Monte Carlo (mean±std,
    CI95) -- analogous to print_pka_summary(), but for the output of
    run_chain_montecarlo().

    pka_labels: list of (key, result_dict_or_None, label_str) tuples,
    e.g. [("pKa0", pka0_result, "pKa₀ (A→R/D)"), ("pKa1", pka1_result,
    "pKa₁ (R/D→B)"), ("pKa2", pka2_result, "pKa₂ (B→C)")] -- key must
    match mc_pka0/mc_pka1/mc_pka2 within chain_mc.
    """
    sep = "═" * 74
    print(f"\n{sep}")
    print("  UNCERTAINTY PROPAGATION — MONTE CARLO")
    print(sep)

    if chain_mc is None or not chain_mc.get("ok"):
        print("\n  ⚠  Monte Carlo could not run.")
        for w in (chain_mc or {}).get("warnings", []):
            print(f"    ⚠  {w}")
        print(f"{sep}\n")
        return

    mc_map = {
        "pKa0": chain_mc.get("mc_pka0"),
        "pKa1": chain_mc.get("mc_pka1"),
        "pKa2": chain_mc.get("mc_pka2"),
    }

    print(f"\n  N = {chain_mc['n_samples']:,} samples  "
          f"(G(H⁺,aq) shared between pKa0/pKa1/pKa2 — see note below)")
    print(f"\n  {'':<22} {'deterministic':>14} {'MC mean':>10} "
          f"{'± std':>8} {'95% CI':>18}")
    print(f"  {'-'*22} {'-'*14} {'-'*10} {'-'*8} {'-'*18}")

    any_row = False
    for key, det, label in pka_labels:
        mc = mc_map.get(key)
        if det is None and mc is None:
            continue
        any_row = True
        det_v = f"{det['pKa']:.2f}" if (det and det.get("ok")) else "—"
        if mc is not None and mc.get("ok"):
            mean_v = f"{mc['pka_mean']:.2f}"
            std_v  = f"±{mc['pka_std']:.2f}"
            lo, hi = mc["pka_ci95"]
            ci_v   = f"[{lo:.2f}, {hi:.2f}]"
        else:
            mean_v = std_v = ci_v = "—"
        print(f"  {label:<22} {det_v:>14} {mean_v:>10} {std_v:>8} {ci_v:>18}")

    if not any_row:
        print("  (no pKa's available for Monte Carlo)")

    sample_mc = next((mc for mc in mc_map.values() if mc is not None and mc.get("ok")), None)
    if sample_mc is not None:
        print(f"\n  assumed σ: E_elec=±{sample_mc['sigma_elec_kcal']:.2f}  "
              f"G_corr=±{sample_mc['sigma_gcorr_kcal']:.2f}  "
              f"G(H⁺,aq)=±{sample_mc['sigma_hplus_kcal']:.2f} kcal/mol")

    if chain_mc["warnings"]:
        print("\n  ⚠  Warnings:")
        for w in chain_mc["warnings"]:
            print(f"     ⚠  {w}")

    print("\n  Note: G(H⁺,aq) is the same physical constant in all three")
    print("  deprotonation steps, so its perturbation is shared across")
    print("  pKa0/pKa1/pKa2 in each MC sample (it is not sampled independently")
    print("  per segment) — this correlates the systematic bias between pKa's")
    print("  and avoids artificially inflating the uncertainty of derived")
    print("  quantities such as Δ(pKa2−pKa1) or the species fraction at a")
    print("  given pH. The species distribution's confidence bands are")
    print("  left in df_dist_bands (2.5/50/97.5 percentiles).")
    print(f"{sep}\n")
