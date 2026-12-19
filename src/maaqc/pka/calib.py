"""maaqc.pka.calib -- experimental pKa table and the empirical calibration
(fit, apply, calibration-file loading)."""
from __future__ import annotations

import json
import logging
import sys
from pathlib import Path
from typing import Optional

from maaqc import config
from maaqc import core
from maaqc import jobio


# ══════════════════════════════════════════════════════════════════════════════
#  §  PROTONATION
#     pKa thermodynamic cycle, 5-state chain and Monte Carlo
# ══════════════════════════════════════════════════════════════════════════════


# Analysis temperatures (Antarctic FAE context)


# ═════════════════════════════════════════════════════════════════════════
#  EMPIRICAL CORRECTION  (external calibration: Gly / Val / Asp / Glu / AP)
# ═════════════════════════════════════════════════════════════════════════
#
# The Born/CPCM cycle has a systematic error that is NOT uniform across
# group types (Ho & Coote 2010). That's why the correction is calibrated PER
# TRANSITION TYPE, not by position in the chain. The "slot" (pKa0/pKa1/pKa2) is
# only the position of the transition within the A→[R/D]→B→C chain of the
# molecule being run; the same chemical type falls into different slots depending on
# the molecule (Gly/Val's NH₃⁺ is slot pKa1; Glu's is pKa2).
#
#   type           transition                       charge   natural slot  calibrators
#   carboxyl       1st COOH → COO⁻  (A → R/D)       +1 → 0   pKa0          Gly, Val, Asp(α), Glu(α)
#   carboxyl_2     2nd COOH → COO⁻  (R/D → B)        0 → −1  pKa1          Asp(β), Glu(γ)
#   amino          NH₃⁺ → NH₂, no neighboring charge  0 → −1  pKa1          Gly, Val
#   amino_dianion  NH₃⁺ → NH₂ with 2×COO⁻ (B → C)    −1 → −2  pKa2          Glu
#   pyridinium     aromatic N–H⁺ → N (pair APA→APR)  +1 → 0  pKa2 / pair   AP (4-aminopyridine)
#
# Corrections relative to the previous version (verified against the chemistry
# of the .xyz files and against the McMurry/Carey table, not against this file):
#   · Asp does NOT calibrate 'amino': its R/D→B step (AD→AB) is the β-COOH, i.e.
#     'carboxyl_2'. (The previous comment treated it as NH₃⁺.)
#   · 'carboxyl' (+1→0) and 'carboxyl_2' (0→−1) are different charge classes and
#     are not mixed: the 2nd carboxyl deprotonates with a COO⁻ already present.
#   · Glu's exp. pKa (α-NH₃⁺) = 9.67 (previously 9.60).
#   · RMSE with n=1 is undefined (previously reported as 0.000).
#   · 'auto' mode: free slope only if n≥3 AND the computed pKa range
#     covers ≥1.0 unit; otherwise, pure offset (see fit_empirical_correction).
#
# The computed pKa values come from the calibration runs. To populate/
# update this table without editing the script:
#     maaqc.py calibrate --base <dir> --out calibration.json
#     maaqc.py pka ... --calibration-file calibration.json --empirical-correction ...
# Entries with calc_*=None are "pending computation": the fit ignores them.
#
# IMPORTANT -- scope: the correction is valid for the SAME group type at the
# SAME level of theory, method (born/direct) and T. Verify that the MAA's
# transition really is of that type before applying it; if not, report it as a
# limitation. For pyridinium (AP, +1→0, no neighboring charge) transferred to a
# B→C (−1→−2), the same caveat as 'amino_dianion' below applies: the screening by
# explicit water of two COO⁻ groups is not captured by an isolated N–H⁺.
#
# 'amino_dianion' -- A SEPARATE CASE, NOT a variant of 'amino':
#   The 'amino' type above (Gly/Val, n=2) calibrates the deprotonation of an
#   α-NH₃⁺ that has NO other nearby formal charge in the molecule
#   (the starting species, R/D, is neutral). That calibration does not transfer to
#   an NH₃⁺ deprotonation that occurs with TWO carboxylate groups already
#   formed in the same molecule (starting species with charge -1, product
#   with charge -2) -- the near-field electrostatics and especially the
#   first-shell water screening missing from the CPCM continuum
#   are qualitatively different in that environment.
#
#   This was verified by running the complete glutamic acid cycle (GA/GR/
#   GD/GB/GC), which has exactly that topology (GB→GC: NH₃⁺ flanked
#   by 2×COO⁻ → NH₂ + 2×COO⁻, just like the B→C step of M-Gly:Val). The
#   pKa₂ computed with the 'born' method (17.89 harmonic / 17.89 goodvibes,
#   both passes give practically the same value) ends up ~8 units above
#   Glu's experimental pKa₂ (9.67, McMurry/Carey), an error MUCH larger than the method's
#   typical ±1-2 and than the 'amino' correction from Gly/Val (which only covers ~2.4-2.5 units).
#   This rules out the problem being specific to M-Gly:Val: it is a
#   systematic Born/CPCM bias for NH₃⁺→NH₂ transitions with a neighboring
#   double negative charge, reproduced almost identically in two
#   independent molecules (raw M-Gly:Val: pKa₂=18.02; raw Glu:
#   pKa₂=17.89 -- only a 0.13-unit difference between them, both ~8
#   units above expected). The most plausible physical hypothesis
#   is that CPCM, being an isotropic dielectric continuum, does not resolve the
#   explicit first-shell water screening around the two
#   carboxylates, which in reality dampens much of the electrostatic cost
#   of deprotonating the neighboring ammonium -- a specific-solvation effect
#   that a continuum cannot capture by construction.
#
#   n=1 (a single point, Glu): does not allow estimating calibration RMSE: the
#   pure-offset fit (m=1, b=exp−calc) is exact by
#   definition with a single point. It is still reported because an exact
#   topological analog with n=1 is preferable to extrapolating 'amino' (n=2, with
#   no neighboring charge) outside its calibration domain -- but the
#   corrected result must be presented with this explicit caveat,
#   not as a number with the same confidence as 'carboxyl' (n=3).
# ⚠ WARNING (G(H⁺,aq) constants revision): the calc_harmonic /
# calc_goodvibes values in the table below come from an OLD calibration
# (born/CPCM, previous constants: G(H⁺,aq) = −272.18 without δG_conc for 'born',
# −264.61 for 'direct'). They are NOT comparable to runs made with the
# unified constant G(H⁺,aq) = −270.286 kcal/mol, and in particular the
# "harmonic" block that `calibrate` prints comes from THIS table (not from a run),
# so it "lands" on the experimental value only because of that old calibration.
# Re-run `calibrate` with current data (or --calibration-file with
# regenerated values) before applying --empirical-correction.
# SINGLE SOURCE of experimental pKa values. EMPIRICAL_CALIBRATION and
# CALIBRATION_SETS read from here (do not repeat literals). Values verified on
# 2026-11-17 against the Williams/Evans compilation (ACS Org. Div., 4/2022,
# pka-compilation-williams.pdf) and cross-checked on 2026-11-22 against the IUPAC
# Digitized pKa Dataset (github.com/IUPAC/Dissociation-Constants,
# iupac_high-confidence_v2_4.csv, 25 °C, no cosolvent). Rule: a "Reliable"
# entry (thermodynamic constant, I→0) → IUPAC value; otherwise, Williams/Evans.
# IUPAC: Gly 2.35/9.78, Val 2.29/9.72, Asp 1.99/3.90/9.84, AP 9.11. Williams/Evans
# (no Reliable entry): Glu 2.19/4.25/9.67 (IUPAC K34 approx. 2.13/4.31/9.76),
# IDA 2.98/9.89, MeIDA 2.81/10.18 (IUPAC N11 9.57 at I=0.1, concentration
# constant: differs by 0.6, to review), Tris 8.10, benzamidine 11.6,
# acetamidine 12.52. Change ONLY this table.
# The previous Asp value (1.88/3.65/9.60) came from McMurry and is discarded.
_REF_W = "Williams/Evans pKa compilation (ACS Org. Div., 4/2022)"
_REF_IUPAC = "IUPAC Digitized pKa Dataset v2.4 (Reliable, 25 °C)"
_REF_AA = _REF_IUPAC + "; Glu: " + _REF_W
_REF_AP = "4-aminopyridine, 9.11 at 25 °C (IUPAC Digitized pKa Dataset v2.4, B29 Reliable)"
PKA_EXP: dict[str, dict[str, float]] = {
    "Glycine":  {"carboxyl": 2.35, "amino": 9.78},
    "Valine":   {"carboxyl": 2.29, "amino": 9.72},
    "Aspartic": {"carboxyl": 1.99, "carboxyl_2": 3.90, "amino": 9.84},
    "Glutamic": {"carboxyl": 2.19, "carboxyl_2": 4.25, "amino_dianion": 9.67},
    "AP":       {"pyridinium": 9.11},
    "IDA":      {"ammonium_dianion": 9.89},
    "MeIDA":    {"ammonium_dianion": 10.18},
    "Benzamidine": {"amidinium": 11.6},
    "Acetamidine": {"amidinium": 12.52},
    "Tris":     {"ammonium": 8.10},
}

EMPIRICAL_CALIBRATION: dict[str, list[dict]] = {
    "carboxyl": [
        {"mol": "Glycine",  "calc_harmonic": 2.50, "calc_goodvibes": 2.45,
         "exp": PKA_EXP["Glycine"]["carboxyl"], "exp_ref": _REF_AA},
        {"mol": "Valine",   "calc_harmonic": 2.38, "calc_goodvibes": 2.37,
         "exp": PKA_EXP["Valine"]["carboxyl"], "exp_ref": _REF_AA},
        {"mol": "Aspartic", "calc_harmonic": 2.09, "calc_goodvibes": 2.01,
         "exp": PKA_EXP["Aspartic"]["carboxyl"], "exp_ref": _REF_AA + " (α-COOH)"},
        {"mol": "Glutamic", "calc_harmonic": None, "calc_goodvibes": None,
         "exp": PKA_EXP["Glutamic"]["carboxyl"], "exp_ref": _REF_AA + " (α-COOH)"},
    ],
    "carboxyl_2": [
        {"mol": "Aspartic", "calc_harmonic": None, "calc_goodvibes": None,
         "exp": PKA_EXP["Aspartic"]["carboxyl_2"], "exp_ref": _REF_AA + " (β-COOH)"},
        {"mol": "Glutamic", "calc_harmonic": None, "calc_goodvibes": None,
         "exp": PKA_EXP["Glutamic"]["carboxyl_2"], "exp_ref": _REF_AA + " (γ-COOH)"},
    ],
    "amino": [
        {"mol": "Glycine",  "calc_harmonic": 11.95, "calc_goodvibes": 11.91,
         "exp": PKA_EXP["Glycine"]["amino"], "exp_ref": _REF_AA},
        {"mol": "Valine",   "calc_harmonic": 12.18, "calc_goodvibes": 12.19,
         "exp": PKA_EXP["Valine"]["amino"], "exp_ref": _REF_AA},
    ],
    "amino_dianion": [
        {"mol": "Glutamic", "calc_harmonic": 17.89, "calc_goodvibes": 17.89,
         "exp": PKA_EXP["Glutamic"]["amino_dianion"], "exp_ref": _REF_AA + " (α-NH₃⁺ of Glu)"},
    ],
    "pyridinium": [
        {"mol": "AP", "calc_harmonic": None, "calc_goodvibes": None,
         "exp": PKA_EXP["AP"]["pyridinium"], "exp_ref": _REF_AP},
    ],
    # Calibrators for the newer types (calc=None: pending
    # computation; only exp verified in [W]).
    "ammonium_dianion": [
        {"mol": "IDA",   "calc_harmonic": None, "calc_goodvibes": None,
         "exp": PKA_EXP["IDA"]["ammonium_dianion"], "exp_ref": _REF_W},
        {"mol": "MeIDA", "calc_harmonic": None, "calc_goodvibes": None,
         "exp": PKA_EXP["MeIDA"]["ammonium_dianion"], "exp_ref": _REF_W},
    ],
    "amidinium": [
        {"mol": "Benzamidine", "calc_harmonic": None, "calc_goodvibes": None,
         "exp": PKA_EXP["Benzamidine"]["amidinium"], "exp_ref": _REF_W},
        {"mol": "Acetamidine", "calc_harmonic": None, "calc_goodvibes": None,
         "exp": PKA_EXP["Acetamidine"]["amidinium"], "exp_ref": _REF_W},
    ],
    "ammonium": [
        {"mol": "Tris", "calc_harmonic": None, "calc_goodvibes": None,
         "exp": PKA_EXP["Tris"]["ammonium"], "exp_ref": _REF_W},
    ],
}

# Metadata per type: the slot(s) where it makes sense to apply it, and charge class.
# Only used to validate/warn in --empirical-correction; they do not change numbers.
EMPIRICAL_TYPE_META: dict[str, dict] = {
    "carboxyl":      {"slots": ("pKa0",),          "dq": "+1→0",  "group": "1st COOH (A→R/D)"},
    "carboxyl_2":    {"slots": ("pKa1",),          "dq": "0→−1",  "group": "2nd COOH (R/D→B)"},
    "amino":         {"slots": ("pKa1",),          "dq": "0→−1",  "group": "NH₃⁺ with no neighboring charge"},
    "amino_dianion": {"slots": ("pKa2",),          "dq": "−1→−2", "group": "NH₃⁺ with 2×COO⁻"},
    "pyridinium":    {"slots": ("pKa2", "pair"),   "dq": "+1→0",  "group": "aromatic N–H⁺ → N"},
    # Types for the vinylogous amidinium site of MGLYVAL
    "amidinium":        {"slots": ("pKa0", "pair"), "dq": "+1→0",  "group": "amidinium N–H⁺ → N (no neighboring COO⁻)"},
    "ammonium":         {"slots": ("pair",),        "dq": "+1→0",  "group": "R–NH₃⁺ → R–NH₂ (double-difference pair)"},
    "ammonium_dianion": {"slots": ("pKa2",),        "dq": "−1→−2", "group": "ammonium with 2×COO⁻ (IDA, MeIDA, Glu)"},
    "pyridinium_anion": {"slots": ("pair",),        "dq": "0→−1",  "group": "pyridinium with COO⁻ (additivity test)"},
    "amidinium_dianion": {"slots": ("pKa2",),       "dq": "−1→−2", "group": "vinylogous amidinium with 2×COO⁻ (M3 target; no direct calibrators)"},
    # COMPOSITE type (not a simple offset): see apply_double_difference_correction().
    "double_difference": {"slots": ("pKa2",),       "dq": "−1→−2", "group": "double difference: vinylogous amidinium with 2×COO⁻",
                          "components": ("ammonium_dianion", "amidinium", "ammonium")},
}
EMPIRICAL_VALID_SLOTS = ("pKa0", "pKa1", "pKa2", "pair")

# Metadata of the last calibration loaded with --calibration-file (if any).
CALIBRATION_META: dict = {}

def _ols_fit(x: list[float], y: list[float]) -> dict:
    """
    Simple least-squares linear regression y = m·x + b (no
    scipy dependency -- numpy only). Returns slope, intercept, R² and
    RMSE of the residuals. ok=False if there are <2 points or zero variance in x.
    """
    xa = core.np.asarray(x, dtype=float)
    ya = core.np.asarray(y, dtype=float)
    n = len(xa)
    if n < 2:
        return {"ok": False, "n": n}
    mean_x, mean_y = xa.mean(), ya.mean()
    sxx = float(core.np.sum((xa - mean_x) ** 2))
    if sxx == 0:
        return {"ok": False, "n": n}
    sxy = float(core.np.sum((xa - mean_x) * (ya - mean_y)))
    m = sxy / sxx
    b = mean_y - m * mean_x
    y_pred = m * xa + b
    resid = ya - y_pred
    ss_res = float(core.np.sum(resid ** 2))
    ss_tot = float(core.np.sum((ya - mean_y) ** 2))
    r2 = (1 - ss_res / ss_tot) if ss_tot > 0 else float("nan")
    rmse = float(core.np.sqrt(ss_res / n))
    return {"ok": True, "n": n, "slope": float(m), "intercept": float(b),
            "r2": float(r2), "rmse": rmse, "residuals": resid.tolist()}


# Minimum number of calibrators to apply a class's offset. With n=2, RMSE_LOO is just |b1−b2| (the spread between
# the two calibrators, not a prediction error); classes below the
# minimum are reported UNcalibrated.
CALIB_MIN_N = 3

# Global options for the empirical correction (set by the `pka` parser).
#   allow_n1        : allows corrections calibrated with a single point (and,
#                     with it, any n below the minimum)
#   allow_below_min : allows classes with 2 ≤ n < CALIB_MIN_N (only as a
#                     sensitivity analysis; not the primary specification)
#   force_class     : applies the type even if the charge class (q_acid→q_base) of the
#                     segment being corrected does not match the calibrator's
EMPIRICAL_OPTS: dict = {"allow_n1": False, "allow_below_min": False, "force_class": False}
_WARNED_ONCE: set = set()


def _dq_of_type(group_type: str) -> Optional[tuple[int, int]]:
    """'+1→0' / '0→−1' / '−1→−2' (EMPIRICAL_TYPE_META) → (q_acid, q_base)."""
    meta = EMPIRICAL_TYPE_META.get(group_type)
    if not meta:
        return None
    txt = meta["dq"].replace("−", "-").replace("+", "")
    try:
        a, b = txt.split("→")
        return int(a), int(b)
    except ValueError:
        return None


def _aicc_offset_vs_linear(x: list[float], y: list[float]) -> tuple[float, float]:
    """
    AICc of the two calibration models, with the same convention:
    AICc = n·ln(RSS/n) + 2k + 2k(k+1)/(n−k−1), k = parameters + 1 (residual σ).
    offset: k=2 (b); linear: k=3 (m, b). NaN if n−k−1 ≤ 0 (offset: n<4;
    linear: n<5, hence the "n≥5" rule). RSS is floored at 1e-12 to avoid
    ln(0) with exact fits.
    """
    n = len(x)
    xa, ya = core.np.asarray(x, dtype=float), core.np.asarray(y, dtype=float)

    def _aicc(rss: float, k: int) -> float:
        if n - k - 1 <= 0:
            return float("nan")
        return float(n * core.np.log(max(rss / n, 1e-12)) + 2 * k
                     + 2 * k * (k + 1) / (n - k - 1))

    rss_off = float(core.np.sum((ya - (xa + core.np.mean(ya - xa))) ** 2)) if n >= 1 else float("nan")
    fit = _ols_fit(x, y)
    rss_lin = float(core.np.sum(core.np.square(fit["residuals"]))) if fit.get("ok") else float("nan")
    a_off = _aicc(rss_off, 2) if n >= 1 else float("nan")
    a_lin = _aicc(rss_lin, 3) if fit.get("ok") else float("nan")
    return a_off, a_lin


def fit_empirical_correction(group_type: str, gcorr_source: str = "goodvibes",
                             mode: str = "auto") -> dict:
    """
    Fits the empirical correction pKa_exp ≈ m·pKa_calc + b for a
    transition type (EMPIRICAL_CALIBRATION keys), from the points with a
    computed pKa available for that gcorr_source (None entries are ignored).

    mode:
      'auto'   (default) -- free linear regression ONLY if there are ≥3 points AND
               the computed pKa range covers ≥1.0 unit (otherwise the slope
               is not estimable and would extrapolate poorly to other pKa's). In any
               other case, pure offset (m=1, b=mean bias).
      'linear' -- forces linear regression (≥2 points; with 2 the fit is exact).
      'offset' -- forces a pure offset with ≥1 point.
      'aicc'   -- criterion of docs/METHODS.md §6: free slope
               only with n≥5, computed pKa range ≥3 AND AICc(linear) <
               AICc(offset) − 2; otherwise, pure offset.

    With n=1 the RMSE is undefined (NaN): the fit is exact by construction.
    With n≥2 in offset mode, and n≥3 in linear mode, loo_rmse is reported
    (leave-one-out; with 2 points linear mode leaves no degrees of freedom
    for the LOO → NaN). aicc_offset / aicc_linear are always returned
    (NaN if n is insufficient: AICc requires n ≥ k+2, with k = parameters + σ).
    """
    calib = EMPIRICAL_CALIBRATION.get(group_type)
    if not calib:
        return {"ok": False,
                "reason": f"unknown group type: '{group_type}' "
                          f"(valid: {list(EMPIRICAL_CALIBRATION)})"}

    calc_key = "calc_goodvibes" if gcorr_source == "goodvibes" else "calc_harmonic"
    pts = [(pt[calc_key], pt["exp"], pt["mol"]) for pt in calib
           if pt.get(calc_key) is not None and pt.get("exp") is not None]
    n = len(pts)
    if n < 1:
        pend = [pt["mol"] for pt in calib]
        return {"ok": False,
                "reason": f"'{group_type}' has no computed pKa for "
                          f"gcorr_source='{gcorr_source}' (pending: "
                          f"{', '.join(pend)}). Run `maaqc.py calibrate` and "
                          f"pass --calibration-file."}

    if n < 2 and not EMPIRICAL_OPTS.get("allow_n1"):
        return {"ok": False,
                "reason": f"'{group_type}' has only n={n} calibration point "
                          f"({pts[0][2]}): the shift is not transferable "
                          f"(exact fit, no validation). Add a calibrator "
                          f"of the same charge class or use --allow-n1 at your "
                          f"own risk."}
    below_min = n < CALIB_MIN_N
    if (below_min and n >= 2 and not EMPIRICAL_OPTS.get("allow_below_min")
            and not EMPIRICAL_OPTS.get("allow_n1")):
        return {"ok": False,
                "reason": f"'{group_type}' has n={n} calibrators "
                          f"({', '.join(p[2] for p in pts)}), below the specification's "
                          f"minimum CALIB_MIN_N={CALIB_MIN_N}: reported "
                          f"uncalibrated. With n=2 RMSE_LOO is just the "
                          f"spread between the two calibrators. Use "
                          f"--allow-below-min only as a sensitivity analysis."}

    x = [p[0] for p in pts]
    y = [p[1] for p in pts]
    mols = [p[2] for p in pts]
    warn: list[str] = []
    if below_min:
        warn.append(f"n={n} < CALIB_MIN_N={CALIB_MIN_N}: correction applied by "
                    f"override; report it only as a sensitivity analysis.")
    x_range = max(x) - min(x)

    aicc_off, aicc_lin = _aicc_offset_vs_linear(x, y)

    if mode == "aicc":
        use_mode = ("linear" if (n >= 5 and x_range >= 3.0 and core.np.isfinite(aicc_lin)
                                 and core.np.isfinite(aicc_off) and aicc_lin < aicc_off - 2.0)
                    else "offset")
    elif mode == "auto":
        use_mode = "linear" if (n >= 3 and x_range >= 1.0) else "offset"
        if n >= 3 and use_mode == "offset":
            warn.append(f"n={n} but the computed pKa range is only "
                        f"{x_range:.2f} units (<1.0): the slope is not "
                        f"estimable; using a pure offset instead.")
    else:
        use_mode = mode

    if use_mode == "linear" and n < 2:
        warn.append("Linear regression was requested but only 1 "
                    "calibration point is available; using a pure offset instead.")
        use_mode = "offset"

    loo_rmse = float("nan")
    if use_mode == "linear":
        fit = _ols_fit(x, y)
        slope, intercept, r2, rmse = fit["slope"], fit["intercept"], fit["r2"], fit["rmse"]
        if n >= 3:
            loo = []
            for k in range(n):
                xs = [x[j] for j in range(n) if j != k]
                ys = [y[j] for j in range(n) if j != k]
                fk = _ols_fit(xs, ys)
                if not fk["ok"]:
                    loo = []
                    break
                loo.append(y[k] - (fk["slope"] * x[k] + fk["intercept"]))
            if loo:
                loo_rmse = float(core.np.sqrt(core.np.mean(core.np.square(loo))))
        if n == 2:
            warn.append("Linear regression with only 2 points: the fit is EXACT "
                        "(0 degrees of freedom), R² is not informative, and the slope "
                        "is unverified. Consider mode='offset'.")
    else:  # 'offset'
        bias = [yi - xi for xi, yi in zip(x, y)]
        intercept = float(core.np.mean(bias))
        slope = 1.0
        r2 = float("nan")
        if n >= 2:
            resid = [yi - (xi + intercept) for xi, yi in zip(x, y)]
            rmse = float(core.np.sqrt(core.np.mean(core.np.square(resid))))
            loo = []
            for k in range(n):
                b_k = float(core.np.mean([bias[j] for j in range(n) if j != k]))
                loo.append(y[k] - (x[k] + b_k))
            loo_rmse = float(core.np.sqrt(core.np.mean(core.np.square(loo))))
        else:
            rmse = float("nan")

    if n < 3:
        warn.append(f"Calibration with only n={n} point(s) for '{group_type}'. "
                    f"The uncertainty of this correction is large and adds to "
                    f"(does not replace) the typical ±1-2 pKa unit "
                    f"uncertainty of the Born/CPCM method.")
    if n == 1:
        warn.append("n=1: the fit is exact by construction; the calibration RMSE "
                    "is undefined and there is no cross-validation.")

    return {"ok": True, "group_type": group_type, "gcorr_source": gcorr_source,
            "mode": use_mode, "n": n, "molecules": mols,
            "slope": slope, "intercept": intercept, "r2": r2, "rmse": rmse,
            "loo_rmse": loo_rmse,
            "aicc_offset": aicc_off, "aicc_linear": aicc_lin,
            "calib_x": x, "calib_y": y, "warnings": warn}


_FREQ_SOURCE_WARNED = False


def _warn_freq_source_mismatch_once() -> None:
    """calibration_v4 was fitted on NumFreq (03_numfreq) Hessians and its
    meta has no 'freq_source'. Warn once per process when such a calibration
    corrects pKa's whose G_corr was read from analytic-Hessian SUBDIR_FREQ
    outputs (a meta without 'freq_source' is taken as NumFreq)."""
    global _FREQ_SOURCE_WARNED
    if _FREQ_SOURCE_WARNED or core.SUBDIR_FREQ not in core.FREQ_SUBDIRS_READ:
        return
    cal_src = CALIBRATION_META.get("freq_source", [core.SUBDIR_FREQ_LEGACY])
    if core.SUBDIR_FREQ in cal_src:
        return
    import warnings
    warnings.warn(
        f"[calibration] the empirical calibration was fitted on frequencies from "
        f"{cal_src} (NumFreq Hessians) but this run read G_corr from "
        f"{core.SUBDIR_FREQ} (analytic Hessian): the correction may not transfer; "
        f"recalibrate with `maaqc calibrate` on {core.SUBDIR_FREQ} data.")
    _FREQ_SOURCE_WARNED = True


def apply_empirical_correction(pka_value: Optional[float], group_type: str,
                               gcorr_source: str = "goodvibes",
                               mode: str = "auto",
                               pka_result: Optional[dict] = None) -> dict:
    """
    Applies fit_empirical_correction() to a raw pKa value (Born/CPCM).
    Returns a dict with pKa_raw, pKa_corrected, delta, and the fit's
    metadata; ok=False (with 'reason') if it cannot be applied (pKa None or no
    calibration available for that type/gcorr_source).
    """
    if pka_value is None:
        return {"ok": False, "reason": "raw pKa not available (None)",
                "group_type": group_type}
    # Charge-class validation: the CPCM error depends on the product's
    # charge (≈+0.2 for +1→0, ≈+2 for 0→−1, ≈+8 for −1→−2 in Glu), so
    # an offset calibrated on one class is NOT transferable to another.
    dq_cal = _dq_of_type(group_type)
    qa = (pka_result or {}).get("q_acid")
    qb = (pka_result or {}).get("q_base")
    if dq_cal and qa is not None and qb is not None and (qa, qb) != dq_cal:
        msg = (f"different charge class: the segment being corrected is {qa:+d}→{qb:+d} "
               f"but '{group_type}' was calibrated for "
               f"{EMPIRICAL_TYPE_META[group_type]['dq']}. The CPCM bias grows "
               f"with the product anion's charge; the offset is not transferable.")
        if not EMPIRICAL_OPTS.get("force_class"):
            return {"ok": False, "group_type": group_type,
                    "reason": msg + " Use a calibrator of the same class "
                                    "(e.g. amino_dianion for −1→−2) or "
                                    "--force-charge-class to force it."}
        print(f"WARNING: {msg} (forced with --force-charge-class)", file=sys.stderr)
    fit = fit_empirical_correction(group_type, gcorr_source=gcorr_source, mode=mode)
    if not fit["ok"]:
        return {"ok": False, "reason": fit.get("reason", "fit not available"),
                "group_type": group_type}
    _warn_freq_source_mismatch_once()
    corrected = fit["slope"] * pka_value + fit["intercept"]
    out = {"ok": True, "pKa_raw": pka_value, "pKa_corrected": corrected,
           "delta": corrected - pka_value}
    out.update({k: fit[k] for k in
                ("group_type", "gcorr_source", "mode", "n", "molecules",
                 "slope", "intercept", "r2", "rmse", "loo_rmse", "warnings",
                 "aicc_offset", "aicc_linear")})
    return out


def apply_double_difference_correction(pka_value: Optional[float],
                                       gcorr_source: str = "goodvibes",
                                       mode: str = "offset",
                                       pka_result: Optional[dict] = None) -> dict:
    """
    Double-difference correction for MGLYVAL's site (iii) (vinylogous
    amidinium with 2×COO⁻, transition −1→−2):

        pKa_corr = pKa_calc − δ(ammonium, −1→−2) − [δ(amidinium, +1→0) − δ(ammonium, +1→0)]

    with δ = calc − exp. In terms of the already-fitted corrections
    (Δ = corrected − raw = −δ):

        pKa_corr = pKa_calc + Δ[ammonium_dianion] + Δ[amidinium] − Δ[ammonium]

    The charge term comes from calibrators of the SAME charge (−1→−2); the
    chemical correction of a +1→0 pair assumes both errors add up (this must
    be checked with the additivity test against pyridinium_anion). It is an
    explicit composite type: it does not go through --force-charge-class. The
    −1→−2 term uses `mode`; the two +1→0 terms always use a pure offset. The returned uncertainty (`sigma`) is the
    quadrature sum of the loo_rmse of the three components (NaN if any one
    has no LOO).

    Experimental API, not wired to the CLI.
    """
    comps = EMPIRICAL_TYPE_META["double_difference"]["components"]
    if pka_value is None:
        return {"ok": False, "group_type": "double_difference",
                "reason": "raw pKa not available (None)"}
    qa = (pka_result or {}).get("q_acid")
    qb = (pka_result or {}).get("q_base")
    if qa is not None and qb is not None and (qa, qb) != (-1, -2):
        return {"ok": False, "group_type": "double_difference",
                "reason": f"the double difference is for −1→−2; the segment is "
                          f"{qa:+d}→{qb:+d}."}
    fits = {}
    for t, md in zip(comps, (mode, "offset", "offset")):
        f = fit_empirical_correction(t, gcorr_source=gcorr_source, mode=md)
        if not f["ok"]:
            return {"ok": False, "group_type": "double_difference",
                    "reason": f"component '{t}' not available: {f.get('reason')}"}
        fits[t] = f
    _warn_freq_source_mismatch_once()
    f_dia, f_amd, f_amm = (fits[t] for t in comps)
    d_dia = f_dia["slope"] * pka_value + f_dia["intercept"] - pka_value
    d_amd = f_amd["intercept"]            # pure offset: Δ = b
    d_amm = f_amm["intercept"]
    delta = d_dia + (d_amd - d_amm)
    loos = [f["loo_rmse"] for f in (f_dia, f_amd, f_amm)]
    sigma = float(core.np.sqrt(core.np.sum(core.np.square(loos)))) if all(core.np.isfinite(loos)) else float("nan")
    return {"ok": True, "group_type": "double_difference",
            "pKa_raw": pka_value, "pKa_corrected": pka_value + delta, "delta": delta,
            "components": {"ammonium_dianion": d_dia, "amidinium": d_amd, "ammonium": d_amm},
            "sigma": sigma, "n": {t: fits[t]["n"] for t in comps}}


def _print_empirical_correction(corr: Optional[dict], label: str):
    """Prints the empirical correction block for a pKa, if applicable."""
    if not corr:
        return
    sep = "  " + "─" * 70
    if not corr.get("ok"):
        print(f"\n{sep}")
        print(f"  EMPIRICAL CORRECTION  —  {label}  (type: {corr.get('group_type', '?')})")
        print(f"    ⚠  NOT applied: {corr.get('reason', 'no detail')}")
        print(sep)
        return
    print(f"\n{sep}")
    print(f"  EMPIRICAL CORRECTION  —  {label}  (type: {corr['group_type']})")
    print(sep)
    mode_txt = {
        "linear": "linear regression  (pKa_exp ≈ m·pKa_calc + b)",
        "offset": "pure offset  (pKa_exp ≈ pKa_calc + b, m=1)",
    }[corr["mode"]]
    print(f"  Calibration: {', '.join(corr['molecules'])}  "
          f"(n={corr['n']}, gcorr_source={corr['gcorr_source']})")
    print(f"  Fit: {mode_txt}")
    r2_txt = f"   R² = {corr['r2']:.4f}" if not core.np.isnan(corr["r2"]) else ""
    print(f"    m = {corr['slope']:.4f}   b = {corr['intercept']:+.4f}{r2_txt}")
    if core.np.isnan(corr["rmse"]):
        print("    RMSE (calibration residuals) = n/a  (n=1: exact fit)")
    else:
        print(f"    RMSE (calibration residuals) = {corr['rmse']:.3f} pKa units")
    if not core.np.isnan(corr.get("loo_rmse", float("nan"))):
        print(f"    RMSE leave-one-out             = {corr['loo_rmse']:.3f} pKa units")
    for w in corr["warnings"]:
        print(f"    ⚠  {w}")
    print(f"\n    pKa (Born/CPCM, raw)           = {corr['pKa_raw']:.2f}")
    print(f"    pKa (empirically corrected)    = {corr['pKa_corrected']:.2f}"
          f"   (Δ = {corr['delta']:+.2f})")
    print(sep)


def _parse_empirical_correction_spec(spec: Optional[str]) -> dict[str, str]:
    """
    Parses the --empirical-correction argument, format
    'pKa0=carboxyl,pKa1=carboxyl_2,pKa2=amino_dianion' (or 'pair=pyridinium' with
    --pair). Returns {} if spec is None/empty. Aborts with SystemExit if the
    format, the slot, or the group type are not valid. If the type is applied
    to a slot other than its natural slot(s) (EMPIRICAL_TYPE_META) it is only
    warned about via stderr: it may be intentional (e.g. pyridinium in pKa2).
    """
    if not spec:
        return {}
    out: dict[str, str] = {}
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        if "=" not in part:
            raise SystemExit(
                f"--empirical-correction: invalid format in '{part}' "
                f"(expected 'pKaN=type', e.g. 'pKa0=carboxyl')")
        key, val = part.split("=", 1)
        key, val = key.strip(), val.strip().lower()
        if key not in EMPIRICAL_VALID_SLOTS:
            raise SystemExit(
                f"--empirical-correction: unknown slot '{key}' in "
                f"'{part}'. Valid slots: {list(EMPIRICAL_VALID_SLOTS)}")
        if val not in EMPIRICAL_CALIBRATION:
            raise SystemExit(
                f"--empirical-correction: unknown type '{val}' in "
                f"'{part}'. Valid types: {list(EMPIRICAL_CALIBRATION)}")
        meta = EMPIRICAL_TYPE_META.get(val)
        if meta and key not in meta["slots"]:
            print(f"WARNING: --empirical-correction: type '{val}' "
                  f"({meta['group']}, {meta['dq']}) was calibrated for slot(s) "
                  f"{list(meta['slots'])}, but you are applying it to '{key}'. "
                  f"Verify that this transition's chemistry is the same.",
                  file=sys.stderr)
        out[key] = val
    return out


DEFAULT_CALIBRATION_FILE = Path("calibration") / "calibration_v4.json"


def resolve_calibration_source(calibration_file: Optional[str],
                               empirical_correction: Optional[str],
                               allow_builtin: bool = False,
                               search_roots: Optional[list[Path]] = None
                               ) -> Optional[Path]:
    """
    The embedded EMPIRICAL_CALIBRATION table is OBSOLETE (old
    G(H⁺,aq) constants, born/CPCM). With --empirical-correction, a current
    calibration.json is required: the one given with --calibration-file or, if none,
    calibration/calibration_v4.json in the cwd. If that does not exist, the copy
    bundled with the package is used -- a user's own calibration file in cwd
    still wins over it. If none exists either → SystemExit with a clear
    message, unless --allow-builtin-calibration. Without --empirical-correction
    nothing is needed (returns the explicit file, if any).
    """
    if calibration_file:
        return Path(calibration_file).expanduser()
    if not empirical_correction or allow_builtin:
        return None
    use_default_roots = search_roots is None
    roots = search_roots if search_roots is not None else [Path.cwd()]
    for r in roots:
        cand = Path(r) / DEFAULT_CALIBRATION_FILE
        if cand.is_file():
            bundled = config._PACKAGE_DATA_DIR / "calibration_v4.json"
            if use_default_roots and bundled.is_file() and \
                    cand.read_bytes() != bundled.read_bytes():
                print(f"WARNING: using {cand}, which differs from the calibration "
                      f"bundled with the package.", file=sys.stderr)
            return cand
    if use_default_roots:
        packaged = config._PACKAGE_DATA_DIR / "calibration_v4.json"
        if packaged.is_file():
            return packaged
    msg = (
        "ERROR: --empirical-correction requires a current calibration.json: "
        "pass --calibration-file PATH, or place "
        f"{DEFAULT_CALIBRATION_FILE} (not found in "
        f"{', '.join(str(r) for r in roots)}). The embedded "
        "EMPIRICAL_CALIBRATION table is obsolete; to use it anyway "
        "(not recommended) add --allow-builtin-calibration.")
    if use_default_roots:
        msg += " The copy bundled with the package was not found either."
    raise SystemExit(msg)


_CALIBRATION_SOURCE_LOGGED = False


def _log_calibration_source_once(path: Path) -> None:
    """Logs the calibration file actually used and its sha1[:12],
    once per process, so a run's provenance records which calibration_v4
    won resolve_calibration_source()'s lookup (explicit / cwd / packaged)."""
    global _CALIBRATION_SOURCE_LOGGED
    if _CALIBRATION_SOURCE_LOGGED:
        return
    try:
        sha1 = jobio._sha1_bytes(path.read_bytes())[:12]
    except OSError:
        sha1 = None
    logging.getLogger("maaqc").info(f"calibration file: {path} (sha1 {sha1})")
    _CALIBRATION_SOURCE_LOGGED = True


def load_calibration_file(path: Path) -> dict:
    """
    Loads a calibration.json (generated by `maaqc.py calibrate`) and REPLACES
    the EMPIRICAL_CALIBRATION entries, per type, with the ones from the file. The
    types the file does not include are left as-is. Returns the 'meta' block.
    """
    import json
    with open(path, encoding="utf-8") as fh:
        blob = json.load(fh)
    cal = blob.get("EMPIRICAL_CALIBRATION")
    if not isinstance(cal, dict) or not cal:
        raise SystemExit(f"--calibration-file: '{path}' does not contain the "
                         f"'EMPIRICAL_CALIBRATION' key.")
    missing = sorted(set(EMPIRICAL_CALIBRATION) - set(cal))
    if missing:
        print(f"WARNING: {path} has no entry for {missing}; for those types the "
              f"embedded (OBSOLETE) calibration points stay in use.", file=sys.stderr)
    for t, pts in cal.items():
        EMPIRICAL_CALIBRATION[t] = pts
    CALIBRATION_META.clear()
    CALIBRATION_META.update(blob.get("meta", {}))
    return CALIBRATION_META
