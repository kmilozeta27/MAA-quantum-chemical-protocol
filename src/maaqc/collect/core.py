"""maaqc.collect.core -- `collect` core: result collection per molecule,
multi-T Boltzmann analysis, GoodVibes appendix, CREST-vs-DFT analysis and
the comparison/spectrum plots."""
from __future__ import annotations

import os
import re
import shutil
import warnings
from pathlib import Path
from typing import Optional

from maaqc import config
from maaqc import core
from maaqc import orca_out
from maaqc import runtime
from maaqc import thermo


# ══════════════════════════════════════════════════════════════════════════════
#  §  COLLECTOR
#     Collection and analysis: multi-T Boltzmann, GoodVibes, ESP/Multiwfn, ADC2 vs TD-DFT
# ══════════════════════════════════════════════════════════════════════════════

# ─────────────────────────────────────────────
#  CONSTANTS
# ─────────────────────────────────────────────

# Project root where each molecule's folders live, e.g.:
#   PROJECT_ROOT/MGLYVAL/runs/<state>/04_sp/conf_xxx/...
# Can be overridden with --project-root. The default is
# PAPER_ROOT, the same
# auto-detection (.git / README.md / LICENSE / tasks.json / scripts, or
# PIPELINE_ROOT) that `run` uses, so `collect` finds the same root with
# no flags in any clone of the repo. None by default,
# resolved on first use via _resolve_project_root() -- see PAPER_ROOT.
PROJECT_ROOT: Optional[Path] = None


def _resolve_project_root() -> Path:
    if PROJECT_ROOT is not None:
        return PROJECT_ROOT
    return config._resolve_paper_root()


# ── Multiwfn / surface ESP constants ────────────────────────────────────────
# Resolved lazily via _resolve_orca_2mkl_bin()/
# _resolve_multiwfn_bin() -- see ORCA_BIN/CREST_BIN/CENSO_BIN above for the
# same None-means-"resolve from env/PATH" pattern.
ORCA_2MKL_BIN: Optional[str] = None
MULTIWFN_BIN:  Optional[str] = None


def _resolve_orca_2mkl_bin() -> str:
    """orca_2mkl: MAAQC_ORCA_2MKL, else alongside the resolved ORCA binary
    (same install), else shutil.which("orca_2mkl")."""
    if ORCA_2MKL_BIN is not None:
        return ORCA_2MKL_BIN
    raw = os.environ.get("MAAQC_ORCA_2MKL")
    if raw:
        return raw
    sibling = config._resolve_orca_bin().with_name("orca_2mkl")
    if sibling.exists():
        return str(sibling)
    return shutil.which("orca_2mkl") or str(sibling)


def _resolve_multiwfn_bin() -> str:
    """Multiwfn: MAAQC_MULTIWFN, else shutil.which("Multiwfn")."""
    if MULTIWFN_BIN is not None:
        return MULTIWFN_BIN
    raw = os.environ.get("MAAQC_MULTIWFN")
    if raw:
        return raw
    return shutil.which("Multiwfn") or "Multiwfn"

# Generous timeouts: orca_2mkl is fast, but the ESP surface analysis
# (mapping + extrema search over thousands of points) can take several
# minutes per conformer depending on molecule size and grid density.
ORCA_2MKL_TIMEOUT = 120     # s
MULTIWFN_TIMEOUT  = 21600   # s — 6 h per conformer (ESP can take a while)

# Multiwfn respects OMP_NUM_THREADS to parallelize the surface
# ESP analysis (grid mapping + extrema search). By default it inherits
# the parent process environment, which may be limited to 2. Adjust based on
# cores available on the machine (see also the environment setup: MKL/OpenBLAS to 1
# to avoid oversubscription when Multiwfn already distributes with OMP).
# NOTE: OMP_NUM_THREADS is not enough, settings.ini (nthreads) wins; "-nt" is passed.
MULTIWFN_NTHREADS = 2
MULTIWFN_PARALLEL = 4       # simultaneous Multiwfn conformers per molecule


# ─────────────────────────────────────────────
#  CREST → DFT ANALYSIS
# ─────────────────────────────────────────────

def analyze_crest_to_dft(mol_dir: Path, df_conf: core.pd.DataFrame) -> core.pd.DataFrame:
    """
    Compares the conformational order from CREST (GFN2-xTB) with the post-opt DFT order.

    Adds to the conformer DataFrame:
      - E_xtb_hartree    : xTB energy of the conformer in CREST (Hartree)
      - dE_xtb_kcal      : ΔE(xTB) relative to the xTB minimum (kcal/mol)
      - rank_crest        : CREST rank (1 = most stable by xTB)
      - rank_dft          : DFT rank (1 = most stable by SP)
      - rank_change       : rank_dft - rank_crest (0 = no inversion)
      - dE_reranking_kcal : ΔE_DFT - ΔE_xTB (how much the energy gap changed)

    Returns the enriched df_conf.
    """
    conformers_xyz = mol_dir / core.SUBDIR_CREST / "crest_conformers.xyz"
    xtb_energies = orca_out.parse_crest_energies(conformers_xyz)

    if not xtb_energies:
        warnings.warn("[CREST→DFT] Could not read xTB energies from CREST.")
        return df_conf

    # Map conf_id → CREST index (conf_001 = index 0, etc.)
    xtb_map: dict[str, Optional[float]] = {}
    for conf_id in df_conf["conformer"]:
        try:
            idx = int(conf_id.split("_")[1]) - 1   # "conf_003" → 2
        except (IndexError, ValueError):
            continue
        xtb_map[conf_id] = xtb_energies[idx] if idx < len(xtb_energies) else None

    df = df_conf.copy()
    df["E_xtb_hartree"] = df["conformer"].map(xtb_map)

    valid_xtb = df["E_xtb_hartree"].notna()
    valid_dft = df["E_hartree"].notna()

    if valid_xtb.any():
        e_xtb_min = df.loc[valid_xtb, "E_xtb_hartree"].min()
        df["dE_xtb_kcal"] = (df["E_xtb_hartree"] - e_xtb_min) * core.HARTREE_TO_KCAL

    # Rankings (1 = most stable)
    if valid_xtb.any():
        df.loc[valid_xtb, "rank_crest"] = (
            df.loc[valid_xtb, "E_xtb_hartree"]
            .rank(method="min")
            .astype("Int64")
        )
    if valid_dft.any():
        df.loc[valid_dft, "rank_dft"] = (
            df.loc[valid_dft, "E_hartree"]
            .rank(method="min")
            .astype("Int64")
        )

    if "rank_crest" in df.columns and "rank_dft" in df.columns:
        df["rank_change"] = df["rank_dft"] - df["rank_crest"]

    # How much the relative energy gap changed going from xTB to DFT
    if "dE_xtb_kcal" in df.columns and "dE_kcal" in df.columns:
        df["dE_reranking_kcal"] = df["dE_kcal"] - df["dE_xtb_kcal"]

    return df


def print_crest_dft_analysis(df: core.pd.DataFrame):
    """Print CREST→DFT reranking analysis table."""
    needed = ["conformer", "rank_crest", "rank_dft", "rank_change",
              "dE_xtb_kcal", "dE_kcal", "dE_reranking_kcal"]
    cols = [c for c in needed if c in df.columns]
    if len(cols) < 3:
        print("  (xTB energies not available — skipping CREST→DFT analysis)")
        return

    sub = df[cols].copy()
    inversions = df["rank_change"].abs() if "rank_change" in df.columns else core.pd.Series(dtype=float)
    n_inv = (inversions > 0).sum() if not inversions.empty else 0

    print("\n  ── Conformational reranking CREST (GFN2-xTB) → DFT ──")
    print(f"  Rank inversions detected: {n_inv}/{len(df)}")

    def fmt(x):
        if core.pd.isna(x):
            return "    —   "
        return f"{x:+8.3f}" if isinstance(x, float) else f"{x:>8}"

    # Header
    header_map = {
        "conformer":         "conf",
        "rank_crest":        "rank_xTB",
        "rank_dft":          "rank_DFT",
        "rank_change":       "Δrank",
        "dE_xtb_kcal":       "ΔE_xTB(kcal)",
        "dE_kcal":           "ΔE_DFT(kcal)",
        "dE_reranking_kcal": "ΔΔE(kcal)",
    }
    print("\n  " + "  ".join(f"{header_map.get(c,c):>13}" for c in cols))
    print("  " + "─" * (15 * len(cols)))
    for _, row in sub.iterrows():
        vals = []
        for c in cols:
            v = row[c]
            if c == "conformer":
                vals.append(f"{v:>13}")
            elif core.pd.isna(v):
                vals.append(f"{'—':>13}")
            elif isinstance(v, (int, core.np.integer)):
                flag = " ◀" if c == "rank_change" and abs(int(v)) > 0 else ""
                vals.append(f"{int(v):>12}{flag}")
            else:
                vals.append(f"{float(v):>13.4f}")
        print("  " + "  ".join(vals))

    if "dE_reranking_kcal" in df.columns:
        max_shift = df["dE_reranking_kcal"].abs().max()
        print(f"\n  Maximum xTB→DFT energy shift: {max_shift:.3f} kcal/mol")
        if max_shift > 2.0:
            print("  ⚠  The xTB energy function differs significantly from DFT")
            print("     for this system. Consider expanding the CREST sampling.")


# ─────────────────────────────────────────────
#  COMPOSITE THERMODYNAMIC CYCLE + BOLTZMANN
# ─────────────────────────────────────────────

RC_GCORR_SOURCE = "harmonic"   # same convention as --goodvibes off in `pka`


def rc_thermochem_multiT(freq_out: Path, source: Optional[str] = None) -> dict:
    """
    Thermochemistry of a freq.out for `collect`, from the SAME source as
    `pka` (get_thermochem → GoodVibes) evaluated at each T in TEMPS_K.
    Returns the get_thermochem(T_STD) dict plus "G_corr_by_T" {label: Eh}.
    GoodVibes calls are cached (memory + disk).
    """
    source = source or RC_GCORR_SOURCE
    kw = dict(source=source, gv_cutoff=config.GV_CUTOFF, gv_qs=config.GV_QS, gv_qh=config.GV_QH)
    tc = thermo.get_thermochem(freq_out, T=core.T_STD, **kw)
    by_T = {}
    for T, label in zip(core.TEMPS_K, core.TEMP_LABELS):
        r = tc if T == core.T_STD else thermo.get_thermochem(freq_out, T=T, **kw)
        by_T[label] = r.get("G_corr") if r.get("ok") else None
    return {**tc, "G_corr_by_T": by_T}


def compute_G_total(df_conf: core.pd.DataFrame) -> core.pd.DataFrame:
    """
    Applies the composite thermodynamic cycle to compute G_total for each
    conformer, using the temperatures defined in TEMPS_K.

    Cycle implemented (standard in the MAAs literature, Ho & Coote 2010):

        G_total_i(T) = E_SP(TZVPD/CPCM) + G_corr_i(T, SVP/CPCM)

    where G_corr_i(T) = H_corr_i - T·S_total_i
    and H_corr, S_total come from NumFreq at def2-SVP/CPCM.

    IMPORTANT — temperature:
    If the row carries "G_corr_by_T" (rc_thermochem_multiT, the normal path of
    collect_results) GoodVibes evaluated AT EACH T is used — the same source
    as `maaqc.py pka`. Only if missing does it fall back to the extrapolation

        G_corr(T) = H_corr(T_ref) - T · S_total(T_ref)

    Columns added to the DataFrame:
        G_corr_298K       : Gibbs correction at 298.15 K (Hartree)
        G_total_{T}K      : composite Gibbs free energy at each T (Hartree)
        dG_{T}K_kcal      : ΔG relative to the minimum at each T (kcal/mol)
        H_corr            : enthalpic correction (Hartree, T-independent)
        S_total_EhK       : total entropy (Eh/K)
        ZPE               : zero-point energy (Hartree)
        thermo_ok         : True if NumFreq was parsed correctly
        thermo_warning    : description of problems found
    """
    df = df_conf.copy()

    # New columns with default values
    df["G_corr_298K"]     = core.np.nan
    df["H_corr"]          = core.np.nan
    df["S_total_EhK"]     = core.np.nan
    df["ZPE"]             = core.np.nan
    df["thermo_ok"]       = False
    df["thermo_warning"]  = ""

    for label in core.TEMP_LABELS:
        df[f"G_total_{label}"] = core.np.nan
        df[f"dG_{label}_kcal"] = core.np.nan

    extrapolated: dict[str, list] = {label: [] for label in core.TEMP_LABELS}

    for idx, row in df.iterrows():
        tc = row.get("_thermochem", None)
        if tc is None or not isinstance(tc, dict):
            df.at[idx, "thermo_warning"] = "no thermochemical data"
            continue

        if not tc.get("ok", False):
            issues = []
            for field in ("ZPE", "H_corr", "S_total", "G_corr"):
                if tc.get(field) is None:
                    issues.append(field)
            df.at[idx, "thermo_warning"] = f"missing fields: {', '.join(issues)}"
            # Try partial use if at least H_corr and S_total are present
            if tc.get("H_corr") is None or tc.get("S_total") is None:
                continue

        e_sp = row.get("E_hartree")
        if e_sp is None or core.pd.isna(e_sp):
            df.at[idx, "thermo_warning"] = (
                df.at[idx, "thermo_warning"] + " | missing E_SP"
            ).removeprefix(" | ")
            continue

        H_corr  = tc["H_corr"]
        S_total = tc["S_total"]   # Eh/K
        ZPE     = tc.get("ZPE")

        df.at[idx, "H_corr"]       = H_corr
        df.at[idx, "S_total_EhK"]  = S_total
        df.at[idx, "ZPE"]          = ZPE
        df.at[idx, "thermo_ok"]    = True

        # G_corr at each T: if it comes from rc_thermochem_multiT() it is GoodVibes
        # evaluated AT THAT T (the same source as `maaqc.py pka`); otherwise,
        # extrapolation H(T_ref) − T·S(T_ref).
        by_T = tc.get("G_corr_by_T") or {}
        for T, label in zip(core.TEMPS_K, core.TEMP_LABELS):
            G_corr_T = by_T.get(label)
            if G_corr_T is None:
                G_corr_T = H_corr - T * S_total
                extrapolated[label].append(idx)
            df.at[idx, f"G_total_{label}"] = e_sp + G_corr_T

        # reference G_corr at 298.15 K
        g298 = by_T.get(core.TEMP_LABELS[core.TEMPS_K.index(core.T_STD)])
        df.at[idx, "G_corr_298K"] = g298 if g298 is not None else H_corr - core.T_STD * S_total

    # The two G_corr(T) sources are not comparable within one ensemble.
    n_ok = int(df["thermo_ok"].sum())
    mixed = {lbl: ids for lbl, ids in extrapolated.items() if 0 < len(ids) < n_ok}
    for idx in sorted({i for ids in mixed.values() for i in ids}):
        labels = ", ".join(lbl for lbl, ids in mixed.items() if idx in ids)
        df.at[idx, "thermo_warning"] = (
            df.at[idx, "thermo_warning"] + f" | G_corr extrapolated as H - T*S at {labels}"
        ).removeprefix(" | ")
    if mixed:
        warnings.warn(
            f"[THERMOCHEM] G_corr(T) mixes sources at {', '.join(mixed)}: some conformers "
            f"have it evaluated at T and others extrapolated as H - T*S. ΔG and Boltzmann "
            f"weights there are not reliable. Details in the 'thermo_warning' column."
        )

    # ΔG relative to the minimum for each temperature
    for T, label in zip(core.TEMPS_K, core.TEMP_LABELS):
        col_g   = f"G_total_{label}"
        col_dg  = f"dG_{label}_kcal"
        valid_g = df["thermo_ok"] & df[col_g].notna()
        if valid_g.any():
            g_min = df.loc[valid_g, col_g].min()
            df.loc[valid_g, col_dg] = (df.loc[valid_g, col_g] - g_min) * core.HARTREE_TO_KCAL

    # Pure electronic ΔE (from SP) — kept for comparison
    valid_e = df["E_hartree"].notna()
    if valid_e.any():
        e_min = df.loc[valid_e, "E_hartree"].min()
        df["dE_kcal"] = (df["E_hartree"] - e_min) * core.HARTREE_TO_KCAL

    # Global warning if there are conformers without thermochemistry
    n_missing = (~df["thermo_ok"]).sum()
    if n_missing > 0:
        warnings.warn(
            f"[THERMOCHEM] {n_missing}/{len(df)} conformers without valid "
            f"thermal corrections. The Boltzmann weight for those confs will be skipped. "
            f"Details in the 'thermo_warning' column."
        )

    return df


def compute_boltzmann_multiT(df_conf: core.pd.DataFrame) -> core.pd.DataFrame:
    """
    Computes Boltzmann weights at all temperatures in TEMPS_K.

    Uses ΔG = G_total(T) - G_min(T) when thermal corrections are
    available (full composite cycle). If thermo_ok is False for some
    conformer, that conformer is excluded from the ensemble and its weight is NaN.

    Fallback: if NO conformer has thermochemistry, uses pure electronic
    ΔE with an explicit warning in df.attrs["boltzmann_mode"].

    Additional metrics computed for each T:
        N_eff(T)      = exp(-Σ p_i · ln(p_i))  (effective number of confs)
        S_mix(T)/R    = -Σ p_i · ln(p_i)       (mixing entropy in units of R)

    Convenience column:
        boltz_298K    = alias of boltz_298K (label "298K"), for compatibility
                        with the rest of the code.
    """
    df = df_conf.copy()

    # Determine whether the full cycle is available
    has_thermo = "thermo_ok" in df.columns and df["thermo_ok"].any()

    if not has_thermo:
        warnings.warn(
            "[BOLTZMANN] No thermal corrections available. "
            "Using only electronic SP energy (ΔE). "
            "Boltzmann weights do NOT include ZPE or conformational entropy. "
            "Report as 'Boltzmann weighting based on electronic energies'."
        )
        df.attrs["boltzmann_mode"] = "electronic_only"
        valid = df["E_hartree"].notna()
        e_min = df.loc[valid, "E_hartree"].min()
        df.loc[valid, "dE_kcal"] = (df.loc[valid, "E_hartree"] - e_min) * core.HARTREE_TO_KCAL

        for T, label in zip(core.TEMPS_K, core.TEMP_LABELS):
            col = f"boltz_{label}"
            raw = core.np.exp(-df.loc[valid, "dE_kcal"] / (core.R_KCAL * T))
            df.loc[valid, col] = raw / raw.sum()
    else:
        df.attrs["boltzmann_mode"] = "gibbs_composite"
        for T, label in zip(core.TEMPS_K, core.TEMP_LABELS):
            col_g  = f"G_total_{label}"
            col_dg = f"dG_{label}_kcal"
            col_b  = f"boltz_{label}"

            valid = df["thermo_ok"] & df[col_g].notna()
            if not valid.any():
                warnings.warn(f"[BOLTZMANN] No valid G_total at {label}.")
                continue

            dG = df.loc[valid, col_dg]
            raw = core.np.exp(-dG / (core.R_KCAL * T))
            df.loc[valid, col_b] = raw / raw.sum()

    # ── Ensemble metrics ─────────────────────────────────────────────────
    for T, label in zip(core.TEMPS_K, core.TEMP_LABELS):
        col_b = f"boltz_{label}"
        if col_b not in df.columns:
            continue
        valid_b = df[col_b].notna()
        if not valid_b.any():
            continue
        p = df.loc[valid_b, col_b].clip(lower=1e-15)
        s_mix  = -(p * core.np.log(p)).sum()     # S_mix / R (dimensionless)
        n_eff  = core.np.exp(s_mix)
        df.attrs[f"S_mix_{label}"] = float(s_mix)
        df.attrs[f"N_eff_{label}"] = float(n_eff)
        df.attrs[f"n_above_1pct_{label}"] = int((df[col_b] > 0.01).sum())

    # ── Convenience alias for 298K ──────────────────────────────────────
    # The "298K" label corresponds to index 2 in TEMP_LABELS
    lbl_298 = "298K"
    col_298 = f"boltz_{lbl_298}"
    if col_298 in df.columns:
        df["boltz_298K"] = df[col_298]
        df.attrs["S_mix_298K"] = df.attrs.get(f"S_mix_{lbl_298}")
        df.attrs["N_eff_298K"] = df.attrs.get(f"N_eff_{lbl_298}")
        df.attrs["n_above_1pct_298K"] = df.attrs.get(f"n_above_1pct_{lbl_298}")

    return df


def print_boltzmann_analysis(df: core.pd.DataFrame):
    """Print multi-temperature Boltzmann weights table with thermodynamic mode."""
    mode = df.attrs.get("boltzmann_mode", "unknown")
    mode_str = {
        "gibbs_composite":  "composite ΔG [E_SP(TZVPD) + G_corr(SVP/CPCM)]",
        "electronic_only":  "Pure electronic ΔE — NO ZPE/entropy ⚠",
        "unknown":          "unknown mode",
    }.get(mode, mode)

    print("\n  ── Boltzmann weights by temperature ──")
    print(f"  Mode: {mode_str}")

    avail_labels = [lbl for lbl in core.TEMP_LABELS if f"boltz_{lbl}" in df.columns]
    if not avail_labels:
        print("  (no boltz_* columns available)")
        return

    # Header with temperature in K
    header = f"\n  {'conf':>10}  "
    header += "  ".join(f"{lbl:>8}" for lbl in avail_labels)
    if mode == "gibbs_composite":
        header += "   ΔG_298(kcal)"
    else:
        header += "   ΔE(kcal)"
    print(header)
    print("  " + "─" * (14 + 10 * len(avail_labels) + 16))

    for _, row in df.iterrows():
        thermo_flag = ""
        if "thermo_ok" in df.columns and not row.get("thermo_ok", True):
            thermo_flag = " [no G_corr]"

        vals = [f"  {row['conformer']:>10}"]
        for lbl in avail_labels:
            col = f"boltz_{lbl}"
            v   = row.get(col, core.np.nan)
            if core.pd.isna(v):
                vals.append(f"  {'—':>8}")
            else:
                marker = " ★" if v > 0.50 else (" ·" if v > 0.10 else "  ")
                vals.append(f"  {v:6.4f}{marker}")

        # ΔG or ΔE depending on mode
        dg_col = "dG_298K_kcal" if mode == "gibbs_composite" else "dE_kcal"
        dg_val = row.get(dg_col, core.np.nan)
        if core.pd.isna(dg_val):
            vals.append(f"   {'—':>12}")
        else:
            vals.append(f"   {dg_val:+12.4f}")

        print("".join(vals) + thermo_flag)

    # Ensemble metrics
    print()
    for lbl in avail_labels:
        s   = df.attrs.get(f"S_mix_{lbl}")
        n   = df.attrs.get(f"N_eff_{lbl}")
        n1  = df.attrs.get(f"n_above_1pct_{lbl}")
        if s is not None:
            print(f"  {lbl:>5}:  S_mix/R = {s:.4f}  │  N_eff = {n:.2f}  │  "
                  f"confs >1% = {n1}/{len(df)}")

    # Temperature sensitivity: does the dominant conf change between extremes?
    b_low  = f"boltz_{core.TEMP_LABELS[0]}"    # 250K
    b_high = f"boltz_{core.TEMP_LABELS[-1]}"   # 310K
    if b_low in df.columns and b_high in df.columns:
        valid_low  = df[b_low].notna()
        valid_high = df[b_high].notna()
        if valid_low.any() and valid_high.any():
            dom_low  = df.loc[df[b_low].idxmax(),  "conformer"]
            dom_high = df.loc[df[b_high].idxmax(), "conformer"]
            if dom_low != dom_high:
                print("\n  ⚠  Dominant conformer changes with T:")
                print(f"     {core.TEMP_LABELS[0]} → {dom_low}   │   "
                      f"{core.TEMP_LABELS[-1]} → {dom_high}")
            else:
                print(f"\n  Dominant conformer stable between "
                      f"{core.TEMP_LABELS[0]}–{core.TEMP_LABELS[-1]}: {dom_low}")


# ─────────────────────────────────────────────
#  MAIN COLLECTOR
# ─────────────────────────────────────────────

# ─────────────────────────────────────────────
#  NUMERIC CONFORMER IDENTIFIER (conf_5 ≡ conf_005)
# ─────────────────────────────────────────────
# Folders for the same conformer may be called conf_005 (pipeline) or
# conf_5 (redone by hand). Comparing by name lost conf_5/conf_6 when crossing
# stages and Boltzmann weights. Folders with a suffix (conf_6_PBE0) are
# auxiliary calculations and are NOT part of the ensemble.

_CONF_DIR_RE = re.compile(r"^conf_(\d+)$")


def _conf_num(name: str) -> Optional[int]:
    """conf_5 / conf_005 → 5; conf_6_PBE0, conf6 or others → None."""
    mt = _CONF_DIR_RE.match(name)
    return int(mt.group(1)) if mt else None


def _ensemble_conf_dirs(stage_root: Path, must_have: Optional[str] = None) -> list[Path]:
    """
    conf_<n> folders of a stage, sorted by n, one per numeric id.
    Excludes suffixes (conf_6_PBE0). If there are numeric duplicates (conf_6 and
    conf_006) prefers the one containing `must_have` and warns.
    """
    if not stage_root.exists():
        return []
    by_num: dict[int, list[Path]] = {}
    for d in stage_root.glob("conf_*"):
        n = _conf_num(d.name)
        if n is not None and d.is_dir():
            by_num.setdefault(n, []).append(d)
    out: list[Path] = []
    for n in sorted(by_num):
        cands = sorted(by_num[n], key=lambda d: d.name)
        if len(cands) > 1:
            warnings.warn(f"[collect] duplicate ids for conf {n} in {stage_root}: "
                          f"{[c.name for c in cands]}")
            if must_have:
                cands.sort(key=lambda d: not (d / must_have).exists())
        out.append(cands[0])
    return out


def _find_conf_dir(stage_root: Path, conf_id: str,
                   must_have: Optional[str] = None) -> Optional[Path]:
    """Folder of `stage_root` whose numeric id matches `conf_id`."""
    n = _conf_num(conf_id)
    if n is None:
        return None
    for d in _ensemble_conf_dirs(stage_root, must_have):
        if _conf_num(d.name) == n:
            return d
    return None


def _canon_conf_id(conf_id: str, known_ids) -> str:
    """Returns the name from `known_ids` with the same numeric id (or conf_id)."""
    n = _conf_num(conf_id)
    for k in known_ids:
        if n is not None and _conf_num(k) == n:
            return k
    return conf_id


def collect_results(mol_name: str) -> tuple[core.pd.DataFrame, core.pd.DataFrame]:
    """
    Returns (df_conf, df_tddft) with all enriched fields:
      df_conf  — one row per conformer
      df_tddft — one row per TDDFT excitation of each conformer
    """
    mol_dir = config.RC_WORK_ROOT / mol_name
    if not mol_dir.exists():
        raise FileNotFoundError(f"Could not find {mol_dir}")

    conf_rows: list[dict] = []
    tddft_rows: list[dict] = []

    # numeric ids: conf_5 ≡ conf_005; suffixes (conf_6_PBE0) outside the ensemble
    sp_dirs = _ensemble_conf_dirs(mol_dir / core.SUBDIR_SP, "sp.out")

    def _stage_file(stage: str, conf_id: str, fname: str) -> Path:
        d = _find_conf_dir(mol_dir / stage, conf_id, fname)
        return (d or mol_dir / stage / conf_id) / fname

    for sp_dir in sp_dirs:
        conf_id  = sp_dir.name
        sp_out   = sp_dir / "sp.out"
        e_sp     = orca_out.extract_sp_energy(sp_out)

        # Post-opt DFT energy (from the optimization, not the SP)
        opt_out  = _stage_file(core.SUBDIR_OPT, conf_id, "opt.out")
        e_opt    = orca_out.extract_sp_energy(opt_out)

        # Imaginary frequencies
        freq_out   = core.freq_out_file(
            mol_dir, conf_id, lambda s: _stage_file(s, conf_id, "freq.out"))
        imag_freqs = orca_out.parse_imaginary_freqs(freq_out)

        conf_rows.append({
            "conformer":      conf_id,
            "E_hartree":      e_sp,       # high-precision SP (def2-TZVPD)
            "E_opt_hartree":  e_opt,      # energy at the end of the Opt (def2-SVP)
            "opt_converged":  orca_out.check_opt_converged(opt_out),
            "has_imaginary":  any(f < -orca_out.IMAG_TOL_CM1 for f in imag_freqs),
            "n_imaginary":    sum(f < -orca_out.IMAG_TOL_CM1 for f in imag_freqs),
            "imag_freqs_cm1": str(imag_freqs) if imag_freqs else "—",
        })

        # TDDFT
        tddft_out = _stage_file(core.SUBDIR_TDDFT, conf_id, "tddft.out")
        for exc in orca_out.parse_tddft_excitations(tddft_out):
            tddft_rows.append({"conformer": conf_id, **exc})

    df_conf = core.pd.DataFrame(conf_rows)

    if df_conf.empty:
        print(f"⚠  No SP results found for '{mol_name}'")
        return df_conf, core.pd.DataFrame(tddft_rows)

    # ── ORCA thermal corrections (NumFreq) per conformer ───────────────────
    # compute_boltzmann_multiT() needs the "thermo_ok" column (created by
    # compute_G_total) to use the composite Gibbs cycle; without this step
    # it always fell back to "electronic_only" mode (pure ΔE) even though NumFreq
    # had been parsed correctly.
    _thermochem_cache: list[Optional[dict]] = []
    for _, row in df_conf.iterrows():
        conf_id  = row["conformer"]
        freq_out = core.freq_out_file(
            mol_dir, conf_id, lambda s: _stage_file(s, conf_id, "freq.out"))
        tc = rc_thermochem_multiT(freq_out)
        _thermochem_cache.append(tc if tc.get("ok") else None)
    df_conf["_thermochem"] = _thermochem_cache
    df_conf = compute_G_total(df_conf)

    # Multi-temperature Boltzmann
    df_conf = compute_boltzmann_multiT(df_conf)

    # CREST→DFT analysis
    df_conf = analyze_crest_to_dft(mol_dir, df_conf)

    df_tddft = core.pd.DataFrame(tddft_rows)

    # Boltzmann-averaged λ_max (S1, 298 K) — attached as a DF attribute
    if not df_tddft.empty and "boltz_298K" in df_conf.columns:
        s1 = df_tddft[df_tddft["state"] == 1].copy()
        s1 = s1.merge(df_conf[["conformer", "boltz_298K"]], on="conformer", how="left")
        w = s1["boltz_298K"].fillna(0)
        if w.sum() > 0:
            df_conf.attrs["lambda_max_boltz_298K"] = float(
                (s1["wavelength_nm"] * w).sum() / w.sum()
            )
            df_conf.attrs["f_max_boltz_298K"] = float(
                (s1["fosc"] * w).sum() / w.sum()
            )

    return df_conf, df_tddft


# ─────────────────────────────────────────────
#  PRINTING RESULTS
# ─────────────────────────────────────────────

def print_summary(df_conf: core.pd.DataFrame, df_tddft: core.pd.DataFrame, mol_name: str):
    sep = "─" * 74
    print(f"\n{sep}")
    print(f"  RESULTS: {mol_name}")
    print(sep)

    if df_conf.empty:
        print("  No conformer data.")
        return

    # ── Base conformer table ───────────────────────────────────────────────
    print("\n  ── Conformers (SP def2-TZVPD / CPCM) ──")
    base_cols = ["conformer", "E_hartree", "dE_kcal", "boltz_298K",
                 "has_imaginary", "n_imaginary"]
    base_cols = [c for c in base_cols if c in df_conf.columns]
    print(df_conf[base_cols].to_string(
        index=False, float_format=lambda x: f"{x:.6f}"
    ))

    lmax = df_conf.attrs.get("lambda_max_boltz_298K")
    if lmax:
        fmax = df_conf.attrs.get("f_max_boltz_298K", float("nan"))
        print(f"\n  Boltzmann-averaged λ_max (298 K, S1): {lmax:.1f} nm  "
              f"(f_avg = {fmax:.5f})")

    # ── CREST→DFT analysis ────────────────────────────────────────────────
    print_crest_dft_analysis(df_conf)

    # ── Multi-temperature Boltzmann ────────────────────────────────────────
    print_boltzmann_analysis(df_conf)

    # ── TDDFT excitations ────────────────────────────────────────────────
    if not df_tddft.empty:
        print("\n  ── S1 excitations by conformer ──")
        s1 = df_tddft[df_tddft["state"] == 1].copy()
        if not s1.empty:
            s1 = s1.merge(
                df_conf[["conformer", "boltz_298K", "dE_kcal"]],
                on="conformer", how="left"
            )
            disp_cols = ["conformer", "wavelength_nm", "E_eV", "fosc",
                         "boltz_298K", "dE_kcal"]
            disp_cols = [c for c in disp_cols if c in s1.columns]
            print(s1[disp_cols].to_string(
                index=False, float_format=lambda x: f"{x:.4f}"
            ))

        # Top 5 excitations by weighted fosc
        if "boltz_298K" in df_conf.columns:
            top = df_tddft.merge(
                df_conf[["conformer", "boltz_298K"]], on="conformer", how="left"
            ).copy()
            top["f_weighted"] = top["fosc"] * top["boltz_298K"].fillna(0)
            top5 = top.nlargest(5, "f_weighted")[
                ["conformer", "state", "wavelength_nm", "E_eV", "fosc", "f_weighted"]
            ]
            print("\n  ── Top 5 excitations by weighted intensity (298 K) ──")
            print(top5.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    print(f"\n{sep}\n")


# ─────────────────────────────────────────────
#  COMPARISON BETWEEN PROTONATION STATES
# ─────────────────────────────────────────────

def compare_protonation_states(
    ref_mol: Optional[str] = None,
) -> core.pd.DataFrame:
    """
    Collects results from all protonation states available under runs/
    and builds a comparison table.

    The table includes per mol:
      - Number of conformers with completed SP
      - Minimum-energy conformer
      - Boltzmann weight distribution (confs > 1%, > 5%, > 20%)
      - N_eff at 298 K and 250 K
      - Boltzmann-averaged λ_max (S1, 298 K)
      - f_avg (298 K)
      - E_min (Hartree) — to compare between states with the same level of theory

    If ref_mol is specified, also computes relative ΔE between states
    (only meaningful if they have the same charge and level of theory).

    Returns the comparison DataFrame.
    """
    mols = sorted(p.name for p in config.RC_WORK_ROOT.iterdir()
                  if p.is_dir() and (p / core.SUBDIR_SP).exists())

    if not mols:
        print("No SP results found in any molecule under runs/")
        return core.pd.DataFrame()

    rows = []
    dfs_conf: dict[str, core.pd.DataFrame] = {}
    dfs_tddft: dict[str, core.pd.DataFrame] = {}

    for mol in mols:
        try:
            df_c, df_t = collect_results(mol)
        except Exception as e:
            print(f"  ⚠  {mol}: error reading results — {e}")
            runtime._PARTIAL_FAILURES += 1
            continue

        dfs_conf[mol]  = df_c
        dfs_tddft[mol] = df_t

        if df_c.empty:
            continue

        valid = df_c["E_hartree"].notna()
        n_confs = valid.sum()
        e_min   = df_c.loc[valid, "E_hartree"].min() if n_confs > 0 else None
        best    = df_c.loc[df_c["E_hartree"].idxmin(), "conformer"] \
                  if n_confs > 0 else "—"

        # Conformational distribution (298 K)
        col298 = "boltz_298K"
        n_1pct  = int((df_c[col298] > 0.01).sum()) if col298 in df_c.columns else None
        n_5pct  = int((df_c[col298] > 0.05).sum()) if col298 in df_c.columns else None
        n_20pct = int((df_c[col298] > 0.20).sum()) if col298 in df_c.columns else None
        n_eff   = df_c.attrs.get("N_eff_298K")

        # N_eff a 250 K
        col250 = "boltz_250K"
        if col250 in df_c.columns:
            p250 = df_c.loc[valid, col250].clip(lower=1e-15)
            s250 = -(p250 * core.np.log(p250)).sum()
            n_eff_250 = core.np.exp(s250)
        else:
            n_eff_250 = None

        lmax = df_c.attrs.get("lambda_max_boltz_298K")
        favg = df_c.attrs.get("f_max_boltz_298K")

        # Inversiones CREST→DFT
        n_inv = None
        if "rank_change" in df_c.columns:
            n_inv = int((df_c["rank_change"].abs() > 0).sum())

        rows.append({
            "molecule":       mol,
            "n_confs_sp":     n_confs,
            "best_conformer": best,
            "E_min_hartree":  e_min,
            "N_eff_298K":     n_eff,
            "N_eff_250K":     n_eff_250,
            "n_confs_>1%":    n_1pct,
            "n_confs_>5%":    n_5pct,
            "n_confs_>20%":   n_20pct,
            "lambda_max_nm":  lmax,
            "f_avg_298K":     favg,
            "n_rank_inversions": n_inv,
        })

    df_cmp = core.pd.DataFrame(rows)

    if ref_mol and ref_mol in df_cmp["molecule"].values:
        e_ref = df_cmp.loc[df_cmp["molecule"] == ref_mol, "E_min_hartree"].values[0]
        if e_ref is not None:
            df_cmp["dE_vs_ref_kcal"] = (df_cmp["E_min_hartree"] - e_ref) * core.HARTREE_TO_KCAL
            df_cmp["dE_vs_ref_kJ"]   = df_cmp["dE_vs_ref_kcal"] * 4.184

    return df_cmp, dfs_conf, dfs_tddft


def print_comparison(df_cmp: core.pd.DataFrame, ref_mol: Optional[str] = None):
    sep = "─" * 80
    print(f"\n{sep}")
    print(f"  PROTONATION STATE COMPARISON  "
          f"({'ref: ' + ref_mol if ref_mol else 'no reference'})")
    print(sep)

    if df_cmp.empty:
        print("  No data to compare.")
        return

    # Main table
    core_cols = ["molecule", "n_confs_sp", "N_eff_298K", "N_eff_250K",
                 "n_confs_>1%", "lambda_max_nm", "f_avg_298K",
                 "n_rank_inversions"]
    if "dE_vs_ref_kcal" in df_cmp.columns:
        core_cols.insert(4, "dE_vs_ref_kcal")
    core_cols = [c for c in core_cols if c in df_cmp.columns]

    print("\n  ── Summary by state ──")
    print(df_cmp[core_cols].to_string(
        index=False, float_format=lambda x: f"{x:.3f}"
    ))

    # Highlight who has the highest UV weight (highest λ_max)
    if "lambda_max_nm" in df_cmp.columns and df_cmp["lambda_max_nm"].notna().any():
        idx_max = df_cmp["lambda_max_nm"].idxmax()
        mol_max = df_cmp.loc[idx_max, "molecule"]
        lmax    = df_cmp.loc[idx_max, "lambda_max_nm"]
        print(f"\n  State with highest λ_max: {mol_max}  ({lmax:.1f} nm)")

    # N_eff: which has the more disordered ensemble (more conformationally flexible)
    if "N_eff_298K" in df_cmp.columns and df_cmp["N_eff_298K"].notna().any():
        idx_neff = df_cmp["N_eff_298K"].idxmax()
        mol_neff = df_cmp.loc[idx_neff, "molecule"]
        neff_v   = df_cmp.loc[idx_neff, "N_eff_298K"]
        print(f"  Most conformationally flexible state (298 K): {mol_neff}  "
              f"(N_eff = {neff_v:.2f})")

    if "dE_vs_ref_kcal" in df_cmp.columns:
        print(f"\n  Relative ΔE (minimum of each state vs {ref_mol}):")
        print("  NOTE: ΔE between protonation states with different charge are not")
        print("        thermodynamically directly comparable without corrections")
        print("        for absolute solvation and proton energy.")

    print(f"\n{sep}\n")


# ─────────────────────────────────────────────
#  UV-VIS SPECTRA
# ─────────────────────────────────────────────

def _build_spectrum(df_tddft: core.pd.DataFrame, df_conf: core.pd.DataFrame,
                    sigma: float, x: core.np.ndarray,
                    temp_label: str = "298K") -> core.np.ndarray:
    """Builds the Gaussian-broadened, Boltzmann-averaged spectrum."""
    col = f"boltz_{temp_label}"
    if col not in df_conf.columns:
        col = "boltz_298K"

    y = core.np.zeros_like(x)
    if df_tddft.empty:
        return y

    df = df_tddft.merge(df_conf[["conformer", col]], on="conformer", how="left")
    # Conformers excluded from the Boltzmann average (NaN weight) contribute 0,
    # as in the sticks and the λmax estimates.
    df[col] = df[col].fillna(0)

    for _, row in df.iterrows():
        gauss = core.np.exp(-0.5 * ((x - row["wavelength_nm"]) / sigma) ** 2)
        y += row["fosc"] * row[col] * gauss
    return y


def plot_spectrum(df_tddft: core.pd.DataFrame, df_conf: core.pd.DataFrame, mol_name: str,
                  sigma: float = 20.0, x_range: tuple = (200, 500)):
    """Individual UV-Vis spectrum: Boltzmann-averaged at multiple temperatures."""
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not available — skipping plot")
        return

    if df_tddft.empty:
        print("No TDDFT data to plot.")
        return

    x = core.np.linspace(x_range[0], x_range[1], 1500)
    colors = ["#0077bb", "#33bbee", "#ee7733", "#cc3311"]

    fig, ax = plt.subplots(figsize=(9, 4.5))

    for lbl, color in zip(core.TEMP_LABELS, colors):
        y = _build_spectrum(df_tddft, df_conf, sigma, x, temp_label=lbl)
        ax.plot(x, y, lw=1.8, label=f"T = {lbl}", color=color)

    # Sticks of individual excitations (weighted, 298 K)
    col298 = "boltz_298K"
    df_sticks = df_tddft.merge(df_conf[["conformer", col298]], on="conformer", how="left")
    df_sticks[col298] = df_sticks[col298].fillna(0)
    ax.vlines(df_sticks["wavelength_nm"], 0,
              df_sticks["fosc"] * df_sticks[col298],
              colors="gray", alpha=0.35, lw=0.8)

    ax.set_xlabel("Wavelength (nm)", fontsize=12)
    ax.set_ylabel("Intensity (a.u.)", fontsize=12)
    ax.set_title(f"UV-Vis  —  {mol_name}  (σ = {sigma} nm)", fontsize=13)
    ax.legend(fontsize=10)
    plt.tight_layout()

    out_png = config.RC_WORK_ROOT / mol_name / "uvvis_spectrum.png"
    plt.savefig(out_png, dpi=150)
    print(f"  Spectrum saved to: {out_png}")
    plt.close()


def plot_comparison(dfs_conf: dict, dfs_tddft: dict,
                    sigma: float = 20.0, x_range: tuple = (200, 500)):
    """
    Overlays UV-Vis spectra (298 K) of all protonation states,
    normalized to the individual maximum to facilitate shape comparison.
    """
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not available — skipping plot")
        return

    x = core.np.linspace(x_range[0], x_range[1], 1500)

    # Colorblind-friendly (Paul Tol)
    palette = [
        "#4477AA", "#EE6677", "#228833", "#CCBB44",
        "#66CCEE", "#AA3377", "#BBBBBB"
    ]

    fig, axes = plt.subplots(2, 1, figsize=(10, 8),
                             gridspec_kw={"height_ratios": [3, 1]})
    ax_spec, ax_bar = axes

    mol_names = sorted(dfs_conf.keys())
    lambda_maxs = []

    for i, mol in enumerate(mol_names):
        df_t = dfs_tddft.get(mol, core.pd.DataFrame())
        df_c = dfs_conf.get(mol, core.pd.DataFrame())
        if df_t.empty or df_c.empty:
            continue

        y = _build_spectrum(df_t, df_c, sigma, x, temp_label="298K")
        y_norm = y / y.max() if y.max() > 0 else y

        color = palette[i % len(palette)]
        ax_spec.plot(x, y_norm, lw=2, label=mol.replace("_", " "), color=color)

        # Mark λ_max of S1 (Boltzmann-averaged, 298 K) — NOT the argmax of the
        # combined spectrum, which mixes all states (S1, S2, S3...)
        # weighted by fosc and can end up dominated by a higher state
        # with a larger oscillator strength. We use the same value that goes to the xlsx
        # (df_conf.attrs["lambda_max_boltz_298K"], computed with S1 only) so
        # the figure and the exported table are consistent.
        lmax = df_c.attrs.get("lambda_max_boltz_298K")
        if lmax is None:
            # Fallback: recompute filtering to S1 if the attribute is not available
            s1 = df_t[df_t["state"] == 1].copy()
            if not s1.empty:
                s1 = s1.merge(df_c[["conformer", "boltz_298K"]], on="conformer", how="left")
                w = s1["boltz_298K"].fillna(0)
                lmax = float((s1["wavelength_nm"] * w).sum() / w.sum()) if w.sum() > 0 else None

        if lmax is not None:
            lambda_maxs.append((mol, lmax, color))
            ax_spec.axvline(lmax, color=color, lw=0.7, ls="--", alpha=0.6)

    ax_spec.set_xlabel("Wavelength (nm)", fontsize=12)
    ax_spec.set_ylabel("Normalized intensity", fontsize=12)
    ax_spec.set_title(f"UV-Vis Comparison — Protonation States  "
                      f"(σ = {sigma} nm, T = 298 K; curve = all states, "
                      f"dotted lines = λ_max of S1)", fontsize=13)
    ax_spec.legend(fontsize=9, loc="upper right")

    # λ_max bar chart
    mols_bar  = [m for m, _, _ in lambda_maxs]
    lmax_bar  = [l for _, l, _ in lambda_maxs]
    cols_bar  = [c for _, _, c in lambda_maxs]
    y_pos = range(len(mols_bar))
    ax_bar.barh(y_pos, lmax_bar, color=cols_bar, alpha=0.85)
    ax_bar.set_yticks(list(y_pos))
    ax_bar.set_yticklabels([m.replace("_", " ") for m in mols_bar], fontsize=9)
    ax_bar.set_xlabel("λ_max (nm)", fontsize=11)
    ax_bar.set_title("Boltzmann-averaged λ_max (S1, 298 K)", fontsize=11)

    plt.tight_layout()
    out_png = config.RC_WORK_ROOT / "comparison_uvvis.png"
    plt.savefig(out_png, dpi=150)
    print(f"  Comparison spectrum saved to: {out_png}")
    plt.close()


# ═══════════════════════════════════════════════════════════════════════════════
#  GOODVIBES APPENDIX — Grimme mRRHO quasi-harmonic correction
# ═══════════════════════════════════════════════════════════════════════════════
#
#  Background:
#  ORCA computes G using the standard rigid-rotor/harmonic-oscillator (RRHO)
#  treatment, which overestimates the entropic contribution of low-
#  frequency modes (< ~100 cm⁻¹), making G too negative.
#  GoodVibes applies Grimme's quasi-RRHO correction (J. Chem. Theory Comput.
#  2012, 8, 4165): below the cutoff f₀ (default 100 cm⁻¹), the
#  vibrational entropy is replaced by an interpolation between the harmonic
#  oscillator and a free rotor, smoothing out the systematic error.
#
#  What is compared in this appendix:
#
#    G_ORCA(i) = E_SP(TZVPD) + G_corr_ORCA(RRHO, SVP/CPCM)
#    G_GV(i)   = E_SP(TZVPD) + G_corr_GV(mRRHO Grimme, SVP/CPCM)
#
#    ΔG_corr(i)   = G_corr_GV - G_corr_ORCA           [Eh]  — pure difference
#    ΔΔG_rel(i,T) = ΔG_GV_rel(i,T) - ΔG_ORCA_rel(i,T) [kcal/mol] — effect on ranking
#    Δboltz(i,T)  = boltz_GV(i,T) - boltz_ORCA(i,T)    — effect on Boltzmann
#
#  Flow:
#    run_goodvibes_on_mol()  → run_goodvibes() (the same one used by `pka`) per conformer
#    compute_gv_appendix()  → builds the comparison DataFrame
#    export_gv_appendix()   → saves CSV/XLSX of the appendix in runs/<mol>/
#
# ═══════════════════════════════════════════════════════════════════════════════


def run_goodvibes_on_mol(mol_name: str) -> dict[str, dict]:
    """
    run_goodvibes() at T_STD on each SUBDIR_FREQ/conf_*/freq.out of mol_name.

    Returns { "conf_001": {"G_GV", "G_corr_GV", "S_GV", "ZPE_GV", "E_elec_GV"
    (Eh, Eh/K), "ok", "warning"}, ... } with the quasi-harmonic values.
    """
    mol_dir  = config.RC_WORK_ROOT / mol_name
    freq_dir = mol_dir / core.SUBDIR_FREQ
    # Conformers from SUBDIR_FREQ and/or the legacy 03_numfreq dir
    conf_ids = sorted({d.name for s in (core.SUBDIR_FREQ, core.SUBDIR_FREQ_LEGACY)
                       for d in (mol_dir / s).glob("conf_*")})
    results: dict[str, dict] = {}
    for conf_id in conf_ids:
        gv = thermo.run_goodvibes(core.freq_out_file(mol_dir, conf_id), T=core.T_STD,
                           cutoff=config.GV_CUTOFF, qs=config.GV_QS, qh=config.GV_QH)
        results[conf_id] = {
            "G_GV": gv["G_total_qh"], "G_corr_GV": gv["G_corr_qh"],
            "S_GV": gv["S_total_qh"], "ZPE_GV": gv["ZPE"],
            "E_elec_GV": gv["scf_energy"],
            "ok": gv["ok"], "warning": gv["warning"] or "",
        }
    if not results:
        warnings.warn(f"[GoodVibes] No conf_* subdirectories in {freq_dir}.")
    return results


def compute_gv_appendix(
    mol_name: str,
    df_conf: core.pd.DataFrame,
    gv_results: dict[str, dict],
) -> core.pd.DataFrame:
    """
    Builds the GoodVibes appendix DataFrame, comparing G_ORCA vs G_GV
    for each conformer at all temperatures.

    Requires df_conf to have the columns produced by compute_G_total()
    (G_total_{label}, dG_{label}_kcal, boltz_{label}, H_corr, S_total_EhK).
    If compute_G_total() was not called beforehand (the normal flow of
    collect_results does not call it), this module invokes it internally.

    Columns of the resulting DataFrame:
        conformer          — conformer id
        E_SP_hartree       — ORCA SP energy (def2-TZVPD, Eh)
        — ORCA (RRHO) —
        G_corr_ORCA_Eh     — ORCA G correction at 298 K (Eh)
        H_corr_ORCA_Eh     — ORCA H correction (Eh)
        S_ORCA_EhK         — ORCA entropy (Eh/K)
        G_total_ORCA_Eh    — ORCA composite G at 298 K (Eh)
        dG_ORCA_kcal       — relative ORCA ΔG at 298 K (kcal/mol)
        boltz_ORCA_298K    — ORCA Boltzmann weight at 298 K
        — GoodVibes (mRRHO Grimme) —
        G_GV_abs_Eh        — absolute GoodVibes G (Eh, includes E_elec)
        G_corr_GV_Eh       — GV G correction (Eh, None if no E_elec in JSON)
        S_GV_EhK           — GV quasi-RRHO entropy (Eh/K)
        ZPE_GV_Eh          — GoodVibes ZPE (Eh)
        G_total_GV_Eh      — GV composite G at 298 K = E_SP + G_corr_GV (Eh)
        dG_GV_kcal         — relative GV ΔG at 298 K (kcal/mol)
        boltz_GV_298K      — GV Boltzmann weight at 298 K
        — Differences —
        dG_corr_Eh         — G_corr_GV - G_corr_ORCA (Eh)
        dG_corr_kcal       — same in kcal/mol
        dS_EhK             — S_GV - S_ORCA (Eh/K)  ← origin of the Δ
        ddG_rel_kcal       — ΔG_GV_rel - ΔG_ORCA_rel at 298 K (kcal/mol)
        d_boltz_298K       — boltz_GV - boltz_ORCA at 298 K
        rank_ORCA          — ORCA conformational ranking (1=most stable)
        rank_GV            — GV conformational ranking
        rank_change_GV     — rank_GV - rank_ORCA (0 = no inversion)
        gv_ok              — True if GoodVibes processed this conformer
        gv_warning         — warning message if gv_ok=False
    """
    mol_dir = config.RC_WORK_ROOT / mol_name

    # ── Ensure ORCA thermal corrections in df_conf ────────────────────────
    # If compute_G_total was already called, G_total_298K will exist.
    # If not (normal flow), we recompute it internally here.
    if "G_total_298K" not in df_conf.columns or "H_corr" not in df_conf.columns:
        # Load ORCA thermochemistry for each conformer
        df_work = df_conf.copy()
        _thermochem_cache: list[Optional[dict]] = []
        for _, row in df_work.iterrows():
            conf_id  = row["conformer"]
            freq_out = core.freq_out_file(mol_dir, conf_id)
            tc = thermo.rc_parse_thermochem(freq_out, T=core.T_STD)
            _thermochem_cache.append(tc if tc.get("ok") else None)
        df_work["_thermochem"] = _thermochem_cache
        df_work = compute_G_total(df_work)
        df_work = compute_boltzmann_multiT(df_work)
    else:
        df_work = df_conf.copy()

    rows: list[dict] = []

    for _, row in df_work.iterrows():
        conf_id  = row["conformer"]
        gv       = gv_results.get(conf_id, {})
        gv_ok    = gv.get("ok", False)

        e_sp = row.get("E_hartree")

        # ── ORCA RRHO ──────────────────────────────────────────────────────
        g_corr_orca = row.get("G_corr_298K")     # Eh
        h_corr_orca = row.get("H_corr")           # Eh
        s_orca      = row.get("S_total_EhK")      # Eh/K
        g_total_orca = row.get("G_total_298K")    # Eh
        dg_orca      = row.get("dG_298K_kcal")    # kcal/mol
        boltz_orca   = row.get("boltz_298K")

        # ── GoodVibes mRRHO ────────────────────────────────────────────────
        g_gv_abs   = gv.get("G_GV")              # absolute Eh
        g_corr_gv  = gv.get("G_corr_GV")         # Eh (may be None)
        s_gv       = gv.get("S_GV")              # Eh/K
        zpe_gv     = gv.get("ZPE_GV")            # Eh
        e_elec_gv  = gv.get("E_elec_GV")         # Eh

        # GV composite G = E_SP(TZVPD) + G_corr_GV
        # If GoodVibes does not report E_elec separately, use G_GV directly
        # as a proxy (valid for relative differences between conformers).
        g_total_gv: Optional[float] = None
        if g_corr_gv is not None and e_sp is not None:
            g_total_gv = e_sp + g_corr_gv          # correct composite cycle
        elif g_gv_abs is not None and e_elec_gv is not None and e_sp is not None:
            # Rebuild G_corr from the absolute value
            g_corr_gv  = g_gv_abs - e_elec_gv
            g_total_gv = e_sp + g_corr_gv
        elif g_gv_abs is not None:
            # Last resort: use absolute GV G for the ΔG (loses the SP TZVPD)
            g_total_gv = g_gv_abs

        # ── Differences ────────────────────────────────────────────────────
        dg_corr_eh   = None
        dg_corr_kcal = None
        ds_ehk       = None

        if g_corr_gv is not None and g_corr_orca is not None:
            dg_corr_eh   = g_corr_gv - g_corr_orca
            dg_corr_kcal = dg_corr_eh * core.HARTREE_TO_KCAL
        if s_gv is not None and s_orca is not None:
            ds_ehk = s_gv - s_orca

        rows.append({
            "conformer":        conf_id,
            "E_SP_hartree":     e_sp,
            # ORCA
            "G_corr_ORCA_Eh":   g_corr_orca,
            "H_corr_ORCA_Eh":   h_corr_orca,
            "S_ORCA_EhK":       s_orca,
            "G_total_ORCA_Eh":  g_total_orca,
            "dG_ORCA_kcal":     dg_orca,
            "boltz_ORCA_298K":  boltz_orca,
            # GoodVibes
            "G_GV_abs_Eh":      g_gv_abs,
            "G_corr_GV_Eh":     g_corr_gv,
            "S_GV_EhK":         s_gv,
            "ZPE_GV_Eh":        zpe_gv,
            "G_total_GV_Eh":    g_total_gv,
            # (dG_GV_kcal and boltz_GV_298K are computed below, once all g_total are known)
            "gv_ok":            gv_ok,
            "gv_warning":       gv.get("warning", ""),
            # Partial differences (those that do not depend on the ensemble minimum)
            "dG_corr_Eh":       dg_corr_eh,
            "dG_corr_kcal":     dg_corr_kcal,
            "dS_EhK":           ds_ehk,
        })

    df_gv = core.pd.DataFrame(rows)

    if df_gv.empty:
        return df_gv

    # ── Relative ΔG and Boltzmann for GV (needs the ensemble minimum) ──────
    valid_gv = df_gv["G_total_GV_Eh"].notna() & df_gv["gv_ok"]

    if valid_gv.any():
        g_min_gv = df_gv.loc[valid_gv, "G_total_GV_Eh"].min()
        df_gv["dG_GV_kcal"] = core.np.nan
        df_gv.loc[valid_gv, "dG_GV_kcal"] = (
            (df_gv.loc[valid_gv, "G_total_GV_Eh"] - g_min_gv) * core.HARTREE_TO_KCAL
        )

        # Boltzmann GV a 298 K
        dg_gv = df_gv.loc[valid_gv, "dG_GV_kcal"]
        raw   = core.np.exp(-dg_gv / (core.R_KCAL * core.T_STD))
        df_gv["boltz_GV_298K"] = core.np.nan
        df_gv.loc[valid_gv, "boltz_GV_298K"] = raw / raw.sum()
    else:
        df_gv["dG_GV_kcal"]    = core.np.nan
        df_gv["boltz_GV_298K"] = core.np.nan

    # ── relative ΔΔG and Δboltz ───────────────────────────────────────────
    df_gv["ddG_rel_kcal"] = df_gv["dG_GV_kcal"] - df_gv["dG_ORCA_kcal"]
    df_gv["d_boltz_298K"] = df_gv["boltz_GV_298K"] - df_gv["boltz_ORCA_298K"]

    # ── Rankings ──────────────────────────────────────────────────────────
    valid_orca = df_gv["G_total_ORCA_Eh"].notna()
    if valid_orca.any():
        df_gv.loc[valid_orca, "rank_ORCA"] = (
            df_gv.loc[valid_orca, "G_total_ORCA_Eh"]
            .rank(method="min").astype("Int64")
        )
    if valid_gv.any():
        df_gv.loc[valid_gv, "rank_GV"] = (
            df_gv.loc[valid_gv, "G_total_GV_Eh"]
            .rank(method="min").astype("Int64")
        )
    if "rank_ORCA" in df_gv.columns and "rank_GV" in df_gv.columns:
        df_gv["rank_change_GV"] = df_gv["rank_GV"] - df_gv["rank_ORCA"]

    return df_gv


def export_gv_appendix(df_gv: core.pd.DataFrame, mol_name: str, fmt: str):
    """
    Saves the GoodVibes appendix DataFrame in runs/<mol>/.
    Formats: "csv", "xlsx" or "both".
    If fmt includes xlsx, adds it as an extra sheet of the existing Excel if it
    already exists, or creates a dedicated goodvibes_appendix.xlsx file.
    """
    if df_gv.empty:
        return

    mol_dir   = config.RC_WORK_ROOT / mol_name
    base_name = f"{mol_name}_goodvibes_appendix"

    # Columns to export (in logical order)
    export_cols = [
        "conformer", "E_SP_hartree",
        "G_corr_ORCA_Eh", "G_corr_GV_Eh", "dG_corr_Eh", "dG_corr_kcal",
        "S_ORCA_EhK", "S_GV_EhK", "dS_EhK", "ZPE_GV_Eh",
        "G_total_ORCA_Eh", "G_total_GV_Eh",
        "dG_ORCA_kcal", "dG_GV_kcal", "ddG_rel_kcal",
        "boltz_ORCA_298K", "boltz_GV_298K", "d_boltz_298K",
        "rank_ORCA", "rank_GV", "rank_change_GV",
        "gv_ok", "gv_warning",
    ]
    export_cols = [c for c in export_cols if c in df_gv.columns]
    df_out = df_gv[export_cols].copy()

    if fmt in ("csv", "both"):
        csv_path = mol_dir / f"{base_name}.csv"
        df_out.to_csv(csv_path, index=False)
        print(f"  GoodVibes appendix CSV → {csv_path}")

    if fmt in ("xlsx", "both"):
        # Try to add a sheet to the existing Excel file
        xlsx_main = mol_dir / f"{mol_name}_results.xlsx"
        xlsx_gv   = mol_dir / f"{base_name}.xlsx"

        target = xlsx_main if xlsx_main.exists() else xlsx_gv
        mode   = "a" if xlsx_main.exists() else "w"
        kw     = {"if_sheet_exists": "replace"} if mode == "a" else {}

        try:
            with core.pd.ExcelWriter(target, engine="openpyxl", mode=mode, **kw) as writer:
                df_out.to_excel(writer, sheet_name="GoodVibes_mRRHO", index=False)
            print(f"  GoodVibes appendix XLSX → {target} (sheet: GoodVibes_mRRHO)")
        except Exception as exc:
            # If adding to the existing Excel fails, write a separate file
            warnings.warn(f"[GoodVibes export] Could not append to {target}: {exc}. "
                          f"Writing {xlsx_gv}.")
            with core.pd.ExcelWriter(xlsx_gv, engine="openpyxl") as writer:
                df_out.to_excel(writer, sheet_name="GoodVibes_mRRHO", index=False)
            print(f"  GoodVibes appendix XLSX → {xlsx_gv}")
