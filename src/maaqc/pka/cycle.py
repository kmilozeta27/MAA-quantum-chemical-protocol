"""maaqc.pka.cycle -- thermodynamic pKa cycle: per-molecule data collection,
micro/macro equilibria, compute_pka and the cycle printers."""
from __future__ import annotations

import warnings
from typing import Optional

from maaqc import config
from maaqc import core
from maaqc import orca_out
from maaqc import thermo
from maaqc.pka import calib as pka_calib


# ─────────────────────────────────────────────
#  PER-MOLECULE COLLECTOR  (lightweight version, no TDDFT
#  or CREST reranking -- only what's needed for
#  the pKa cycle)
# ─────────────────────────────────────────────

def collect_mol_data(mol_name: str, verbose: bool = False,
                      gcorr_source: str = "harmonic",
                      use_smd: bool = False) -> dict:
    """
    Collects the thermodynamic data of every conformer of a molecule.

    For each conformer with an aqueous SP:
      - E_sp_aq   : "aqueous" SP energy (Hartree). By default, CPCM(water)
                    from 04_sp/conf_NNN/sp.out. If use_smd=True, SMD(water)
                    from 04c_sp_smd/conf_NNN/sp_smd.out is used instead (silently
                    falls to NaN if that conformer has no SP_SMD
                    computed -- same as E_sp_gas with SP_GAS).
      - E_sp_gas  : SP energy without CPCM (Hartree, from 04b_sp_gas -- optional)
      - G_corr(T) : NumFreq Gibbs correction, re-evaluated at each T (Hartree)
      - G_total(T): E_sp_aq + G_corr(T)    Ho & Coote composite cycle

    Returns a dict with:
        mol_name        : str
        conformers      : list[dict]  -- per-conformer data
        df              : pd.DataFrame
        best_conf_298K  : str -- id of the conformer with the lowest G_total at 298.15 K
        G_boltz(T)      : dict {label: Boltzmann G in Hartree} -- effective ensemble
        ok              : bool
        warnings        : list[str]
        aq_source       : str -- "CPCM" or "SMD", depending on use_smd
    """
    mol_dir = config.PC_WORK_ROOT / mol_name
    warns: list[str] = []

    if not mol_dir.exists():
        return {"mol_name": mol_name, "ok": False,
                "warnings": [f"Directory not found: {mol_dir}"],
                "conformers": [], "df": core.pd.DataFrame()}

    sp_dirs = sorted((mol_dir / core.SUBDIR_SP).glob("conf_*")) \
              if (mol_dir / core.SUBDIR_SP).exists() else []

    if not sp_dirs:
        return {"mol_name": mol_name, "ok": False,
                "warnings": [f"No SP conformers in {mol_dir / core.SUBDIR_SP}"],
                "conformers": [], "df": core.pd.DataFrame()}

    aq_source = "SMD" if use_smd else "CPCM"
    rows: list[dict] = []
    n_missing_smd = 0

    for sp_dir in sp_dirs:
        conf_id = sp_dir.name

        # Aqueous SP -- CPCM (default) or SMD (if use_smd=True). The column
        # name stays E_sp_aq in both cases: the rest of the pipeline
        # (compute_pka, _state_G_total_direct, compute_tautomer_equilibrium)
        # does not need to know which of the two solvent models was used, only
        # that "E_sp_aq" is the aqueous energy in effect for this run.
        if use_smd:
            sp_aq_file = mol_dir / core.SUBDIR_SP_SMD / conf_id / "sp_smd.out"
            e_sp_aq    = orca_out.extract_sp_energy(sp_aq_file)
            if e_sp_aq is None:
                n_missing_smd += 1
        else:
            sp_aq_file  = sp_dir / "sp.out"
            e_sp_aq     = orca_out.extract_sp_energy(sp_aq_file)

        # Gas-phase SP (no CPCM) -- for the pKa cycle
        sp_gas_file = mol_dir / core.SUBDIR_SP_GAS / conf_id / "sp_gas.out"
        e_sp_gas    = orca_out.extract_sp_energy(sp_gas_file)

        # Thermal corrections -- read at T_STD, S_total rescaled.
        # gcorr_source="harmonic" → GoodVibes' T.S/G(T) columns (pure
        # RRHO, undamped); "goodvibes" → T.qh-S/qh-G(T) (quasi-harmonic
        # mRRHO). Both come from the same GoodVibes run
        # (see get_thermochem()/run_goodvibes()), so a GoodVibes
        # failure affects both sources equally.
        freq_file = core.freq_out_file(mol_dir, conf_id)
        tc = thermo.get_thermochem(freq_file, T=core.T_STD, source=gcorr_source,
                            gv_cutoff=config.GV_CUTOFF, gv_qs=config.GV_QS, gv_qh=config.GV_QH)
        if not tc["ok"] and tc.get("warning"):
            warns.append(f"[{mol_name}/{conf_id}] GoodVibes ({gcorr_source}): {tc['warning']}")

        # Charge/multiplicity/atom count -- for cross-validation between
        # states (see _validate_state_charges). First tried from the
        # aqueous SP (CPCM, always available as structural reference) and,
        # if that fails, from the same conformer's freq.out.
        cmn = orca_out.parse_charge_mult_natoms(sp_dir / "sp.out")
        if cmn["charge"] is None and cmn["n_atoms"] is None:
            cmn = orca_out.parse_charge_mult_natoms(freq_file)

        row: dict = {
            "conformer":   conf_id,
            "E_sp_aq":     e_sp_aq,
            "E_sp_gas":    e_sp_gas,
            "thermo_ok":   tc["ok"],
            "n_imag":      tc["n_imag"],
            "H_corr":      tc["H_corr"],
            "S_total_EhK": tc["S_total"],
            "ZPE":         tc["ZPE"],
            "charge":      cmn["charge"],
            "mult":        cmn["mult"],
            "n_atoms":     cmn["n_atoms"],
        }

        # Composite G_total at each temperature
        for T, lbl in zip(core.TEMPS_K, core.TEMP_LABELS):
            if e_sp_aq is not None and tc["ok"]:
                G_corr_T  = tc["H_corr"] - T * tc["S_total"]
                row[f"G_total_{lbl}"] = e_sp_aq + G_corr_T
            else:
                row[f"G_total_{lbl}"] = None

        rows.append(row)

        if verbose:
            gas_str = f"{e_sp_gas:.8f}" if e_sp_gas is not None else "—"
            aq_str  = f"{e_sp_aq:.8f}"  if e_sp_aq is not None  else "—"
            print(f"    {conf_id}: E_aq[{aq_source}]={aq_str}  E_gas={gas_str}  "
                  f"thermo={'✓' if tc['ok'] else '✗'}  n_imag={tc['n_imag']}")

    df = core.pd.DataFrame(rows)

    # Conformational Boltzmann weights at each T
    G_boltz: dict[str, Optional[float]] = {}
    for T, lbl in zip(core.TEMPS_K, core.TEMP_LABELS):
        col = f"G_total_{lbl}"
        valid = df[col].notna() & df["thermo_ok"]
        if valid.any():
            G_vals = df.loc[valid, col].values.astype(float)
            G_min  = G_vals.min()
            dG     = G_vals - G_min                           # in Hartree
            dG_kcal= dG * core.HARTREE_TO_KCAL
            weights = core.np.exp(-dG_kcal / (core.R_KCAL * T))
            weights /= weights.sum()
            df.loc[valid, f"boltz_{lbl}"] = weights
            df.loc[valid, f"dG_{lbl}_kcal"] = dG_kcal

            # Ensemble G_Boltzmann (effective free energy):
            # -RT·ln(Σ exp(-G_i/RT)) = G_min - RT·ln(Σ exp(-ΔG_i/RT))
            ln_Z   = core.np.log(core.np.sum(core.np.exp(-dG_kcal / (core.R_KCAL * T))))
            G_boltz[lbl] = G_min - (core.R_KCAL * T * ln_Z) / core.HARTREE_TO_KCAL
        else:
            G_boltz[lbl] = None
            if not df["thermo_ok"].any():
                warns.append(
                    f"[{mol_name}] No valid thermal corrections. "
                    f"Conformational Boltzmann distribution not available."
                )

    # Representative conformer (minimum G_total at 298.15 K)
    col_298 = "G_total_298K"
    best_conf = None
    if col_298 in df.columns:
        valid = df[col_298].notna() & df["thermo_ok"]
        if valid.any():
            best_conf = df.loc[df.loc[valid, col_298].idxmin(), "conformer"]

    # Warning about imaginary frequencies
    n_imag_any = (df["n_imag"] > 0).sum()
    if n_imag_any > 0:
        warns.append(
            f"[{mol_name}] {n_imag_any} conformer(s) with imaginary frequencies. "
            f"Check geometries before using them in the pKa cycle."
        )

    # Warning if gas-phase SP is missing
    n_missing_gas = df["E_sp_gas"].isna().sum()
    if n_missing_gas > 0:
        warns.append(
            f"[{mol_name}] {n_missing_gas}/{len(df)} conformers without gas-phase SP "
            f"(expected at runs/{mol_name}/{core.SUBDIR_SP_GAS}/conf_NNN/sp_gas.out). "
            f"The pKa cycle requires the gas-phase SP of the representative conformer."
        )

    # Warning if SMD SP is missing (only relevant when use_smd=True — in
    # that case E_sp_aq itself comes from SUBDIR_SP_SMD, so a missing file
    # here means the conformer has NO aqueous energy at all, not just a
    # secondary/optional one like E_sp_gas).
    if use_smd and n_missing_smd > 0:
        warns.append(
            f"[{mol_name}] {n_missing_smd}/{len(df)} conformers without SMD SP "
            f"(expected at runs/{mol_name}/{core.SUBDIR_SP_SMD}/conf_NNN/sp_smd.out). "
            f"Run the pipeline with --spsmd for this molecule, or use --no-spsmd "
            f"in `pka` to use CPCM. Those conformers will have E_sp_aq=NaN and be "
            f"excluded from the Boltzmann ensemble and from best_conf."
        )

    # ── Charge / multiplicity / atom count at the state level ────────────────
    # Every conformer of the same state must share charge, mult.
    # and atom count (they are the same chemical system, only
    # different geometries). If not, something is wrong in runs/<mol_name>/ (e.g.
    # conformers of two protonation states mixed in the same
    # folder) and NO single value can be trusted for
    # cross-validation against neighboring states (_validate_state_charges).
    charges_seen  = sorted(set(df["charge"].dropna().astype(int)))
    mults_seen    = sorted(set(df["mult"].dropna().astype(int)))
    natoms_seen   = sorted(set(df["n_atoms"].dropna().astype(int)))

    state_charge  = charges_seen[0] if len(charges_seen) == 1 else None
    state_mult    = mults_seen[0]   if len(mults_seen)   == 1 else None
    state_n_atoms = natoms_seen[0]  if len(natoms_seen)  == 1 else None

    if len(charges_seen) > 1:
        warns.append(
            f"[{mol_name}] Inconsistent charge across conformers: "
            f"{charges_seen}. Cannot validate against neighboring states; "
            f"check runs/{mol_name}/{core.SUBDIR_SP}/conf_*/sp.out."
        )
    if len(natoms_seen) > 1:
        warns.append(
            f"[{mol_name}] Inconsistent atom count across conformers: "
            f"{natoms_seen}. Cannot validate against neighboring states; "
            f"check runs/{mol_name}/{core.SUBDIR_SP}/conf_*/sp.out."
        )
    if not charges_seen or not natoms_seen:
        warns.append(
            f"[{mol_name}] Could not determine charge and/or atom count "
            f"from any .out file. Cross-validation of charge/atom count "
            f"against neighboring states will be disabled for this "
            f"state (only an informational warning will be issued, not "
            f"an error)."
        )

    return {
        "mol_name":     mol_name,
        "conformers":   rows,
        "df":           df,
        "best_conf":    best_conf,
        "G_boltz":      G_boltz,      # Hartree, effective ensemble per T
        "charge":       state_charge,
        "mult":         state_mult,
        "n_atoms":      state_n_atoms,
        "ok":           len(rows) > 0,
        "warnings":     warns,
        "gcorr_source": gcorr_source,
        "aq_source":    aq_source,    # "CPCM" or "SMD" -- where E_sp_aq came from
        "use_smd":      use_smd,
    }


# ─────────────────────────────────────────────
#  REPRESENTATIVE FREE ENERGY OF A STATE (direct method)
# ─────────────────────────────────────────────

def _state_G_total_direct(data: dict, T: float = core.T_STD,
                           gcorr_source: str = "harmonic",
                           use_ensemble: bool = False) -> dict:
    """
    G_total_CPCM of the state, for the direct method. Works with two
    kinds of input:

      1. A "normal" dict out of collect_mol_data(): by default
         (use_ensemble=False) the representative conformer's freq.out
         (best_conf) is reread and G_corr recomputed at T (E_SP_aq(best_conf) + G_corr).

         If use_ensemble=True, data["G_boltz"][T_label] is used instead
         -- the G_Boltzmann of the FULL conformational ENSEMBLE, already computed
         by collect_mol_data() (line ~1005-1008) -- avoiding discarding the
         population of non-minimum conformers. If there is no
         valid G_boltz entry for the requested T, it automatically falls back to
         the best_conf behavior and records it in 'warn' (it does not fail
         silently).

      2. A "macrostate" dict (data["is_macrostate"] = True), built by
         compute_tautomer_equilibrium(): it already carries a precomputed G_total_direct_Eh
         (Boltzmann combination between neutral and zwitterion) and is used as-is,
         without touching files again. use_ensemble does not apply here (the
         macrostate is, by construction, already a Boltzmann combination).

    Returns a dict: G_total_Eh, conf, theory_sp, theory_freq, ok, warn (str|None).
    """
    if data.get("is_macrostate"):
        return {
            "G_total_Eh":  data["G_total_direct_Eh"],
            "conf":        data.get("conf_label", "macrostate"),
            "theory_sp":   data.get("theory_label"),
            "theory_freq": data.get("theory_label"),
            "ok":          True,
            "warn":        None,
        }

    mol  = data["mol_name"]
    conf = data.get("best_conf")
    if conf is None:
        return {"ok": False, "warn": f"No representative conformer for {mol}."}

    use_smd = data.get("use_smd", False)
    freq_file = core.freq_out_file(config.PC_WORK_ROOT / mol, conf)
    if use_smd:
        theory_sp = orca_out.parse_theory_level(config.PC_WORK_ROOT / mol / core.SUBDIR_SP_SMD / conf / "sp_smd.out")
    else:
        theory_sp = orca_out.parse_theory_level(config.PC_WORK_ROOT / mol / core.SUBDIR_SP / conf / "sp.out")
    theory_freq = orca_out.parse_theory_level(freq_file)

    warn_fallback = None
    if use_ensemble:
        T_label = next(
            (lbl for T_i, lbl in zip(core.TEMPS_K, core.TEMP_LABELS) if core.np.isclose(T_i, T, atol=1e-3)),
            None,
        )
        G_ens = data.get("G_boltz", {}).get(T_label) if T_label is not None else None
        if G_ens is not None:
            return {
                "G_total_Eh":  G_ens,
                "conf":        f"ensemble Boltzmann ({conf}=best_conf)",
                "theory_sp":   theory_sp,
                "theory_freq": theory_freq,
                "ok":          True,
                "warn":        None,
            }
        warn_fallback = (
            f"use_ensemble=True but no valid G_boltz at T={T:.2f} K "
            f"for {mol} (T_label={T_label!r}); using the representative "
            f"conformer (best_conf={conf}) instead."
        )

    df = data["df"]
    row = df[df["conformer"] == conf].iloc[0]
    E_aq = row["E_sp_aq"]
    if E_aq is None or core.pd.isna(E_aq):
        return {"ok": False, "warn": f"No aqueous SP for {mol}/{conf}."}

    tc = thermo.get_thermochem(freq_file, T=T, source=gcorr_source,
                        gv_cutoff=config.GV_CUTOFF, gv_qs=config.GV_QS, gv_qh=config.GV_QH)
    G_corr = tc["G_corr"] if tc["ok"] else None
    warn = None
    if not tc["ok"]:
        extra = f" ({tc['warning']})" if tc.get("warning") else ""
        warn = f"G_corr ({gcorr_source}) not available for {mol}/{conf}. Using G≈E_SP instead (no ZPE/entropy).{extra}"

    if warn_fallback:
        warn = f"{warn_fallback} {warn}" if warn else warn_fallback

    G_total = E_aq + (G_corr if G_corr is not None else 0.0)

    return {
        "G_total_Eh":  G_total,
        "conf":        conf,
        "theory_sp":   theory_sp,
        "theory_freq": theory_freq,
        "ok":          True,
        "warn":        warn,
    }


# ─────────────────────────────────────────────
#  TAUTOMER EQUILIBRIUM  (neutral ⇌ zwitterion, no H⁺)
# ─────────────────────────────────────────────

def compute_tautomer_equilibrium(
    data_R: dict,
    data_D: dict,
    T: float = core.T_STD,
    verbose: bool = False,
    gcorr_source: str = "harmonic",
) -> dict:
    """
    Compares the neutral (R) and the zwitterion (D) as TAUTOMERS: same q=0,
    same atom count (only an internal H moves, e.g. from COOH to
    N). Unlike the pKa cycle, this does NOT involve bulk H⁺ -- it is a
    direct comparison of G_total_CPCM between representative conformers.

      ΔG_taut = G_total(D) − G_total(R)     [kcal/mol]
      K_taut  = [D]/[R] = exp(−ΔG_taut / RT)
      f_R     = 1 / (1 + K_taut)
      f_D     = K_taut / (1 + K_taut)

    Also builds the combined "neutral macrostate" (R+D) via Boltzmann,
    used as the base/acid in compute_pka() for the steps with the cation
    and with the anion:

      G_macro = G_min − RT·ln( Σ exp(−(G_i − G_min)/RT) )   i ∈ {R, D}

    Note: f_R and f_D are independent of pH (it is an intramolecular equilibrium),
    so they are computed once here and reused throughout the distribution.
    """
    mol_R = data_R["mol_name"]
    mol_D = data_D["mol_name"]
    warns: list[str] = []
    result: dict = {
        "mol_R": mol_R, "mol_D": mol_D, "T": T, "ok": False, "warnings": warns,
        "conf_R": None, "conf_D": None, "G_R_Eh": None, "G_D_Eh": None,
        "dG_taut_kcal": None, "K_taut": None, "f_R": None, "f_D": None,
        "G_macro_Eh": None, "theory_R": None, "theory_D": None,
    }

    def _warn(msg: str):
        warns.append(msg)
        warnings.warn(f"[tautomer {mol_R}⇌{mol_D}] {msg}")

    # ── Validation of charge / atom count between R and D ──────────────────────
    # R and D are tautomers: same q, same atom count (only an internal
    # H moves). If they differ, they are not tautomers of the same acid-base pair and
    # the "equilibrium" that would be computed would have no physical meaning.
    charge_msgs = orca_out._validate_state_charges(
        data_R, data_D, dq_expected=0, dn_expected=0,
        label_a=mol_R, label_b=mol_D,
    )
    for m in charge_msgs:
        _warn(m)
    if any(m.startswith("❌") for m in charge_msgs):
        _warn(
            f"Aborting tautomer equilibrium ({mol_R}⇌{mol_D}) due to "
            f"charge/atom-count inconsistency."
        )
        return result

    if data_R.get("use_smd", False) != data_D.get("use_smd", False):
        _warn(
            f"INCONSISTENT SOLVATION MODEL between tautomers: "
            f"{mol_R} uses aqueous SP from {data_R.get('aq_source', 'CPCM')}, "
            f"{mol_D} uses {data_D.get('aq_source', 'CPCM')}. Both tautomers "
            f"must use the same solvent model (both --spsmd or neither)."
        )

    gR = _state_G_total_direct(data_R, T=T, gcorr_source=gcorr_source)
    gD = _state_G_total_direct(data_D, T=T, gcorr_source=gcorr_source)

    if not gR.get("ok"):
        _warn(gR.get("warn") or f"Could not obtain G_total for {mol_R}.")
        return result
    if not gD.get("ok"):
        _warn(gD.get("warn") or f"Could not obtain G_total for {mol_D}.")
        return result
    if gR.get("warn"):
        warns.append(gR["warn"])
    if gD.get("warn"):
        warns.append(gD["warn"])

    if gR["theory_sp"] and gD["theory_sp"] and gR["theory_sp"] != gD["theory_sp"]:
        _warn(
            f"INCONSISTENT THEORY LEVEL in the aqueous SP between "
            f"{mol_R} ('{gR['theory_sp']}') and {mol_D} ('{gD['theory_sp']}'). "
            f"The tautomer comparison is not valid if basis set/functional/solvent model differ."
        )

    G_R = gR["G_total_Eh"]
    G_D = gD["G_total_Eh"]
    result["conf_R"], result["conf_D"] = gR["conf"], gD["conf"]
    result["G_R_Eh"], result["G_D_Eh"] = G_R, G_D
    result["theory_R"], result["theory_D"] = gR["theory_sp"], gD["theory_sp"]

    dG_taut_kcal = (G_D - G_R) * core.HARTREE_TO_KCAL
    K_taut = core.np.exp(-dG_taut_kcal / (core.R_KCAL * T))
    f_R = 1.0 / (1.0 + K_taut)
    f_D = K_taut / (1.0 + K_taut)

    # Combined macrostate (Boltzmann of two "conformers" R and D)
    G_min = min(G_R, G_D)
    dG_R_kcal = (G_R - G_min) * core.HARTREE_TO_KCAL
    dG_D_kcal = (G_D - G_min) * core.HARTREE_TO_KCAL
    lnZ = core.np.log(core.np.exp(-dG_R_kcal / (core.R_KCAL * T)) + core.np.exp(-dG_D_kcal / (core.R_KCAL * T)))
    G_macro = G_min - (core.R_KCAL * T * lnZ) / core.HARTREE_TO_KCAL

    result.update({
        "dG_taut_kcal": dG_taut_kcal, "K_taut": K_taut,
        "f_R": f_R, "f_D": f_D, "G_macro_Eh": G_macro, "ok": True,
        "aq_source": data_R.get("aq_source", "CPCM"),
    })

    if verbose:
        _print_tautomer_cycle(result)

    return result


def _boltzmann_macro_G(G_eh: list[float], g: Optional[list[float]] = None,
                       T: float = core.T_STD) -> tuple[float, list[float]]:
    """
    G_macro = −RT·ln Σᵢ gᵢ·exp(−Gᵢ/RT) (in Eh) and the fractions
    fᵢ = gᵢ·exp(−Gᵢ/RT)/Z. gᵢ is the microstate's degeneracy (number of
    symmetry-equivalent microstates, e.g. 2 for IDA/amidines;
    ±RT·ln2 = 0.41 kcal/mol ↔ 0.30 pKa units). Numerically stable
    (G_min is subtracted).
    """
    g_arr = core.np.ones(len(G_eh)) if g is None else core.np.asarray(g, dtype=float)
    G = core.np.asarray(G_eh, dtype=float)
    if len(g_arr) != len(G) or core.np.any(g_arr <= 0):
        raise ValueError("degeneracies: same length as G and all > 0")
    G_min = float(G.min())
    w = g_arr * core.np.exp(-(G - G_min) * core.HARTREE_TO_KCAL / (core.R_KCAL * T))
    Z = float(w.sum())
    G_macro = G_min - (core.R_KCAL * T * core.np.log(Z)) / core.HARTREE_TO_KCAL
    return float(G_macro), (w / Z).tolist()


def compute_micro_equilibrium(
    micro: list[dict],
    degeneracy: Optional[dict] = None,
    T: float = core.T_STD,
    gcorr_source: str = "harmonic",
) -> dict:
    """
    Macrostate of a single charge with N microstates (generalizes the
    R/D pair from compute_tautomer_equilibrium, which is kept unchanged).

    micro      : list of state dicts (collect_mol_data() or macrostates with
                 is_macrostate=True); all with the same q and atom count.
    degeneracy : {mol_name: g} (default 1). Enters as g·exp(−G/RT).

    Returns a dict: ok, labels, G_Eh (per microstate), g, fractions
    ({mol_name: f}), G_macro_Eh, theory, aq_source, warnings. ok=False (with
    warnings) if G is missing for some microstate or there is a charge,
    atom-count, or solvation-model inconsistency; it does NOT fall back silently.
    """
    degeneracy = degeneracy or {}
    labels = [d["mol_name"] for d in micro]
    warns: list[str] = []
    out: dict = {"ok": False, "labels": labels, "T": T, "warnings": warns,
                 "G_Eh": None, "g": None, "fractions": None, "G_macro_Eh": None,
                 "theory": None, "aq_source": micro[0].get("aq_source", "CPCM") if micro else None}
    if len(micro) < 1:
        warns.append("compute_micro_equilibrium: empty list of microstates.")
        return out
    for d in micro[1:]:
        msgs = orca_out._validate_state_charges(micro[0], d, dq_expected=0, dn_expected=0,
                                       label_a=labels[0], label_b=d["mol_name"])
        warns.extend(msgs)
        if any(m.startswith("❌") for m in msgs):
            return out
        if d.get("use_smd", False) != micro[0].get("use_smd", False):
            warns.append(f"INCONSISTENT SOLVATION MODEL between {labels[0]} and {d['mol_name']}.")
            return out
    Gs, theories = [], []
    for d in micro:
        gi = _state_G_total_direct(d, T=T, gcorr_source=gcorr_source)
        if not gi.get("ok"):
            warns.append(gi.get("warn") or f"No G_total for {d['mol_name']}.")
            return out
        if gi.get("warn"):
            warns.append(gi["warn"])
        Gs.append(gi["G_total_Eh"])
        theories.append(gi["theory_sp"])
    th = {t for t in theories if t}
    if len(th) > 1:
        warns.append(f"INCONSISTENT THEORY LEVEL between microstates: {sorted(th)}")
    g = [float(degeneracy.get(lbl, 1.0)) for lbl in labels]
    G_macro, f = _boltzmann_macro_G(Gs, g, T=T)
    out.update({"ok": True, "G_Eh": Gs, "g": g,
                "fractions": dict(zip(labels, f)), "G_macro_Eh": G_macro,
                "theory": next(iter(th), None)})
    return out


def _print_tautomer_cycle(r: dict):
    """Prints the neutral⇌zwitterion tautomer equilibrium."""
    sep = "─" * 66
    print(f"\n  {sep}")
    print(f"  TAUTOMER EQUILIBRIUM (no H⁺) — {r['mol_R']} ⇌ {r['mol_D']}")
    print(f"  T = {r['T']:.2f} K")
    print(f"  {sep}")
    print(f"  Conf. R (neutral)     : {r['conf_R']}")
    print(f"  Conf. D (zwitterion)  : {r['conf_D']}")
    print(f"  SP level (R) : {r['theory_R'] or '—'}")
    print(f"  SP level (D) : {r['theory_D'] or '—'}")
    print()
    aq_src_taut = r.get("aq_source", "CPCM")
    print(f"  {'G_total_' + aq_src_taut + '(R)  [Eh]':<40} {r['G_R_Eh']:>14.8f}")
    print(f"  {'G_total_' + aq_src_taut + '(D)  [Eh]':<40} {r['G_D_Eh']:>14.8f}")
    print(f"  {'─'*40}  {'─'*14}")
    print(f"  {'ΔG_taut = G(D) − G(R)  [kcal/mol]':<40} {r['dG_taut_kcal']:>+14.3f}")
    print(f"  {'K_taut = [D]/[R]':<40} {r['K_taut']:>14.4g}")
    print()
    print(f"  f(R, neutral)     = {r['f_R']*100:6.2f} %")
    print(f"  f(D, zwitterion)  = {r['f_D']*100:6.2f} %")
    dominant = "R (neutral)" if r["f_R"] >= r["f_D"] else "D (zwitterion)"
    print(f"  Dominant tautomer: {dominant}")
    print(f"\n  Neutral macrostate G (Boltzmann R+D) = {r['G_macro_Eh']:.8f} Eh")
    print("  (this combined value is what enters the pKa cycle as the")
    print("   'neutral/zwitterion' state versus the cation and the anion)")
    if r["warnings"]:
        print("\n  Warnings:")
        for w in r["warnings"]:
            print(f"    ⚠  {w}")
    print(f"  {sep}\n")


# ─────────────────────────────────────────────
#  pKa THERMODYNAMIC CYCLE
# ─────────────────────────────────────────────

def compute_pka(
    data_acid: dict,
    data_base: dict,
    T: float = core.T_STD,
    verbose: bool = False,
    method: str = "auto",
    gcorr_source: str = "harmonic",
    use_ensemble: bool = True,
) -> dict:
    """
    Computes the pKa of AH → A⁻ + H⁺.

    use_ensemble=True (default): both states are treated the same, with the
    conformational ensemble's Boltzmann G (data["G_boltz"][T]) instead of just
    best_conf -- the same as the macrostate steps (pKa₀/pKa₁) already did.
    This way the same species (e.g. B) does not enter pKa₁ as an ensemble and
    pKa₂ as a single conformer. In that mode the cycle is solved via the
    exact algebraic reduction (see the note in compute_pka_montecarlo), so it
    does not use per-conformer gas-phase SP. use_ensemble=False restores the
    previous behavior (best_conf, with an explicit Born cycle if gas-phase
    SP is available).

    Two methods available:

    1. "born"   -- Full Born cycle (Ho & Coote 2010). Requires a gas-phase
                  SP (04b_sp_gas) in addition to the aqueous SP (CPCM):
                    ΔG_solv(X) = E_SP(CPCM) − E_SP(gas) + δG_conc
                    ΔG_aq = ΔG_gas + ΔG_solv(A⁻) + ΔG_solv(H⁺) + δG_conc(H⁺)
                            − ΔG_solv(AH)
                  Uses G(H⁺,aq) = G(H⁺,gas) + δG_conc + ΔG_solv(H⁺)
                  = −6.28 + 1.894 − 265.9 = −270.286 kcal/mol (Tissandier
                  1998 + Kelly 2006; the H⁺'s δG_conc is added ONCE for
                  Δn = +1).

    2. "direct" -- CPCM-only direct method. Does not require a gas-phase SP; uses
                  the already-computed CPCM G_total directly (E_SP_CPCM + G_corr)
                  and the SAME G(H⁺,aq) as "born"
                  (G_HPLUS_AQ_DIRECT = G_HPLUS_AQ_BORN = −270.286 kcal/mol):
                    ΔG_aq = G_total_CPCM(A⁻) − G_total_CPCM(AH) + G(H⁺, aq)
                  With this script's definitions, "born" and "direct"
                  reduce algebraically to this same expression (the E_gas
                  terms cancel), so they share the constant. The
                  previous "direct" value (−264.61, Pliego & Riveros 2002)
                  omitted G(H⁺,gas) and δG_conc and shifted the pKa by ≈ +4.2.

    method="auto" (default): uses "born" if gas-phase SP is available for
    both representative conformers; otherwise it automatically falls back to "direct"
    and records this in result["method"] / result["warnings"].

    Uses each state's representative conformer (minimum G_total at 298 K).
    Returns a dict with every contribution to the cycle and the final pKa.
    """
    mol_acid = data_acid["mol_name"]
    mol_base = data_base["mol_name"]
    warns: list[str] = []
    result: dict = {
        "mol_acid": mol_acid, "mol_base": mol_base,
        "q_acid": data_acid.get("charge"), "q_base": data_base.get("charge"),
        "T": T, "pKa": None, "ok": False, "warnings": warns,
        "method": None,
        # contributions (Born cycle)
        "dG_gas_kcal": None, "dG_solv_acid_kcal": None,
        "dG_solv_base_kcal": None, "dG_solv_hplus_kcal": core.DG_SOLV_HPLUS,
        "dG_aq_kcal": None,
        # contributions (direct method)
        "G_total_acid_Eh": None, "G_total_base_Eh": None,
        "G_hplus_aq_kcal": None,
        # intermediate data
        "conf_acid": None, "conf_base": None,
        "G_gas_acid_Eh": None, "G_gas_base_Eh": None,
        "E_sp_aq_acid_Eh": None, "E_sp_aq_base_Eh": None,
        "E_sp_gas_acid_Eh": None, "E_sp_gas_base_Eh": None,
        "G_corr_acid_Eh": None, "G_corr_base_Eh": None,
        "theory_sp_acid": None, "theory_sp_base": None,
        "theory_freq_acid": None, "theory_freq_base": None,
    }

    def _warn(msg: str):
        warns.append(msg)
        # The macrostate's informational warnings repeat on every call
        # (calibration, Monte Carlo, T scan): emit only the first time.
        if msg.startswith(("method='born' with a combined",
                           "method='auto' resolved to 'born'",
                           "method='direct' explicitly requested for the combined")):
            if msg[:40] in pka_calib._WARNED_ONCE:
                return
            pka_calib._WARNED_ONCE.add(msg[:40])
        warnings.warn(f"[pKa {mol_acid}→{mol_base}] {msg}")

    if method not in ("auto", "born", "direct"):
        raise ValueError(f"method must be 'auto', 'born', or 'direct', not {method!r}")

    # ── Validation of charge / atom count between acid and base ──────────────
    # A pKa models AH → A⁻ + H⁺: the base must ALWAYS have Δq=-1 and
    # ΔN_atoms=-1 relative to the acid. This check runs BEFORE any
    # calculation, to immediately catch a misaligned folder mapping
    # (e.g. --anion pointing to the wrong state, or a best_conf that does not
    # correspond to the expected geometry) instead of letting the script
    # compute a numerically valid but physically meaningless pKa.
    charge_msgs = orca_out._validate_state_charges(
        data_acid, data_base, dq_expected=-1, dn_expected=-1,
        label_a=mol_acid, label_b=mol_base,
    )
    for m in charge_msgs:
        _warn(m)
    if any(m.startswith("❌") for m in charge_msgs):
        _warn(
            f"Aborting pKa calculation ({mol_acid}→{mol_base}) due to "
            f"charge/atom-count inconsistency. Check the state mapping "
            f"before continuing."
        )
        return result

    # ── Simplified branch: one of the two sides is a combined macrostate ─
    # (neutral+zwitterion, built by compute_tautomer_equilibrium).
    #
    # method='born' CAN be solved here, and EXACTLY, without any
    # gas-phase SP for the mixture. The reason is the same algebraic identity
    # already documented above compute_pka_montecarlo() for the single-species
    # case: with this script's definitions,
    #
    #   G_gas(X)    = E_gas(X) + G_corr(X)
    #   ΔG_solv(X)  = E_aq(X) − E_gas(X) + δG_conc
    #
    # ALL the E_gas terms cancel when building the Born cycle's ΔG_aq,
    # and what remains is exactly the CPCM energy subtraction (identical
    # to the direct method's) plus the corresponding G(H⁺,aq) constant:
    #
    #   ΔG_aq(born)   = G_total_CPCM(base) − G_total_CPCM(acid) + G_HPLUS_AQ_BORN
    #   ΔG_aq(direct) = G_total_CPCM(base) − G_total_CPCM(acid) + G_HPLUS_AQ_DIRECT
    #
    # That cancellation extends unchanged to the combined macrostate: if the
    # mixture's "G_gas" is defined with the SAME mixing entropy (same
    # f_R/f_D weights) already used by G_macro_Eh in compute_tautomer_equilibrium, the
    # mixing-entropy term appears the same way in G_macro_aq and in
    # G_macro_gas and cancels exactly like G_corr does in the single-species
    # case. There is no need to even build that
    # G_macro_gas explicitly -- the final result is the same as above,
    # with G_total_CPCM(macro) = G_macro_Eh already computed by
    # compute_tautomer_equilibrium(). That is also why no gas-phase SP was
    # needed for the side that is NOT a macrostate: those terms also
    # cancel there.
    _is_macro = bool(data_acid.get("is_macrostate") or data_base.get("is_macrostate"))
    if _is_macro or use_ensemble:
        # Ensemble branch: macrostate and/or simple states with G_boltz.
        # use_ensemble=True: for the side that is NOT a macrostate (A or B), uses
        # the full conformational ensemble's Boltzmann G instead of just
        # best_conf -- see review note #3. For the side that IS a
        # macrostate, _state_G_total_direct ignores use_ensemble (it already goes
        # through the is_macrostate branch above).
        use_smd_acid = data_acid.get("use_smd", False)
        use_smd_base = data_base.get("use_smd", False)
        if use_smd_acid != use_smd_base:
            _warn(
                f"INCONSISTENT SOLVATION MODEL between states: "
                f"{mol_acid} uses aqueous SP from "
                f"{data_acid.get('aq_source', 'CPCM')}, {mol_base} uses "
                f"{data_base.get('aq_source', 'CPCM')}. Both --spsmd or "
                f"neither — the energy difference is not physically "
                f"meaningful otherwise."
            )

        g_acid = _state_G_total_direct(data_acid, T=T, gcorr_source=gcorr_source,
                                       use_ensemble=True)
        g_base = _state_G_total_direct(data_base, T=T, gcorr_source=gcorr_source,
                                       use_ensemble=True)

        result["conf_acid"] = g_acid.get("conf")
        result["conf_base"] = g_base.get("conf")
        result["is_macro_pair"] = _is_macro
        result["theory_sp_acid"] = g_acid.get("theory_sp")
        result["theory_sp_base"] = g_base.get("theory_sp")
        result["aq_source_acid"] = data_acid.get("aq_source", "CPCM")
        result["aq_source_base"] = data_base.get("aq_source", "CPCM")

        if not g_acid.get("ok"):
            _warn(g_acid.get("warn") or f"Could not obtain G_total for {mol_acid}.")
            return result
        if not g_base.get("ok"):
            _warn(g_base.get("warn") or f"Could not obtain G_total for {mol_base}.")
            return result
        if g_acid.get("warn"):
            warns.append(g_acid["warn"])
        if g_base.get("warn"):
            warns.append(g_base["warn"])

        if (g_acid["theory_sp"] and g_base["theory_sp"]
                and g_acid["theory_sp"] != g_base["theory_sp"]):
            _warn(
                f"INCONSISTENT THEORY LEVEL between {mol_acid} "
                f"('{g_acid['theory_sp']}') and {mol_base} ('{g_base['theory_sp']}')."
            )

        G_total_acid = g_acid["G_total_Eh"]
        G_total_base = g_base["G_total_Eh"]
        result["G_total_acid_Eh"] = G_total_acid
        result["G_total_base_Eh"] = G_total_base

        if method == "born":
            use_born_macro = True
        elif method == "direct":
            use_born_macro = False
        else:  # "auto"
            # Exact without a gas-phase SP, by the algebraic derivation
            # above: the Born cycle reduces to the same CPCM subtraction as
            # 'direct', only with the G_HPLUS_AQ_BORN constant instead of
            # G_HPLUS_AQ_DIRECT. There is no reason for 'auto' to degrade to
            # 'direct' here -- unlike the simple branch, where 'auto'
            # DOES depend on whether gas-phase SPs exist.
            use_born_macro = True

        if use_born_macro:
            result["G_hplus_aq_kcal"] = core.g_hplus_aq(T)
            result["method"] = "born"
            if not _is_macro:
                pass  # simple states with ensemble: no macrostate warnings
            elif method == "auto":
                _warn(
                    f"method='auto' resolved to 'born' for the combined "
                    f"neutral+zwitterion macrostate "
                    f"({mol_acid if data_acid.get('is_macrostate') else mol_base}): "
                    f"no gas-phase SP is needed here (see derivation note "
                    f"above), so 'born' is used exactly, same as it would be "
                    f"for a single species with gas-phase SPs available."
                )
            else:
                _warn(
                    f"method='born' with a combined neutral+zwitterion macrostate "
                    f"({mol_acid if data_acid.get('is_macrostate') else mol_base}): "
                    f"no gas-phase SP is used (or needed) for the mixture. ΔG_aq "
                    f"is obtained via the algebraic reduction of the Born cycle "
                    f"to G_total_CPCM(base) − G_total_CPCM(acid) + G_HPLUS_AQ_BORN "
                    f"— the same reduction that already applies to a single "
                    f"species in this script, since the E_gas terms cancel "
                    f"identically (see the derivation note above "
                    f"compute_pka_montecarlo())."
                )
        else:
            result["G_hplus_aq_kcal"] = core.g_hplus_aq(T)
            result["method"] = "direct"
            if method == "direct" and _is_macro:
                _warn(
                    f"method='direct' explicitly requested for the combined "
                    f"neutral+zwitterion macrostate "
                    f"({mol_acid if data_acid.get('is_macrostate') else mol_base})."
                )

        dG_aq_kcal = (
            (G_total_base - G_total_acid) * core.HARTREE_TO_KCAL
            + result["G_hplus_aq_kcal"]
        )
        result["dG_aq_kcal"] = dG_aq_kcal
        result["pKa"] = dG_aq_kcal / (core.R_KCAL * T * core.LN10)
        result["ok"] = True

        if verbose:
            if result["method"] == "born":
                _print_born_cycle_macrostate(result)
            else:
                _print_direct_cycle(result)

        return result

    # ── Get each state's representative conformer ──────────────────
    conf_acid = data_acid.get("best_conf")
    conf_base = data_base.get("best_conf")
    result["conf_acid"] = conf_acid
    result["conf_base"] = conf_base

    if conf_acid is None:
        _warn(f"No representative conformer for {mol_acid}.")
        return result
    if conf_base is None:
        _warn(f"No representative conformer for {mol_base}.")
        return result

    df_acid = data_acid["df"]
    df_base = data_base["df"]

    row_acid = df_acid[df_acid["conformer"] == conf_acid].iloc[0]
    row_base = df_base[df_base["conformer"] == conf_base].iloc[0]

    # ── Does either state use SMD instead of CPCM? ─────────────────
    use_smd_acid = data_acid.get("use_smd", False)
    use_smd_base = data_base.get("use_smd", False)
    aq_source_acid = data_acid.get("aq_source", "CPCM")
    aq_source_base = data_base.get("aq_source", "CPCM")

    if use_smd_acid != use_smd_base:
        _warn(
            f"INCONSISTENT SOLVATION MODEL between states: "
            f"{mol_acid} uses aqueous SP from {aq_source_acid}, "
            f"{mol_base} uses {aq_source_base}. Both states of a pKa pair "
            f"must use the same solvent model (both --spsmd or neither) — "
            f"the energy difference is not physically meaningful otherwise."
        )

    # ── Theory-level consistency check ────────────────────
    # Compares the ORCA keyword lines of the aqueous SP and of freq.out between
    # acid and base. A mismatch here (different basis, functional, or
    # solvent/grid model) invalidates subtracting ~1000+ Eh energies to get
    # a ~0.4 Eh difference, regardless of which G(H⁺)
    # convention is used afterward.
    sp_acid_file = (
        config.PC_WORK_ROOT / mol_acid / core.SUBDIR_SP_SMD / conf_acid / "sp_smd.out"
        if use_smd_acid else
        config.PC_WORK_ROOT / mol_acid / core.SUBDIR_SP / conf_acid / "sp.out"
    )
    sp_base_file = (
        config.PC_WORK_ROOT / mol_base / core.SUBDIR_SP_SMD / conf_base / "sp_smd.out"
        if use_smd_base else
        config.PC_WORK_ROOT / mol_base / core.SUBDIR_SP / conf_base / "sp.out"
    )
    freq_acid_lvl = orca_out.parse_theory_level(core.freq_out_file(config.PC_WORK_ROOT / mol_acid, conf_acid))
    freq_base_lvl = orca_out.parse_theory_level(core.freq_out_file(config.PC_WORK_ROOT / mol_base, conf_base))
    sp_acid_lvl   = orca_out.parse_theory_level(sp_acid_file)
    sp_base_lvl   = orca_out.parse_theory_level(sp_base_file)

    result["theory_sp_acid"]   = sp_acid_lvl
    result["theory_sp_base"]   = sp_base_lvl
    result["theory_freq_acid"] = freq_acid_lvl
    result["theory_freq_base"] = freq_base_lvl
    result["aq_source_acid"]   = aq_source_acid
    result["aq_source_base"]   = aq_source_base

    if sp_acid_lvl and sp_base_lvl and sp_acid_lvl != sp_base_lvl:
        _warn(
            f"INCONSISTENT THEORY LEVEL in the aqueous SP between "
            f"{mol_acid} ('{sp_acid_lvl}') and {mol_base} ('{sp_base_lvl}'). "
            f"The pKa cycle is NOT valid if the basis set/functional/solvent "
            f"model differ between states — check before reporting."
        )
    if freq_acid_lvl and freq_base_lvl and freq_acid_lvl != freq_base_lvl:
        _warn(
            f"INCONSISTENT THEORY LEVEL in NumFreq between "
            f"{mol_acid} ('{freq_acid_lvl}') and {mol_base} ('{freq_base_lvl}')."
        )

    # ── Aqueous SP energies (CPCM or SMD, depending on use_smd) ────────────────────
    E_aq_acid = row_acid["E_sp_aq"]
    E_aq_base = row_base["E_sp_aq"]
    result["E_sp_aq_acid_Eh"] = E_aq_acid
    result["E_sp_aq_base_Eh"] = E_aq_base

    if E_aq_acid is None or core.pd.isna(E_aq_acid):
        _warn(f"No aqueous SP ({aq_source_acid}) for {mol_acid}/{conf_acid}.")
        return result
    if E_aq_base is None or core.pd.isna(E_aq_base):
        _warn(f"No aqueous SP ({aq_source_base}) for {mol_base}/{conf_base}.")
        return result

    # ── Gas-phase SP energies (may be missing) ───────────────────────────────
    E_gas_acid = row_acid["E_sp_gas"]
    E_gas_base = row_base["E_sp_gas"]
    result["E_sp_gas_acid_Eh"] = E_gas_acid
    result["E_sp_gas_base_Eh"] = E_gas_base

    have_gas = not (
        E_gas_acid is None or core.pd.isna(E_gas_acid) or
        E_gas_base is None or core.pd.isna(E_gas_base)
    )

    # ── Decide method ──────────────────────────────────────────────────────
    if method == "born" and not have_gas:
        _warn(
            f"method='born' requested but gas-phase SPs are missing for "
            f"{mol_acid}/{conf_acid} and/or {mol_base}/{conf_base}. "
            f"Create runs/{mol_acid}/{core.SUBDIR_SP_GAS}/{conf_acid}/sp_gas.inp "
            f"and the equivalent for {mol_base} (same functional/basis, no CPCM)."
        )
        return result

    use_born = have_gas and method in ("auto", "born")

    if use_born and (use_smd_acid or use_smd_base):
        _warn(
            "method='born' with --spsmd: the Born-cycle constants "
            "(G_HPLUS_GAS, DG_SOLV_HPLUS, DG_CONC_CORR) were calibrated "
            "against CPCM(water) aqueous energies, not SMD(water). "
            "ΔG_solv(X) = E_SP(SMD) − E_SP(gas) + δG_conc mixes solvent "
            "models against a cycle closed for CPCM — treat this pKa as "
            "uncalibrated/exploratory. Consider method='direct' with "
            "--spsmd instead, which only compares SMD energies to each "
            "other and does not depend on the Born-cycle gas-phase constants."
        )

    if method == "auto" and not have_gas:
        _warn(
            f"No gas-phase SP for {mol_acid}/{conf_acid} and/or {mol_base}/{conf_base}. "
            f"Using the direct method ({aq_source_acid} only) instead: "
            f"ΔG_aq = G_total_{aq_source_base}(base) − G_total_{aq_source_acid}(acid) + G(H⁺,aq). "
            f"For the full Born cycle, create the gas-phase SPs in "
            f"{core.SUBDIR_SP_GAS}/conf_NNN/sp_gas.out."
        )

    # ── Thermal corrections G_corr at temperature T (needed in both methods) ─
    freq_acid = core.freq_out_file(config.PC_WORK_ROOT / mol_acid, conf_acid)
    freq_base = core.freq_out_file(config.PC_WORK_ROOT / mol_base, conf_base)
    tc_acid = thermo.get_thermochem(freq_acid, T=T, source=gcorr_source,
                             gv_cutoff=config.GV_CUTOFF, gv_qs=config.GV_QS, gv_qh=config.GV_QH)
    tc_base = thermo.get_thermochem(freq_base, T=T, source=gcorr_source,
                             gv_cutoff=config.GV_CUTOFF, gv_qs=config.GV_QS, gv_qh=config.GV_QH)

    G_corr_acid: Optional[float] = None
    G_corr_base: Optional[float] = None

    if tc_acid["ok"]:
        G_corr_acid = tc_acid["G_corr"]
    else:
        extra = f" ({tc_acid['warning']})" if tc_acid.get("warning") else ""
        _warn(
            f"G_corr ({gcorr_source}) not available for {mol_acid}/{conf_acid}. "
            f"Using G ≈ E_SP instead (no ZPE/entropy; pKa has higher uncertainty).{extra}"
        )
    if tc_base["ok"]:
        G_corr_base = tc_base["G_corr"]
    else:
        extra = f" ({tc_base['warning']})" if tc_base.get("warning") else ""
        _warn(
            f"G_corr ({gcorr_source}) not available for {mol_base}/{conf_base}. "
            f"Using G ≈ E_SP.{extra}"
        )

    result["G_corr_acid_Eh"] = G_corr_acid
    result["G_corr_base_Eh"] = G_corr_base

    if use_born:
        # ── Gas-phase G_total ───────────────────────────────────────────
        # G_gas(X) = E_SP_gas(X) + G_corr(X)
        # Ho & Coote approximation: G_corr from the CPCM calculation is valid in gas.
        G_gas_acid = E_gas_acid + (G_corr_acid if G_corr_acid is not None else 0.0)
        G_gas_base = E_gas_base + (G_corr_base if G_corr_base is not None else 0.0)
        result["G_gas_acid_Eh"] = G_gas_acid
        result["G_gas_base_Eh"] = G_gas_base

        # ── ΔG_gas ─────────────────────────────────────────────────────────
        # ΔG_gas = G(A⁻, gas) + G(H⁺, gas) − G(AH, gas)
        G_hp_gas = core.g_hplus_gas(T)
        dG_conc  = core.dg_conc_corr(T)
        result["G_hplus_gas_kcal"] = G_hp_gas
        result["dG_conc_kcal"]     = dG_conc
        dG_gas_kcal = (G_gas_base - G_gas_acid) * core.HARTREE_TO_KCAL + G_hp_gas
        result["dG_gas_kcal"] = dG_gas_kcal

        # ── ΔG_solv per species ───────────────────────────────────────────
        # ΔG_solv(X) = E_SP(aq_source) − E_SP(gas) + δG_conc
        # aq_source is CPCM unless use_smd=True for that state (see
        # the warning above: mixing SMD with the Born constants calibrated
        # for CPCM leaves the result as uncalibrated/exploratory).
        dG_solv_acid = (E_aq_acid - E_gas_acid) * core.HARTREE_TO_KCAL + dG_conc
        dG_solv_base = (E_aq_base - E_gas_base) * core.HARTREE_TO_KCAL + dG_conc
        result["dG_solv_acid_kcal"] = dG_solv_acid
        result["dG_solv_base_kcal"] = dG_solv_base

        # ── ΔG_aq (full Born cycle) ────────────────────────────────
        # ΔG_aq = ΔG_gas + ΔG_solv(A⁻) + ΔG_solv(H⁺) − ΔG_solv(AH)
        # + DG_CONC_CORR (once): Δn = +1, H⁺ enters from gas at 1 atm and
        # must move to 1 M. The δG_conc of A⁻ and AH is already in dG_solv_* and
        # cancels between them; the H⁺'s is not in DG_SOLV_HPLUS (1 M→1 M).
        dG_aq_kcal = (
            dG_gas_kcal
            + dG_solv_base
            + core.DG_SOLV_HPLUS
            + dG_conc
            - dG_solv_acid
        )
        result["dG_aq_kcal"] = dG_aq_kcal
        result["G_hplus_aq_kcal"] = G_hp_gas + dG_conc + core.DG_SOLV_HPLUS
        result["method"] = "born"

    else:
        # ── Direct method: aqueous energies only (CPCM or SMD) ────────────
        # G_total(X) = E_SP(aq_source) + G_corr(X)
        G_total_acid = E_aq_acid + (G_corr_acid if G_corr_acid is not None else 0.0)
        G_total_base = E_aq_base + (G_corr_base if G_corr_base is not None else 0.0)
        result["G_total_acid_Eh"] = G_total_acid
        result["G_total_base_Eh"] = G_total_base
        result["G_hplus_aq_kcal"] = core.g_hplus_aq(T)

        # ΔG_aq = G_total(A⁻) − G_total(AH) + G(H⁺, aq)   [aq_source: CPCM or SMD]
        dG_aq_kcal = (G_total_base - G_total_acid) * core.HARTREE_TO_KCAL + result["G_hplus_aq_kcal"]
        result["dG_aq_kcal"] = dG_aq_kcal
        result["method"] = "direct"

    # ── pKa ──────────────────────────────────────────────────────────────
    pKa = result["dG_aq_kcal"] / (core.R_KCAL * T * core.LN10)
    result["pKa"] = pKa
    result["ok"]  = True

    if verbose:
        if result["method"] == "born":
            _print_born_cycle(result)
        else:
            _print_direct_cycle(result)

    return result


def _print_born_cycle(r: dict):
    """Prints the detailed contributions of the Born cycle."""
    aq_acid_bc = r.get("aq_source_acid", "CPCM")
    aq_base_bc = r.get("aq_source_base", "CPCM")
    aq_label_bc = aq_acid_bc if aq_acid_bc == aq_base_bc else f"{aq_acid_bc}/{aq_base_bc}"
    sep = "─" * 66
    print(f"\n  {sep}")
    print(f"  BORN CYCLE — {r['mol_acid']} → {r['mol_base']} + H⁺")
    print(f"  T = {r['T']:.2f} K")
    print(f"  {sep}")
    print(f"  Conf. AH  : {r['conf_acid']}")
    print(f"  Conf. A⁻  : {r['conf_base']}")
    print(f"  SP level (AH)  : {r['theory_sp_acid'] or '—'}")
    print(f"  SP level (A⁻)  : {r['theory_sp_base'] or '—'}")
    if aq_label_bc != "CPCM":
        print(f"  Aqueous SP source: {aq_label_bc}  (Born-cycle constants "
              f"calibrated for CPCM — see warnings below)")
    print()
    print(f"  {'Term':<40} {'Value':>12}")
    print(f"  {'─'*40}  {'─'*12}")

    def fmt(v): return f"{v:+12.3f}" if v is not None else "       N/A"

    print(f"  {'G_gas(AH)  [Eh]':<40} {r['G_gas_acid_Eh']:>12.8f}")
    print(f"  {'G_gas(A⁻)  [Eh]':<40} {r['G_gas_base_Eh']:>12.8f}")
    print(f"  {'G(H⁺, gas)  [kcal/mol]':<40} {r.get('G_hplus_gas_kcal', core.G_HPLUS_GAS):>12.3f}")
    print()
    print(f"  {'ΔG_gas  [kcal/mol]':<40} {fmt(r['dG_gas_kcal'])}")
    print(f"  {'ΔG_solv(AH)  [kcal/mol]':<40} {fmt(r['dG_solv_acid_kcal'])}")
    print(f"  {'ΔG_solv(A⁻)  [kcal/mol]':<40} {fmt(r['dG_solv_base_kcal'])}")
    print(f"  {'ΔG_solv(H⁺) [Kelly 2006]  [kcal/mol]':<40} {core.DG_SOLV_HPLUS:>12.3f}")
    print(f"  {'δG_conc(H⁺) 1 atm→1 M (Δn=+1) [kcal/mol]':<40} {r.get('dG_conc_kcal', core.DG_CONC_CORR):>12.3f}")
    print(f"  {'─'*40}  {'─'*12}")
    print(f"  {'ΔG_aq  [kcal/mol]':<40} {fmt(r['dG_aq_kcal'])}")
    print(f"  {'ΔG_aq  [kJ/mol]':<40} {r['dG_aq_kcal']*4.184:>12.3f}" if r['dG_aq_kcal'] else "")
    print()
    pka_str = f"{r['pKa']:.2f}" if r['pKa'] is not None else "N/A"
    print(f"  pKa = ΔG_aq / (RT·ln10)  =  {pka_str}")
    print(f"  (typical uncertainty ±1–2 units; Born/{aq_label_bc}/TZVPD)")
    if r["warnings"]:
        print("\n  Warnings:")
        for w in r["warnings"]:
            print(f"    ⚠  {w}")
    print(f"  {sep}\n")


def _print_direct_cycle(r: dict):
    """Prints the direct method's contributions (aqueous energy only, no gas phase)."""
    aq_acid = r.get("aq_source_acid", "CPCM")
    aq_base = r.get("aq_source_base", "CPCM")
    aq_label = aq_acid if aq_acid == aq_base else f"{aq_acid}/{aq_base}"
    sep = "─" * 66
    print(f"\n  {sep}")
    print(f"  DIRECT METHOD ({aq_label} only) — {r['mol_acid']} → {r['mol_base']} + H⁺")
    print(f"  T = {r['T']:.2f} K")
    print(f"  {sep}")
    print(f"  Conf. AH  : {r['conf_acid']}")
    print(f"  Conf. A⁻  : {r['conf_base']}")
    print(f"  SP level (AH)  : {r['theory_sp_acid'] or '—'}")
    print(f"  SP level (A⁻)  : {r['theory_sp_base'] or '—'}")
    print()
    print(f"  {f'G_total_{aq_acid}(AH)  [Eh]':<40} {r['G_total_acid_Eh']:>12.8f}")
    print(f"  {f'G_total_{aq_base}(A⁻)  [Eh]':<40} {r['G_total_base_Eh']:>12.8f}")
    print(f"  {'G(H⁺, aq)  [kcal/mol]':<40} {r['G_hplus_aq_kcal']:>12.3f}"
          f"   [Pliego & Riveros 2002, JPCA 106, 7434]")
    print(f"  {'─'*40}  {'─'*12}")
    dG = r["dG_aq_kcal"]
    print(f"  {'ΔG_aq  [kcal/mol]':<40} {dG:+12.3f}" if dG is not None else "")
    print(f"  {'ΔG_aq  [kJ/mol]':<40} {dG*4.184:>12.3f}" if dG is not None else "")
    print()
    pka_str = f"{r['pKa']:.2f}" if r['pKa'] is not None else "N/A"
    print(f"  pKa = ΔG_aq / (RT·ln10)  =  {pka_str}")
    print("  (direct method: valid if the solvation error of the theory")
    print("  level is consistent across species; typical uncertainty ±1–2")
    print("  units, similar to the full Born cycle)")
    if r["warnings"]:
        print("\n  Warnings:")
        for w in r["warnings"]:
            print(f"    ⚠  {w}")
    print(f"  {sep}\n")


def _print_born_cycle_macrostate(r: dict):
    """
    Prints the Born cycle when one of the two sides is a combined
    neutral+zwitterion macrostate. There is no per-species G_gas/ΔG_solv to show
    (they are not computed, nor needed -- see the note in compute_pka()): instead,
    the algebraic reduction to the CPCM energy subtraction with the
    G_HPLUS_AQ_BORN constant is shown explicitly.
    """
    aq_acid_ms = r.get("aq_source_acid", "CPCM")
    aq_base_ms = r.get("aq_source_base", "CPCM")
    aq_label_ms = aq_acid_ms if aq_acid_ms == aq_base_ms else f"{aq_acid_ms}/{aq_base_ms}"
    sep = "─" * 66
    print(f"\n  {sep}")
    _kind = "macrostate" if r.get("is_macro_pair", True) else "Boltzmann ensemble"
    print(f"  BORN CYCLE ({_kind}, algebraic reduction) — "
          f"{r['mol_acid']} → {r['mol_base']} + H⁺")
    print(f"  T = {r['T']:.2f} K")
    print(f"  {sep}")
    print(f"  Conf. AH  : {r['conf_acid']}")
    print(f"  Conf. A⁻  : {r['conf_base']}")
    print(f"  SP level (AH)  : {r['theory_sp_acid'] or '—'}")
    print(f"  SP level (A⁻)  : {r['theory_sp_base'] or '—'}")
    print()
    print("  No explicit gas-phase SP is used for the mixture/ensemble — the Born")
    print(f"  cycle reduces algebraically to the {aq_label_ms}-only energy difference")
    print("  (same E_gas-cancellation already present for a single species")
    print("  in this script; see the derivation note above")
    print("  compute_pka_montecarlo()).")
    print()
    print(f"  {'G_total_' + aq_acid_ms + '(AH)  [Eh]':<40} {r['G_total_acid_Eh']:>12.8f}")
    print(f"  {'G_total_' + aq_base_ms + '(A⁻)  [Eh]':<40} {r['G_total_base_Eh']:>12.8f}")
    print(f"  {'G(H⁺, aq)  [kcal/mol]':<40} {r['G_hplus_aq_kcal']:>12.3f}"
          f"   [G_gas + δG_conc + ΔG_solv(H⁺)]")
    print(f"  {'─'*40}  {'─'*12}")
    dG = r["dG_aq_kcal"]
    print(f"  {'ΔG_aq  [kcal/mol]':<40} {dG:+12.3f}" if dG is not None else "")
    print(f"  {'ΔG_aq  [kJ/mol]':<40} {dG*4.184:>12.3f}" if dG is not None else "")
    print()
    pka_str = f"{r['pKa']:.2f}" if r['pKa'] is not None else "N/A"
    print(f"  pKa = ΔG_aq / (RT·ln10)  =  {pka_str}")
    print(f"  (typical uncertainty ±1–2 units; Born/{aq_label_ms}/TZVPD)")
    if r["warnings"]:
        print("\n  Warnings:")
        for w in r["warnings"]:
            print(f"    ⚠  {w}")
    print(f"  {sep}\n")


class MacrostateError(SystemExit):
    """The R/D macrostate could not be built. Subclass of SystemExit to
    preserve the historical behavior (terminates the program if nobody
    catches it), but callers that want to continue catch ONLY this instead
    of any SystemExit (which is also Ctrl-C/SIGTERM)."""


def _build_neutral_macrostate(data_R: dict, data_D: dict, neutral: str,
                              zwitterion: str, T: float, verbose: bool,
                              gcorr_source: str = "harmonic",
                              extra_micro: Optional[list[dict]] = None,
                              degeneracy: Optional[dict] = None) -> tuple[dict, dict]:
    """
    `extra_micro` (list of state dicts of the same charge, e.g.
    MGLYVAL's D′ and R′) and `degeneracy` ({mol_name: g}) extend the macrostate to
    N microstates via compute_micro_equilibrium(); G_macro and the labels
    come from that sum (R and D are always included). Without both, behavior is
    identical to the historical one (R and D only). taut_result keeps f_R/f_D from the R/D
    PAIR (used by boltzmann_5state) and adds "micro" with the N's detail.

    Builds the neutral/zwitterion macrostate (R ⇌ D, tautomers) used as the
    intermediate state of the A → [R/D] → B → C chain. Returns
    (taut_result, data_neutral_macro). Extracted as-is from _run_extended()
    so that `calibrate` uses exactly the same construction. If not even
    R has G_total, raises MacrostateError (exits with code 1 if nobody catches it).
    """
    # ── Tautomer equilibrium R ⇌ D (no H⁺) ────────────────────────────
    print(f"\n▸ Computing tautomer equilibrium  ({neutral} ⇌ {zwitterion})  @ T={T:.2f} K")
    taut_result = compute_tautomer_equilibrium(data_R, data_D, T=T, verbose=verbose,
                                               gcorr_source=gcorr_source)

    if not taut_result["ok"]:
        # Could not close the R⇌D equilibrium (typically because D has no
        # representative conformer). This must NOT abort the whole script:
        # it falls back to using R alone as the "neutral" state (f_R=100%, f_D=0%) and
        # continues with the pKa chain for the states that do have data.
        print(f"\n  ⚠  Could not compute the tautomer equilibrium "
              f"({neutral}⇌{zwitterion}). Continuing using only "
              f"'{neutral}' as the neutral state "
              f"(f_{neutral}=100%, f_{zwitterion}=0%).")
        for w in taut_result["warnings"]:
            print(f"    ⚠  {w}")

        gR_fallback = _state_G_total_direct(data_R, T=T, gcorr_source=gcorr_source)
        if not gR_fallback.get("ok"):
            print(f"\n  ⚠  Could not obtain G_total for "
                  f"'{neutral}' either. Aborting.")
            raise MacrostateError(1)

        taut_result = {
            "mol_R": neutral, "mol_D": zwitterion, "T": T,
            "ok": True,
            "warnings": taut_result["warnings"] + [
                f"Neutral macrostate built using only '{neutral}' "
                f"(no valid data for '{zwitterion}')."
            ],
            "conf_R": gR_fallback["conf"], "conf_D": None,
            "G_R_Eh": gR_fallback["G_total_Eh"], "G_D_Eh": None,
            "dG_taut_kcal": None, "K_taut": None,
            "f_R": 1.0, "f_D": 0.0,
            "G_macro_Eh": gR_fallback["G_total_Eh"],
            "theory_R": gR_fallback["theory_sp"], "theory_D": None,
        }
        print(f"    → G_total({neutral}, conformer {gR_fallback['conf']}) "
              f"= {gR_fallback['G_total_Eh']:.8f} Eh  used as G_macro")
    elif not verbose:
        _print_tautomer_cycle(taut_result)

    micro_res = None
    if extra_micro or degeneracy:
        members = [data_R] + ([data_D] if taut_result["conf_D"] is not None else []) \
                  + list(extra_micro or [])
        micro_res = compute_micro_equilibrium(members, degeneracy=degeneracy, T=T,
                                              gcorr_source=gcorr_source)
        if micro_res["ok"]:
            taut_result["G_macro_Eh"] = micro_res["G_macro_Eh"]
            taut_result["micro"] = micro_res
            taut_result["f_micro"] = micro_res["fractions"]
            # with N microstates f_R/f_D = fractions of R and D WITHIN the N-state macrostate
            taut_result["f_R"] = micro_res["fractions"][data_R["mol_name"]]
            taut_result["f_D"] = micro_res["fractions"].get(data_D["mol_name"], 0.0) \
                if taut_result["conf_D"] is not None else 0.0
            print("\n  Fractions in the N-microstate macrostate (with degeneracy): "
                  + ", ".join(f"{k}={v*100:.2f}%" for k, v in micro_res["fractions"].items()))
        else:
            print(f"\n  ⚠  N-microstate macrostate could not be computed; using the "
                  f"{neutral}/{zwitterion} pair instead.")
            for w in micro_res["warnings"]:
                print(f"    ⚠  {w}")
            taut_result["warnings"] = list(taut_result["warnings"]) + micro_res["warnings"]

    if micro_res is not None and micro_res["ok"]:
        conf_label = " + ".join(micro_res["labels"]) + " (Boltzmann, N micro)"
        mol_label = "/".join(micro_res["labels"])
    elif taut_result["conf_D"] is not None:
        conf_label = (f"{neutral}:{taut_result['conf_R']} + "
                      f"{zwitterion}:{taut_result['conf_D']} (Boltzmann)")
        mol_label  = f"{neutral}/{zwitterion}"
    else:
        conf_label = f"{neutral}:{taut_result['conf_R']} (no {zwitterion})"
        mol_label  = neutral

    data_neutral_macro = {
        "mol_name":          mol_label,
        "is_macrostate":     True,
        "G_total_direct_Eh": taut_result["G_macro_Eh"],
        "conf_label":        conf_label,
        "theory_label":      taut_result["theory_R"] or taut_result["theory_D"],
        # R and D are tautomers (same q, same atom count, already validated in
        # compute_tautomer_equilibrium), so either one serves as the
        # macrostate's representative for compute_pka()'s cross-validation
        # against the cation (A) and the anion (B).
        "charge":            data_R.get("charge"),
        "n_atoms":           data_R.get("n_atoms"),
        "use_smd":           data_R.get("use_smd", False),
        "aq_source":         data_R.get("aq_source", "CPCM"),
    }

    return taut_result, data_neutral_macro
