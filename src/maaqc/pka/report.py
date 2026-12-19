"""maaqc.pka.report -- pKa result reporting: summaries, temperature scans,
distribution tables, plots and the Excel/CSV export."""
from __future__ import annotations

from pathlib import Path
from typing import Optional

from maaqc import config
from maaqc import core
from maaqc.pka import cycle as pka_cycle


# ─────────────────────────────────────────────
#  RESULT PRINTING
# ─────────────────────────────────────────────

def print_mol_summary(data: dict, verbose: bool = False):
    """Prints a summary of a molecule's conformational ensemble."""
    mol = data["mol_name"]
    df  = data["df"]
    sep = "─" * 74

    print(f"\n{sep}")
    print(f"  STATE: {mol}")
    print(sep)

    if df.empty:
        print("  ⚠  No data.")
        return

    q, mult, n_at = data.get("charge"), data.get("mult"), data.get("n_atoms")
    q_str  = f"{q:+d}"  if q  is not None else "?"
    m_str  = f"{mult}"  if mult is not None else "?"
    n_str  = f"{n_at}"  if n_at is not None else "?"
    print(f"  Charge: {q_str}   Multiplicity: {m_str}   N atoms: {n_str}")

    # Conformer table
    cols_base = ["conformer", "E_sp_aq", "thermo_ok", "n_imag"]
    cols_g    = [c for c in df.columns if c.startswith("G_total_")]
    cols_b    = [c for c in df.columns if c.startswith("boltz_")]
    cols_dg   = [c for c in df.columns if c.startswith("dG_")]

    print(f"\n  SP conformers (aqueous, {data.get('aq_source', 'CPCM')}):")
    disp = df[cols_base + cols_g[:2] + cols_b[:2] + cols_dg[:2]].copy()
    print(disp.to_string(index=False, float_format=lambda x: f"{x:.5f}"))

    print(f"\n  Representative conformer (min G_total @ 298K): {data['best_conf']}")
    print("\n  Ensemble G_Boltzmann (effective free energy, Hartree):")
    for lbl, G in data["G_boltz"].items():
        if G is not None:
            print(f"    {lbl}: {G:.8f} Eh")
        else:
            print(f"    {lbl}: N/A")

    for w in data["warnings"]:
        print(f"\n  ⚠  {w}")


def _print_single_pka(pka: dict, label: str):
    """Prints a single pKa result with its label (pKa₀, pKa₁, pKa₂, ...)."""
    if pka is None:
        return
    if pka["ok"]:
        print(f"\n  {label}  ({pka['mol_acid']} → {pka['mol_base']} + H⁺)"
              f"   [method: {pka['method']}]")
        if pka["method"] == "born" and pka.get("dG_gas_kcal") is not None:
            print(f"  ΔG_gas        = {pka['dG_gas_kcal']:+.3f} kcal/mol")
            print(f"  ΔG_solv(acid) = {pka['dG_solv_acid_kcal']:+.3f} kcal/mol")
            print(f"  ΔG_solv(base)  = {pka['dG_solv_base_kcal']:+.3f} kcal/mol")
            print(f"  ΔG_solv(H⁺)   = {core.DG_SOLV_HPLUS:+.3f} kcal/mol  [Kelly 2006]")
            print(f"  δG_conc(H⁺)   = {pka.get('dG_conc_kcal', core.DG_CONC_CORR):+.3f} kcal/mol  [1 atm→1 M, Δn=+1]")
        elif pka["method"] == "born":
            # Macrostate: Born cycle solved via the algebraic reduction
            # (no gas-phase SP for the mixture) -- see compute_pka().
            print(f"  G(H⁺, aq)     = {pka['G_hplus_aq_kcal']:+.3f} kcal/mol "
                  f"[G_gas + δG_conc + ΔG_solv(H⁺); algebraic reduction]")
        else:
            print(f"  G(H⁺, aq)     = {pka['G_hplus_aq_kcal']:+.3f} kcal/mol "
                  f"[Pliego & Riveros 2002]")
        print(f"  ΔG_aq         = {pka['dG_aq_kcal']:+.3f} kcal/mol")
        print(f"\n  ━━►  {label}  =  {pka['pKa']:.2f}  (T = {pka['T']:.2f} K)")
        if pka["warnings"]:
            print("\n  ⚠  Warnings (review before reporting):")
            for w in pka["warnings"]:
                print(f"     ⚠  {w}")
    else:
        print(f"\n  {label}: NOT computed.")
        for w in pka["warnings"]:
            print(f"    ⚠  {w}")


def print_pka_summary(pka_list: list):
    """
    Prints a summary of all computed pKa's.

    pka_list: list of (result_dict_or_None, label_str) tuples, in order,
    e.g. [(pka0, "pKa₀ (A→R/D)"), (pka1, "pKa₁ (R/D→B)"), (pka2, "pKa₂ (B→C)")]
    """
    sep = "═" * 74
    print(f"\n{sep}")
    print("  FINAL RESULTS — pKa CYCLES")
    print(sep)

    for pka, label in pka_list:
        if pka is not None:
            _print_single_pka(pka, label)

    print("\n  Note: typical uncertainty ±1–2 pKa units for")
    print("  Born/CPCM methods at the ωB97X-D3/def2-TZVPD level (Ho & Coote 2010). The")
    print("  'direct' method uses only CPCM energies (no gas-phase SP) with the G(H⁺,aq) of")
    print("  Pliego & Riveros 2002 -- this constant is NOT interchangeable with the")
    print("  Tissandier/Kelly one used in 'born', which is calibrated for pure")
    print("  gas-phase SP. Each method uses its own proton reference.")
    print("  Steps involving the combined neutral/zwitterion macrostate")
    print("  resolve method='auto' to 'born' (exact there, with no gas-phase SP -- see")
    print("  the warnings above). With --method direct explicit, they use 'direct'.")
    print(f"{sep}\n")


def _cross_validate_ph_scale(
    data_acid: dict,
    data_base: dict,
    result: dict,
    T: float = core.T_STD,
    gcorr_source: str = "harmonic",
) -> dict:
    """
    Proton free-energy scale consistency diagnostic.

    Problem this solves: with method='auto', pKa₁ (R/D→B, macrostate) and
    pKa₂ (B→C, simple) can resolve to different methods. pKa₁ always resolves to
    'born' whenever it involves the macrostate (exact there, with no need
    for a gas-phase SP -- see the is_macrostate branch in compute_pka), while pKa₂
    depends on whether gas-phase SPs exist for B and C. 'direct' and 'born' now share the same
    G(H⁺,aq) constant (−270.286 kcal/mol = G_gas + δG_conc + ΔG_solv), so
    the expected delta is ~0; if it is not, there is a proton scale that
    differs between methods (or inconsistent gas-phase SPs). Under method='auto' this is now treated as a hard
    error in the caller (see the check after _cross_validate_ph_scale below),
    not just as a diagnostic.

    This function does NOT replace the already-computed result (`result`); it only
    audits it. If `result['method'] == 'born'`, it recomputes the same
    acid/base pair forcing method='direct' (reusing compute_pka, which already
    implements both routes) and reports the delta between both pKa's as a
    diagnostic. If `result['method']` is already 'direct', there is nothing to
    cross-validate (both steps already share the same scale) and it returns
    ok=False with no warning.
    """
    diag: dict = {
        "ok": False, "applicable": False,
        "pKa_born": None, "pKa_direct": None,
        "delta_pKa": None, "delta_dG_kcal": None,
        "warnings": [],
    }

    if result is None or not result.get("ok"):
        return diag

    if result.get("method") != "born":
        # Already in 'direct': same footing as pKa₁/pKa₀, nothing to cross-validate.
        return diag

    diag["applicable"] = True
    diag["pKa_born"] = result["pKa"]

    direct_result = pka_cycle.compute_pka(
        data_acid, data_base, T=T, verbose=False,
        method="direct", gcorr_source=gcorr_source,
    )

    if not direct_result.get("ok"):
        diag["warnings"].append(
            "Could not recompute with method='direct' to cross-validate "
            "against the 'born' result (check the sub-calculation's warnings)."
        )
        return diag

    diag["ok"] = True
    diag["pKa_direct"] = direct_result["pKa"]
    diag["delta_pKa"] = result["pKa"] - direct_result["pKa"]
    diag["delta_dG_kcal"] = result["dG_aq_kcal"] - direct_result["dG_aq_kcal"]
    return diag


def _print_ph_scale_diagnostic(diag: dict, label: str = "pKa₂ (B→C)"):
    """Prints the result of _cross_validate_ph_scale(), if applicable."""
    if not diag.get("applicable"):
        return

    sep = "─" * 66
    print(f"\n  {sep}")
    print(f"  DIAGNOSTIC — proton scale consistency ({label})")
    print(f"  {sep}")

    if not diag["ok"]:
        print("  ⚠  Could not complete the cross-check:")
        for w in diag["warnings"]:
            print(f"     {w}")
        print(f"  {sep}\n")
        return

    lbl_born = 'method="born"  -> pKa'
    lbl_direct = 'method="direct" (forced) -> pKa'
    print(f"  {lbl_born:<40} {diag['pKa_born']:>10.2f}")
    print(f"  {lbl_direct:<40} {diag['pKa_direct']:>10.2f}")
    print(f"  {'Delta pKa (born - direct)':<40} {diag['delta_pKa']:>+10.2f}")
    print(f"  {'Delta dG_aq (born - direct)  [kcal/mol]':<40} {diag['delta_dG_kcal']:>+10.2f}")
    print()
    if abs(diag["delta_pKa"]) > 2.0:
        print("  \u26a0  Delta pKa > 2 units: born and direct disagree more than")
        print("     typically expected between methods. If this result is going")
        print("     to be combined with pKa1 (which always uses 'direct'), consider")
        print("     also reporting the 'direct' version of this step so that")
        print("     the whole chain shares the same G(H+,aq) reference.")
    else:
        print("  Delta within what is expected between G(H+,aq) conventions;")
        print("  it does not invalidate the result, but remember that 'direct' is the")
        print("  scale shared by the rest of the chain (pKa0/pKa1).")
    print(f"  {sep}\n")


def _pka_temperature_scan(
    steps: list,
    gcorr_source: str = "harmonic",
    method: str = "auto",
) -> dict:
    """
    Scans pKa at the 4 temperatures in TEMPS_K/TEMP_LABELS (the same T's
    at which collect_mol_data() already tabulates G_boltz per conformational ensemble).

    Review note #8: T was hardcoded to T_STD=298.15 K throughout the
    orchestration (_run_classic/_run_extended), even though the pipeline already
    computes G at 4 temperatures for the conformational Boltzmann. This
    function reuses that infrastructure via compute_pka(T=...) to report
    how each pKa changes with T, without fixing a single "factory" T -- relevant
    for MAAs in Antarctic seawater (~274 K), not just at the standard 298.15 K.

    steps: list of (label, data_acid, data_base) tuples. If data_acid or
    data_base is None, that step is omitted (same as in the main flow).

    Returns {label: {T_label: pka_result_dict}}.
    """
    scan: dict = {}
    for label, data_acid, data_base in steps:
        if data_acid is None or data_base is None:
            continue
        scan[label] = {}
        for T, lbl in zip(core.TEMPS_K, core.TEMP_LABELS):
            scan[label][lbl] = pka_cycle.compute_pka(
                data_acid, data_base, T=T, verbose=False,
                method=method, gcorr_source=gcorr_source,
            )
    return scan


def _print_pka_temperature_scan(scan: dict, reported_T: float):
    """Prints a pKa vs. T table for each step of _pka_temperature_scan()."""
    if not scan:
        return

    sep = "─" * 66
    print(f"\n  {sep}")
    print("  TEMPERATURE SCAN — pKa(T)")
    print(f"  {sep}")
    print(f"  {'Step':<18}" + "".join(f"{lbl:>12}" for lbl in core.TEMP_LABELS))
    print(f"  {'─'*18}" + "".join(f"{'─'*12}" for _ in core.TEMP_LABELS))

    for label, by_T in scan.items():
        row = f"  {label:<18}"
        for T, lbl in zip(core.TEMPS_K, core.TEMP_LABELS):
            r = by_T.get(lbl)
            marker = "*" if core.np.isclose(T, reported_T, atol=1e-3) else " "
            if r and r.get("ok"):
                row += f"{r['pKa']:>11.2f}{marker}"
            else:
                row += f"{'N/A':>11}{marker}"
        print(row)

    print(f"\n  * = T reported in the rest of the output (--temp, default "
          f"{core.T_STD:.2f} K).")
    print("  Note: pKa includes T in G_corr (GoodVibes at each T), in")
    print("  G(H⁺,gas)(T) and δG_conc(T) (closed form, see g_hplus_gas), and in")
    print("  RT·ln10. ΔG_solv(H⁺) stays at its 298 K value (Kelly")
    print("  2006): that part of the T dependence is left unmodeled.")
    print("  Do not confuse with --goodvibes (harmonic vs. quasi-harmonic),")
    print("  which is an axis orthogonal to this T.")
    print(f"  {sep}\n")


def _extended_temperature_scan(
    data_A: Optional[dict], data_R: dict, data_D: dict,
    data_B: Optional[dict], data_C: Optional[dict],
    gcorr_source: str = "harmonic",
    method: str = "auto",
    extra_micro: Optional[list] = None,
    degeneracy: Optional[dict] = None,
) -> dict:
    """
    Analogous to _pka_temperature_scan() but for the extended 5-state
    chain, where pKa₀/pKa₁ depend on the neutral/zwitterion macrostate
    (data_neutral_macro), which is itself "baked" at a single T inside
    taut_result["G_macro_Eh"]. Passing a different T to
    compute_pka() for those two steps is not enough -- the tautomer
    equilibrium and the macrostate must be rebuilt at each T of the scan.

    Returns {label: {T_label: pka_result_dict}}, same format as
    _pka_temperature_scan(), plus "f_D" (zwitterion fraction per T) for
    context, since it also depends on T.

    With `extra_micro`/`degeneracy` the macrostate is rebuilt at each T from
    the N microstates, as _build_neutral_macrostate() does, so the row at the
    reported T matches pKa0/pKa1. If the N-microstate sum fails at a T, that
    T is reported as N/A (no silent fallback to the R/D pair).
    """
    scan: dict = {"f_D": {}}

    for T, lbl in zip(core.TEMPS_K, core.TEMP_LABELS):
        taut_T = pka_cycle.compute_tautomer_equilibrium(data_R, data_D, T=T, verbose=False,
                                              gcorr_source=gcorr_source)
        if not taut_T["ok"]:
            gR_T = pka_cycle._state_G_total_direct(data_R, T=T, gcorr_source=gcorr_source)
            if not gR_T.get("ok"):
                scan["f_D"][lbl] = None
                continue
            taut_T = {
                "f_R": 1.0, "f_D": 0.0,
                "G_macro_Eh": gR_T["G_total_Eh"],
                "theory_R": gR_T["theory_sp"], "theory_D": None,
            }

        if extra_micro or degeneracy:
            members = [data_R] + ([data_D] if taut_T.get("ok") else []) \
                      + list(extra_micro or [])
            micro_T = pka_cycle.compute_micro_equilibrium(
                members, degeneracy=degeneracy, T=T, gcorr_source=gcorr_source)
            if not micro_T["ok"]:
                scan["f_D"][lbl] = None
                continue
            taut_T["G_macro_Eh"] = micro_T["G_macro_Eh"]
            taut_T["f_D"] = micro_T["fractions"].get(data_D["mol_name"], 0.0) \
                if taut_T.get("ok") else 0.0

        scan["f_D"][lbl] = taut_T["f_D"]

        macro_T = {
            "mol_name":          "neutral/zwitterion",
            "is_macrostate":     True,
            "G_total_direct_Eh": taut_T["G_macro_Eh"],
            "conf_label":        f"macrostate @ {lbl}",
            "theory_label":      taut_T["theory_R"] or taut_T["theory_D"],
            "charge":            data_R.get("charge"),
            "n_atoms":           data_R.get("n_atoms"),
            "use_smd":           data_R.get("use_smd", False),
            "aq_source":         data_R.get("aq_source", "CPCM"),
        }

        if data_A is not None:
            scan.setdefault("pKa0", {})[lbl] = pka_cycle.compute_pka(
                data_A, macro_T, T=T, verbose=False,
                method=method, gcorr_source=gcorr_source,
            )
        if data_B is not None:
            scan.setdefault("pKa1", {})[lbl] = pka_cycle.compute_pka(
                macro_T, data_B, T=T, verbose=False,
                method=method, gcorr_source=gcorr_source,
            )
        if data_B is not None and data_C is not None:
            scan.setdefault("pKa2", {})[lbl] = pka_cycle.compute_pka(
                data_B, data_C, T=T, verbose=False,
                method=method, gcorr_source=gcorr_source,
            )

    return scan


def _print_extended_temperature_scan(scan: dict, reported_T: float):
    """Prints a pKa(T) + f_D(T) table for the extended 5-state chain."""
    pka_labels = [k for k in ("pKa0", "pKa1", "pKa2") if k in scan]
    if not pka_labels:
        return

    sep = "─" * 66
    print(f"\n  {sep}")
    print("  TEMPERATURE SCAN — pKa(T) and f_D(T)  (extended chain)")
    print(f"  {sep}")
    print(f"  {'Step':<18}" + "".join(f"{lbl:>12}" for lbl in core.TEMP_LABELS))
    print(f"  {'─'*18}" + "".join(f"{'─'*12}" for _ in core.TEMP_LABELS))

    row = f"  {'f_D (zwitt.)':<18}"
    for lbl in core.TEMP_LABELS:
        fD = scan["f_D"].get(lbl)
        row += f"{fD*100:>10.1f}% " if fD is not None else f"{'N/A':>11} "
    print(row)

    for label in pka_labels:
        row = f"  {label:<18}"
        for T, lbl in zip(core.TEMPS_K, core.TEMP_LABELS):
            r = scan[label].get(lbl)
            marker = "*" if core.np.isclose(T, reported_T, atol=1e-3) else " "
            if r and r.get("ok"):
                row += f"{r['pKa']:>11.2f}{marker}"
            else:
                row += f"{'N/A':>11}{marker}"
        print(row)

    print(f"\n  * = T reported in the rest of the output (--temp, default "
          f"{core.T_STD:.2f} K).")
    print("  f_D depends on T (R⇌D equilibrium) and the neutral/zwitterion")
    print("  macrostate is re-closed at each T -- it is not just re-evaluating RT·ln10 with")
    print("  a fixed G_macro. pKa₂ (B→C) does not use the macrostate and may differ")
    print("  in method ('born' vs 'direct') from pKa₀/pKa₁; see the proton scale")
    print("  cross-validation diagnostic above if applicable.")
    print(f"  {sep}\n")


def print_distribution_table(
    df_dist: core.pd.DataFrame,
    pKa1: Optional[float],
    pKa2: Optional[float],
    ph_highlight: Optional[float] = None,
):
    """Prints a species distribution table vs. pH."""
    sep = "─" * 74
    print(f"\n{sep}")
    print(f"  PROTONATION STATE DISTRIBUTION  "
          f"(pKa₁ = {pKa1:.2f}" + (f", pKa₂ = {pKa2:.2f}" if pKa2 else "") + ")")
    print(sep)

    has_dianion = "f_dianion" in df_dist.columns

    # Header
    if has_dianion:
        print(f"\n  {'pH':>6}  {'f(AH₂)':>10}  {'f(AH⁻)':>10}  {'f(A²⁻)':>10}  {'Dominant'}")
        print(f"  {'─'*6}  {'─'*10}  {'─'*10}  {'─'*10}  {'─'*12}")
    else:
        print(f"\n  {'pH':>6}  {'f(AH)':>10}  {'f(A⁻)':>10}  {'Dominant'}")
        print(f"  {'─'*6}  {'─'*10}  {'─'*10}  {'─'*12}")

    for _, row in df_dist.iterrows():
        pH   = row["pH"]
        fn   = row.get("f_neutral", 0.0)
        fa   = row.get("f_anion",   0.0)
        fd   = row.get("f_dianion", 0.0) if has_dianion else None

        fracs = {"neutral": fn, "anion": fa}
        if has_dianion:
            fracs["dianion"] = fd
        dominant = max(fracs, key=fracs.get)

        marker = " ◀" if (ph_highlight is not None and abs(pH - ph_highlight) < 0.05) else ""

        if has_dianion:
            print(f"  {pH:6.2f}  {fn:10.4f}  {fa:10.4f}  {fd:10.4f}  "
                  f"{dominant}{marker}")
        else:
            print(f"  {pH:6.2f}  {fn:10.4f}  {fa:10.4f}  {dominant}{marker}")

    # Points where the dominant species changes
    print("\n  Isoelectric point (equal dominance):")
    if pKa1:
        print(f"    AH₂ = AH⁻  →  pH = pKa₁ = {pKa1:.2f}")
    if pKa2:
        print(f"    AH⁻ = A²⁻  →  pH = pKa₂ = {pKa2:.2f}")
    if pKa1 and pKa2:
        pH_PI = (pKa1 + pKa2) / 2
        print(f"    Isoelectric point (pI) ≈ (pKa₁ + pKa₂)/2 = {pH_PI:.2f}")

    print(sep)


def _add_extra_micro_cols(df: core.pd.DataFrame, taut_result: dict) -> core.pd.DataFrame:
    """With an N-microstate macrostate, adds to df (boltzmann_5state) the
    f_<mol_name> = f_neutral_macro·f_micro column for each microstate other than R and D, and
    stores [(column, label)] in df.attrs["extra_micro"]. Does nothing without micro."""
    micro = taut_result.get("micro")
    if not micro or not micro.get("ok"):
        return df
    extras = [(f"f_{lbl}", lbl) for lbl in micro["labels"]
              if lbl not in (taut_result["mol_R"], taut_result["mol_D"])]
    for col, lbl in extras:
        df[col] = df["f_neutral_macro"] * taut_result["f_micro"][lbl]
    df.attrs["extra_micro"] = extras
    return df


def print_distribution_table_5(
    df_dist: core.pd.DataFrame,
    pKa0: Optional[float],
    pKa1: Optional[float],
    pKa2: Optional[float],
    ph_highlight: Optional[float] = None,
):
    """Prints a 5-species distribution table (cation, R, D, anion, dianion)."""
    sep = "─" * 92
    print(f"\n{sep}")
    hdr = "  PROTONATION STATE DISTRIBUTION  ("
    parts = []
    if pKa0 is not None: parts.append(f"pKa₀ = {pKa0:.2f}")
    if pKa1 is not None: parts.append(f"pKa₁ = {pKa1:.2f}")
    if pKa2 is not None: parts.append(f"pKa₂ = {pKa2:.2f}")
    print(hdr + ", ".join(parts) + ")")
    print(sep)

    has_cation  = "f_cation"  in df_dist.columns
    has_anion   = "f_anion"   in df_dist.columns
    has_dianion = "f_dianion" in df_dist.columns

    labels = [f"{'pH':>6}"]
    if has_cation:  labels.append(f"{'f(A⁺)':>9}")
    labels.append(f"{'f(R)':>9}")
    labels.append(f"{'f(D)':>9}")
    extras = df_dist.attrs.get("extra_micro", [])
    for _c, _l in extras:
        labels.append(f"{'f(' + _l + ')':>9}")
    if has_anion:   labels.append(f"{'f(B⁻)':>9}")
    if has_dianion: labels.append(f"{'f(C²⁻)':>9}")
    labels.append("Dominant")
    print(f"\n  {'  '.join(labels)}")
    print(f"  {'─'*(len(''.join(labels)) + 2*(len(labels)-1))}")

    for _, row in df_dist.iterrows():
        pH = row["pH"]
        fracs = {"R": row.get("f_R", 0.0), "D": row.get("f_D", 0.0)}
        vals = [f"{pH:6.2f}"]
        if has_cation:
            fracs["A⁺"] = row.get("f_cation", 0.0)
            vals.append(f"{row.get('f_cation', 0.0):9.4f}")
        vals.append(f"{row.get('f_R', 0.0):9.4f}")
        vals.append(f"{row.get('f_D', 0.0):9.4f}")
        for _c, _l in extras:
            fracs[_l] = row.get(_c, 0.0)
            vals.append(f"{row.get(_c, 0.0):9.4f}")
        if has_anion:
            fracs["B⁻"] = row.get("f_anion", 0.0)
            vals.append(f"{row.get('f_anion', 0.0):9.4f}")
        if has_dianion:
            fracs["C²⁻"] = row.get("f_dianion", 0.0)
            vals.append(f"{row.get('f_dianion', 0.0):9.4f}")
        dominant = max(fracs, key=fracs.get)
        marker = " ◀" if (ph_highlight is not None and abs(pH - ph_highlight) < 0.05) else ""
        print(f"  {'  '.join(vals)}  {dominant}{marker}")

    print("\n  Note: f(R) and f(D) are the fractions WITHIN the neutral macrostate")
    if extras:
        print("  (N microstates, independent of pH); Σ f(microstates) = f(neutral macrostate).")
    else:
        print("  (tautomer equilibrium, independent of pH); f(R)+f(D) = f(total neutral/zwitterion).")
    if pKa0 is not None and pKa1 is not None:
        pH_PI = (pKa0 + pKa1) / 2
        print(f"\n  approximate pI ≈ (pKa₀ + pKa₁)/2 = {pH_PI:.2f}")
    print(sep)


# ─────────────────────────────────────────────
#  VISUALIZATION (matplotlib)
# ─────────────────────────────────────────────

def plot_distribution(
    df_dist: core.pd.DataFrame,
    pKa1: Optional[float],
    pKa2: Optional[float],
    output_path: Optional[Path] = None,
    ph_highlight: Optional[float] = None,
    chain_mc: Optional[dict] = None,
):
    """
    Species distribution diagram (molar fractions vs pH).
    Saves as PNG if output_path is provided; otherwise shows on screen.

    chain_mc : dict from run_chain_montecarlo(), optional (--montecarlo). In
        _run_classic() it is built with data_A=None, f_R=1.0, f_D=0.0, so
        the 'f_neutral_macro' column of df_dist_bands is equivalent to
        'f_neutral' here (f_R=1 → f_R_macro == f_neutral_macro).
    """
    try:
        import matplotlib.pyplot as plt
        import matplotlib.ticker as ticker
    except ImportError:
        print("  ⚠  matplotlib not available. Install with: conda install matplotlib")
        return

    has_dianion = "f_dianion" in df_dist.columns
    pH_vals = df_dist["pH"].values

    df_bands = None
    if chain_mc is not None and chain_mc.get("ok"):
        cand = chain_mc.get("df_dist_bands")
        if cand is not None and not cand.empty and len(cand) == len(pH_vals):
            df_bands = cand
        elif cand is not None and not cand.empty:
            print("  ⚠  df_dist_bands has a different length than df_dist "
                  "(pH_all does not match) — the MC bands are omitted from the plot.")

    fig, ax = plt.subplots(figsize=(8, 5))

    colors = ["#2196F3", "#4CAF50", "#F44336"]  # blue, green, red
    labels = ["AH₂ (q=0)", "AH⁻ (q=−1)", "A²⁻ (q=−2)"]
    cols   = ["f_neutral", "f_anion"] + (["f_dianion"] if has_dianion else [])
    # mapping to df_dist_bands columns (run_chain_montecarlo always uses
    # 5-state nomenclature internally)
    band_cols = {"f_neutral": "f_neutral_macro", "f_anion": "f_anion", "f_dianion": "f_dianion"}

    for col, label, color in zip(cols, labels, colors):
        if col in df_dist.columns:
            bcol = band_cols.get(col)
            if df_bands is not None and bcol and f"{bcol}_lo" in df_bands.columns and f"{bcol}_hi" in df_bands.columns:
                ax.fill_between(pH_vals,
                                 df_bands[f"{bcol}_lo"].values * 100,
                                 df_bands[f"{bcol}_hi"].values * 100,
                                 color=color, alpha=0.15, linewidth=0, zorder=1)
            ax.plot(pH_vals, df_dist[col].values * 100, label=label,
                    color=color, linewidth=2.0, zorder=2)

    if df_bands is not None:
        ax.plot([], [], color="gray", alpha=0.3, linewidth=8,
                label="95% MC band (2.5–97.5 percentile)")

    # Vertical lines at pKa
    if pKa1:
        ax.axvline(pKa1, color="#2196F3", linestyle="--", alpha=0.6,
                   label=f"pKa₁ = {pKa1:.2f}")
    if pKa2:
        ax.axvline(pKa2, color="#4CAF50", linestyle="--", alpha=0.6,
                   label=f"pKa₂ = {pKa2:.2f}")

    # Antarctic ocean pH
    if ph_highlight:
        ax.axvline(ph_highlight, color="gray", linestyle=":", alpha=0.8,
                   label=f"pH = {ph_highlight} (reference)")
        ax.axvspan(ph_highlight - 0.1, ph_highlight + 0.1,
                   alpha=0.08, color="gray")

    ax.set_xlabel("pH", fontsize=12)
    ax.set_ylabel("Molar fraction (%)", fontsize=12)
    ax.set_title("Protonation state distribution\n"
                 "(Henderson-Hasselbalch, Born cycle)", fontsize=11)
    ax.set_ylim(-2, 102)
    ax.set_xlim(pH_vals[0], pH_vals[-1])
    ax.yaxis.set_major_formatter(ticker.FormatStrFormatter("%g%%"))
    ax.legend(fontsize=9, loc="center right")
    ax.grid(True, alpha=0.3)
    plt.tight_layout()

    if output_path:
        fig.savefig(output_path, dpi=150, bbox_inches="tight")
        print(f"  Plot saved to: {output_path}")
    else:
        plt.show()
    plt.close(fig)


def plot_distribution_5(
    df_dist: core.pd.DataFrame,
    pKa0: Optional[float],
    pKa1: Optional[float],
    pKa2: Optional[float],
    output_path: Optional[Path] = None,
    ph_highlight: Optional[float] = None,
    chain_mc: Optional[dict] = None,
):
    """
    5-species distribution diagram (cation, R, D, anion, dianion) vs pH.

    chain_mc : dict from run_chain_montecarlo(), optional (--montecarlo). If
        provided and it has a non-empty df_dist_bands, a shaded band
        at the 2.5–97.5 percentile is drawn around each curve (same pH
        column as df_dist, since both are generated with the same pH_all -- see
        _run_extended()/_run_classic()).
    """
    try:
        import matplotlib.pyplot as plt
        import matplotlib.ticker as ticker
    except ImportError:
        print("  ⚠  matplotlib not available. Install with: conda install matplotlib")
        return

    pH_vals = df_dist["pH"].values

    df_bands = None
    if chain_mc is not None and chain_mc.get("ok"):
        cand = chain_mc.get("df_dist_bands")
        if cand is not None and not cand.empty and len(cand) == len(pH_vals):
            df_bands = cand
        elif cand is not None and not cand.empty:
            print("  ⚠  df_dist_bands has a different length than df_dist "
                  "(pH_all does not match) — the MC bands are omitted from the plot.")

    fig, ax = plt.subplots(figsize=(9, 5.5))

    series = []
    if "f_cation" in df_dist.columns:
        series.append(("f_cation", "A⁺ cation (q=+1)", "#9C27B0", "-"))
    series.append(("f_R", "R neutral (q=0)",       "#2196F3", "-"))
    series.append(("f_D", "D zwitterion (q=0)",   "#00BCD4", "--"))
    for _i, (_c, _l) in enumerate(df_dist.attrs.get("extra_micro", [])):
        series.append((_c, f"{_l} (q=0)", ["#FF9800", "#795548", "#607D8B"][_i % 3], ":"))
    if "f_anion" in df_dist.columns:
        series.append(("f_anion", "B⁻ anion (q=−1)",   "#4CAF50", "-"))
    if "f_dianion" in df_dist.columns:
        series.append(("f_dianion", "C²⁻ dianion (q=−2)", "#F44336", "-"))

    for col, label, color, ls in series:
        if col in df_dist.columns:
            if df_bands is not None and f"{col}_lo" in df_bands.columns and f"{col}_hi" in df_bands.columns:
                ax.fill_between(pH_vals,
                                 df_bands[f"{col}_lo"].values * 100,
                                 df_bands[f"{col}_hi"].values * 100,
                                 color=color, alpha=0.15, linewidth=0, zorder=1)
            ax.plot(pH_vals, df_dist[col].values * 100, label=label,
                    color=color, linewidth=2.0, linestyle=ls, zorder=2)

    if df_bands is not None:
        ax.plot([], [], color="gray", alpha=0.3, linewidth=8,
                label="95% MC band (2.5–97.5 percentile)")

    if pKa0 is not None:
        ax.axvline(pKa0, color="#9C27B0", linestyle=":", alpha=0.6, label=f"pKa₀ = {pKa0:.2f}")
    if pKa1 is not None:
        ax.axvline(pKa1, color="#4CAF50", linestyle=":", alpha=0.6, label=f"pKa₁ = {pKa1:.2f}")
    if pKa2 is not None:
        ax.axvline(pKa2, color="#F44336", linestyle=":", alpha=0.6, label=f"pKa₂ = {pKa2:.2f}")

    if ph_highlight is not None:
        ax.axvline(ph_highlight, color="gray", linestyle=":", alpha=0.8,
                   label=f"pH = {ph_highlight} (reference)")
        ax.axvspan(ph_highlight - 0.1, ph_highlight + 0.1, alpha=0.08, color="gray")

    ax.set_xlabel("pH", fontsize=12)
    ax.set_ylabel("Molar fraction (%)", fontsize=12)
    ax.set_title("Protonation state distribution\n"
                 "cation ⇌ [neutral ⇌ zwitterion] ⇌ anion ⇌ dianion", fontsize=11)
    ax.set_ylim(-2, 102)
    ax.set_xlim(pH_vals[0], pH_vals[-1])
    ax.yaxis.set_major_formatter(ticker.FormatStrFormatter("%g%%"))
    ax.legend(fontsize=8, loc="center right", ncol=1)
    ax.grid(True, alpha=0.3)
    plt.tight_layout()

    if output_path:
        fig.savefig(output_path, dpi=150, bbox_inches="tight")
        print(f"  Plot saved to: {output_path}")
    else:
        plt.show()
    plt.close(fig)


def plot_conformer_boltzmann(data_list: list[dict], output_path: Optional[Path] = None):
    """
    Stacked bar chart: conformational distribution (298 K) per state.
    Shows the highest-weight conformers in each protonation state.
    """
    try:
        import matplotlib.pyplot as plt
        import matplotlib.cm as cm
    except ImportError:
        return

    fig, axes = plt.subplots(1, len(data_list), figsize=(5 * len(data_list), 4),
                             sharey=True)
    if len(data_list) == 1:
        axes = [axes]

    for ax, data in zip(axes, data_list):
        df = data["df"]
        if df.empty or "boltz_298K" not in df.columns:
            ax.set_title(data["mol_name"])
            ax.text(0.5, 0.5, "No data", ha="center", va="center",
                    transform=ax.transAxes)
            continue

        # Filter confs with boltz > 1%
        col_b = "boltz_298K"
        sub = df[df[col_b] > 0.01].sort_values(col_b, ascending=False)

        colors = cm.viridis(core.np.linspace(0.2, 0.85, len(sub)))
        bars = ax.bar(range(len(sub)), sub[col_b].values * 100,
                      color=colors, width=0.7)
        ax.set_xticks(range(len(sub)))
        ax.set_xticklabels(sub["conformer"].tolist(), rotation=45, ha="right",
                           fontsize=7)
        ax.set_title(data["mol_name"], fontsize=9)
        ax.set_ylabel("Boltzmann @ 298 K (%)" if ax == axes[0] else "")
        ax.set_ylim(0, 105)

        # Annotate percentage above each bar
        for bar, pct in zip(bars, sub[col_b].values * 100):
            if pct > 5:
                ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 1,
                        f"{pct:.1f}%", ha="center", fontsize=7)

    fig.suptitle("Conformational distribution (Boltzmann, 298 K)", fontsize=11)
    plt.tight_layout()

    if output_path:
        fig.savefig(output_path, dpi=150, bbox_inches="tight")
        print(f"  Conformational plot saved to: {output_path}")
    else:
        plt.show()
    plt.close(fig)


def plot_pka_histograms(chain_mc: Optional[dict], pka_labels: list,
                        output_path: Optional[Path] = None):
    """
    Histogram of the Monte Carlo samples for each pKa present in the
    chain (chain_mc['mc_pka0']/['mc_pka1']/['mc_pka2']), with the deterministic
    pKa (compute_pka(), vertical line) and the MC distribution's mean/CI95
    overlaid. Complements the confidence bands of
    plot_distribution_5()/plot_distribution() with a histogram of each
    individual pKa.

    pka_labels : same structure as print_mc_summary() -- list of
        (key, base_result, label) tuples with key in {'pKa0','pKa1','pKa2'}
        and base_result the deterministic compute_pka() result (for
        the reference vertical line).
    """
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("  ⚠  matplotlib not available. Install with: conda install matplotlib")
        return

    if chain_mc is None or not chain_mc.get("ok"):
        return

    key_to_mc = {"pKa0": "mc_pka0", "pKa1": "mc_pka1", "pKa2": "mc_pka2"}
    panels = []
    for key, base_result, label in pka_labels:
        mc = chain_mc.get(key_to_mc.get(key))
        if mc is not None and mc.get("ok") and mc.get("pka_samples") is not None:
            panels.append((key, base_result, label, mc))

    if not panels:
        return

    fig, axes = plt.subplots(1, len(panels), figsize=(4.5 * len(panels), 4),
                             sharey=False)
    if len(panels) == 1:
        axes = [axes]

    for ax, (key, base_result, label, mc) in zip(axes, panels):
        samples = mc["pka_samples"]
        ax.hist(samples, bins=60, color="#2196F3", alpha=0.75, edgecolor="none")

        pka_det = base_result["pKa"] if (base_result and base_result.get("ok")) else None
        if pka_det is not None:
            ax.axvline(pka_det, color="black", linestyle="-", linewidth=1.5,
                       label=f"deterministic = {pka_det:.2f}")

        ax.axvline(mc["pka_mean"], color="#F44336", linestyle="--", linewidth=1.5,
                   label=f"MC mean = {mc['pka_mean']:.2f}")
        lo95, hi95 = mc["pka_ci95"]
        ax.axvspan(lo95, hi95, color="#F44336", alpha=0.08,
                   label=f"CI95 = [{lo95:.2f}, {hi95:.2f}]")

        ax.set_title(label, fontsize=10)
        ax.set_xlabel("pKa")
        ax.set_ylabel("Frequency" if ax == axes[0] else "")
        ax.legend(fontsize=7, loc="upper right")
        ax.grid(True, alpha=0.25)

    fig.suptitle(f"Monte Carlo pKa distribution (N={chain_mc['n_samples']:,} samples)",
                fontsize=11)
    plt.tight_layout()

    if output_path:
        fig.savefig(output_path, dpi=150, bbox_inches="tight")
        print(f"  pKa histograms (MC) saved to: {output_path}")
    else:
        plt.show()
    plt.close(fig)


# ─────────────────────────────────────────────
#  EXPORT
# ─────────────────────────────────────────────

def export_results(
    pka_list: list,
    df_dist: core.pd.DataFrame,
    data_list: list[dict],
    fmt: str,
    taut_result: Optional[dict] = None,
    chain_mc: Optional[dict] = None,
    suffix: str = "",
):
    """
    Exports pKa cycle and species distribution results.

    suffix: appended to every output file stem (e.g. "_harmonic") so that
      passes with different gcorr_source/aq_source do not overwrite each
      other; "" (primary protocol) keeps the historical names.

    pka_list: list of (result_dict_or_None, label_str) tuples, e.g.
      [(pka0, "pKa0"), (pka1, "pKa1"), (pka2, "pKa2")]
    taut_result: dict from compute_tautomer_equilibrium(), optional (added
      as an extra row/sheet if provided).
    chain_mc: dict from run_chain_montecarlo(), optional (--montecarlo). If
      provided and ok=True, adds the raw pKa0/pKa1/pKa2 samples
      (mc_samples.csv / MC_samples sheet) and the species distribution's
      confidence bands (mc_distribution_bands.csv / MC_distribution_bands
      sheet) -- useful to reproduce the uncertainty analysis without
      running through the whole pipeline.
    """
    out_dir = config.PC_WORK_ROOT
    out_dir.mkdir(parents=True, exist_ok=True)

    # ── Born / direct cycle DataFrame ────────────────────────────
    cycle_rows = []
    for pka_r, label in pka_list:
        if pka_r is None:
            continue
        cycle_rows.append({
            "reaction":          label,
            "mol_acid":          pka_r.get("mol_acid"),
            "mol_base":          pka_r.get("mol_base"),
            "method":            pka_r.get("method"),
            "aq_source_acid":    pka_r.get("aq_source_acid", "CPCM"),
            "aq_source_base":    pka_r.get("aq_source_base", "CPCM"),
            "conf_acid":         pka_r.get("conf_acid"),
            "conf_base":         pka_r.get("conf_base"),
            "T_K":               pka_r.get("T"),
            "dG_gas_kcal":       pka_r.get("dG_gas_kcal"),
            "dG_solv_acid_kcal": pka_r.get("dG_solv_acid_kcal"),
            "dG_solv_base_kcal": pka_r.get("dG_solv_base_kcal"),
            "dG_solv_Hplus_kcal": core.DG_SOLV_HPLUS if pka_r.get("method") == "born" else None,
            "G_hplus_aq_kcal":   pka_r.get("G_hplus_aq_kcal"),
            "dG_aq_kcal":        pka_r.get("dG_aq_kcal"),
            "dG_aq_kJ":          (pka_r.get("dG_aq_kcal") or 0) * 4.184,
            "pKa":               pka_r.get("pKa"),
            "ok":                pka_r.get("ok"),
            # Empirical correction (--empirical-correction), if applied to
            # this pKa; columns stay None/NaN if no correction was requested.
            "pKa_raw":           pka_r.get("pKa_raw"),
            "pKa_corrected":     pka_r.get("pKa_corrected"),
            "correction_type":   (pka_r.get("correction") or {}).get("group_type"),
            "correction_mode":   (pka_r.get("correction") or {}).get("mode"),
            "correction_n_calib": (pka_r.get("correction") or {}).get("n"),
            "correction_slope":  (pka_r.get("correction") or {}).get("slope"),
            "correction_intercept": (pka_r.get("correction") or {}).get("intercept"),
        })

    df_cycle = core.pd.DataFrame(cycle_rows)

    # ── Tautomer equilibrium DataFrame (optional) ────────────────
    df_taut = None
    if taut_result is not None and taut_result.get("ok"):
        df_taut = core.pd.DataFrame([{
            "mol_R":         taut_result.get("mol_R"),
            "mol_D":         taut_result.get("mol_D"),
            "aq_source":     taut_result.get("aq_source", "CPCM"),
            "conf_R":        taut_result.get("conf_R"),
            "conf_D":        taut_result.get("conf_D"),
            "T_K":           taut_result.get("T"),
            "G_R_Eh":        taut_result.get("G_R_Eh"),
            "G_D_Eh":        taut_result.get("G_D_Eh"),
            "dG_taut_kcal":  taut_result.get("dG_taut_kcal"),
            "K_taut":        taut_result.get("K_taut"),
            "f_R":           taut_result.get("f_R"),
            "f_D":           taut_result.get("f_D"),
            "G_macro_Eh":    taut_result.get("G_macro_Eh"),
        }])
        if taut_result.get("f_micro"):
            # N microstates: K_taut and dG_taut are from the R↔D PAIR; f_<mol> = fraction within the N-state macrostate
            df_taut = df_taut.rename(columns={"K_taut": "K_taut_par_RD",
                                              "dG_taut_kcal": "dG_taut_par_RD_kcal"})
            for _k, _v in taut_result["f_micro"].items():
                df_taut[f"f_micro_{_k}"] = _v

    # ── Conformational distribution DataFrame ─────────────────────────
    conf_rows = []
    for d in data_list:
        df_c = d["df"]
        for _, row in df_c.iterrows():
            r = {"mol": d["mol_name"], "aq_source": d.get("aq_source", "CPCM")}
            r.update(row.to_dict())
            conf_rows.append(r)
    df_confs = core.pd.DataFrame(conf_rows)

    # ── Raw Monte Carlo samples DataFrame (optional) ───────────────
    df_mc_samples = None
    df_mc_bands = None
    if chain_mc is not None and chain_mc.get("ok"):
        mc_cols = {}
        for key, colname in [("mc_pka0", "pKa0"), ("mc_pka1", "pKa1"), ("mc_pka2", "pKa2")]:
            mc = chain_mc.get(key)
            if mc is not None and mc.get("ok"):
                mc_cols[colname] = mc["pka_samples"]
        if mc_cols:
            df_mc_samples = core.pd.DataFrame(mc_cols)
        if chain_mc.get("df_dist_bands") is not None and not chain_mc["df_dist_bands"].empty:
            df_mc_bands = chain_mc["df_dist_bands"]

    if fmt in ("csv", "both"):
        df_cycle.to_csv(out_dir / f"pka_cycle{suffix}.csv", index=False)
        df_dist.to_csv(out_dir / f"protonation_distribution{suffix}.csv", index=False)
        df_confs.to_csv(out_dir / f"conformer_boltzmann{suffix}.csv", index=False)
        if df_taut is not None:
            df_taut.to_csv(out_dir / f"tautomer_equilibrium{suffix}.csv", index=False)
        if df_mc_samples is not None:
            df_mc_samples.to_csv(out_dir / f"mc_samples{suffix}.csv", index=False)
        if df_mc_bands is not None:
            df_mc_bands.to_csv(out_dir / f"mc_distribution_bands{suffix}.csv", index=False)
        print(f"  CSVs saved to: {out_dir}/")

    if fmt in ("xlsx", "both"):
        xlsx_path = out_dir / f"protonation_cycle_results{suffix}.xlsx"
        with core.pd.ExcelWriter(xlsx_path, engine="openpyxl") as writer:
            if not df_cycle.empty:
                df_cycle.to_excel(writer, sheet_name="pKa_cycle", index=False)
            if df_taut is not None:
                df_taut.to_excel(writer, sheet_name="Tautomer_equilibrium", index=False)
            df_dist.to_excel(writer, sheet_name="Species_distribution", index=False)
            if not df_confs.empty:
                # relevant columns
                keep = ["mol", "conformer", "E_sp_aq", "thermo_ok", "n_imag",
                        "G_total_298K", "boltz_298K", "dG_298K_kcal"]
                keep = [c for c in keep if c in df_confs.columns]
                df_confs[keep].to_excel(writer, sheet_name="Conformer_Boltzmann", index=False)
            if df_mc_samples is not None:
                df_mc_samples.to_excel(writer, sheet_name="MC_samples", index=False)
            if df_mc_bands is not None:
                df_mc_bands.to_excel(writer, sheet_name="MC_distribution_bands", index=False)
        print(f"  Excel saved to: {xlsx_path}")
