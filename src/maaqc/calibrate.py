"""maaqc.calibrate -- the `calibrate` subcommand: transition plan, raw pKa
computation per molecule and the per-type calibration fit."""
from __future__ import annotations

import argparse
import copy
import csv
import datetime
import json
from pathlib import Path
from typing import Optional

from maaqc import config
from maaqc import core
from maaqc import jobio
from maaqc import runmeta
from maaqc.pka import calib as pka_calib
from maaqc.pka import cycle as pka_cycle

# ══════════════════════════════════════════════════════════════════════════════
#  §  SYSTEMATIC pKa CALIBRATION   (subcommand `calibrate`)
#     Transition plan + raw pKa calculation + per-type fit
# ══════════════════════════════════════════════════════════════════════════════
#
# States (inferred from .xyz connectivity, not from headers):
#   A  NH₃⁺, all COOH (+1)         D  NH₃⁺, α-COO⁻, rest COOH (0, zwitterion)
#   R  NH₂, all COOH (0)          B  Asp/Glu: NH₃⁺ + all COO⁻ (−1)
#                                    Gly/Val: NH₂ + COO⁻ (−1)
#   C  Glu: NH₂ + 2×COO⁻ (−2)     B2 (AB2, GB2): NH₂, α-COO⁻, rest COOH (−1)
#                                    — tautomer of B, does NOT enter the chain.
# Chain per molecule:  A →[R/D]→ B (→ C)
#   pKa0 = A→R/D     pKa1 = R/D→B     pKa2 = B→C
# AP (4-aminopyridine, verified by connectivity) is an isolated APA→APR pair.
#
# 'chain' = {role: folder inside <base>/<MOL>/runs/}. If a folder is
# named differently (e.g. glycine instead of GR) use --override GLYCINE.neutral=glycine.
_CALIB_REF_AA = pka_calib._REF_W
CALIBRATION_SETS: dict[str, dict] = {
    "ASPARTIC": {
        "label": "Aspartic",
        "chain": {"protonated": "AA", "neutral": "AR", "zwitterion": "AD", "anion": "AB"},
        "transitions": [
            {"slot": "pKa0", "type": "carboxyl",   "step": "A→R/D", "group": "α-COOH", "exp": pka_calib.PKA_EXP["Aspartic"]["carboxyl"]},
            {"slot": "pKa1", "type": "carboxyl_2", "step": "R/D→B", "group": "β-COOH", "exp": pka_calib.PKA_EXP["Aspartic"]["carboxyl_2"]},
        ],
    },
    "GLUTAMIC": {
        "label": "Glutamic",
        "chain": {"protonated": "GA", "neutral": "GR", "zwitterion": "GD",
                  "anion": "GB", "dianion": "GC"},
        "transitions": [
            {"slot": "pKa0", "type": "carboxyl",      "step": "A→R/D", "group": "α-COOH",  "exp": pka_calib.PKA_EXP["Glutamic"]["carboxyl"]},
            {"slot": "pKa1", "type": "carboxyl_2",    "step": "R/D→B", "group": "γ-COOH",  "exp": pka_calib.PKA_EXP["Glutamic"]["carboxyl_2"]},
            {"slot": "pKa2", "type": "amino_dianion", "step": "B→C",   "group": "NH₃⁺ (2×COO⁻)", "exp": pka_calib.PKA_EXP["Glutamic"]["amino_dianion"]},
        ],
    },
    "GLYCINE": {
        "label": "Glycine",
        "chain": {"protonated": "GA", "neutral": "GR", "zwitterion": "GD", "anion": "GB"},
        "transitions": [
            {"slot": "pKa0", "type": "carboxyl", "step": "A→R/D", "group": "COOH", "exp": pka_calib.PKA_EXP["Glycine"]["carboxyl"]},
            {"slot": "pKa1", "type": "amino",    "step": "R/D→B", "group": "NH₃⁺",  "exp": pka_calib.PKA_EXP["Glycine"]["amino"]},
        ],
    },
    "VALINE": {
        "label": "Valine",
        "chain": {"protonated": "VA", "neutral": "VR", "zwitterion": "VD", "anion": "VB"},
        "transitions": [
            {"slot": "pKa0", "type": "carboxyl", "step": "A→R/D", "group": "COOH", "exp": pka_calib.PKA_EXP["Valine"]["carboxyl"]},
            {"slot": "pKa1", "type": "amino",    "step": "R/D→B", "group": "NH₃⁺",  "exp": pka_calib.PKA_EXP["Valine"]["amino"]},
        ],
    },
    "AP": {
        "label": "AP",
        "pair": ("APA", "APR"),
        "transitions": [
            {"slot": "pair", "type": "pyridinium", "step": "APA→APR",
             "group": "N–H⁺ (4-aminopyridinium)", "exp": pka_calib.PKA_EXP["AP"]["pyridinium"]},
        ],
    },
}
_CALIB_ROLE_ORDER = ("protonated", "neutral", "zwitterion", "anion", "dianion")


def _calib_files(spec: dict, slot: str) -> tuple[str, str]:
    """Files/folders (acid, base) involved in a transition."""
    if "pair" in spec:
        return spec["pair"][0], spec["pair"][1]
    ch = spec["chain"]
    macro = f"{ch['neutral']}/{ch['zwitterion']}"
    if slot == "pKa0":
        return ch["protonated"], macro
    if slot == "pKa1":
        return macro, ch["anion"]
    if slot == "pKa2":
        return ch["anion"], ch["dianion"]
    raise KeyError(slot)


def _calib_apply_overrides(sets: dict, overrides: list[str]) -> dict:
    import copy
    sets = copy.deepcopy(sets)
    for item in overrides or []:
        try:
            lhs, folder = item.split("=", 1)
            mol, role = lhs.split(".", 1)
        except ValueError:
            raise SystemExit(f"--override: invalid format '{item}' "
                             f"(expected MOL.role=folder, e.g. GLYCINE.neutral=glycine)") from None
        mol, role = mol.upper(), role.lower()
        if mol not in sets or "chain" not in sets[mol] or role not in sets[mol]["chain"]:
            raise SystemExit(f"--override: '{mol}.{role}' does not exist in CALIBRATION_SETS")
        sets[mol]["chain"][role] = folder.strip()
    return sets


def _calib_plan_rows(sets: dict, only: Optional[list[str]]) -> list[dict]:
    rows = []
    for mol, spec in sets.items():
        if only and mol not in only:
            continue
        for tr in spec["transitions"]:
            acid, base = _calib_files(spec, tr["slot"])
            rows.append({**tr, "mol": mol, "label": spec["label"],
                         "acid": acid, "base": base})
    return rows


def _calib_print_plan(rows: list[dict]) -> None:
    sep = "═" * 100
    print(f"\n{sep}\n  CALIBRATION PLAN — transitions, files and experimental pKa\n{sep}")
    hdr = (f"  {'Molecule':<9s} {'slot':<5s} {'type':<14s} {'step':<8s} "
           f"{'group':<22s} {'acid':<10s} {'base':<10s} {'exp':>5s}")
    print(hdr)
    print("  " + "─" * 96)
    last = None
    for r in rows:
        mol = r["mol"] if r["mol"] != last else ""
        last = r["mol"]
        print(f"  {mol:<9s} {r['slot']:<5s} {r['type']:<14s} {r['step']:<8s} "
              f"{r['group']:<22s} {r['acid']:<10s} {r['base']:<10s} {r['exp']:>5.2f}")
    print(sep)


def _calib_check_dirs(base: Path, sets: dict, only: Optional[list[str]]) -> list[str]:
    """List of folder layout problems (empty = everything present)."""
    probs: list[str] = []
    for mol, spec in sets.items():
        if only and mol not in only:
            continue
        runs = base / mol / "runs"
        if not runs.is_dir():
            probs.append(f"{mol}: {runs} does not exist")
            continue
        names = list(spec["pair"]) if "pair" in spec else \
            [spec["chain"][r] for r in _CALIB_ROLE_ORDER if r in spec["chain"]]
        for nm in names:
            d = runs / nm
            if not d.is_dir():
                probs.append(f"{mol}: missing state folder '{nm}' ({d})")
            elif not (d / core.SUBDIR_SP).is_dir():
                probs.append(f"{mol}: '{nm}' has no {core.SUBDIR_SP}/ (SP not finished?)")
    return probs


def _calib_failed(msg: str) -> dict:
    return {"ok": False, "pKa": None, "method": None, "warnings": [msg]}


def _calib_compute_mol(mol: str, spec: dict, base: Path, T: float,
                       method: str, gcorr_source: str,
                       use_smd: bool = False) -> dict[str, dict]:
    """
    Raw pKa of all transitions for ONE molecule. Uses exactly
    the same pieces as `pka` (collect_mol_data, _build_neutral_macrostate,
    compute_pka), without printing the cycle. Returns {slot: compute_pka_result}.
    """
    config.PC_WORK_ROOT = (base / mol / "runs").resolve()
    wanted = [t["slot"] for t in spec["transitions"]]
    out: dict[str, dict] = {}

    def load(name: str) -> dict:
        return pka_cycle.collect_mol_data(name, verbose=False, gcorr_source=gcorr_source,
                                use_smd=use_smd)

    if "pair" in spec:
        a, b = spec["pair"]
        da, db = load(a), load(b)
        if not (da.get("ok") and db.get("ok")):
            out["pair"] = _calib_failed(
                f"incomplete data: {a} ok={da.get('ok')}, {b} ok={db.get('ok')}")
        else:
            out["pair"] = pka_cycle.compute_pka(da, db, T=T, verbose=False, method=method,
                                      gcorr_source=gcorr_source)
        return out

    ch = spec["chain"]
    D = {role: load(name) for role, name in ch.items()}

    macro = None
    if D["neutral"].get("ok") and D["zwitterion"].get("ok"):
        try:
            taut, macro = pka_cycle._build_neutral_macrostate(
                D["neutral"], D["zwitterion"], ch["neutral"], ch["zwitterion"],
                T, verbose=False, gcorr_source=gcorr_source)
        except pka_cycle.MacrostateError:
            macro = None
        else:
            if taut["conf_D"] is None:   # Neutral form alone, not a calibration point
                macro = None

    def need(*roles) -> Optional[str]:
        miss = [ch[r] for r in roles if r not in D or not D[r].get("ok")]
        return f"states without valid data: {', '.join(miss)}" if miss else None

    if "pKa0" in wanted:
        e = need("protonated") or (None if macro else "R/D macrostate could not be built")
        out["pKa0"] = _calib_failed(e) if e else pka_cycle.compute_pka(
            D["protonated"], macro, T=T, verbose=False, method=method,
            gcorr_source=gcorr_source)
    if "pKa1" in wanted:
        e = need("anion") or (None if macro else "R/D macrostate could not be built")
        out["pKa1"] = _calib_failed(e) if e else pka_cycle.compute_pka(
            macro, D["anion"], T=T, verbose=False, method=method,
            gcorr_source=gcorr_source)
    if "pKa2" in wanted:
        e = need("anion", "dianion")
        out["pKa2"] = _calib_failed(e) if e else pka_cycle.compute_pka(
            D["anion"], D["dianion"], T=T, verbose=False, method=method,
            gcorr_source=gcorr_source)
    return out


def _calib_print_fits(types: list[str], mode: str = "aicc") -> None:
    _prev_n1 = pka_calib.EMPIRICAL_OPTS.get("allow_n1")
    pka_calib.EMPIRICAL_OPTS["allow_n1"] = True   # the table also shows n=1 (marked)
    try:
        _calib_print_fits_inner(types, mode)
    finally:
        pka_calib.EMPIRICAL_OPTS["allow_n1"] = _prev_n1
    print("\n  Note: types with n=1 are NOT applied in `pka` unless --allow-n1; and "
          "each type is only applied to segments of its same charge class "
          "(q_acid→q_base), unless --force-charge-class.")


def _calib_print_fits_inner(types: list[str], mode: str = "aicc") -> None:
    sep = "─" * 100
    print(f"\n{'═' * 100}\n  FIT BY TYPE  (mode {mode}; auto: offset unless range≥1.0 and n≥3; aicc: n≥5, range≥3, ΔAICc>2)\n{'═' * 100}")
    for gsrc in ("harmonic", "goodvibes"):
        shown = False
        for t in types:
            fit = pka_calib.fit_empirical_correction(t, gcorr_source=gsrc, mode=mode)
            if not fit.get("ok"):
                continue
            if not shown:
                print(f"\n  gcorr_source = {gsrc}")
                print(f"  {'type':<14s} {'n':>2s} {'mode':<7s} {'m':>7s} {'b':>8s} "
                      f"{'RMSE':>7s} {'LOO':>7s}  calibrators")
                print("  " + sep)
                shown = True
            rm = "n/a" if core.np.isnan(fit["rmse"]) else f"{fit['rmse']:.3f}"
            lo = "n/a" if core.np.isnan(fit["loo_rmse"]) else f"{fit['loo_rmse']:.3f}"
            print(f"  {t:<14s} {fit['n']:>2d} {fit['mode']:<7s} {fit['slope']:>7.3f} "
                  f"{fit['intercept']:>+8.3f} {rm:>7s} {lo:>7s}  {', '.join(fit['molecules'])}")
            for w in fit["warnings"]:
                print(f"      ⚠  {w}")


def _main_calibrate(argv: "list[str] | None" = None) -> int:
    import copy, csv, datetime, json

    ap = argparse.ArgumentParser(
        prog="maaqc.py calibrate",
        description="Systematic calibration of the pKa cycle: prints the plan of "
                    "transitions (files and exp. pKa), calculates the raw pKa "
                    "of Asp/Glu/Gly/Val/AP with the same chain as `pka`, fits "
                    "a per-type correction and writes calibration.json "
                    "(consumable with `pka --calibration-file`).",
        epilog="""
Expected layout:  <base>/<MOL>/runs/<state>/   (as in `pka --mol`)
  ASPARTIC/runs/{AA,AR,AD,AB}   GLUTAMIC/runs/{GA,GR,GD,GB,GC}
  GLYCINE/runs/{GA,GR,GD,GB}    VALINE/runs/{VA,VR,VD,VB}    AP/runs/{APA,APR}

Examples:
  maaqc.py calibrate --list --base calib
  maaqc.py calibrate --base calib --method direct --gcorr both
  maaqc.py calibrate --base calib --override GLYCINE.neutral=glycine
""",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", default=".", metavar="DIR",
                    help="folder containing ASPARTIC/, GLUTAMIC/, GLYCINE/, "
                         "VALINE/ and AP/ (default: cwd)")
    ap.add_argument("--mols", nargs="+", choices=list(CALIBRATION_SETS), default=None,
                    help="subset of molecules (default: all)")
    ap.add_argument("--list", action="store_true",
                    help="only print the plan and check folders; no calculation")
    ap.add_argument("--method", choices=["auto", "born", "direct"], default="auto",
                    help="compute_pka method (default auto). Use the SAME one "
                         "you will use in M-Gly:Val; it is saved in the JSON.")
    ap.add_argument("--temp", type=float, default=core.T_STD, choices=core.TEMPS_K,
                    help=f"T for the calibration (default {core.T_STD}); the exp. pKa are at 25 °C")
    ap.add_argument("--gcorr", choices=["harmonic", "goodvibes", "both"],
                    default="goodvibes",
                    help="G_corr source (default goodvibes: quasi-RRHO "
                         "correction for soft modes; harmonic remains as a "
                         "sensitivity check, differs ≤0.1 in pKa)")
    ap.add_argument("--spsmd", action=argparse.BooleanOptionalAction, default=True,
                    help="(default: active, as in `pka`; --no-spsmd for CPCM) "
                         "use the SMD SPs (04c_sp_smd) instead of CPCM for E_sp_aq. "
                         "Recommended together with --method direct: the Born "
                         "constants are calibrated for CPCM. Saved in the JSON.")
    ap.add_argument("--override", nargs="*", default=[], metavar="MOL.role=FOLDER",
                    help="renames a state folder, e.g. GLYCINE.neutral=glycine")
    ap.add_argument("--fit-mode", choices=["auto", "linear", "offset", "aicc"],
                    default="aicc",
                    help="mode of the displayed per-type fit (default aicc). "
                         "'aicc': free slope only with n≥5, range≥3 and "
                         "ΔAICc>2 (pka-spec-v1); 'linear': forces linear with "
                         "LOO. RMSE and LOO are printed; the JSON does not change.")
    ap.add_argument("--out", default="calibration.json", metavar="JSON")
    ap.add_argument("--csv", default=None, metavar="CSV",
                    help="also, flat table of transitions in CSV")
    args = ap.parse_args(argv)

    sets = _calib_apply_overrides(CALIBRATION_SETS, args.override)
    rows = _calib_plan_rows(sets, args.mols)
    _calib_print_plan(rows)

    base = Path(args.base).expanduser().resolve()
    probs = _calib_check_dirs(base, sets, args.mols)
    if probs:
        print("\n  ⚠  Problems in the folder layout:")
        for p_ in probs:
            print(f"     · {p_}")
    else:
        print(f"\n  ✔ All state folders exist under {base}")
    if args.list:
        return 0
    if probs:
        print("\n  Only transitions whose states are complete will be calculated.")

    gsources = ["harmonic", "goodvibes"] if args.gcorr == "both" else [args.gcorr]
    if args.spsmd and args.method in ("auto", "born"):
        print("\n  ⚠  SMD with method='%s': the Born constants "
              "(G_HPLUS_AQ_BORN) are calibrated for CPCM. Use "
              "--method direct (and the same method in `pka`) or --no-spsmd." % args.method)
    # results[(mol, slot)][gsrc] = compute_pka result
    results: dict[tuple[str, str], dict[str, dict]] = {}
    for mol, spec in sets.items():
        if args.mols and mol not in args.mols:
            continue
        for gsrc in gsources:
            print(f"\n▸ {mol}  (gcorr_source={gsrc}, method={args.method}, T={args.temp:.2f} K)")
            try:
                res = _calib_compute_mol(mol, spec, base, args.temp, args.method, gsrc,
                                         use_smd=args.spsmd)
            except SystemExit as exc:
                if exc.code == 130:      # Ctrl-C / SIGTERM: do not continue with the queue
                    raise
                res = {t["slot"]: _calib_failed(f"aborted (SystemExit {exc.code})")
                       for t in spec["transitions"]}
            for slot, r in res.items():
                results.setdefault((mol, slot), {})[gsrc] = r

    # ── results table ──────────────────────────────────────────────────────
    methods: set[str] = set()
    out_rows: list[dict] = []
    sep = "═" * 100
    print(f"\n{sep}\n  RAW vs EXPERIMENTAL pKa\n{sep}")
    print(f"  {'Molecule':<9s} {'slot':<5s} {'type':<14s} {'step':<8s} "
          f"{'gcorr':<10s} {'method':<7s} {'calc':>7s} {'exp':>6s} {'calc−exp':>9s}")
    print("  " + "─" * 96)
    for r in rows:
        for gsrc in gsources:
            res = results.get((r["mol"], r["slot"]), {}).get(gsrc)
            ok = bool(res and res.get("ok"))
            calc = res["pKa"] if ok else None
            meth = res.get("method") if res else None
            if ok and meth:
                methods.add(meth)
            err = (calc - r["exp"]) if calc is not None else None
            cs = f"{calc:7.2f}" if calc is not None else "    n/a"
            es = f"{err:+9.2f}" if err is not None else "      n/a"
            print(f"  {r['mol']:<9s} {r['slot']:<5s} {r['type']:<14s} {r['step']:<8s} "
                  f"{gsrc:<10s} {str(meth or '-'):<7s} {cs} {r['exp']:6.2f} {es}")
            if not ok and res:
                for w in res.get("warnings", [])[:2]:
                    print(f"      ⚠  {w}")
            out_rows.append({
                "mol": r["mol"], "slot": r["slot"], "type": r["type"], "step": r["step"],
                "group": r["group"], "acid_files": r["acid"], "base_files": r["base"],
                "gcorr_source": gsrc, "method": meth, "pKa_calc": calc,
                "pKa_exp": r["exp"], "error": err, "ok": ok})

    # Any failed transition -> exit code 1;
    # if none came out ok, do not overwrite a previous --out with calc=None.
    n_failed = sum(1 for row in out_rows if not row["ok"])
    if out_rows and n_failed == len(out_rows):
        print(f"\n  ✖  ERROR: no transition could be computed; {args.out} is left untouched.")
        return 1

    if len(methods) > 1:
        print(f"\n  ⚠  MIXED METHODS in the calibration: {sorted(methods)}. "
              f"G(H⁺,aq) differs between 'born' and 'direct': force --method so "
              f"that all transitions use the same one.")
    method_resolved = (next(iter(methods)) if len(methods) == 1
                       else ("mixed" if methods else args.method))

    # ── Updated EMPIRICAL_CALIBRATION ──────────────────────────────────
    cal = copy.deepcopy(pka_calib.EMPIRICAL_CALIBRATION)
    for _pts in cal.values():       # the embedded calc values are stale: only those from this run are valid
        for _pt in _pts:
            _pt["calc_harmonic"] = _pt["calc_goodvibes"] = None
    for r in rows:
        pts = cal.setdefault(r["type"], [])
        pt = next((p_ for p_ in pts if p_["mol"] == r["label"]), None)
        if pt is None:
            pt = {"mol": r["label"], "calc_harmonic": None, "calc_goodvibes": None,
                  "exp": r["exp"], "exp_ref": _CALIB_REF_AA}
            pts.append(pt)
        pt["exp"] = r["exp"]
        for gsrc in gsources:
            res = results.get((r["mol"], r["slot"]), {}).get(gsrc)
            if res and res.get("ok"):
                pt[f"calc_{gsrc}"] = round(float(res["pKa"]), 3)
    # Partial run (--mols subset or a single --gcorr) over an existing --out:
    # merge instead of wiping the calibrators this run did not recompute.
    gcorr_meta = gsources
    outp = Path(args.out).expanduser()
    partial = (bool(args.mols) and set(args.mols) != set(sets)) or \
        set(gsources) != {"harmonic", "goodvibes"}
    if partial and outp.exists():
        try:
            old = json.loads(outp.read_text(encoding="utf-8"))
            old_cal = old["EMPIRICAL_CALIBRATION"]
            old_meta = old.get("meta", {})
        except (OSError, ValueError, KeyError, TypeError) as exc:
            old = None
            print(f"\n  ⚠  Partial run: could not read {outp} ({exc}); "
                  f"it will be overwritten without merging.")
        if old is not None:
            new_meta = {"T": args.temp, "method_requested": args.method,
                        "solvent_model": "SMD" if args.spsmd else "CPCM"}
            # Calibrators from another dataset or another G(H+,aq) reference
            # (born vs direct) must not be mixed. method_resolved is only
            # compared when this run resolved a single method, so an all-failed
            # partial run still keeps the old values.
            if old_meta.get("base") is not None:
                new_meta["base"] = str(base)
            if old_meta.get("method_resolved") is not None and \
                    len(methods) == 1:
                new_meta["method_resolved"] = method_resolved
            diff = {k: (old_meta.get(k), v) for k, v in new_meta.items()
                    if old_meta.get(k) != v}
            if diff:
                print(f"\n  ⚠  Partial run: {outp} was made with different settings "
                      f"{diff} (old, new); not merging, it will be overwritten.")
            else:
                kept = []
                for typ, old_pts in old_cal.items():
                    pts = cal.setdefault(typ, [])
                    for op in old_pts:
                        pt = next((p_ for p_ in pts if p_["mol"] == op.get("mol")), None)
                        if pt is None:
                            pts.append(copy.deepcopy(op))
                            kept += [f"{typ}/{op.get('mol')}/{g}" for g in ("harmonic", "goodvibes")
                                     if op.get(f"calc_{g}") is not None]
                            continue
                        for g in ("harmonic", "goodvibes"):
                            key = f"calc_{g}"
                            if pt.get(key) is None and op.get(key) is not None:
                                pt[key] = op[key]
                                kept.append(f"{typ}/{pt['mol']}/{g}")
                done = {(p_["mol"], p_["slot"], p_["gcorr_source"]) for p_ in out_rows}
                out_rows.extend(p_ for p_ in old.get("points", [])
                                if (p_.get("mol"), p_.get("slot"), p_.get("gcorr_source"))
                                not in done)
                if not methods and old_meta.get("method_resolved"):
                    method_resolved = old_meta["method_resolved"]
                old_g = old_meta.get("gcorr") or []
                gcorr_meta = [g for g in ("harmonic", "goodvibes")
                              if g in gsources or g in old_g]
                if kept:
                    print(f"\n  Partial run: kept {len(kept)} calibrator value(s) "
                          f"from {outp} that this run did not (successfully) recompute:")
                    for k in kept:
                        print(f"     · {k}")
    # Install in memory so the fits below use these values.
    pka_calib.EMPIRICAL_CALIBRATION.clear()
    pka_calib.EMPIRICAL_CALIBRATION.update(cal)
    _calib_print_fits(list(cal), args.fit_mode)

    blob = {
        "meta": {"created": datetime.datetime.now().isoformat(timespec="seconds"),
                 "T": args.temp, "method_requested": args.method,
                 "method_resolved": method_resolved, "gcorr": gcorr_meta,
                 "base": str(base), "script": "maaqc.py calibrate",
                 "solvent_model": "SMD" if args.spsmd else "CPCM",
                 "freq_source": sorted(core.FREQ_SUBDIRS_READ),
                 "constants": runmeta.pka_constants(),
                 "note": "exp. pKa at 25 °C; see exp_ref of each point"},
        "points": out_rows,
        "EMPIRICAL_CALIBRATION": cal,
    }
    jobio.atomic_write(outp, json.dumps(blob, indent=2, ensure_ascii=False))
    print(f"\n  → {outp.resolve()}")
    states = [base / mol / "runs" / name for mol, spec in sets.items()
              if not args.mols or mol in args.mols
              for name in (spec["pair"] if "pair" in spec else spec["chain"].values())]
    runmeta.write_run_meta(outp.with_suffix(".meta.json"), "calibrate", argv, vars(args), states)
    if args.csv:
        with open(args.csv, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out_rows[0]))
            w.writeheader()
            w.writerows(out_rows)
        print(f"  → {Path(args.csv).resolve()}")
    print("\n  Usage for M-Gly:Val:\n"
          f"    maaqc.py pka --mol MGLYVAL --protonated A --neutral R --zwitterion D \\\n"
          f"        --anion B --dianion C --method {method_resolved if method_resolved != 'mixed' else '<born|direct>'} \\\n"
          f"        --calibration-file {outp} \\\n"
          f"        --empirical-correction pKa0=carboxyl,pKa1=carboxyl_2,pKa2=amino_dianion\n")
    return 1 if n_failed else 0
