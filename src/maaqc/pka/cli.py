"""maaqc.pka.cli -- the `pka` subcommand: run logger, classic / extended /
comparison drivers and the GoodVibes cross-check."""
from __future__ import annotations

import argparse
import logging
import os
import subprocess
import sys
from datetime import datetime as _dt_datetime
from pathlib import Path
from typing import Optional

from maaqc import config
from maaqc import core
from maaqc import runmeta
from maaqc import thermo
from maaqc.pka import calib as pka_calib
from maaqc.pka import cycle as pka_cycle
from maaqc.pka import montecarlo as pka_mc
from maaqc.pka import report as pka_report


# ─────────────────────────────────────────────
#  ENTRY POINT
# ─────────────────────────────────────────────

class _Tee:
    """
    Duplicates every write to an original stream (console stdout/stderr)
    and also to a .log file on disk. Uses an immediate flush() on every
    write() so the .log stays complete even if the process dies halfway
    through (ORCA crashes, Ctrl+C, etc.) instead of being lost in the
    buffer.
    """

    def __init__(self, primary, logfile):
        self._primary = primary
        self._logfile = logfile

    def write(self, data):
        self._primary.write(data)
        self._logfile.write(data)
        self._logfile.flush()
        return len(data)

    def flush(self):
        self._primary.flush()
        self._logfile.flush()

    def isatty(self):
        return self._primary.isatty()


def _setup_run_logger(work_root: Path, argv: list[str]):
    """
    Prepares a COMPLETE, EXCLUSIVE .log for this run.

    Location: <mol_folder>/logs/, i.e. one level above runs/
    (the group folder determined by --mol / --work-root), so that
    the logs of every run on the same molecule stay
    together and separate from another molecule's.

    Name: run_<timestamp with microseconds>_pid<PID>.log -- this way,
    no matter how many times or in which modes/configurations the
    script is run (even if two runs are launched almost at the same time),
    each invocation gets its own file and none overwrites
    another.

    Redirects sys.stdout and sys.stderr through _Tee, so that EVERYTHING
    the script already prints (including the Born cycle's verbose
    detail, which is now the default behavior) also gets
    dumped to the .log, without having to touch every print() in the
    code.

    Returns (log_path, log_file, orig_stdout, orig_stderr) so the
    caller can properly close/restore everything in a finally.
    """
    group_dir = work_root.parent  # molecule's folder (e.g. <cwd>/MGLYVAL/)
    log_dir = group_dir / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)

    ts = _dt_datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    log_path = log_dir / f"run_{ts}_pid{os.getpid()}.log"

    log_file = open(log_path, "w", encoding="utf-8")
    log_file.write("═" * 74 + "\n")
    log_file.write("  protonation_cycle.py — full run log\n")
    log_file.write(f"  date     : {_dt_datetime.now().isoformat(timespec='seconds')}\n")
    log_file.write(f"  cwd      : {Path.cwd()}\n")
    log_file.write(f"  work_root: {work_root}\n")
    log_file.write(f"  command  : {' '.join(argv)}\n")
    log_file.write("═" * 74 + "\n\n")
    log_file.flush()

    orig_stdout, orig_stderr = sys.stdout, sys.stderr
    sys.stdout = _Tee(orig_stdout, log_file)
    sys.stderr = _Tee(orig_stderr, log_file)

    return log_path, log_file, orig_stdout, orig_stderr


# pKa requested but not computed in this
# `pka` run; _main_pka() returns exit code 1 if it ends up > 0.
_FAILED_PKA = 0


def _count_failed_pka(*results) -> None:
    """Count each requested pKa (result not None) that did not come out ok,
    or that did with an incomplete macrostate ("degraded")."""
    global _FAILED_PKA
    _FAILED_PKA += sum(1 for r in results
                       if r is not None and (not r.get("ok") or r.get("degraded")))


def _main_pka(argv: "list[str] | None" = None) -> int:
    parser = argparse.ArgumentParser(
        prog="maaqc.py pka",
        description="pKa thermodynamic cycle and Boltzmann distribution "
                    "between protonation states (Born cycle, Ho & Coote 2010).",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # The three classic states (pKa1 + pKa2 + distribution):
  maaqc.py pka \\
      --mol MGLYVAL --neutral R --anion B --dianion C

  # Just pKa1:
  maaqc.py pka --mol MGLYVAL --neutral R --anion B

  # Full 5-state chain with cation and zwitterion (R's tautomer):
  maaqc.py pka \\
      --mol MGLYVAL \\
      --neutral R --anion B --dianion C --protonated A --zwitterion D \\
      --ph 7 --method direct --export xlsx --plot --verbose

  # With export, plots and the Antarctic reference pH:
  maaqc.py pka \\
      --mol SHINORINE --neutral R --anion B --dianion C \\
      --ph 8.1 --export xlsx --plot --verbose
        """,
    )

    parser.add_argument("--neutral",    metavar="DIR",
                        help="Folder in runs/ for the neutral R (q=0), e.g. 'R'")
    parser.add_argument("--anion",      metavar="DIR",
                        help="Folder in runs/ for the anion B (q=−1), e.g. 'B'")
    parser.add_argument("--dianion",    metavar="DIR",
                        help="Folder in runs/ for the dianion C (q=−2), e.g. 'C'")
    parser.add_argument("--protonated", metavar="DIR",
                        help="Folder in runs/ for the protonated cation A (q=+1), "
                             "e.g. 'A'. OPTIONAL: only has an effect together with "
                             "--zwitterion. If omitted, pKa₀ is not computed and the "
                             "chain starts at the neutral/zwitterion macrostate.")
    parser.add_argument("--zwitterion", metavar="DIR",
                        help="Folder in runs/ for the zwitterion D -- a TAUTOMER of "
                             "--neutral (same q=0, same atoms), e.g. 'D'. "
                             "Activates the extended chain; also requires "
                             "--neutral. --protonated is optional within this "
                             "chain.")
    parser.add_argument("--mol", metavar="MOL", default=None,
                        help="Name of the molecule's folder inside the "
                             "current directory, e.g. 'MGLYVAL' or 'SHINORINE'. "
                             "Used to build the default path: "
                             "<cwd>/<MOL>/runs. Ignored if --work-root is passed.")
    parser.add_argument("--work-root", metavar="DIR", default=None,
                        help="Explicit path to the runs/ folder that contains the "
                             "states (default: <cwd>/<MOL>/runs using --mol, "
                             "e.g. /path/to/project/MGLYVAL/runs). If passed, it takes "
                             "priority over --mol.")
    parser.add_argument("--ph",       type=float, default=thermo.PH_ANTARCTIC,
                        help=f"Reference pH for the distribution "
                             f"(default: {thermo.PH_ANTARCTIC}, Antarctic seawater)")
    parser.add_argument("--ph-range", nargs=2, type=float, default=[0.0, 14.0],
                        metavar=("pH_MIN", "pH_MAX"),
                        help="pH range for the diagram (default: 0 14)")
    parser.add_argument("--ph-step",  type=float, default=0.1,
                        help="pH axis step (default: 0.1)")
    parser.add_argument("--method",   choices=["auto", "born", "direct"], default="auto",
                        help="Method for ΔG_aq: 'born' (full cycle, requires "
                             "a gas-phase SP), 'direct' (aqueous energy only, no gas-phase "
                             "SP), 'auto' uses born if a gas-phase SP exists and otherwise falls "
                             "back to direct (default: auto). Steps involving the "
                             "neutral/zwitterion macrostate (with --protonated/"
                             "--zwitterion) always use 'direct'.")
    parser.add_argument("--spsmd", action=argparse.BooleanOptionalAction, default=True,
                        help="(default: on; --no-spsmd for CPCM) "
                             "Uses the SP energies with SMD(water) "
                             "(04c_sp_smd/conf_NNN/sp_smd.out, computed with "
                             "pipeline.py --spsmd) as the aqueous SP energy instead of "
                             "the normal CPCM(water) ones (04_sp/conf_NNN/sp.out) for "
                             "ALL states of this run (neutral, anion, "
                             "dianion, cation, zwitterion). No mixing -- if a "
                             "conformer has no SP_SMD computed, it is left with "
                             "E_sp_aq=NaN and excluded from the ensemble/best_conf "
                             "(same behavior as a missing gas-phase SP). "
                             "With method='born' a warning is issued: the "
                             "Born cycle's constants were calibrated against "
                             "CPCM, not SMD; combining with "
                             "--method direct is recommended.")
    parser.add_argument("--temp",     type=float, default=core.T_STD, choices=core.TEMPS_K,
                        help=f"Temperature T (K) for the reported pKa (default: "
                             f"{core.T_STD} K, standard). Restricted to {core.TEMPS_K} because "
                             f"G_boltz (used in the steps with the "
                             f"neutral/zwitterion macrostate, --protonated/--zwitterion) is only "
                             f"tabulated at those 4 T's; requesting another T silently "
                             f"degrades those steps to a single conformer instead "
                             f"of the Boltzmann ensemble. Useful for reporting the "
                             f"pKa at the Antarctic seawater T (274.15 K) instead "
                             f"of the standard 298.15 K. See also the scan of "
                             f"the 4 T's that is always printed as a diagnostic.")
    parser.add_argument("--export",   choices=["csv", "xlsx", "both"], default=None,
                        help="Export results")
    parser.add_argument("--plot",     action="store_true",
                        help="Generate distribution and conformational Boltzmann plots")
    parser.add_argument("--verbose",  action=argparse.BooleanOptionalAction, default=True,
                        help="Show the Born cycle's detailed contributions "
                             "(default: on). Use --no-verbose for the "
                             "summarized mode. The run's .log (see --mol) always "
                             "saves EVERYTHING printed, regardless of this flag.")
    parser.add_argument("--goodvibes", action=argparse.BooleanOptionalAction, default=True,
                        help="(default: on; --no-goodvibes for harmonic only) "
                             "Runs the COMPLETE cycle twice: once with the "
                             "standard harmonic G_corr from NumFreq (RRHO, exactly as "
                             "ORCA reports it) and again with GoodVibes's "
                             "quasi-harmonic correction (Grimme's mRRHO for the low-"
                             "frequency modes), and finally compares how much the "
                             "pKa's and the species fractions change. Requires the "
                             "'goodvibes' binary installed "
                             "(pip install goodvibes==4.3.0; see MAAQC_GV_PYTHON).")
    parser.add_argument("--gv-cutoff", type=float, default=config.GV_CUTOFF, metavar="CM-1",
                        help=f"GoodVibes's frequency cutoff in cm⁻¹ "
                             f"(default: {config.GV_CUTOFF:.0f})")
    parser.add_argument("--gv-qs", choices=["grimme", "truhlar"], default=config.GV_QS,
                        help=f"GoodVibes's quasi-harmonic entropy interpolation "
                             f"method (default: {config.GV_QS})")
    parser.add_argument("--gv-qh", action="store_true",
                        help="In addition to entropy, also applies the "
                             "Head-Gordon quasi-harmonic correction to the enthalpy "
                             "(default: entropy only, the more relevant one)")
    parser.add_argument("--montecarlo", action="store_true",
                        help="Propagates uncertainty by Monte Carlo through "
                             "the whole pKa chain (see --mc-*), preserving "
                             "the physical correlation of G(H⁺,aq) between pKa0/pKa1/"
                             "pKa2. Prints mean±std/CI95 alongside the "
                             "deterministic value and, if --export is also "
                             "passed, adds the raw samples and the species "
                             "distribution's confidence bands.")
    parser.add_argument("--mc-samples", type=int, default=10_000, metavar="N",
                        help="Number of Monte Carlo samples (default: 10000)")
    parser.add_argument("--mc-sigma-elec", type=float, default=0.5, metavar="KCAL",
                        help="Assumed σ for the electronic SP energy per "
                             "state, in kcal/mol (default: 0.5, typical for "
                             "ωB97X-D3/def2-TZVPD)")
    parser.add_argument("--mc-sigma-gcorr", type=float, default=0.4, metavar="KCAL",
                        help="Assumed σ for the thermal correction G_corr per "
                             "state, in kcal/mol (default: 0.4; higher if "
                             "n_imag>0 or gcorr_source='harmonic' instead of mRRHO)")
    parser.add_argument("--mc-sigma-hplus", type=float, default=2.5, metavar="KCAL",
                        help="Assumed σ for G(H⁺,aq) -- typical spread among "
                             "literature values (consistent total G(H⁺,aq) "
                             "−270.29; ΔG_solv only: Kelly-Cramer-Truhlar −265.9, "
                             "Pliego-Riveros −264.61, Zhan-Dixon ≈−262.4; "
                             "default: 2.5). This is systematic and is shared "
                             "across the chain's three pKa's; it is not sampled "
                             "independently per segment.")
    parser.add_argument("--mc-seed", type=int, default=None, metavar="N",
                        help="Seed for Monte Carlo reproducibility "
                             "(default: unset)")
    parser.add_argument("--mc-calibrated", action="store_true",
                        help="With --montecarlo and --empirical-correction: the MC "
                             "samples the calibration error (intercept "
                             "t_{n−1}·s_LOO) in the corrected segments, instead "
                             "of σ_H⁺/σ_elec/σ_gcorr (classes with n<CALIB_MIN_N "
                             "fall back to the raw MC with a warning). Uses --mc-seed and "
                             "--mc-samples.")
    parser.add_argument("--extra-micro", action="append", default=[], metavar="DIR",
                        help="Additional neutral microstate of the R/D macrostate "
                             "(same charge and atom count as --neutral; loaded "
                             "like --neutral). Repeatable. Extended chain only "
                             "(--protonated/--zwitterion). E.g.: MGLYVAL's D′.")
    parser.add_argument("--degeneracy", action="append", default=[], metavar="NAME=g",
                        help="Degeneracy g>0 of a microstate of the macrostate "
                             "(NAME = --neutral, --zwitterion or an --extra-micro). "
                             "Repeatable. Enters as g·exp(−G/RT); default 1.")
    parser.add_argument("--pair", nargs=2, metavar=("ACID", "BASE"), default=None,
                        help="Pair mode: computes a SINGLE pKa between two "
                             "runs/ folders (acid → base + H⁺), with no chain or "
                             "macrostate. Intended for AP: --pair APA APR. "
                             "Incompatible with --neutral/--anion/--dianion/"
                             "--protonated/--zwitterion. The correction is requested "
                             "with --empirical-correction pair=pyridinium, but that "
                             f"type has only n=1 calibration point and is rejected "
                             f"by default (n<CALIB_MIN_N={pka_calib.CALIB_MIN_N}); pass "
                             f"--allow-n1 to apply it.")
    parser.add_argument("--calibration-file", metavar="JSON", default=None,
                        help="calibration.json generated by `maaqc.py calibrate`: "
                             "replaces, per type, the embedded EMPIRICAL_CALIBRATION "
                             "table. Warns if --method or --temp differ from those "
                             "used when calibrating.")
    parser.add_argument("--empirical-correction", metavar="pKaN=TYPE[,pKaN=TYPE...]",
                        default=None,
help="Applies the calibrated empirical correction (see "
                             "EMPIRICAL_CALIBRATION) to the indicated slots. "
                             "Format: 'pKa0=carboxyl,pKa1=carboxyl_2,"
                             "pKa2=amino_dianion' (with --pair: 'pair=pyridinium', "
                             "rejected by default without --allow-n1; see --pair). "
                             "Types: 'carboxyl' [1st COOH, +1→0], 'carboxyl_2' "
                             "[2nd COOH, 0→−1], 'amino' [NH₃⁺ with no neighboring charge, "
                             "0→−1], 'amino_dianion' [NH₃⁺ with 2×COO⁻, −1→−2], "
                             "'pyridinium' [aromatic N–H⁺, +1→0, AP]. The corrected "
                             "pKa replaces the raw one in the distribution, the "
                             "pI and the plots; the raw one is still printed and "
                             "exported. Without this flag there is no correction.")
    parser.add_argument("--empirical-correction-mode",
                        choices=["auto", "linear", "offset", "aicc"], default="aicc",
                        help="Fitting mode of --empirical-correction (see "
                             "fit_empirical_correction()). 'aicc' (default): "
                             "pka-spec-v1 criterion (linear only with n≥5, "
                             "range≥3, and ΔAICc>2; otherwise offset); 'linear' "
                             "forces linear LOO. 'auto': "
                             "linear regression if there are ≥3 calibration "
                             "points for that type, a pure offset "
                             "if there are exactly 2 (recommended -- with 2 "
                             "points a regression's slope is not "
                             "verified).")
    parser.add_argument("--allow-n1", action="store_true",
                        help="Allows --empirical-correction with types calibrated "
                             "with a SINGLE point (exact fit, no validation). "
                             "By default n≥2 is required.")
    parser.add_argument("--allow-below-min", action="store_true",
                        help=f"Applies --empirical-correction to classes with fewer "
                             f"than CALIB_MIN_N={pka_calib.CALIB_MIN_N} calibrators (n≥2). "
                             f"Only as a sensitivity analysis: the "
                             f"primary specification reports them uncalibrated.")
    parser.add_argument("--allow-builtin-calibration", action="store_true",
                        help="Allows --empirical-correction with the embedded "
                             "EMPIRICAL_CALIBRATION table (OBSOLETE) when there is "
                             "no --calibration-file nor calibration/"
                             "calibration_v4.json (cwd or the one bundled with "
                             "the package). Not recommended.")
    parser.add_argument("--force-charge-class", action="store_true",
                        help="Applies --empirical-correction's type even if the "
                             "segment's charge class (q_acid→q_base) does not "
                             "match the calibrator's (not recommended: "
                             "CPCM's bias grows with the anion's charge).")
    args = parser.parse_args(argv)
    pka_calib.EMPIRICAL_OPTS["allow_n1"] = bool(args.allow_n1)
    pka_calib.EMPIRICAL_OPTS["allow_below_min"] = bool(args.allow_below_min)
    pka_calib.EMPIRICAL_OPTS["force_class"] = bool(args.force_charge_class)

    # Without --mc-seed, the MC is determined by a seed that is not
    # saved and the run cannot be reproduced. If missing, one is drawn
    # from SeedSequence().entropy, used, and printed/logged so it can be
    # repeated with --mc-seed N. With an explicit seed nothing changes.
    if args.montecarlo and args.mc_seed is None:
        args.mc_seed = int(core.np.random.SeedSequence().entropy)
        print(f"  (no --mc-seed: using seed {args.mc_seed} "
              f"for this Monte Carlo -- pass --mc-seed {args.mc_seed} "
              f"to reproduce it)")
        logging.getLogger("maaqc").info(f"MC seed (no --mc-seed): {args.mc_seed}")

    _calib_path = pka_calib.resolve_calibration_source(
        args.calibration_file, args.empirical_correction,
        allow_builtin=args.allow_builtin_calibration)
    if _calib_path is not None:
        if not _calib_path.is_file():
            raise SystemExit(f"ERROR: --calibration-file: {_calib_path} does not exist")
        pka_calib._log_calibration_source_once(_calib_path)
        _meta = pka_calib.load_calibration_file(_calib_path)
        _cm, _ct = _meta.get("method_resolved"), _meta.get("T")
        if _cm and args.method not in ("auto", _cm):
            print(f"WARNING: the calibration was done with method='{_cm}' and you are "
                  f"running --method {args.method}: they use different "
                  f"G(H⁺,aq) references; the correction is not transferable.",
                  file=sys.stderr)
        _csm = _meta.get("solvent_model", "CPCM")
        _rsm = "SMD" if getattr(args, "spsmd", False) else "CPCM"
        if _csm != _rsm:
            print(f"WARNING: the calibration uses {_csm} and you are running with "
                  f"{_rsm}: the solvation bias is not transferable.",
                  file=sys.stderr)
        if _ct is not None and abs(float(_ct) - float(args.temp)) > 1e-6:
            print(f"WARNING: the calibration is at T={_ct} K and you are running at "
                  f"T={args.temp} K; the empirical correction was only fitted at "
                  f"the calibration T.", file=sys.stderr)
        _now = runmeta.pka_constants()
        _diff = {k: (v, _now[k]) for k, v in (_meta.get("constants") or {}).items()
                 if not k.startswith("GV_") and k in _now and _now[k] != v}
        if _diff:
            print(f"WARNING: the calibration was computed with other constants "
                  f"{_diff} (calibration, now): recalibrate.", file=sys.stderr)
        _cg = _meta.get("gcorr")
        _used = ["harmonic"] + (["goodvibes"] if args.goodvibes else [])
        if _cg and any(g not in _cg for g in _used):
            print(f"WARNING: the calibration was computed with gcorr={_cg} and `pka` uses "
                  f"gcorr_source={_used} (use --no-goodvibes or recalibrate with --gcorr both).",
                  file=sys.stderr)

    args.empirical_correction_spec = pka_calib._parse_empirical_correction_spec(
        args.empirical_correction)

    config.GV_CUTOFF = args.gv_cutoff
    config.GV_QS     = args.gv_qs
    config.GV_QH     = args.gv_qh
    if args.work_root:
        config.PC_WORK_ROOT = Path(args.work_root).expanduser().resolve()
    elif args.mol:
        config.PC_WORK_ROOT = (Path.cwd() / args.mol / "runs").resolve()
    else:
        parser.error(
            "You must specify --mol MOL (e.g. --mol MGLYVAL) or, alternatively, "
            "--work-root /path/to/runs. ./runs in the current directory is no longer assumed, "
            "because several molecules (MGLYVAL, SHINORINE, etc.) now coexist under "
            "the same project folder."
        )
    if not config.PC_WORK_ROOT.exists():
        parser.error(
            f"The runs/ folder does not exist: {config.PC_WORK_ROOT}\n"
            f"Check that molecule '{args.mol}' exists under {Path.cwd()} "
            f"(expected {Path.cwd() / (args.mol or '<MOL>') / 'runs'}), "
            f"or use --work-root /path/to/runs to point to the right one."
        )

    # Pair mode: mutually exclusive with the chain
    if args.pair:
        _chain_flags = [n for n, v in (("--neutral", args.neutral), ("--anion", args.anion),
                                       ("--dianion", args.dianion),
                                       ("--protonated", args.protonated),
                                       ("--zwitterion", args.zwitterion)) if v is not None]
        if _chain_flags:
            parser.error("--pair is incompatible with " + ", ".join(_chain_flags))

    # Verify that at least one pair of states was passed
    if not args.pair and args.neutral is None and args.anion is None:
        parser.error("You must provide at least --neutral and --anion (or use --pair).")

    # The protonated cation A⁺ (--protonated) is OPTIONAL within the extended
    # chain: if not passed, pKa₀ is simply omitted and the distribution
    # starts at the neutral/zwitterion macrostate. The only thing that activates
    # extended mode (with the R⇌D tautomer) is --zwitterion.
    use_extended = args.zwitterion is not None
    if use_extended:
        missing = [name for name, val in
                   [("--zwitterion", args.zwitterion), ("--neutral", args.neutral)]
                   if val is None]
        if missing:
            parser.error(
                "The extended chain (zwitterion) requires --zwitterion and "
                "--neutral simultaneously. Missing: " + ", ".join(missing) + ". "
                "--protonated (cation A⁺, q=+1) is optional: if omitted, "
                "pKa₀ is simply not computed and the chain starts at the "
                "neutral/zwitterion macrostate."
            )
    elif args.protonated is not None and not args.pair:
        parser.error(
            "--protonated (cation A⁺) only makes sense together with "
            "--zwitterion (extended chain); it is not used for the classic 3-"
            "state chain. Add --zwitterion or remove --protonated."
        )

    # Provenance header logged to pka.log: same "prog + args" shape main()
    # used to build via sys.argv rewriting.
    _pka_argv = ["maaqc.py pka", *(sys.argv[1:] if argv is None else argv)]
    log_path, log_file, orig_stdout, orig_stderr = _setup_run_logger(config.PC_WORK_ROOT, _pka_argv)

    global _FAILED_PKA
    _FAILED_PKA = 0
    try:
        print("\n" + "═" * 74)
        print("  PROTONATION CYCLE  —  FAE-MAA")
        print("═" * 74)
        if args.mol:
            print(f"  molecule : {args.mol}")
        print(f"  runs/ : {config.PC_WORK_ROOT}")
        print(f"  log   : {log_path}")
        _desv = ([] if args.spsmd else ["CPCM instead of SMD (--no-spsmd)"]) \
              + ([] if args.goodvibes else ["harmonic instead of qh-GoodVibes (--no-goodvibes)"]) \
              + ([] if args.temp == core.T_STD else [f"T={args.temp:g} K"])
        if _desv:
            print("  ⚠  sensitivity analysis, not the primary protocol "
                  "(METHODS §11): " + "; ".join(_desv))

        if args.pair:
            _run_pair(args, "harmonic")
            if args.goodvibes:
                print("\n" + "═" * 74 + "\n  SECOND PASS: gcorr_source=goodvibes\n" + "═" * 74)
                _run_pair(args, "goodvibes")
        elif args.goodvibes:
            _run_comparison(args, use_extended)
        elif use_extended:
            _run_extended(args)
        else:
            _run_classic(args)
        _states = args.pair or [args.neutral, args.anion, args.dianion, args.protonated,
                                args.zwitterion, *(args.extra_micro or [])]
        _meta_path = log_path.with_suffix(".meta.json")
        runmeta.write_run_meta(_meta_path, "pka", argv, vars(args),
                               [config.PC_WORK_ROOT / s for s in _states if s],
                               calibration=_calib_path)
        print(f"  provenance: {_meta_path}")
    finally:
        # Restore the original stdout/stderr and close this run's .log
        # BEFORE exiting, regardless of whether it finished well or with an error
        # (this way an exception or a Ctrl+C also get logged).
        sys.stdout, sys.stderr = orig_stdout, orig_stderr
        print(f"\n  (this run's full log saved to: {log_path})\n")
        log_file.close()
    return 1 if _FAILED_PKA else 0


def _output_suffix(args, gcorr_source: str) -> str:
    """File-stem suffix for --export/--plot outputs of one pass.

    The primary protocol (qh-GoodVibes + SMD) keeps the historical bare
    names; sensitivity passes get "_harmonic" and/or "_nospsmd" so the
    harmonic pass of the default comparison run, or a --no-spsmd run, no
    longer overwrites the primary results.
    """
    return (("_harmonic" if gcorr_source == "harmonic" else "")
            + ("" if args.spsmd else "_nospsmd"))


def _run_pair(args, gcorr_source: str = "harmonic"):
    """
    Pair mode: a SINGLE pKa HA → A⁻ + H⁺ between two folders (e.g. AP:
    --pair APA APR). Does not build a chain or a macrostate. The empirical
    correction is requested with --empirical-correction pair=<type>.
    """
    acid, base = args.pair
    print(f"\n▸ Loading acid: {acid}")
    data_a = pka_cycle.collect_mol_data(acid, verbose=args.verbose,
                              gcorr_source=gcorr_source, use_smd=args.spsmd)
    pka_report.print_mol_summary(data_a, verbose=args.verbose)
    print(f"\n▸ Loading base: {base}")
    data_b = pka_cycle.collect_mol_data(base, verbose=args.verbose,
                              gcorr_source=gcorr_source, use_smd=args.spsmd)
    pka_report.print_mol_summary(data_b, verbose=args.verbose)

    print(f"\n▸ Computing pKa  ({acid} → {base} + H⁺)  @ T={args.temp:.2f} K")
    res = pka_cycle.compute_pka(data_a, data_b, T=args.temp, verbose=args.verbose,
                      method=args.method, gcorr_source=gcorr_source)
    _count_failed_pka(res)
    label = f"pKa ({acid}→{base})"
    pka_report.print_pka_summary([(res, label)])

    ec_spec = getattr(args, "empirical_correction_spec", {}) or {}
    if "pair" in ec_spec:
        raw = res["pKa"] if (res and res["ok"]) else None
        corr = pka_calib.apply_empirical_correction(raw, ec_spec["pair"],
                                          gcorr_source=gcorr_source,
                                          mode=getattr(args, "empirical_correction_mode", "aicc"),
                                          pka_result=res)
        pka_calib._print_empirical_correction(corr, label)
    return {"pka": res}


def _apply_empirical_corrections(args, gcorr_source: str, sites: list) -> dict:
    """
    Applies --empirical-correction to each segment of `sites` = [(key "pKa1",
    label, pka_result)], prints the blocks and the note, and leaves pKa_raw /
    pKa_corrected / correction on each corrected pka_result. Returns
    {key: corr | None} (None if no correction was requested for that key).
    """
    ec_spec = getattr(args, "empirical_correction_spec", {}) or {}
    ec_mode = getattr(args, "empirical_correction_mode", "aicc")
    corrs = {key: None for key, _, _ in sites}
    if not ec_spec:
        return corrs
    for key, _, pka_result in sites:
        if key in ec_spec:
            raw = pka_result["pKa"] if (pka_result and pka_result["ok"]) else None
            corrs[key] = pka_calib.apply_empirical_correction(raw, ec_spec[key],
                                                    gcorr_source=gcorr_source, mode=ec_mode,
                                                    pka_result=pka_result)
    for key, label, _ in sites:
        pka_calib._print_empirical_correction(corrs[key], label)
    if any(c and c.get("ok") for c in corrs.values()):
        print("\n  Note: the species distribution, the pI and the "
              "plots from here on use the EMPIRICALLY CORRECTED "
              "pKa's where correction was requested (see above). "
              "The temperature scan (above) still shows "
              "uncorrected RAW Born/CPCM values: the empirical "
              "calibration was only fitted at T=298.15 K. " + ((
              "If you are also using "
              "--montecarlo, that uncertainty propagation runs "
              "over the raw Born cycle (it does not know about the "
              "empirical correction); add the calibration RMSE reported "
              "above as a separate source of systematic error."
              ) if not args.mc_calibrated else (
              "With --mc-calibrated the MC samples the calibration error "
              "(intercept t_{n−1}·s_LOO) in the corrected segments; those with "
              "n<CALIB_MIN_N fall back to the raw MC (see warnings above).")
              ))
    for key, _, pka_result in sites:
        c = corrs[key]
        if c and c.get("ok") and pka_result is not None:
            pka_result["pKa_raw"] = c["pKa_raw"]
            pka_result["pKa_corrected"] = c["pKa_corrected"]
            pka_result["correction"] = c
    return corrs


def _run_classic(args, gcorr_source: str = "harmonic"):
    """
    Original 3-state chain: neutral → anion → dianion.

    gcorr_source controls where G_corr comes from for ALL states:
      "harmonic"  → pure RRHO from NumFreq (default, original behavior)
      "goodvibes" → GoodVibes quasi-harmonic mRRHO (see --goodvibes)

    Returns a dict with the key results (pKa1, pKa2, df_dist, ...) so
    that _run_comparison() can tell the two passes apart.
    """
    data_neutral = data_anion = data_dianion = None

    if args.neutral:
        print(f"\n▸ Loading neutral state: {args.neutral}")
        data_neutral = pka_cycle.collect_mol_data(args.neutral, verbose=args.verbose,
                                        gcorr_source=gcorr_source, use_smd=args.spsmd)
        pka_report.print_mol_summary(data_neutral, verbose=args.verbose)

    if args.anion:
        print(f"\n▸ Loading anion: {args.anion}")
        data_anion = pka_cycle.collect_mol_data(args.anion, verbose=args.verbose,
                                      gcorr_source=gcorr_source, use_smd=args.spsmd)
        pka_report.print_mol_summary(data_anion, verbose=args.verbose)

    if args.dianion:
        print(f"\n▸ Loading dianion: {args.dianion}")
        data_dianion = pka_cycle.collect_mol_data(args.dianion, verbose=args.verbose,
                                        gcorr_source=gcorr_source, use_smd=args.spsmd)
        pka_report.print_mol_summary(data_dianion, verbose=args.verbose)

    pka1_result = pka2_result = None

    if data_neutral and data_anion:
        print(f"\n▸ Computing pKa₁  ({args.neutral} → {args.anion} + H⁺)  @ T={args.temp:.2f} K")
        pka1_result = pka_cycle.compute_pka(data_neutral, data_anion,
                                  T=args.temp, verbose=args.verbose, method=args.method,
                                  gcorr_source=gcorr_source)

    if data_anion and data_dianion:
        print(f"\n▸ Computing pKa₂  ({args.anion} → {args.dianion} + H⁺)  @ T={args.temp:.2f} K")
        pka2_result = pka_cycle.compute_pka(data_anion, data_dianion,
                                  T=args.temp, verbose=args.verbose, method=args.method,
                                  gcorr_source=gcorr_source)

    _count_failed_pka(pka1_result, pka2_result)
    if pka1_result is None and pka2_result is None:
        print("\n  ⚠  Could not compute any pKa. "
              "Check the directories and the gas-phase SPs.")
        sys.exit(1)

    temp_scan = pka_report._pka_temperature_scan(
        [("pKa1", data_neutral, data_anion), ("pKa2", data_anion, data_dianion)],
        gcorr_source=gcorr_source, method=args.method,
    )
    pka_report._print_pka_temperature_scan(temp_scan, reported_T=args.temp)

    pka_report.print_pka_summary([(pka1_result, "pKa₁"), (pka2_result, "pKa₂")])

    pKa1_raw = pka1_result["pKa"] if (pka1_result and pka1_result["ok"]) else None
    pKa2_raw = pka2_result["pKa"] if (pka2_result and pka2_result["ok"]) else None

    # ── Empirical correction (--empirical-correction) ───────────────────────
    corrs = _apply_empirical_corrections(
        args, gcorr_source,
        [("pKa1", "pKa₁", pka1_result), ("pKa2", "pKa₂", pka2_result)])
    corr1, corr2 = corrs["pKa1"], corrs["pKa2"]

    pKa1 = corr1["pKa_corrected"] if (corr1 and corr1.get("ok")) else pKa1_raw
    pKa2 = corr2["pKa_corrected"] if (corr2 and corr2.get("ok")) else pKa2_raw

    if pKa1 is not None:
        pH_range = core.np.arange(args.ph_range[0], args.ph_range[1] + args.ph_step / 2,
                             args.ph_step)
        pH_highlights = [args.ph, thermo.PH_STANDARD]
        if pKa1: pH_highlights.append(round(pKa1, 1))
        if pKa2: pH_highlights.append(round(pKa2, 1))
        pH_all = sorted(set(list(pH_range) + pH_highlights))
        pH_all = [p for p in pH_all if args.ph_range[0] <= p <= args.ph_range[1]]

        df_dist = pka_mc.boltzmann_protonation_states(pKa1, pKa2, pH_all)

        pH_display = core.np.arange(args.ph_range[0], args.ph_range[1] + 0.5, 0.5)
        pH_display_list = sorted(set(
            [round(p, 1) for p in pH_display] + pH_highlights
        ))
        pH_display_list = [p for p in pH_display_list
                           if args.ph_range[0] <= p <= args.ph_range[1]]
        df_display = pka_mc.boltzmann_protonation_states(pKa1, pKa2, pH_display_list)
        pka_report.print_distribution_table(df_display, pKa1, pKa2, ph_highlight=args.ph)

        print("\n  ── Fractions at the reference pH's ──")
        for pH_ref, label in [
            (args.ph,     f"pH {args.ph} (Antarctic seawater)"),
            (thermo.PH_STANDARD, f"pH {thermo.PH_STANDARD} (standard)"),
        ]:
            row = pka_mc.boltzmann_protonation_states(pKa1, pKa2, [pH_ref])
            if not row.empty:
                fn = row["f_neutral"].iloc[0] * 100 if "f_neutral" in row else None
                fa = row["f_anion"].iloc[0]   * 100 if "f_anion"   in row else None
                fd = row["f_dianion"].iloc[0] * 100 if "f_dianion" in row else None
                parts = []
                if fn is not None: parts.append(f"f(AH₂)={fn:.1f}%")
                if fa is not None: parts.append(f"f(AH⁻)={fa:.1f}%")
                if fd is not None: parts.append(f"f(A²⁻)={fd:.1f}%")
                print(f"    {label}: {', '.join(parts)}")

        # ── Monte Carlo (3-state chain: there is no cation A nor macrostate,
        #    run_chain_montecarlo() is reused with data_A=None, f_R=1/f_D=0) ──
        chain_mc = None
        if args.montecarlo:
            print(f"\n▸ Propagating Monte Carlo uncertainty "
                  f"(N={args.mc_samples:,} samples)...")
            chain_mc = pka_mc.run_chain_montecarlo(
                None, data_neutral, data_anion, data_dianion,
                f_R=1.0, f_D=0.0, pH_values=pH_all,
                T=args.temp, method=args.method, gcorr_source=gcorr_source,
                n_samples=args.mc_samples,
                sigma_elec_kcal=args.mc_sigma_elec,
                sigma_gcorr_kcal=args.mc_sigma_gcorr,
                sigma_hplus_kcal=args.mc_sigma_hplus,
                seed=args.mc_seed,
                calibrations=({k: c for k, c in (("pKa1", corr1), ("pKa2", corr2))
                               if c and c.get("ok")} if args.mc_calibrated else None),
            )
            pka_mc.print_mc_summary(chain_mc, [
                ("pKa1", pka1_result, "pKa₁"),
                ("pKa2", pka2_result, "pKa₂"),
            ])
    else:
        df_dist = core.pd.DataFrame()
        chain_mc = None

    data_list = [d for d in [data_neutral, data_anion, data_dianion] if d is not None]

    if args.export and not df_dist.empty:
        pka_report.export_results([(pka1_result, "pKa1"), (pka2_result, "pKa2")],
                       df_dist, data_list, args.export, chain_mc=chain_mc,
                       suffix=_output_suffix(args, gcorr_source))

    if args.plot and pKa1 is not None:
        out_dir = config.PC_WORK_ROOT
        sfx = _output_suffix(args, gcorr_source)
        pka_report.plot_distribution(df_dist, pKa1, pKa2,
                          output_path=out_dir / f"species_distribution{sfx}.png",
                          ph_highlight=args.ph, chain_mc=chain_mc)
        pka_report.plot_conformer_boltzmann(data_list,
                                 output_path=out_dir / f"conformer_boltzmann{sfx}.png")
        if args.montecarlo:
            pka_report.plot_pka_histograms(chain_mc, [
                ("pKa1", pka1_result, "pKa₁"),
                ("pKa2", pka2_result, "pKa₂"),
            ], output_path=out_dir / f"pka_mc_histograms{sfx}.png")

    print("\nDone.\n")

    return {
        "gcorr_source": gcorr_source,
        "pKa1": pKa1, "pKa2": pKa2,
        "pKa1_raw": pKa1_raw, "pKa2_raw": pKa2_raw,
        "correction": {"pKa1": corr1, "pKa2": corr2},
        "df_dist": df_dist,
        "data_list": data_list,
        "chain_mc": chain_mc,
    }




def _parse_degeneracy(specs: list, members: list) -> dict:
    """['NAME=g', ...] → {NAME: g}; SystemExit if the format is wrong, g≤0, or NAME is not a member."""
    out: dict = {}
    for sp in specs or []:
        name, sep, val = sp.partition("=")
        try:
            g = float(val)
        except ValueError:
            g = None
        if not sep or g is None or not core.np.isfinite(g) or g <= 0:
            raise SystemExit(f"ERROR: --degeneracy '{sp}': expected NAME=g with g>0.")
        if name not in members:
            raise SystemExit(f"ERROR: --degeneracy '{sp}': '{name}' is not a microstate "
                             f"of the macrostate (members: {', '.join(members)}).")
        out[name] = g
    return out


def _run_extended(args, gcorr_source: str = "harmonic"):
    """
    5-state chain:
      A⁺ (cation) ⇌ [R (neutral) ⇌ D (zwitterion)] ⇌ B⁻ (anion) ⇌ C²⁻ (dianion)

    gcorr_source: see _run_classic()'s docstring. Returns a dict with the
    key results (pKa0/1/2, f_R, f_D, df_dist, ...) for _run_comparison().
    """
    data_A = None
    if args.protonated:
        print(f"\n▸ Loading protonated cation: {args.protonated}")
        data_A = pka_cycle.collect_mol_data(args.protonated, verbose=args.verbose,
                                  gcorr_source=gcorr_source, use_smd=args.spsmd)
        pka_report.print_mol_summary(data_A, verbose=args.verbose)
    else:
        print("\n▸ Protonated cation A⁺ not provided (--protonated omitted): "
              "pKa₀ is skipped, the chain starts at the neutral/zwitterion macrostate.")

    print(f"\n▸ Loading neutral state: {args.neutral}")
    data_R = pka_cycle.collect_mol_data(args.neutral, verbose=args.verbose,
                              gcorr_source=gcorr_source, use_smd=args.spsmd)
    pka_report.print_mol_summary(data_R, verbose=args.verbose)

    print(f"\n▸ Loading zwitterion ({args.neutral}'s tautomer): {args.zwitterion}")
    data_D = pka_cycle.collect_mol_data(args.zwitterion, verbose=args.verbose,
                              gcorr_source=gcorr_source, use_smd=args.spsmd)
    pka_report.print_mol_summary(data_D, verbose=args.verbose)

    data_B = data_C = None
    if args.anion:
        print(f"\n▸ Loading anion: {args.anion}")
        data_B = pka_cycle.collect_mol_data(args.anion, verbose=args.verbose,
                                  gcorr_source=gcorr_source, use_smd=args.spsmd)
        pka_report.print_mol_summary(data_B, verbose=args.verbose)

    if args.dianion:
        print(f"\n▸ Loading dianion: {args.dianion}")
        data_C = pka_cycle.collect_mol_data(args.dianion, verbose=args.verbose,
                                  gcorr_source=gcorr_source, use_smd=args.spsmd)
        pka_report.print_mol_summary(data_C, verbose=args.verbose)

    extra_micro = []
    for ex in args.extra_micro:
        if ex in (args.neutral, args.zwitterion) or ex in args.extra_micro[:len(extra_micro)]:
            raise SystemExit(f"ERROR: --extra-micro '{ex}' repeats a microstate already included.")
        print(f"\n▸ Loading additional microstate: {ex}")
        extra_micro.append(pka_cycle.collect_mol_data(ex, verbose=args.verbose,
                                            gcorr_source=gcorr_source, use_smd=args.spsmd))
    degeneracy = _parse_degeneracy(args.degeneracy,
                                   [args.neutral, args.zwitterion, *args.extra_micro])

    taut_result, data_neutral_macro = pka_cycle._build_neutral_macrostate(
        data_R, data_D, args.neutral, args.zwitterion, args.temp,
        verbose=args.verbose, gcorr_source=gcorr_source,
        extra_micro=extra_micro or None, degeneracy=degeneracy or None)
    if (extra_micro or degeneracy) and "micro" not in taut_result:
        raise SystemExit("ERROR: --extra-micro/--degeneracy: the N-microstate macrostate "
                         "could not be computed (see warnings above).")

    # ── pKa chain: A→[R/D], [R/D]→B, B→C ───────────────────────────────
    pka0_result = pka1_result = pka2_result = None

    if data_A:
        print(f"\n▸ Computing pKa₀  ({args.protonated} → neutral/zwitterion + H⁺)  @ T={args.temp:.2f} K")
        pka0_result = pka_cycle.compute_pka(data_A, data_neutral_macro,
                                  T=args.temp, verbose=args.verbose, method=args.method,
                                  gcorr_source=gcorr_source)

    if data_B:
        print(f"\n▸ Computing pKa₁  (neutral/zwitterion → {args.anion} + H⁺)  @ T={args.temp:.2f} K")
        pka1_result = pka_cycle.compute_pka(data_neutral_macro, data_B,
                                  T=args.temp, verbose=args.verbose, method=args.method,
                                  gcorr_source=gcorr_source)

    if data_B and data_C:
        print(f"\n▸ Computing pKa₂  ({args.anion} → {args.dianion} + H⁺)  @ T={args.temp:.2f} K")
        pka2_result = pka_cycle.compute_pka(data_B, data_C,
                                  T=args.temp, verbose=args.verbose, method=args.method,
                                  gcorr_source=gcorr_source)

        # Review note #2: pKa1 always uses 'direct' (macrostate), but
        # pKa2 can resolve to 'born' with method='auto'. Both methods use
        # different, non-interchangeable G(H+,aq) constants -- this check
        # quantifies the discrepancy when applicable, without altering pka2_result.
        ph_scale_diag = pka_report._cross_validate_ph_scale(
            data_B, data_C, pka2_result, T=args.temp, gcorr_source=gcorr_source,
        )
        if ph_scale_diag.get("applicable"):
            pka_report._print_ph_scale_diagnostic(ph_scale_diag, label="pKa₂ (B→C)")

        # With method='auto', pKa1 (macrostate) and pKa2 (simple) can now
        # resolve to different methods ('born' vs 'direct') depending on whether
        # gas-phase SPs exist for B and C. Mixing 'born' (G_HPLUS_AQ_BORN) and 'direct'
        # (G_HPLUS_AQ_DIRECT) in the same pKa chain adds two non-interchangeable
        # G(H+,aq) scales with nothing flagging it. It aborts instead
        # of just warning.
        # With G_HPLUS_AQ_BORN == G_HPLUS_AQ_DIRECT (unified constant), mixing
        # methods no longer mixes proton scales; it only aborts if someone
        # separates the constants again.
        if (args.method == "auto" and pka1_result is not None
                and pka1_result.get("ok") and pka2_result.get("ok")
                and pka1_result.get("method") != pka2_result.get("method")
                and abs(core.G_HPLUS_AQ_DIRECT - core.G_HPLUS_AQ_BORN) > 1e-6):
            raise SystemExit(
                f"\n❌ INCONSISTENT G(H+,aq) REFERENCE within the same pKa "
                f"chain under method='auto':\n"
                f"   pKa₁ ([R/D]→{args.anion}) resolved to "
                f"'{pka1_result.get('method')}'\n"
                f"   pKa₂ ({args.anion}→{args.dianion}) resolved to "
                f"'{pka2_result.get('method')}'\n"
                f"   These use different, non-interchangeable G(H+,aq) "
                f"constants (direct {core.G_HPLUS_AQ_DIRECT:.2f} kcal/mol "
                f"vs. born {core.G_HPLUS_AQ_BORN:.2f} kcal/mol).\n"
                f"   Fix: either provide gas-phase SPs for all species in the "
                f"chain (so 'auto' resolves to 'born' everywhere), or force "
                f"a single method explicitly with --method direct or "
                f"--method born."
            )

    if taut_result["conf_D"] is None:
        for r in (pka0_result, pka1_result):
            if r is not None:
                r["degraded"] = True
                r["warnings"].append(
                    f"NOT VALID as a macrostate pKa: '{args.zwitterion}' has no usable data, "
                    f"so the neutral state is '{args.neutral}' alone.")

    _count_failed_pka(pka0_result, pka1_result, pka2_result)

    # Review note #8: rebuilds tautomer+macrostate and recomputes
    # pKa0/1/2 at the 4 T's of TEMPS_K (not just re-evaluating RT·ln10 at a fixed T).
    ext_temp_scan = pka_report._extended_temperature_scan(
        data_A, data_R, data_D, data_B, data_C,
        gcorr_source=gcorr_source, method=args.method,
        extra_micro=extra_micro or None, degeneracy=degeneracy or None,
    )
    pka_report._print_extended_temperature_scan(ext_temp_scan, reported_T=args.temp)

    pka_report.print_pka_summary([
        (pka0_result, "pKa₀ (A→R/D)"),
        (pka1_result, "pKa₁ (R/D→B)"),
        (pka2_result, "pKa₂ (B→C)"),
    ])

    pKa0_raw = pka0_result["pKa"] if (pka0_result and pka0_result["ok"]) else None
    pKa1_raw = pka1_result["pKa"] if (pka1_result and pka1_result["ok"]) else None
    pKa2_raw = pka2_result["pKa"] if (pka2_result and pka2_result["ok"]) else None

    # ── Empirical correction (--empirical-correction) ───────────────────────
    corrs = _apply_empirical_corrections(
        args, gcorr_source,
        [("pKa0", "pKa₀ (A→R/D)", pka0_result),
         ("pKa1", "pKa₁ (R/D→B)", pka1_result),
         ("pKa2", "pKa₂ (B→C)", pka2_result)])
    corr0, corr1, corr2 = corrs["pKa0"], corrs["pKa1"], corrs["pKa2"]

    pKa0 = corr0["pKa_corrected"] if (corr0 and corr0.get("ok")) else pKa0_raw
    pKa1 = corr1["pKa_corrected"] if (corr1 and corr1.get("ok")) else pKa1_raw
    pKa2 = corr2["pKa_corrected"] if (corr2 and corr2.get("ok")) else pKa2_raw
    f_R, f_D = taut_result["f_R"], taut_result["f_D"]

    if pKa0 is None and pKa1 is None:
        print("\n  ⚠  Could not compute any pKa of the main chain. "
              "Check the directories.")
        sys.exit(1)

    # ── Species distribution ──────────────────────────────────────────
    pH_range = core.np.arange(args.ph_range[0], args.ph_range[1] + args.ph_step / 2, args.ph_step)
    pH_highlights = [args.ph, thermo.PH_STANDARD]
    for pk in (pKa0, pKa1, pKa2):
        if pk is not None:
            pH_highlights.append(round(pk, 1))
    pH_all = sorted(set(list(pH_range) + pH_highlights))
    pH_all = [p for p in pH_all if args.ph_range[0] <= p <= args.ph_range[1]]

    df_dist = pka_report._add_extra_micro_cols(pka_mc.boltzmann_5state(pKa0, pKa1, pKa2, f_R, f_D, pH_all), taut_result)

    pH_display = core.np.arange(args.ph_range[0], args.ph_range[1] + 0.5, 0.5)
    pH_display_list = sorted(set([round(p, 1) for p in pH_display] + pH_highlights))
    pH_display_list = [p for p in pH_display_list if args.ph_range[0] <= p <= args.ph_range[1]]
    df_display = pka_report._add_extra_micro_cols(
        pka_mc.boltzmann_5state(pKa0, pKa1, pKa2, f_R, f_D, pH_display_list), taut_result)
    pka_report.print_distribution_table_5(df_display, pKa0, pKa1, pKa2, ph_highlight=args.ph)

    print("\n  ── Fractions at the reference pH's ──")
    for pH_ref, label in [
        (args.ph,     f"pH {args.ph} (Antarctic seawater)"),
        (thermo.PH_STANDARD, f"pH {thermo.PH_STANDARD} (standard)"),
    ]:
        row = pka_report._add_extra_micro_cols(
            pka_mc.boltzmann_5state(pKa0, pKa1, pKa2, f_R, f_D, [pH_ref]), taut_result)
        if not row.empty:
            r0 = row.iloc[0]
            parts = []
            if "f_cation" in row: parts.append(f"f(A⁺)={r0['f_cation']*100:.1f}%")
            parts.append(f"f(R)={r0['f_R']*100:.1f}%")
            parts.append(f"f(D)={r0['f_D']*100:.1f}%")
            for _c, _l in row.attrs.get("extra_micro", []):
                parts.append(f"f({_l})={r0[_c]*100:.1f}%")
            if "f_anion" in row: parts.append(f"f(B⁻)={r0['f_anion']*100:.1f}%")
            if "f_dianion" in row: parts.append(f"f(C²⁻)={r0['f_dianion']*100:.1f}%")
            print(f"    {label}: {', '.join(parts)}")

    # ── Worst-case test for pKa(M3) ──
    if pKa2_raw is not None and pKa1 is not None:
        _wc_bias = pka_mc.worst_case_bias_m3(gcorr_source)
        _wc = pka_mc.worst_case_m3_test(pKa0, pKa1, pKa2_raw, f_R, f_D,
                                 _wc_bias["bias"] if _wc_bias.get("ok") else None,
                                 pH=args.ph)
        pka_mc._print_worst_case_m3(_wc, _wc_bias)

    # ── Monte Carlo (full 5-state chain, correlated G(H⁺,aq)
    #    between pKa0/pKa1/pKa2 -- see run_chain_montecarlo()) ─────────────────
    chain_mc = None
    if args.montecarlo:
        print(f"\n▸ Propagating Monte Carlo uncertainty through the whole chain "
              f"(N={args.mc_samples:,} samples)...")
        chain_mc = pka_mc.run_chain_montecarlo(
            data_A, data_neutral_macro, data_B, data_C,
            f_R=f_R, f_D=f_D, pH_values=pH_all,
            T=args.temp, method=args.method, gcorr_source=gcorr_source,
            n_samples=args.mc_samples,
            sigma_elec_kcal=args.mc_sigma_elec,
            sigma_gcorr_kcal=args.mc_sigma_gcorr,
            sigma_hplus_kcal=args.mc_sigma_hplus,
            seed=args.mc_seed,
            calibrations=({k: c for k, c in (("pKa0", corr0), ("pKa1", corr1), ("pKa2", corr2))
                           if c and c.get("ok")} if args.mc_calibrated else None),
        )
        pka_mc.print_mc_summary(chain_mc, [
            ("pKa0", pka0_result, "pKa₀ (A→R/D)"),
            ("pKa1", pka1_result, "pKa₁ (R/D→B)"),
            ("pKa2", pka2_result, "pKa₂ (B→C)"),
        ])

    # ── Export ─────────────────────────────────────────────────────────
    data_list = [d for d in [data_A, data_R, data_D, data_B, data_C] if d is not None]

    if args.export and not df_dist.empty:
        pka_report.export_results(
            [(pka0_result, "pKa0"), (pka1_result, "pKa1"), (pka2_result, "pKa2")],
            df_dist, data_list, args.export, taut_result=taut_result,
            chain_mc=chain_mc, suffix=_output_suffix(args, gcorr_source),
        )

    # ── Plots ─────────────────────────────────────────────────────────
    if args.plot:
        out_dir = config.PC_WORK_ROOT
        sfx = _output_suffix(args, gcorr_source)
        pka_report.plot_distribution_5(
            df_dist, pKa0, pKa1, pKa2,
            output_path=out_dir / f"species_distribution{sfx}.png",
            ph_highlight=args.ph,
            chain_mc=chain_mc,
        )
        pka_report.plot_conformer_boltzmann(
            data_list, output_path=out_dir / f"conformer_boltzmann{sfx}.png",
        )
        if args.montecarlo:
            pka_report.plot_pka_histograms(chain_mc, [
                ("pKa0", pka0_result, "pKa₀ (A→R/D)"),
                ("pKa1", pka1_result, "pKa₁ (R/D→B)"),
                ("pKa2", pka2_result, "pKa₂ (B→C)"),
            ], output_path=out_dir / f"pka_mc_histograms{sfx}.png")

    print("\nDone.\n")

    return {
        "gcorr_source": gcorr_source,
        "pKa0": pKa0, "pKa1": pKa1, "pKa2": pKa2,
        "pKa0_raw": pKa0_raw, "pKa1_raw": pKa1_raw, "pKa2_raw": pKa2_raw,
        "correction": {"pKa0": corr0, "pKa1": corr1, "pKa2": corr2},
        "f_R": f_R, "f_D": f_D,
        "df_dist": df_dist,
        "data_list": data_list,
        "chain_mc": chain_mc,
    }


def _run_comparison(args, use_extended: bool):
    """
    Runs the COMPLETE cycle twice with a different G_corr source --
    standard harmonic (NumFreq/RRHO) vs. quasi-harmonic (GoodVibes/mRRHO) --
    and finally compares how much the pKa's and the species distribution change.

    Activated with --goodvibes. Uses _run_classic() or _run_extended() as
    appropriate, without duplicating logic: only gcorr_source changes between passes.
    """
    gv_python = thermo._resolve_gv_python()
    try:
        check = subprocess.run(
            [gv_python, "-c", "import goodvibes"],
            capture_output=True, timeout=10,
        )
    except (subprocess.TimeoutExpired, OSError) as e:
        print(f"\n  ⚠  Could not verify goodvibes with {gv_python}: {e}\n")
        sys.exit(1)
    if check.returncode != 0:
        print(f"\n  ⚠  Cannot import goodvibes with {gv_python}.")
        print(f"     Set MAAQC_GV_PYTHON to a python that has it installed, or: "
              f"{gv_python} -m pip install goodvibes==4.3.0 (on Windows add --no-deps: its pymsym dependency does not build there)")
        print("     (or, in a conda environment: conda install -c conda-forge goodvibes)\n")
        sys.exit(1)

    runner = _run_extended if use_extended else _run_classic

    print("\n" + "═" * 74)
    print("  PASS 1/2  —  STANDARD HARMONIC G_corr (NumFreq, RRHO)")
    print("═" * 74)
    res_harm = runner(args, gcorr_source="harmonic")

    qh_tag = ", +qh (Head-Gordon)" if args.gv_qh else ""
    print("\n" + "═" * 74)
    print(f"  PASS 2/2  —  QUASI-HARMONIC G_corr (GoodVibes, "
          f"qs={args.gv_qs}, cutoff={args.gv_cutoff:.0f} cm⁻¹{qh_tag})")
    print("═" * 74)
    res_gv = runner(args, gcorr_source="goodvibes")

    _print_goodvibes_comparison(res_harm, res_gv, extended=use_extended, args=args)


def _print_goodvibes_comparison(res_harm: dict, res_gv: dict,
                                 extended: bool, args) -> None:
    """
    Prints a comparison table between the harmonic pass (NumFreq) and the
    quasi-harmonic one (GoodVibes): Δ in each pKa and Δ in the species
    fractions at the reference pH's (--ph and standard pH 7.0).
    """
    sep = "═" * 74
    print(f"\n{sep}")
    print("  COMPARISON  —  HARMONIC G_corr (NumFreq) vs. QUASI-HARMONIC (GoodVibes)")
    print(sep)

    if res_harm is None or res_gv is None:
        print("\n  ⚠  One of the two passes produced no results; cannot compare.\n")
        return

    pka_keys = ([("pKa0", "pKa₀ (A→R/D)")] if extended else []) + [
        ("pKa1", "pKa₁"), ("pKa2", "pKa₂"),
    ]

    print(f"\n  {'':<20} {'harmonic':>12} {'GoodVibes':>12} {'Δ (GV−harm)':>12}")
    print(f"  {'-'*20} {'-'*12} {'-'*12} {'-'*12}")
    any_pka = False
    for key, label in pka_keys:
        v1, v2 = res_harm.get(key), res_gv.get(key)
        if v1 is None and v2 is None:
            continue
        any_pka = True
        v1s = f"{v1:.2f}" if v1 is not None else "—"
        v2s = f"{v2:.2f}" if v2 is not None else "—"
        ds  = f"{(v2 - v1):+.2f}" if (v1 is not None and v2 is not None) else "—"
        print(f"  {label:<20} {v1s:>12} {v2s:>12} {ds:>12}")
    if not any_pka:
        print("  (no pKa's computed in either pass)")

    # ── Species fractions at the reference pH's ────────────────────
    def _row_at_ph(df: Optional[core.pd.DataFrame], ph: float):
        if df is None or df.empty or "pH" not in df.columns:
            return None
        sub = df[core.np.isclose(df["pH"].astype(float), ph, atol=1e-6)]
        return sub.iloc[0] if not sub.empty else None

    for ph_ref, ph_label in [
        (args.ph,     f"pH {args.ph} (reference)"),
        (thermo.PH_STANDARD, f"pH {thermo.PH_STANDARD} (standard)"),
    ]:
        row_h = _row_at_ph(res_harm.get("df_dist"), ph_ref)
        row_g = _row_at_ph(res_gv.get("df_dist"), ph_ref)
        if row_h is None or row_g is None:
            continue
        frac_cols = [c for c in row_h.index if c.startswith("f_")]
        if not frac_cols:
            continue
        print(f"\n  Species fractions at {ph_label}:")
        print(f"  {'species':<14} {'harmonic':>10} {'GoodVibes':>10} {'Δ (pp)':>10}")
        for c in frac_cols:
            fh = float(row_h[c]) * 100 if core.pd.notna(row_h[c]) else None
            fg = float(row_g[c]) * 100 if (c in row_g and core.pd.notna(row_g[c])) else None
            if fh is None and fg is None:
                continue
            fhs = f"{fh:.2f}%" if fh is not None else "—"
            fgs = f"{fg:.2f}%" if fg is not None else "—"
            dps = f"{(fg - fh):+.2f}" if (fh is not None and fg is not None) else "—"
            print(f"  {c:<14} {fhs:>10} {fgs:>10} {dps:>10}")

    print("\n  Note: the pure harmonic approximation overestimates the entropy of the")
    print(f"  low-frequency modes (internal rotors, <{args.gv_cutoff:.0f} cm⁻¹) —")
    print("  typical of the Gly/Val side chains and the free OH/NH groups of")
    print("  M-Gly:Val. pKa differences >0.3-0.5 units, or species fraction")
    print("  differences >5 percentage points between both columns, are reason to")
    print("  prefer the GoodVibes (mRRHO) value over the pure RRHO.")
    print(f"{sep}\n")
