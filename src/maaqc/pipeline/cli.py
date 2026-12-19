"""maaqc.pipeline.cli -- the `run` subcommand: argument parsing, per-molecule
orchestration and the batch driver."""
from __future__ import annotations

from typing import Optional
from pathlib import Path
import argparse
import json
import logging
import sys

from maaqc import config
from maaqc import core
from maaqc import jobio
from maaqc import orca_out
from maaqc.pipeline import censo as pipeline_censo
from maaqc.pipeline import select as pipeline_select
from maaqc.pipeline import stages as pipeline_stages
from maaqc import runtime


# ─────────────────────────────────────────────
#  STATUS GLOBAL
# ─────────────────────────────────────────────

def print_status():
    """Print status of all calculations in PAPER_ROOT/<group>/runs/<mol_name>/.

    PAPER_ROOT is auto-detected (see _find_paper_root): uses
    $PIPELINE_ROOT if set, or walks up from cwd looking for
    README.md/LICENSE/tasks.json/scripts/. If the result is not the
    expected one, run from the project root or export PIPELINE_ROOT.
    """
    work_root = config.PIPE_WORK_ROOT if config.PIPE_WORK_ROOT is not None else config._resolve_paper_root()
    if not work_root.exists():
        print(f"Directory '{work_root}/' not found. No calculations yet.")
        return

    print(f"\n{'─'*60}")
    print(f"  Run status in: {work_root.resolve()}")
    print("  (auto-detected root — use $PIPELINE_ROOT to force another)")
    print(f"{'─'*60}")

    # Layout: PAPER_ROOT/<group>/runs/<mol_name>/<stages>
    # (e.g. <root>/MGLYVAL/runs/D/01_crest/, .../D/02_opt/, etc.)
    for group_dir in sorted(work_root.iterdir()):
        if not group_dir.is_dir():
            continue
        runs_dir = group_dir / "runs"
        if not runs_dir.is_dir():
            continue
        for mol_dir in sorted(runs_dir.iterdir()):
            if not mol_dir.is_dir():
                continue
            print(f"\n  📁 {group_dir.name}/{mol_dir.name}")
            for step_num in [core.SUBDIR_CREST, core.SUBDIR_OPT, core.SUBDIR_FREQ, core.SUBDIR_SP, core.SUBDIR_SP_GAS, core.SUBDIR_SP_SMD, core.SUBDIR_TDDFT, core.SUBDIR_SP_NROOT, core.ADC2_SUBDIR]:
                step_dir = mol_dir / step_num
                if not step_dir.exists():
                    print(f"     {step_num:12s}  —  not started")
                    continue

                conf_dirs = [d for d in step_dir.iterdir()
                             if d.is_dir() and d.name.startswith("conf_")]
                if conf_dirs:
                    ok = sum(1 for d in conf_dirs
                             if any(orca_out.check_success(f) for f in d.glob("*.out")))
                    print(f"     {step_num:12s}  ✓ {ok}/{len(conf_dirs)} confs")
                else:
                    xyz = step_dir / "crest_conformers.xyz"
                    if xyz.exists() and xyz.stat().st_size > 0:
                        try:
                            n = len(core.read(str(xyz), index=":"))
                            print(f"     {step_num:12s}  ✓ {n} conformers")
                        except Exception:
                            print(f"     {step_num:12s}  ⚠  XYZ present but unreadable")
                    else:
                        log_f = step_dir / "crest.log"
                        status = "in progress?" if log_f.exists() else "not started"
                        print(f"     {step_num:12s}  — {status}")

    print(f"\n{'─'*60}\n")


# ─────────────────────────────────────────────
#  ENTRY POINT
# ─────────────────────────────────────────────

def _setup_run_resources(args):
    """
    Validates --multitemp/--trange/--skipnumfreq, detects/resolves the
    compute resources (cores/RAM per stage, via ResourceProfile) and
    updates the globals used by the stage_* functions.

    Split off from _run_one() so it can be shared between a normal run
    (one molecule) and the automatic protonation-cycle mode
    (--autoprotonate + --autodeprotonate together, see
    _run_protonation_cycle), which runs three full pipelines (R/A/B)
    with the SAME compute resources detected only once.

    Returns (censo_temperatures, resources) where resources is a dict
    with the already-resolved values (nprocs_crest, nprocs, maxcore, ...)
    so they can be logged in the summary of each run.
    """

    config.ALLOW_NO_CENSO = bool(getattr(args, "allow_no_censo", False))
    config.ALLOW_CREST_BEST = bool(getattr(args, "allow_crest_best", False))
    config.ALLOW_NCONF_FALLBACK = bool(getattr(args, "allow_nconf_fallback", False))
    pipeline_censo._apply_censo_args(args)

    # ── Validate --multitemp / --trange ───────────────────────────────────────
    if args.trange is not None and not args.multitemp:
        sys.exit(
            "ERROR: --trange only has an effect together with --multitemp."
        )
    if args.multitemp and args.nroot:
        sys.exit(
            "ERROR: --multitemp is incompatible with --nroot. "
            "Run --nroot as a separate step on an already completed run."
        )
    # In --multitemp mode: --trange is optional; default = 274 298 24
    # In normal mode: single temperature = --temperature (default 298.15)
    if args.multitemp:
        t_ini, t_fin, n_pts = args.trange if args.trange is not None else (274.0, 298.0, 24)
        n_pts = int(round(n_pts))
        if n_pts < 1:
            sys.exit("ERROR: --trange N must be ≥ 1.")
        if n_pts == 1:
            censo_temperatures = [t_ini]
        else:
            import numpy as _np
            censo_temperatures = list(_np.linspace(t_ini, t_fin, n_pts))
        # Validate that --temperature falls within the generated range
        ref_temp = args.temperature
        # Find the closest temperature in the generated range
        closest = min(censo_temperatures, key=lambda t: abs(t - ref_temp))
        if abs(closest - ref_temp) > 1e-4:
            # The reference temperature is not exactly in the linspace;
            # add it to the range so CENSO computes it too.
            censo_temperatures = sorted(set(censo_temperatures + [ref_temp]))
            import warnings as _w
            _w.warn(
                f"--temperature {ref_temp} K does not exactly match any "
                f"point of --trange; adding it to the range. "
                f"Closest point was {closest:.4f} K (Δ={abs(closest - ref_temp):.4f} K).",
                stacklevel=1,
            )
    else:
        # Normal mode: single temperature
        censo_temperatures = [args.temperature]

    if args.skipnumfreq and args.start in ("freq", "numfreq", "sp", "tddft"):
        sys.exit(
            f"ERROR: --skipnumfreq is incompatible with --start {args.start}. "
            f"--skipnumfreq already implies skipping NUMFREQ from OPT; use only "
            f"--start opt (or --start crest) together with --skipnumfreq."
        )

    # ── Resolve resources: autodetection + CLI flags ──────────────────────────
    #
    # Precedence logic (highest to lowest):
    #   1. Explicit advanced flags (--nprocs, --maxcore, --nprocs-numfreq, ...)
    #   2. --cores N  → ResourceProfile.detect_with_batch(N, --parallel)
    #   3. Without --cores → ResourceProfile.detect()  (reads actual system topology)
    #
    # ResourceProfile computes per stage:
    #   OPT     : OPT_BATCH_SIZE × MAX_OPT_NPROCS_PER_JOB  (3×4 = 12 cores)
    #   NUMFREQ : 1 × MAX_NUMFREQ_NPROCS                   (1×12 = 12 cores)
    #   SP      : SP_BATCH_SIZE × MAX_SP_NPROCS             (3×4 = 12 cores)
    #   TDDFT   : TDDFT_BATCH_SIZE × TDDFT_NPROCS_PER_JOB  (2×6 = 12 cores)
    #   ADC2    : fixed ≤ NPROCS_ADC2_MAX + generous RAM per core

    if args.cores is not None:
        rp = runtime.ResourceProfile.detect_with_batch(
            total_cores = args.cores,
            batch_size  = 1,
        )
    else:
        rp = runtime.ResourceProfile.detect(batch_size=1)

    # Extract values from the autodetected profile
    nprocs_crest   = rp.nprocs_crest
    nprocs         = rp.nprocs_opt
    maxcore        = rp.maxcore_opt
    nprocs_numfreq = rp.nprocs_numfreq
    maxcore_nf     = rp.maxcore_numfreq

    # Override by manual flags (highest precedence)
    if args.nprocs is not None:
        nprocs = args.nprocs
    if args.maxcore is not None:
        maxcore = args.maxcore
    if args.nprocs_numfreq is not None:
        nprocs_numfreq = args.nprocs_numfreq
    if args.maxcore_numfreq is not None:
        maxcore_nf = args.maxcore_numfreq

    # Derived values for TDDFT and ADC2 (not exposed in CLI; always come from the profile)
    nprocs_tddft   = rp.nprocs_tddft
    maxcore_tddft  = rp.maxcore_tddft
    nprocs_adc2    = rp.nprocs_adc2
    maxcore_adc2   = rp.maxcore_adc2
    opt_batch_size = rp.OPT_BATCH_SIZE
    sp_batch_size  = rp.SP_BATCH_SIZE
    tddft_batch    = rp.TDDFT_BATCH_SIZE

    # Update globals (used in the stage_* functions)
    runtime.NPROCS_CREST     = nprocs_crest
    runtime.NPROCS           = nprocs
    runtime.MAXCORE          = maxcore
    runtime.NPROCS_NUMFREQ   = nprocs_numfreq
    runtime.MAXCORE_NUMFREQ  = maxcore_nf
    runtime.NPROCS_TDDFT     = nprocs_tddft
    runtime.MAXCORE_TDDFT    = maxcore_tddft
    runtime.NPROCS_ADC2      = nprocs_adc2
    runtime.MAXCORE_ADC2     = maxcore_adc2
    runtime.OPT_BATCH_SIZE   = opt_batch_size
    runtime.SP_BATCH_SIZE    = sp_batch_size
    runtime.TDDFT_BATCH_SIZE = tddft_batch
    # NumFreq: as many simultaneous jobs as fit in cores AND usable RAM.
    _ram_usable = int(rp.ram_mb * rp.SAFETY_FACTOR)
    runtime.NUMFREQ_BATCH_SIZE = max(1, min(
        len(runtime.usable_pus()) // max(nprocs_numfreq, 1),
        _ram_usable // max(nprocs_numfreq * maxcore_nf, 1),
    ))

    resources = dict(
        nprocs_crest=nprocs_crest, nprocs=nprocs, maxcore=maxcore,
        nprocs_numfreq=nprocs_numfreq, maxcore_nf=maxcore_nf,
        nprocs_tddft=nprocs_tddft, maxcore_tddft=maxcore_tddft,
        nprocs_adc2=nprocs_adc2, maxcore_adc2=maxcore_adc2,
        opt_batch_size=opt_batch_size, sp_batch_size=sp_batch_size,
        tddft_batch=tddft_batch,
    )
    return censo_temperatures, resources


def _run_one(args, parser):
    """
    Runs the full pipeline (CREST -> CENSO -> OPT -> NumFreq -> SP -> TDDFT -> ADC2)
    for ONE molecule/charge/configuration already resolved in `args`.

    Split off from main() so several molecules can be chained in a single
    command (repeated --mol, see _split_argv_by_mol), running the pipeline
    consecutively for each one in the order they were typed in the
    terminal.
    """
    config.RERUN_STALE = bool(getattr(args, "rerun_stale", False))
    censo_temperatures, _res = _setup_run_resources(args)
    nprocs_crest   = _res["nprocs_crest"]
    nprocs         = _res["nprocs"]
    maxcore        = _res["maxcore"]
    nprocs_numfreq = _res["nprocs_numfreq"]
    maxcore_nf     = _res["maxcore_nf"]
    nprocs_tddft   = _res["nprocs_tddft"]
    maxcore_tddft  = _res["maxcore_tddft"]
    opt_batch_size = _res["opt_batch_size"]
    sp_batch_size  = _res["sp_batch_size"]
    tddft_batch    = _res["tddft_batch"]

    if args.status:
        print_status()
        return

    if args.mol is None:
        parser.error("--mol is required unless you use --status")

    mol_xyz = args.mol.resolve()
    if not mol_xyz.exists():
        sys.exit(f"ERROR: {mol_xyz} not found")

    # ── SP_GAS batch mode on group folder (--spgas + --mol folder) ──
    # Not a .xyz: --mol points directly to the group folder (e.g. MGLYVAL),
    # and ALL runs/ inside it are walked, computing whichever SP_GAS is
    # missing, without running any other pipeline step.
    if args.spgas and mol_xyz.is_dir():
        group_dir = mol_xyz
        log = jobio.setup_logging(group_dir)
        log.info("=" * 60)
        log.info(f"MODE: SP_GAS batch (--spgas) on group folder → {group_dir.name}")
        log.info("=" * 60)
        pipeline_select.stage_spgas_batch(group_dir, log)
        log.info("=" * 60)
        log.info("SP_GAS BATCH FINISHED")
        log.info("=" * 60)
        return

    # ── SP_SMD batch mode on group folder (--spsmd + --mol folder) ──
    # Same pattern as the --spgas batch mode: --mol points directly to the
    # group folder (e.g. MGLYVAL), and ALL runs/ inside it are walked
    # computing whichever SP_SMD is missing, without running any other step.
    if args.spsmd and mol_xyz.is_dir():
        group_dir = mol_xyz
        log = jobio.setup_logging(group_dir)
        log.info("=" * 60)
        log.info(f"MODE: SP_SMD batch (--spsmd) on group folder → {group_dir.name}")
        log.info("=" * 60)
        pipeline_select.stage_spsmd_batch(group_dir, log,
                           boltzmann_min_pct=args.spsmd_boltzmann_threshold,
                           temperature=args.temperature,
                           cumulative_pct=args.spsmd_cumulative_pct)
        log.info("=" * 60)
        log.info("SP_SMD BATCH FINISHED")
        log.info("=" * 60)
        return

    if not mol_xyz.suffix.lower() == ".xyz":
        sys.exit(f"ERROR: the input file must be a .xyz: {mol_xyz}")

    # Check binaries before starting
    orca_bin = config._resolve_orca_bin()
    if not orca_bin.exists():
        sys.exit(f"ERROR: ORCA executable not found at: {orca_bin}\n"
                 f"       Set MAAQC_ORCA to its full path, or put it on PATH.")

    mol_name = mol_xyz.stem

    # Folder convention: <group>/molecules/<mol_name>.xyz  →  <group>/runs/<mol_name>/
    # (e.g. MGLYVAL/molecules/D.xyz  →  MGLYVAL/runs/D/).
    # If the .xyz does not live inside a "molecules/" folder, its own folder is used
    # directly as the "group" (reasonable fallback, avoids breaking
    # invocations with another folder layout).
    if mol_xyz.parent.name == "molecules":
        group_dir = mol_xyz.parent.parent
    else:
        group_dir = mol_xyz.parent

    mol_dir = group_dir / "runs" / mol_name
    mol_dir.mkdir(parents=True, exist_ok=True)

    log = jobio.setup_logging(mol_dir)

    # ── Charge resolution (auto by suffix, or explicit --charge) ──────
    # args.charge arrives as None if the user did not pass --charge: it is inferred
    # here and args.charge is overwritten with the resolved value, so that
    # THE WHOLE REST of _run_one()/_run_downstream_from_crest() (which already
    # assumed args.charge as int) keeps working without further changes.
    args.charge = config.resolve_charge(mol_name, args.charge, log)

    log.info("=" * 60)
    log.info(f"PIPELINE ORCA  —  molecule: {mol_name}")
    log.info(f"Charge: {args.charge}   Mult: {config.MULT}")
    log.info("Flow: CREST → CENSO (prescreen) → OPT (nconf auto) → NumFreq → SP → TDDFT → ADC2")
    log.info(f"Starting from stage: {args.start.upper()}")
    log.info(f"ORCA: {orca_bin}")
    # ── Temperature / Multitemp ──────────────────────────────────────────────
    if args.multitemp:
        t_ini_str = f"{censo_temperatures[0]:.2f} K"
        t_fin_str = f"{censo_temperatures[-1]:.2f} K"
        log.info(
            f"CENSO temperature      : MULTITEMP — {len(censo_temperatures)} points "
            f"[{t_ini_str} … {t_fin_str}]  "
            f"(OPT uses T={args.temperature:.2f} K as reference)"
        )
    else:
        log.info(f"CENSO temperature      : {censo_temperatures[0]:.2f} K")
    log.info(f"CREST/CENSO resources  : {nprocs_crest} cores  (xTB --T, linear scaling)")
    log.info(f"OPT resources          : {opt_batch_size}×{nprocs} cores / {maxcore} MB  "
             f"→ {nprocs * maxcore / 1024:.1f} GB/job")
    log.info(f"SP resources           : {sp_batch_size}×{nprocs} cores / {maxcore} MB  "
             f"→ {nprocs * maxcore / 1024:.1f} GB/job")
    log.info(f"TDDFT resources        : {tddft_batch}×{nprocs_tddft} cores / {maxcore_tddft} MB  "
             f"→ {nprocs_tddft * maxcore_tddft / 1024:.1f} GB/job  (NRoots 15)")
    log.info(f"NumFreq resources      : 1×{nprocs_numfreq} cores / {maxcore_nf} MB  "
             f"→ {nprocs_numfreq * maxcore_nf / 1024:.1f} GB")
    log.info("=" * 60)

    # ── Early check of required binaries ─────────────────────────
    # Before, a missing 'censo' was only discovered inside
    # stage_censo_prescreen() via FileNotFoundError — after CREST had
    # already run (e.g. 70+ min of compute). check_required_bins()
    # abort here, before spending compute time, with a clear message
    # naming MAAQC_CREST/MAAQC_CENSO.
    runtime.check_required_bins(log)

    start_idx = runtime.STEPS.index("numfreq" if args.start == "freq" else args.start)

    # ════════════════════════════════════════════════════════════
    #  SP + NROOTS 1  (--nroot)
    # ════════════════════════════════════════════════════════════
    if args.nroot:
        log.info("MODE: SP + NRoots 1 (--nroot)")
        log.info(f"Top-N conformers by E_OPT: {args.nroot_top}")
        nroot_dirs = pipeline_stages.stage_sp_nroot(mol_dir, args.charge, log, n_top=args.nroot_top)
        if not nroot_dirs:
            log.error("[SP_NROOT] No calculation completed.")
            sys.exit(1)
        log.info("=" * 60)
        log.info("PIPELINE (SP_NROOT) FINISHED")
        log.info(f"Results in: {(mol_dir / core.SUBDIR_SP_NROOT).resolve()}")
        log.info("=" * 60)
        return

    # ════════════════════════════════════════════════════════════
    #  ADC2 STANDALONE MODE (--start adc2)
    # ════════════════════════════════════════════════════════════
    # ADC2 only depends on 04_sp/ (energies + opt_opt.xyz of each conformer).
    # CREST, CENSO, OPT, NUMFREQ, TDDFT are skipped entirely — not even
    # their existence is checked — because those files may
    # have been moved off the disk (ADC2 needs ~400 GB free). The only indispensable thing is 04_sp/.
    if args.start == "adc2":
        log.info("MODE: ADC2 standalone (--start adc2)")
        log.info("[ADC2] skipping CREST/CENSO/OPT/NUMFREQ/TDDFT — "
                 "only 04_sp/ is used (lowest-energy conformer)")
        sp_root = mol_dir / core.SUBDIR_SP
        if not sp_root.exists():
            sys.exit(
                f"ERROR: --start adc2 requires {sp_root} to exist\n"
                f"       (the .out and opt_opt.xyz of each SP conformer). "
                f"Run the SP stage first."
            )
        adc2_dir = pipeline_stages.stage_adc2(mol_dir, args.charge, log, mol_name=mol_name)
        if adc2_dir is None:
            log.error("[ADC2] Could not complete ADC2 validation.")
            sys.exit(1)
        log.info("=" * 60)
        log.info(f"[ADC2] validation completed ✓ → {adc2_dir}")
        log.info("PIPELINE (ADC2 standalone) FINISHED")
        log.info(f"Results in: {(mol_dir / core.ADC2_SUBDIR).resolve()}")
        log.info("=" * 60)
        return

    # ════════════════════════════════════════════════════════════
    #  NORMAL MODE
    # ════════════════════════════════════════════════════════════

    # ── Stage 1: CREST ──────────────────────────────────────────
    # CREST always runs when start_idx == 0 (default).
    # If --start opt/numfreq/sp/tddft/adc2 is used, it is assumed that
    # 01_crest/crest_conformers.xyz already exists.
    conformers_xyz = mol_dir / core.SUBDIR_CREST / "crest_conformers.xyz"

    if args.start == "opt":
        # --start opt: without CREST or CENSO. The --mol molecule is the only
        # "conformer" and goes straight into OPT → NumFreq → SP → TDDFT.
        #
        # crest_conformers.xyz is NEVER written -- that is the
        # canonical name that CREST produces, and stage_crest treats it as
        # "already exists, skip" (see its check at the start). Writing it here
        # (a) would destroy, without archiving, a real CREST ensemble that took hours of
        # compute if it already existed, and (b) would leave any later normal run
        # (without --start opt) skipping CREST forever and
        # continuing with this single conformer. A separate name is used.
        conformers_xyz = mol_dir / core.SUBDIR_CREST / "start_opt_single.xyz"
        conformers_xyz.parent.mkdir(parents=True, exist_ok=True)
        _a = core.read(str(mol_xyz))
        _lines = [str(len(_a)), "CONF1"]
        for _s, _p in zip(_a.get_chemical_symbols(), _a.get_positions()):
            _lines.append(f"{_s:2s} {_p[0]:16.10f} {_p[1]:16.10f} {_p[2]:16.10f}")
        conformers_xyz.write_text("\n".join(_lines) + "\n", encoding="utf-8")
        log.info(f"[OPT] --start opt: CREST/CENSO skipped, "
                 f"using {mol_xyz} as the only conformer "
                 f"({conformers_xyz.name}, not crest_conformers.xyz)")
    elif args.start == "freq":
        # --start freq: --mol is already an optimized geometry. It is placed as
        # 02_opt/conf_1/opt_opt.xyz and the pipeline continues from NumFreq.
        #
        # Never overwrite results of a real OPT stage. A separate conf
        # dir is not an option: every later stage, collect and the pKa cycle
        # glob conf_*, so it would be mixed into the real ensemble. Only a
        # conf_1 holding just a previous --start freq placement (opt_opt.xyz,
        # no opt.inp/opt.out) may be reused.
        _opt_root = mol_dir / core.SUBDIR_OPT
        _opt_dir = _opt_root / "conf_1"
        _real = sorted(
            d.name for d in (_opt_root.glob("conf_*") if _opt_root.exists() else [])
            if d.name != "conf_1"
            or (d / "opt.inp").exists() or (d / "opt.out").exists()
        )
        if _real:
            sys.exit(
                f"ERROR: --start freq would overwrite real OPT results in "
                f"{_opt_root} ({', '.join(_real)}).\n"
                f"       Give the --mol file another name (the run directory "
                f"is runs/<mol name>), or use --start numfreq to reuse the "
                f"existing OPT geometries."
            )
        _opt_dir.mkdir(parents=True, exist_ok=True)
        orca_out.safe_copy(mol_xyz, _opt_dir / "opt_opt.xyz")
        log.info(f"[OPT] --start freq: OPT skipped, using {mol_xyz} "
                 f"as the optimized geometry (02_opt/conf_1)")
    elif start_idx == 0:
        conformers_xyz = pipeline_stages.stage_crest(
            mol_xyz, mol_dir, args.charge, log,
            autoprotonate=args.autoprotonate,
            autodeprotonate=args.autodeprotonate,
        )
        if conformers_xyz is None:
            log.error("CREST failed. Aborting pipeline.")
            sys.exit(1)
    else:
        if not conformers_xyz.exists():
            sys.exit(
                f"ERROR: start={args.start} was requested but {conformers_xyz}\n"
                f"       does not exist. Run first from the beginning (without --start) to "
                f"generate the CREST+CENSO ensemble."
            )
        if args.autoprotonate or args.autodeprotonate:
            log.warning(
                "[CREST] --autoprotonate/--autodeprotonate have no effect "
                "here: CREST does not run in this invocation "
                f"(--start {args.start} indicates a later stage)."
            )
        log.info("[CREST] skipped (--start points to a later stage)")

    _run_downstream_from_crest(
        args, conformers_xyz, mol_dir, args.charge, mol_xyz, mol_name,
        log, censo_temperatures, start_idx,
    )


def _previous_ok_dirs(stage_root: Path, log: logging.Logger, tag: str, ok) -> list[Path]:
    """conf_* from a skipped stage, filtering out the ones that did not finish well.

    Before, ALL existing conf_* were taken, including failed or
    unconverged OPTs, which then went into NumFreq/SP.
    """
    dirs = sorted(stage_root.glob("conf_*")) if stage_root.exists() else []
    good = [d for d in dirs if ok(d)]
    bad  = [d.name for d in dirs if d not in good]
    log.info(f"[{tag}] skipped — {len(good)}/{len(dirs)} valid previous directories")
    if bad:
        log.warning(f"[{tag}] excluded for failure/no convergence: {bad}")
    return good


def _first_nconf_ids(conformers_xyz: Path, nconf: int) -> list[str]:
    """CONF# of the first `nconf` frames of conformers_xyz, in the SAME
    order/criterion that stage_opt() uses in classic mode (conf_ids=None) to
    name its directories -- used only so that selection.json
    records which conformers were selected in heuristic mode, without
    duplicating stage_opt()'s actual selection logic."""
    try:
        id_map = core._extract_conf_ids_from_xyz(conformers_xyz)
    except Exception:
        return []
    return [id_map.get(i, f"CONF{i + 1}") for i in range(nconf)]


def _write_opt_selection_json(mol_dir: Path, selection_mode: str,
                               threshold: Optional[float],
                               conf_ids: list[str],
                               log: logging.Logger) -> None:
    """Records in 02_opt/selection.json HOW the conformers that go
    to OPT were chosen -- "boltzmann" (CENSO threshold),
    "heuristic_no_censo" (CENSO did not filter, e.g. --allow-no-censo/--start
    opt: the heuristic is the expected path), "heuristic_fallback" (CENSO
    did filter but its Boltzmann weight could not be read; only with
    --allow-nconf-fallback, which already leaves its own warning), or
    "heuristic_explicit" (--boltzmann-threshold disabled by hand).
    It decides nothing itself; it only records what was already decided."""
    opt_dir = mol_dir / core.SUBDIR_OPT
    opt_dir.mkdir(parents=True, exist_ok=True)
    payload = {
        "selection_mode": selection_mode,
        "boltzmann_threshold": threshold,
        "nconf": len(conf_ids),
        "conf_ids": conf_ids,
    }
    try:
        jobio.atomic_write(opt_dir / "selection.json", json.dumps(payload, indent=2))
    except OSError as e:
        log.warning(f"[NCONF] could not write selection.json: {e}")


def _run_downstream_from_crest(args, conformers_xyz, mol_dir, charge,
                                natoms_ref_xyz, mol_name, log,
                                censo_temperatures, start_idx):
    """
    Runs CENSO (prescreen) → OPT → NumFreq → SP → [SP_GAS] → [SP_SMD] →
    TDDFT → [ADC2] on an already generated CREST ensemble (conformers_xyz).

    Split off from the body of _run_one() so it can be reused both in
    a normal run (one molecule/charge) and in the automatic protonation
    cycle mode (--autoprotonate + --autodeprotonate together,
    see _run_protonation_cycle), which calls this function three times —
    once per protonation state (R/A/B) — with its own mol_dir/charge/
    natoms_ref_xyz, but sharing the rest of the `args` options
    (--skipnumfreq, --adc2, --spgas, --spsmd, --multitemp,
    --boltzmann-threshold, --temperature, etc.) as is.

    natoms_ref_xyz is the base molecule used ONLY to derive
    expected_natoms (sanity check that conformers_xyz corresponds to
    THIS state/charge) — in a normal run it is the same input mol_xyz;
    in cycle mode, for states A/B it is the representative (de)protonated
    structure, not the original neutral molecule.
    """
    # ── Stage 1b: CENSO pre-screening (always required) ──────
    # Runs between CREST and OPT. Fail-open: if CENSO is not available
    # or fails, the pipeline continues with the unfiltered CREST ensemble.
    # On resume (start > opt) it is skipped if the filtered ensemble already exists.
    #
    # --multitemp mode: runs CENSO for each temperature in censo_temperatures
    # and stores the ensembles in separate subdirectories (T<temp>K/).
    # The pipeline continues with the --temperature ensemble (default 298.15 K)
    # to select the conformers that go to OPT; the other ensembles
    # remain available for multi-temperature Boltzmann analysis with
    # results_collector.py.
    # The CREST ensemble is saved as it arrived, BEFORE the CENSO
    # block, to later distinguish "CENSO did not filter anything" (legitimate
    # fail-open, e.g. --allow-no-censo or --start opt) from "CENSO did filter
    # but its Boltzmann weight cannot be read" (see _censo_filtered below).
    # Same criterion already used by _censo_fallback()/stage_censo_multitemp()
    # (their results == the input ensemble means "did not filter").
    _crest_ensemble = conformers_xyz
    # Directory holding the CENSO .out whose Boltzmann weights drive OPT
    # selection; with --multitemp it is the T{T:.2f}K/ subdir of opt_temp.
    _censo_prescreen_dir = mol_dir / core.SUBDIR_CENSO_PRESCREEN

    if start_idx <= runtime.STEPS.index("opt") and args.start != "opt":
        if args.multitemp:
            multitemp_results = pipeline_censo.stage_censo_multitemp(
                conformers_xyz=conformers_xyz,
                mol_dir=mol_dir,
                charge=charge,
                log=log,
                temperatures=censo_temperatures,
            )
            # Pick the ensemble whose temperature matches --temperature.
            # Since censo_temperatures may contain linspace floats with
            # numerical imprecision, we look for the closest point.
            ref_temp = args.temperature
            opt_temp = min(multitemp_results.keys(), key=lambda t: abs(t - ref_temp))
            conformers_xyz = multitemp_results[opt_temp]
            # Same subdir name stage_censo_multitemp uses for opt_temp.
            _censo_prescreen_dir = (mol_dir / core.SUBDIR_CENSO_PRESCREEN
                                    / f"T{opt_temp:.2f}K")
            log.info(
                f"[MULTITEMP] reference ensemble for OPT: "
                f"T={opt_temp:.2f} K (--temperature={ref_temp:.2f} K) "
                f"→ {conformers_xyz}"
            )
        else:
            conformers_xyz = pipeline_censo.stage_censo_prescreen(
                conformers_xyz, mol_dir, charge, log,
                temperature=censo_temperatures[0],
            )

    # ── Stage 2: OPT ────────────────────────────────────────────
    # The number of conformers is determined by the active mode:
    #   --boltzmann-threshold PCT : takes confs with Boltzmann weight ≥ PCT%
    #                               (requires CENSO's 1_SCREENING.out)
    #   automatic mode (default)  : select_nconf_auto based on energy spread
    if start_idx <= runtime.STEPS.index("opt"):
        boltz_conf_ids: list[str] = []
        if args.start == "opt":
            nconf = 1
            selection_mode = "start_opt_single"
        elif args.boltzmann_threshold is not None:
            # Weights from the most advanced CENSO result (3_REFINEMENT >
            # 2_OPTIMIZATION > 1_SCREENING), see _find_screening_out
            _screening_out = pipeline_select._find_screening_out(
                mol_dir, _censo_prescreen_dir)
            if _screening_out:
                nconf, boltz_conf_ids = pipeline_select.select_nconf_boltzmann(
                    conformers_xyz, _screening_out, log,
                    threshold=args.boltzmann_threshold,
                )
            else:
                nconf = 0

            # If no conformer was left by Boltzmann, before it would
            # silently fall back to select_nconf_auto with only a log.debug
            # (or not even that). That is fine IF CENSO never filtered the ensemble
            # (--allow-no-censo, --start opt, etc.) -- the heuristic is the
            # expected path. But if CENSO DID filter (conformers_xyz is already
            # not the input CREST ensemble) and even so no weight could be read
            # at all (1_SCREENING.out or another missing, not
            # parseable, or select_nconf_boltzmann could not match any
            # CONF# in the ensemble), that is the silent fail-open that
            # changes the OPT ensemble (and G_boltz downstream) without
            # leaving a trace -- now an error unless --allow-nconf-fallback.
            if nconf == 0:
                _censo_filtered = (conformers_xyz != _crest_ensemble)
                if _censo_filtered:
                    reason = (
                        "1_SCREENING.out (or another CENSO output) missing or not "
                        "parseable" if not _screening_out else
                        "select_nconf_boltzmann could not determine any "
                        "conformer from the Boltzmann weights"
                    )
                    if config.ALLOW_NCONF_FALLBACK:
                        log.warning(
                            f"[NCONF-BOLTZMANN]  ⚠  {reason} — "
                            f"--allow-nconf-fallback: falling back to "
                            f"select_nconf_auto"
                        )
                        selection_mode = "heuristic_fallback"
                    else:
                        log.error(
                            f"[NCONF-BOLTZMANN]  ✗  {reason} — aborting "
                            f"to avoid silently changing the selection of "
                            f"conformers that go to OPT (use "
                            f"--allow-nconf-fallback to allow it)."
                        )
                        sys.exit(1)
                else:
                    log.warning(
                        f"[NCONF-BOLTZMANN]  ⚠  CENSO did not filter the "
                        f"ensemble (see {_censo_prescreen_dir}) — "
                        f"--boltzmann-threshold not applied, using "
                        f"select_nconf_auto"
                    )
                    selection_mode = "heuristic_no_censo"
                nconf = pipeline_select.select_nconf_auto(conformers_xyz, log)
                boltz_conf_ids = []
            else:
                selection_mode = "boltzmann"
        else:
            nconf = pipeline_select.select_nconf_auto(conformers_xyz, log)
            selection_mode = "heuristic_explicit"

        _write_opt_selection_json(
            mol_dir, selection_mode, args.boltzmann_threshold,
            boltz_conf_ids if boltz_conf_ids else
            _first_nconf_ids(conformers_xyz, nconf), log,
        )

        # expected_natoms is derived from natoms_ref_xyz: it is the base molecule
        # of THIS protonation state (A/B/C/D/R), the same one that started
        # CREST for this mol_dir/charge (or, in automatic cycle mode, the
        # representative (de)protonated structure of that state). If
        # conformers_xyz points to the ensemble of another state, this number does not
        # will match, and stage_opt() detects it before writing
        # any opt.inp.
        try:
            _mol_atoms = core.read(str(natoms_ref_xyz))
            _expected_natoms = len(_mol_atoms)
        except Exception as e:
            log.warning(
                f"[OPT] could not read {natoms_ref_xyz} to derive "
                f"expected_natoms ({e}); skipping state/charge validation."
            )
            _expected_natoms = None

        opt_dirs = pipeline_select.stage_opt(
            conformers_xyz, mol_dir, charge, nconf, log,
            conf_ids=boltz_conf_ids if boltz_conf_ids else None,
            expected_natoms=_expected_natoms,
        )
        if not opt_dirs:
            log.error("No conformer optimized correctly. Aborting.")
            sys.exit(1)
    else:
        opt_dirs = _previous_ok_dirs(
            mol_dir / core.SUBDIR_OPT, log, "OPT",
            # --start freq places an opt_opt.xyz without opt.out: that also counts.
            ok=lambda d: (orca_out.check_opt_converged(d / "opt.out")
                          or (not (d / "opt.out").exists()
                              and orca_out.resolve_opt_xyz(d) is not None)),
        )

    # ── Stage 3: NUMFREQ ────────────────────────────────────────
    if args.skipnumfreq:
        log.warning(
            "[NUMFREQ] SKIPPED due to --skipnumfreq — SP/TDDFT will use "
            "the 02_opt/ geometry directly. No NumFreq thermal corrections "
            "in the pKa thermodynamic cycle."
        )
        freq_dirs = opt_dirs
    elif start_idx <= runtime.STEPS.index("numfreq"):
        freq_dirs = pipeline_select.stage_numfreq(opt_dirs, mol_dir, charge, log)
        if not freq_dirs:
            log.error("No frequency calculation completed. Aborting.")
            sys.exit(1)
    else:
        freq_dirs = _previous_ok_dirs(mol_dir / core.SUBDIR_FREQ, log, "NUMFREQ",
                                      ok=lambda d: orca_out.check_success(d / "freq.out"))

    # ── Stage 4: SP (gas phase) — REQUIRED ─────────────────────
    # SP is the minimum stage required to consider the pipeline finished.
    # If no conformer completes, it aborts before reaching
    # "PIPELINE FINISHED" (see sys.exit(1) below).
    if start_idx <= runtime.STEPS.index("sp"):
        sp_dirs = pipeline_select.stage_sp(freq_dirs, mol_dir, charge, log)
        if not sp_dirs:
            log.error("No SP completed. Aborting "
                      "(gas-phase SP is mandatory to finish the pipeline).")
            sys.exit(1)
    else:
        sp_dirs = _previous_ok_dirs(mol_dir / core.SUBDIR_SP, log, "SP",
                                    ok=lambda d: orca_out.check_success(d / "sp.out"))
        if not sp_dirs:
            log.error("[SP] no valid previous directories available. Aborting "
                      "(gas-phase SP is mandatory to finish the pipeline).")
            sys.exit(1)

    # ── Stage 4b: SP_GAS (OPTIONAL — requires --spgas) ───────────
    # Identical to SP (Stage 4) but without CPCM(water). Does not block
    # "PIPELINE FINISHED" — it is additive, like --adc2.
    if args.spgas:
        log.info(f"[SP_GAS] computing gas-phase SP (without CPCM) for "
                 f"{len(sp_dirs)} conformers from 04_sp/")
        spgas_dirs = pipeline_select.stage_sp_gas(sp_dirs, mol_dir, log)
        if not spgas_dirs:
            log.warning("[SP_GAS] no calculation completed.")
        else:
            log.info(f"[SP_GAS] {len(spgas_dirs)}/{len(sp_dirs)} completed ✓")
    else:
        log.info("[SP_GAS] not included in this run (optional — use --spgas)")

    # ── Stage 4c: SP_SMD (OPTIONAL — requires --spsmd) ────────────
    # Identical to SP (Stage 4) but with SMD(water) instead of CPCM(water).
    # Does not block "PIPELINE FINISHED" — it is additive, like --spgas/--adc2.
    if args.spsmd:
        log.info(f"[SP_SMD] computing SP with SMD(water) for "
                 f"{len(sp_dirs)} conformers from 04_sp/ "
                 f"(Boltzmann filter > {args.spsmd_boltzmann_threshold}% "
                 f"∪ cumulative ≥ {args.spsmd_cumulative_pct}%)")
        spsmd_dirs = pipeline_select.stage_sp_smd(sp_dirs, mol_dir, log,
                                   boltzmann_min_pct=args.spsmd_boltzmann_threshold,
                                   temperature=args.temperature,
                                   cumulative_pct=args.spsmd_cumulative_pct)
        if not spsmd_dirs:
            log.warning("[SP_SMD] no calculation completed.")
        else:
            log.info(f"[SP_SMD] {len(spsmd_dirs)}/{len(sp_dirs)} completed ✓")
    else:
        log.info("[SP_SMD] not included in this run (optional — use --spsmd)")

    # ── Stage 5: TDDFT ──────────────────────────────────────────
    if start_idx <= runtime.STEPS.index("tddft"):
        tddft_dirs = pipeline_select.stage_tddft(sp_dirs, mol_dir, charge, log)
        if not tddft_dirs:
            log.warning("No TDDFT completed.")
        else:
            log.info(f"[TDDFT] {len(tddft_dirs)} spectra computed ✓")
    else:
        log.info("[TDDFT] not included in this run")

    # ── Stage 6: ADC2 (OPTIONAL — requires --adc2) ───────────────
    # ADC2 no longer runs by default. It only runs if the user explicitly
    # requests it with --adc2 (or standalone with --start adc2,
    # handled in its own block above). The pipeline is considered
    # FINISHED with only SP (mandatory) completed; ADC2 is an extra.
    if args.adc2 and start_idx <= runtime.STEPS.index("adc2"):
        adc2_dir = pipeline_stages.stage_adc2(mol_dir, charge, log, mol_name=mol_name)
        if adc2_dir is None:
            log.warning("[ADC2] Could not complete ADC2 validation.")
        else:
            log.info(f"[ADC2] validation completed ✓ → {adc2_dir}")
    else:
        log.info("[ADC2] not included in this run (optional — use --adc2 to enable it)")

    log.info("=" * 60)
    log.info("PIPELINE FINISHED  (required gas-phase SP: OK)")
    log.info(f"Results in: {mol_dir.resolve()}")
    log.info("=" * 60)


def _split_argv_by_mol(argv):
    """
    Splits argv into:
      - preamble: tokens BEFORE the first --mol ("global" flags that
        apply to all molecules: --status, --cores, --nprocs,
        --maxcore, --nprocs-numfreq, --maxcore-numfreq, etc.)
      - mol_blocks: list of blocks. Each block starts at a
        "--mol" token (or "--mol=...") and contains all the flags that
        follow it up to the next "--mol" (or the end of argv).

    This allows chaining several molecules in a single command, where
    each one carries its own specifications (--charge, --start,
    --skipnumfreq, --nroot, --multitemp, --boltzmann-threshold, etc.)
    respecting the order in which they are typed in the terminal, e.g.:

        python pipeline.py --mol molecules/B.xyz --charge -1 \\
                            --mol molecules/C.xyz --charge -2

    Here --charge -1 belongs only to B.xyz and --charge -2 only to C.xyz.
    A flag repeated within the same block (e.g. --cores set again
    after a --mol) overrides the preamble value for that particular
    molecule, since argparse always keeps the
    last occurrence of a flag.
    """
    def _is_mol_flag(tok):
        return tok == "--mol" or tok.startswith("--mol=")

    mol_indices = [i for i, tok in enumerate(argv) if _is_mol_flag(tok)]
    if not mol_indices:
        return argv, []

    preamble = argv[:mol_indices[0]]
    blocks = []
    for j, start in enumerate(mol_indices):
        end = mol_indices[j + 1] if j + 1 < len(mol_indices) else len(argv)
        blocks.append(argv[start:end])
    return preamble, blocks


def _main_run(argv: "list[str] | None" = None, prog: str = "maaqc.py run") -> None:
    # `run`/`status` (both dispatch here, see main()) need
    # taskset/CREST/CENSO/xTB, POSIX process groups (os.killpg), etc.,
    # none of which exist on native Windows. Fail fast with a clear message
    # instead of a confusing AttributeError deep inside a stage. `import
    # maaqc`, `collect`, `pka`, `calibrate` and `cubes` don't call this
    # function and are unaffected.
    if sys.platform == "win32":
        sys.exit("maaqc.py run/status requires Linux or macOS (CREST "
                 "has no native Windows build) -- on Windows, use WSL2.")
    parser = argparse.ArgumentParser(
        prog=prog,
        description=(
            "Pipeline ORCA: CREST → CENSO (prescreen) → Opt → NumFreq → SP → TDDFT → ADC2\n"
            "CREST and CENSO pre-screening are mandatory. The number of conformers for OPT\n"
            "is determined automatically (min 3, max 20) according to the conformational landscape."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples (normal mode):
  # Full pipeline from scratch, 8 total cores
  python pipeline.py --mol molecules/mglyval.xyz --charge -1 --cores 8

  # Resume from OPT (CREST+CENSO already done in 01_crest/ and 01b_censo_prescreen/)
  python pipeline.py --mol molecules/mglyval.xyz --charge -1 --start opt

  # Resume from SP (opt and freq already done)
  python pipeline.py --mol molecules/mglyval.xyz --charge -1 --start sp

  # Resume an interrupted NumFreq (automatic restart detection)
  python pipeline.py --mol molecules/mglyval.xyz --charge -1 --start numfreq
  # → if freq_D*.res.Gradients is in the folder, enables Restart true only

  # SP+NRoots 1 on the 5 best conformers by E_OPT (requires complete 02_opt/)
  python pipeline.py --mol molecules/mglyval.xyz --charge -1 --nroot
  python pipeline.py --mol molecules/mglyval.xyz --charge -1 --nroot --nroot-top 3

  # Standalone ADC2: ONLY requires 04_sp/ (ignores crest/opt/numfreq/tddft
  # even if they do not exist on disk). Useful when everything but 04_sp/
  # has already been deleted to free up space (ADC2 needs ~400GB free).
  python pipeline.py --mol molecules/mglyval.xyz --charge -1 --start adc2

  # Normal pipeline + ADC2 at the end (ADC2 is OPTIONAL: without --adc2 the
  # pipeline is considered finished as soon as SP, which is mandatory, completes).
  python pipeline.py --mol molecules/mglyval.xyz --charge -1 --adc2

  # See status of all runs
  python pipeline.py --status

  # Run ONLY CENSO on an already existing ensemble (replaces invoking
  # `censo` by hand in the terminal — sets up OMP_NUM_THREADS/MKL/OPENBLAS and
  # taskset the same way as the full pipeline, avoiding core oversubscription):
  python pipeline.py --censo-standalone runs/A/01_crest/crest_conformers.xyz \\
                      --charge -1 --temperature 274.15 --cores 12

Examples (multi-molecule mode, repeated --mol):
  # Run B.xyz (charge -1) and then C.xyz (charge -2), consecutively.
  # Each molecule takes the specifications that follow it in the terminal
  # up to the next --mol.
  python pipeline.py --mol molecules/B.xyz --charge -1 \\
                      --mol molecules/C.xyz --charge -2

  # Same, but C.xyz also skips NumFreq and B.xyz resumes from OPT:
  python pipeline.py --mol molecules/B.xyz --charge -1 --start opt \\
                      --mol molecules/C.xyz --charge -2 --skipnumfreq

  # Global flags (--cores, etc.) placed BEFORE the first --mol are
  # inherited by all molecules in the queue:
  python pipeline.py --cores 8 \\
                      --mol molecules/B.xyz --charge -1 \\
                      --mol molecules/C.xyz --charge -2
        """,
    )
    parser.add_argument("--mol",    type=Path, help="path to the input .xyz")
    parser.add_argument(
        "--charge", type=int, default=None,
        help=(
            "formal charge of the molecule. OPTIONAL: if omitted, it is "
            "automatically inferred from the file name according to the "
            "protonation-state suffix (…A=+1, …B=-1, …C=-2, "
            "…D=0, …R=0). Pass an explicit --charge to force another "
            "value or if the name does not follow that convention."
        ),
    )
    _protonation_group = parser.add_mutually_exclusive_group()
    _protonation_group.add_argument(
        "--autoprotonate", action="store_true",
        help=(
            "Only affects the initial CREST stage (01_crest/, requires "
            "--start crest, the default): instead of normal conformational "
            "sampling, runs CREST in --protonate mode to generate and "
            "rank candidate protonation sites. --T/--chrg/--uhf 0/--alpb water "
            "are kept the same as normal CREST — "
            "only the mode flag changes. The result (protonated.xyz) is "
            "copied to 01_crest/crest_conformers.xyz. WARNING: the "
            "resulting structures have REAL charge = --charge + 1; "
            "this flag does NOT propagate that change to later stages "
            "(OPT/SP/...), which keep using --charge as is — start "
            "a new run with the correct --charge on the chosen "
            "structure to continue the pipeline."
        ),
    )
    _protonation_group.add_argument(
        "--autodeprotonate", action="store_true",
        help=(
            "Analogous to --autoprotonate but with CREST's --deprotonate "
            "mode (candidate deprotonation sites), same mechanics "
            "(--T/--chrg/--uhf 0/--alpb water unchanged, output "
            "normalized to 01_crest/crest_conformers.xyz). WARNING: the "
            "resulting REAL charge = --charge - 1; it is likewise not "
            "propagated to this run's later stages."
        ),
    )
    parser.add_argument("--start",  choices=runtime.STEPS + ["freq"], default="crest",
                        help="stage to start from (default: crest). "
                             "SP (gas phase) is mandatory: the pipeline is not "
                             "considered finished without completing it. "
                             "ADC2 is optional in the normal pipeline (use --adc2 "
                             "to include it); --start adc2 is special: it only "
                             "requires 04_sp/, ignoring all other stages and "
                             "their directories.")
    parser.add_argument("--status", action="store_true",
                        help="show status of all runs and exit")
    parser.add_argument("--rerun-stale", action="store_true",
                        help="if an already finished ORCA job was computed with parameters "
                             "different from the current ones (input, charge or source "
                             "geometry; see <job>/job.json), archive it in "
                             "<job>/_archive/ and recompute it. Without this flag it is only "
                             "warned about and reused.")
    parser.add_argument(
        "--censo-standalone", type=Path, default=None, metavar="ENSEMBLE_XYZ",
        help=(
            "Runs ONLY CENSO (--prescreening --screening) on an already existing "
            "multi-XYZ ensemble (e.g. crest_conformers.xyz), with the "
            "SAME core isolation (taskset + OMP_NUM_THREADS/MKL/"
            "OPENBLAS + anti-relaunch lockfile) that the normal pipeline "
            "uses for CENSO — avoids the problem of invoking `censo` by "
            "hand without those variables, which oversubscribes cores badly and "
            "risks clobbering a previous run over the same directory. "
            "Ignores --mol/--start/--multitemp/etc. Uses --charge (mandatory "
            "if != 0), --temperature and --cores (total cores for CENSO; "
            "default: the pipeline's same NPROCS_CREST). Output in "
            "<ENSEMBLE_XYZ>_censo/ next to the input xyz, unless --out is given."
        ),
    )
    parser.add_argument(
        "--out", type=Path, default=None, metavar="DIR",
        help="(only with --censo-standalone) output directory.",
    )
    parser.add_argument(
        "--censo-refine", action="store_true",
        help=(
            "CENSO also runs optimization (r2SCAN-3c/CPCM) and refinement "
            "(ωB97X-D3/def2-TZVP SMD, 95 %% Boltzmann); the ensemble passed to "
            "OPT comes from 3_REFINEMENT with r2SCAN-3c geometries. If a "
            "1_SCREENING/2_OPTIMIZATION already finished exists, it resumes from there. "
            "Uses censo2rc_refine (bundled with the maaqc package) unless --censo-rc is given."
        ),
    )
    parser.add_argument(
        "--censo-rc", type=Path, default=None, metavar="RCFILE",
        help=(
            "CENSO configuration (--inprc). Default: censo2rc_screen, or "
            "censo2rc_refine with --censo-refine (both bundled with the "
            "maaqc package, NOT ~/.censo2rc). Empty [paths] entries (orca/xtb) are "
            "filled in automatically before launching CENSO."
        ),
    )
    parser.add_argument(
        "--omp-min", type=int, default=config.CENSO_OMP_MIN, metavar="N",
        help=(
            "(only with --censo-standalone) minimum OpenMP threads per "
            f"CENSO sub-job — passed as is to `censo --omp-min` AND "
            f"used to compute the environment's OMP_NUM_THREADS (never the "
            f"full --cores pool; see CENSO_OMP_MIN in the code for the "
            f"why). Default: {config.CENSO_OMP_MIN}, same as CENSO's default."
        ),
    )
    parser.add_argument(
        "--skipnumfreq", action="store_true",
        help=(
            "Skips NUMFREQ and goes directly from OPT to SP/TDDFT. "
            "Uses the 02_opt/ geometry "
            "directly as SP input, without NumFreq thermal corrections."
        ),
    )
    parser.add_argument(
        "--adc2", action="store_true",
        help=(
            "Includes the ADC2 stage (07_adc2/) at the end of the normal pipeline. "
            "OPTIONAL: without this flag, the pipeline is considered FINISHED upon "
            "completing SP (04_sp/, gas phase), which is the mandatory stage "
            "and minimum finishing requirement. TDDFT still runs "
            "unless --start is later than that stage; ADC2, however, "
            "must be explicitly requested with --adc2 (or standalone "
            "with --start adc2, which still works the same way)."
        ),
    )
    parser.add_argument(
        "--spgas", action="store_true",
        help=(
            "Includes the gas-phase SP stage (04b_sp_gas/) — OPTIONAL, only "
            "computed if explicitly requested. Identical to SP with CPCM(water) "
            "but without CPCM (same geometry, same charge/mult, read from "
            "04_sp/<conf_id>/opt_opt.xyz and sp.inp). "
            "If --mol points to a .xyz: it is added as an extra step at the end of "
            "that run. If --mol points to a group folder (e.g. MGLYVAL, "
            "without molecules/): computes all missing sp_gas of ALL "
            "runs/ inside that folder, without running any other step."
        ),
    )
    parser.add_argument(
        "--spsmd", action="store_true",
        help=(
            "Includes the SP stage with SMD(water) (04c_sp_smd/) — OPTIONAL, "
            "only computed if explicitly requested. Identical to SP with "
            "CPCM(water) but using SMD(water) instead of CPCM(water) (same "
            "geometry, same charge/mult, read from 04_sp/<conf_id>/"
            "opt_opt.xyz and sp.inp). "
            "If --mol points to a .xyz: it is added as an extra step at the end of "
            "that run. If --mol points to a group folder (e.g. MGLYVAL, "
            "without molecules/): computes all missing sp_smd of ALL "
            "runs/ inside that folder, without running any other step."
        ),
    )

    # ── Compute resources ─────────────────────────────────────────────────
    res_group = parser.add_argument_group(
        "Compute resources",
        "Use --cores for simple control (recommended). The advanced options\n"
        "allow adjusting each stage separately and override --cores.",
    )
    res_group.add_argument(
        "--cores", type=int, default=None, metavar="N",
        help=(
            "TOTAL cores available for the pipeline. The script distributes them\n"
            "automatically among stages (OPT / NumFreq / SP / TDDFT).\n"
            "  maxcore is recalculated as (RAM_total_MB × 0.85) // cores,\n"
            "  with RAM_total_MB = 28000 by default (adjust in MAX_RAM_MB)."
        ),
    )
    res_group.add_argument(
        "--nprocs", type=int, default=None, metavar="N",
        help=(
            f"(advanced) Cores per OPT / SP / TDDFT job. "
            f"Overrides the OPT part of --cores. Default: {runtime.NPROCS}."
        ),
    )
    res_group.add_argument(
        "--maxcore", type=int, default=None, metavar="MB",
        help=(
            f"(advanced) MB/core for OPT / SP / TDDFT. "
            f"Default: {runtime.MAXCORE}. RAM per job = --nprocs × MB."
        ),
    )
    res_group.add_argument(
        "--nprocs-numfreq", type=int, default=None, metavar="N",
        help=(
            f"(advanced) Cores for NumFreq. "
            f"Overrides the NumFreq part of --cores. Default: {runtime.NPROCS_NUMFREQ}."
        ),
    )
    res_group.add_argument(
        "--maxcore-numfreq", type=int, default=None, metavar="MB",
        help=f"(advanced) MB/core for NumFreq. Default: {runtime.MAXCORE_NUMFREQ}.",
    )

    parser.add_argument(
        "--allow-no-censo", action="store_true",
        help=(
            "Allows continuing with the UNFILTERED CREST ensemble if CENSO is not "
            "available or fails. By default this is a fatal error (the unfiltered "
            "ensemble silently changes the protocol)."
        ),
    )
    parser.add_argument(
        "--allow-crest-best", action="store_true",
        help=(
            "If CREST finishes with returncode != 0 (or without crest_conformers.xyz) "
            "but left crest_best.xyz (a single structure: the minimum), it is used as "
            "a 1-conformer ensemble in THIS run, with a warning. It is NOT copied "
            "to the canonical name crest_conformers.xyz (a later normal run "
            "must run full CREST again). By default, a "
            "CREST with returncode != 0 is a fatal error."
        ),
    )
    parser.add_argument(
        "--allow-nconf-fallback", action="store_true",
        help=(
            "If CENSO DID filter the ensemble but no Boltzmann weight can be read "
            "from its .out (missing, not parseable, or another CENSO version "
            "with a different table format), allows falling back to "
            "select_nconf_auto with a warning. By default this is a fatal error "
            "(the change in conformer selection for OPT, and with it "
            "G_boltz downstream, would go untracked). Does not affect the case "
            "where CENSO did not filter anything (--allow-no-censo, --start opt, "
            "etc.): there select_nconf_auto was always the expected path."
        ),
    )

    # ── SP + NRoots 1 mode ─────────────────────────────────────────────────
    parser.add_argument(
        "--nroot", action="store_true",
        help=(
            "SP+NRoots 1 mode: computes an SP with minimal TD-DFT (NRoots 1) "
            "on the best conformers by OPT DFT energy (02_opt/). "
            "The inputs are written to 06_sp_nroot/<conf_id>/sp_nroot.inp. "
            "Requires that OPT has completed."
        ),
    )
    parser.add_argument(
        "--nroot-top", type=int, default=5, metavar="N",
        help=(
            "Number of conformers (top-N by E_OPT) to run "
            "SP+NRoots 1 on with --nroot (default: 5)."
        ),
    )

    # ── Multi-temperature mode (CENSO) ─────────────────────────────────────
    parser.add_argument(
        "--multitemp", action="store_true",
        help=(
            "Multi-temperature mode: runs CENSO pre-screening at multiple "
            "temperatures defined by --trange T_ini T_fin N_points. "
            "Each temperature produces its own ensemble in "
            "01b_censo_prescreen/T<temp>K/. "
            "--trange is optional (default: 274 298 24)."
        ),
    )
    parser.add_argument(
        "--trange", type=float, nargs=3, metavar=("T_INI", "T_FIN", "N"),
        default=None,
        help=(
            "Temperature range for --multitemp. "
            "Format: T_INI T_FIN N  (in K, N = number of points, includes endpoints). "
            "Default when --multitemp is active: 274 298 24 "
            "(24 evenly spaced points from 274 K to 298 K). "
            "If N=1, only T_INI is used."
        ),
    )
    parser.add_argument(
        "--temperature", type=float, default=298.15, metavar="T",
        help=(
            "Reference temperature for CENSO: "
            "in normal mode (without --multitemp) it is the only temperature used; "
            "in --multitemp mode it is the temperature whose CENSO ensemble is used "
            "to select the conformers that go to OPT. "
            "In K. Default: 298.15 (25 °C)."
        ),
    )

    parser.add_argument(
        "--boltzmann-threshold", type=float, default=5.0, metavar="PCT",
        help=(
            "Boltzmann weight threshold (%%) to select conformers that go "
            "to OPT. Requires that CENSO has generated 1_SCREENING.out with the weights. "
            "Example: --boltzmann-threshold 5.0 selects confs with weight ≥ 5%% "
            "(typically CONF7=41.7%%, CONF290=34.8%%, CONF81=5.9%% for SB). "
            "If not specified, select_nconf_auto is used (default behavior). "
            "If the threshold leaves < NCONF_MIN conformers, they are filled in automatically."
        ),
    )
    parser.add_argument(
        "--spsmd-boltzmann-threshold", type=float, default=5.0, metavar="PCT",
        help=(
            "MINIMUM individual Boltzmann weight (%%) for a 04_sp/ conformer "
            "to pass into SP_SMD (--spsmd). The weight is computed from the "
            "pre-existing SP energies (04_sp/*/sp.out), per state/run. "
            "Combined by UNION with --spsmd-cumulative-pct. Default: 5.0 "
            "(previously 20.0, which left states with only 1 SMD conformer and "
            "biased G_boltz). If there are no valid SP energies it falls back to "
            "the CENSO filter (1_SCREENING.out) and, if there is no data either, to "
            "all conformers (fail-open)."
        ),
    )
    parser.add_argument(
        "--spsmd-cumulative-pct", type=float, default=pipeline_select.SPSMD_CUMULATIVE_PCT,
        metavar="PCT",
        help=(
            "CUMULATIVE Boltzmann weight (%%) to cover with --spsmd: the "
            "highest-weight conformers are kept until the sum reaches >= PCT, in addition to those "
            "that exceed --spsmd-boltzmann-threshold. Default: 95.0. Avoids "
            "truncating the SMD ensemble (which biases G_boltz by up to RT·ln(1/f)). "
            "Use 100 to run all conformers."
        ),
    )


    raw_argv = list(sys.argv[1:] if argv is None else argv)

    # --censo-standalone is global and higher priority, same as --status:
    # if present, everything else is ignored (--mol, --start, --multitemp...) and
    # only CENSO is run on the given ensemble, via _run_censo_standalone_cli
    # (which exits the process on its own with SystemExit).
    if "--censo-standalone" in raw_argv:
        cs_args = parser.parse_args(raw_argv)
        if cs_args.censo_standalone:
            pipeline_censo._run_censo_standalone_cli(cs_args)
            return

    # --status is global and takes precedence: if it appears in any
    # part of the command, everything else is ignored (including --mol
    # repeated) and only the status of the runs is printed.
    if "--status" in raw_argv:
        status_args = parser.parse_args(raw_argv)
        if status_args.status:
            print_status()
            return

    preamble, mol_blocks = _split_argv_by_mol(raw_argv)

    if not mol_blocks:
        # No --mol: classic single-run behaviour
        # (parser.error if --mol was required and not given).
        args = parser.parse_args(raw_argv)
        _run_one(args, parser)
        return

    if len(mol_blocks) == 1:
        args = parser.parse_args(preamble + mol_blocks[0])
        _run_one(args, parser)
        return

    # ================================================================
    #  MULTI-MOLECULE MODE: repeated --mol -> run one after another
    # ================================================================
    # Each block (--mol ... up to the next --mol) is parsed as
    # preamble + block, so that the specifications (--charge,
    # --start, --skipnumfreq, --nroot, --multitemp, etc.) are applied
    # according to the order in which they were typed in the terminal, and the flags
    # globals (--cores, --status, etc.) placed BEFORE the first --mol
    # are inherited by all molecules unless overridden
    # within a particular molecule's block.
    n = len(mol_blocks)
    print(f"\n{'='*60}")
    print(f"MULTI-MOLECULE MODE: {n} molecules in the queue (sequential run)")
    print(f"{'='*60}")

    summary = []
    for i, block in enumerate(mol_blocks, start=1):
        run_argv = preamble + block
        try:
            args = parser.parse_args(run_argv)
        except SystemExit:
            print(f"[{i}/{n}] ERROR: invalid arguments in this block -- skipped.")
            summary.append((f"run_{i}", "ERROR: invalid arguments"))
            continue

        label = args.mol.name if args.mol else f"run_{i}"
        charge_str = args.charge if args.charge is not None else "auto"
        print(f"\n{'#'*60}")
        print(f"[{i}/{n}] {label}  (charge={charge_str}, start={args.start})")
        print(f"{'#'*60}\n")

        try:
            _run_one(args, parser)
            summary.append((label, "OK"))
        except SystemExit as e:
            code = 0 if e.code is None else (e.code if isinstance(e.code, int) else 1)
            if code == 0:   # sys.exit() / sys.exit(0) is a normal finish
                summary.append((label, "OK"))
                continue
            if code == 130:
                # Ctrl-C/SIGTERM: _sigint_handler already killed the active ORCA processes;
                # does NOT move on to the next molecule.
                print(f"\n[{i}/{n}] {label}: interrupted — stopping the queue.")
                raise
            print(f"\n[{i}/{n}] {label}: finished with an error (sys.exit={code}). "
                  f"Continuing with the next molecule...\n")
            summary.append((label, f"ERROR (sys.exit={code})"))
        except Exception as e:
            print(f"\n[{i}/{n}] {label}: unhandled exception: {e!r}. "
                  f"Continuing with the next molecule...\n")
            summary.append((label, f"EXCEPTION: {e}"))

    print(f"\n{'='*60}")
    print("MULTI-MOLECULE SUMMARY")
    print(f"{'='*60}")
    for label, status in summary:
        print(f"  {label:30s} -> {status}")
    print(f"{'='*60}\n")
    # Each molecule that did not finish "OK" counts as a partial failure,
    # even if the queue carries on with the rest (see _PARTIAL_FAILURES).
    runtime._PARTIAL_FAILURES += sum(1 for _, status in summary if status != "OK")
