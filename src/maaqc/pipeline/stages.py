"""maaqc.pipeline.stages -- compute stages: opt, numfreq, SP (gas/solvent/
SMD), TD-DFT and ADC(2) drivers on top of the ORCA workers."""
from __future__ import annotations

from typing import Optional
from pathlib import Path
import datetime
import json
import logging
import subprocess
import time

from maaqc import config
from maaqc import core
from maaqc import jobio
from maaqc import orca_out
from maaqc.pipeline import orca as pipeline_orca
from maaqc import runtime


# ─────────────────────────────────────────────
#  EXPERIMENTAL λmax REGISTRY
# ─────────────────────────────────────────────
#
# Maps the run folder name (= mol_xyz.stem, e.g. "A", "SA")
# to the experimental λmax in nm.  Looked up in stage_adc2 to compute
# Δλ = λ_ADC2 − λ_exp and record it in the log and in adc2_results.json.
#
# Canonical source: molecules.yml in the working directory (next to the script).
# If the file does not exist or does not contain the key, the
# EXP_LAMBDA_FALLBACK fallback dictionary defined here is used.
#
# molecules.yml format:
#   exp_lambda:
#     A:   335.0   # M-Gly:Val state A (free carboxylate)
#     B:   335.0   # M-Gly:Val state B
#     C:   335.0   # M-Gly:Val state C
#     D:   335.0   # M-Gly:Val state D (zwitterion)
#     R:   335.0   # M-Gly:Val state R (neutral tautomer)
#     SA:  334.0   # Shinorine state A
#     SB:  334.0   # Shinorine state B
#     SR:  334.0   # Shinorine state R
#
# To add a new molecule without touching the code:
#   echo "  MiMol: 320.0" >> molecules.yml

EXP_LAMBDA_FALLBACK: dict[str, float] = {
    # M-Gly:Val — experimental λmax ~ 335 nm (UV-Vis in water, Antarctic MAAs)
    "A":  335.0,
    "B":  335.0,
    "C":  335.0,
    "D":  335.0,
    "R":  335.0,
    # Shinorine — λmax experimental ~ 334 nm
    "SA": 334.0,
    "SB": 334.0,
    "SC": 334.0,
    "SD": 334.0,
    "SR": 334.0,
}


# Resolved lazily too -- see _resolve_molecules_yml().
_MOLECULES_YML: Optional[Path] = None


def _resolve_molecules_yml() -> Path:
    if _MOLECULES_YML is not None:
        return _MOLECULES_YML
    paper_root = config._resolve_paper_root()
    return next((p for p in (Path.cwd() / "molecules.yml", paper_root / "molecules.yml")
                 if p.exists()), paper_root / "molecules.yml")


def load_exp_lambda(mol_name: str, log: logging.Logger) -> Optional[float]:
    """
    Returns the experimental λmax (nm) for mol_name.

    Lookup order:
      1. molecules.yml  →  exp_lambda:<mol_name> section
      2. EXP_LAMBDA_FALLBACK  (dictionary in this script)
      3. None  (not available; stage_adc2 skips Δλ but does not fail)

    The YAML is read without PyYAML to avoid adding a dependency: only
    "  key: value" lines inside the "exp_lambda:" block are parsed, which is
    enough for the flat format we use.
    """
    # ── Try to read molecules.yml ──────────────────────────────
    molecules_yml = _resolve_molecules_yml()
    if molecules_yml.exists():
        try:
            text = molecules_yml.read_text(encoding="utf-8", errors="replace")
            in_block = False
            for line in text.splitlines():
                stripped = line.strip()
                if stripped.startswith("exp_lambda:"):
                    in_block = True
                    continue
                if in_block:
                    # Exit the block if a top-level key appears (no indentation)
                    if line and not line[0].isspace():
                        in_block = False
                        continue
                    # Parse "  key: value"
                    if ":" in stripped and not stripped.startswith("#"):
                        key, _, val = stripped.partition(":")
                        key = key.strip()
                        val = val.split("#")[0].strip()   # ignore inline comments
                        if key == mol_name:
                            try:
                                return float(val)
                            except ValueError:
                                log.warning(
                                    f"[EXP_LAMBDA] molecules.yml: invalid value "
                                    f"for '{mol_name}': '{val}'"
                                )
        except OSError as e:
            log.warning(f"[EXP_LAMBDA] Could not read molecules.yml: {e}")

    # ── Fallback: dictionary in the script ───────────────────────
    if mol_name in EXP_LAMBDA_FALLBACK:
        log.debug(
            f"[EXP_LAMBDA] '{mol_name}' not found in molecules.yml "
            f"— using fallback ({EXP_LAMBDA_FALLBACK[mol_name]:.1f} nm)"
        )
        return EXP_LAMBDA_FALLBACK[mol_name]

    log.warning(
        f"[EXP_LAMBDA] experimental λmax not available for '{mol_name}'. "
        f"Add it in molecules.yml under 'exp_lambda:' to get Δλ."
    )
    return None


# ─────────────────────────────────────────────
#  PIPELINE STAGES
# ─────────────────────────────────────────────

def stage_crest(mol_xyz: Path, mol_dir: Path, charge: int,
                log: logging.Logger, autoprotonate: bool = False,
                autodeprotonate: bool = False) -> Optional[Path]:
    """
    Stage 01_crest: runs CREST on the input molecule.

    Normal mode: standard conformational sampling.
    Autoprotonate/autodeprotonate mode: uses CREST's --protonate/--deprotonate
    mode to generate and rank candidate (de)protonation sites,
    instead of normal conformational sampling. --T/--chrg/
    --uhf/--alpb water are kept the same as in normal mode — only the
    mode flag changes. The result is normalized to 01_crest/crest_conformers.xyz so
    that the rest of the pipeline uses it unchanged.

    WARNING: the structures resulting from these two modes have
    real charge = charge ± 1 (CREST handles this internally by adding/subtracting the
    proton on top of the starting --chrg), but this function does NOT adjust
    `charge` for the rest of the pipeline — that is left to the caller's
    discretion (see --autoprotonate/--autodeprotonate in the CLI).

    Returns the path to crest_conformers.xyz, or None if it fails.
    """
    crest_dir = mol_dir / core.SUBDIR_CREST
    crest_dir.mkdir(parents=True, exist_ok=True)

    input_xyz      = crest_dir / "crest_input.xyz"
    conformers_xyz = crest_dir / "crest_conformers.xyz"

    # Inputs that define the ensemble (not --T, the thread count).
    fp = {
        "stage": "crest",
        "charge": charge,
        "uhf": 0,
        "mode": ("protonate" if autoprotonate else
                 "deprotonate" if autodeprotonate else "normal"),
        "solvent": "alpb water",
        "input_xyz_sha1": jobio.xyz_sha1(mol_xyz),
    }

    # Skip if it already exists and is not empty
    if conformers_xyz.exists() and conformers_xyz.stat().st_size > 0:
        jobio.check_stage_fingerprint(crest_dir, fp, log, "CREST")
        log.info(f"[CREST] {conformers_xyz} already exists — skipping")
        return conformers_xyz

    orca_out.safe_copy(mol_xyz, input_xyz)

    if autoprotonate:
        mode_str = "  [--autoprotonate → crest --protonate]"
    elif autodeprotonate:
        mode_str = "  [--autodeprotonate → crest --deprotonate]"
    else:
        mode_str = ""

    log.info(f"[CREST] launching on {mol_xyz.name}  (charge={charge})"
             + mode_str
             + ("  [nohup]" if runtime.USE_NOHUP else ""))
    crest_bin = config._resolve_crest_bin()
    cmd = [str(crest_bin), str(input_xyz.name)]
    if autoprotonate:
        cmd.append("--protonate")
    elif autodeprotonate:
        cmd.append("--deprotonate")
    cmd += [
        "--T", str(runtime.NPROCS_CREST),
        "--chrg", str(charge),
        "--uhf", "0",
        "--alpb", "water",
    ]

    returncode = None
    t0 = time.time()
    proc = None
    try:
        with open(crest_dir / "crest.log", "w", encoding="utf-8") as flog:
            # Popen (not subprocess.run) + registration in _active_procs,
            # same as run_orca()/_run_censo_locked() -- CREST runs in its
            # own process group (start_new_session) and its xtb children
            # (--alpb mode) were not receiving any signal on timeout/Ctrl-C,
            # being left orphaned, occupying CPUs.
            proc = subprocess.Popen(
                runtime._apply_nohup(cmd),
                stdout=flog,
                stderr=subprocess.STDOUT,
                cwd=crest_dir,
                env=runtime.build_omp_env(runtime.NPROCS_CREST),
                start_new_session=runtime.USE_NOHUP,
            )
            runtime._register_proc(proc)
            try:
                returncode = proc.wait(timeout=config.CREST_TIMEOUT_HOURS * 3600)
            finally:
                with runtime._procs_lock:
                    try:
                        runtime._active_procs.remove(proc)
                    except ValueError:
                        pass
    except subprocess.TimeoutExpired:
        # Whole group: proc.kill() on the leader left the xtb children alive.
        runtime._terminate_group(proc)
        log.error(f"[CREST] TIMEOUT ({config.CREST_TIMEOUT_HOURS} h) — process killed")
        return None
    except FileNotFoundError:
        log.error(f"[CREST] CREST executable not found: {crest_bin} "
                  f"— set MAAQC_CREST to its full path, or put it on PATH")
        return None
    except Exception as e:
        if proc is not None:
            runtime._terminate_group(proc)
        log.error(f"[CREST] unexpected error: {e}")
        return None
    except BaseException:
        # SystemExit (e.g. _sigint_handler on Ctrl-C) or another exit
        # signal while CREST was running: kill the group before propagating,
        # same as on timeout. _sigint_handler already kills _active_procs
        # asynchronously, but this covers the exception arriving through another
        # path, without leaving orphaned children.
        if proc is not None:
            runtime._terminate_group(proc)
        raise

    elapsed = (time.time() - t0) / 60

    # With returncode != 0 NO output is accepted, even if there is
    # left a partial crest_conformers.xyz/crest_best.xyz -- that partial file
    # (e.g. from a timeout or a crash midway through the GFN2 search) it is
    # archived instead of leaving it, because otherwise the "already
    # exists" check (line ~2147) would reuse it forever in later
    # later stages without anyone noticing.
    if returncode != 0:
        _archived = jobio.archive_files(
            crest_dir,
            [crest_dir / "crest_conformers.xyz", crest_dir / "crest_best.xyz"],
            "failed",
        )
        if _archived is not None:
            log.warning(f"[CREST]  ⚠  returncode={returncode} — partial output "
                        f"archived in {_archived}")
        log.error(f"[CREST]  ✗  CREST finished with returncode={returncode} — "
                  f"check {crest_dir / 'crest.log'}")
        return None

    # CREST can write the file under different names. In
    # --protonate/--deprotonate the final ensemble is named protonated.xyz /
    # deprotonated.xyz instead of crest_conformers.xyz — that one takes precedence
    # name but the normal candidate is kept as fallback.
    # crest_best.xyz (a single structure, the minimum) is NOT a normal
    # candidate: it is only used with --allow-crest-best, below, and is never
    # copied to the canonical name (see why).
    if autoprotonate:
        output_candidates = ["protonated.xyz", "crest_conformers.xyz"]
    elif autodeprotonate:
        output_candidates = ["deprotonated.xyz", "crest_conformers.xyz"]
    else:
        output_candidates = ["crest_conformers.xyz"]

    for candidate in output_candidates:
        src = crest_dir / candidate
        if src.exists() and src.stat().st_size > 0:
            if not orca_out.safe_copy(src, conformers_xyz):
                log.error(f"[CREST] error copying {src} → {conformers_xyz}")
                return None
            break

    if not (conformers_xyz.exists() and conformers_xyz.stat().st_size > 0):
        best = crest_dir / "crest_best.xyz"
        if config.ALLOW_CREST_BEST and best.exists() and best.stat().st_size > 0:
            log.warning(
                f"[CREST]  ⚠  the complete ensemble was not found, but "
                f"{best.name} was (a single structure: the minimum) — "
                f"--allow-crest-best: used as a 1-conformer ensemble. "
                f"NOT copied to {conformers_xyz.name}: a later normal run "
                f"(without --allow-crest-best) must run full CREST again, "
                f"not silently reuse this."
            )
            return best
        log.error(f"[CREST] conformers.xyz not found "
                  f"(returncode={returncode}) — check {crest_dir / 'crest.log'}")
        return None

    # At this point, conformers_xyz exists and is not empty (the
    # opposite case already returned above, with or without --allow-crest-best).
    try:
        n = len(core.read(str(conformers_xyz), index=":"))
    except Exception:
        n = "?"
    label = ("candidate protonation sites" if autoprotonate else
                "candidate deprotonation sites" if autodeprotonate else
                "conformers")
    log.info(f"[CREST] {n} {label} generated in {elapsed:.1f} min")
    if autoprotonate or autodeprotonate:
        real_charge = charge + 1 if autoprotonate else charge - 1
        sign = "+ 1" if autoprotonate else "- 1"
        log.warning(
            f"[CREST] the structures of {conformers_xyz.name} have "
            f"REAL charge = {real_charge}  (--charge={charge} {sign}). "
            f"The following stages of THIS run will keep using "
            f"--charge={charge} unadjusted — if you are going to continue the "
            f"pipeline on the chosen structure, start a new run "
            f"with --charge {real_charge}."
        )
    jobio.write_stage_fingerprint(crest_dir, fp, log)
    return conformers_xyz


# ─────────────────────────────────────────────
#  SP_NROOT STAGE  (--nroot)
# ─────────────────────────────────────────────

def stage_sp_nroot(mol_dir: Path, charge: int, log: logging.Logger,
                   n_top: int = 5) -> list[Path]:
    """
    Stage 06_sp_nroot: SP with NRoots 1 (minimal TD-DFT) on the N best
    conformers by OPT DFT energy (02_opt/conf_*/opt.out).

    Selection: sorts all successful conf_* in 02_opt/ by SCF energy
    (FINAL SINGLE POINT ENERGY of the OPT) and takes the n_top lowest.

    Writes the inputs as 'sp_nroot.inp' in 06_sp_nroot/<conf_id>/.
    Copies the optimized geometry (opt_opt.xyz) from 02_opt/<conf_id>/.

    Returns a list of successfully completed 06_sp_nroot/<conf_id>/ directories.
    """
    opt_root = mol_dir / core.SUBDIR_OPT
    if not opt_root.exists():
        log.error("[SP_NROOT] 02_opt/ does not exist — run the OPT stages first.")
        return []

    # ── Collect OPT energies ────────────────────────────────────
    energies: list[tuple[float, Path]] = []
    for conf_dir in sorted(opt_root.glob("conf_*")):
        out_file = conf_dir / "opt.out"
        if not orca_out.check_opt_converged(out_file):
            continue
        e = orca_out.extract_sp_energy(out_file)
        if e is not None:
            energies.append((e, conf_dir))
        else:
            log.warning(f"[SP_NROOT] {conf_dir.name}: OPT completed but no parseable energy — excluded")

    if not energies:
        log.error("[SP_NROOT] No successful OPT conformer with a valid energy.")
        return []

    # Sort by ascending energy and take the n_top best
    energies.sort(key=lambda x: x[0])
    selected = energies[:n_top]

    e_ref = selected[0][0]
    log.info(f"[SP_NROOT] {len(energies)} OPT conf(s) available → "
             f"selecting top-{len(selected)} by E(OPT):")
    for rank, (e, conf_dir) in enumerate(selected, start=1):
        dE = (e - e_ref) * core.HARTREE_TO_KCAL
        log.info(f"[SP_NROOT]   #{rank:2d}  {conf_dir.name}  "
                 f"E = {e:.10f} Ha  ΔE = {dE:+.4f} kcal/mol")

    # ── Compute SP+NRoots 1 ─────────────────────────────────────
    template   = pipeline_orca.get_template("sp_nroot")
    nroot_root = mol_dir / core.SUBDIR_SP_NROOT
    nroot_root.mkdir(parents=True, exist_ok=True)
    tasks = []
    for e, opt_dir in selected:
        opt_xyz = orca_out.resolve_opt_xyz(opt_dir)
        if opt_xyz is None:
            log.warning(f"[SP_NROOT] {opt_dir.name}: opt_opt.xyz not found — skipping")
            continue
        tasks.append({
            "conf_id":  opt_dir.name,
            "job_dir":  nroot_root / opt_dir.name,
            "inp_name": "sp_nroot.inp",
            "inp_text": template.format(CHARGE=charge, MULT=config.MULT,
                                        NPROCS=runtime.NPROCS, MAXCORE=runtime.MAXCORE),
            "xyz_src":  opt_xyz,
            "nprocs":   runtime.NPROCS,
            "tag":      "SP_NROOT",
            "log":      log,
        })
    successful = pipeline_orca._run_batched(tasks, pipeline_orca._orca_job_worker, runtime.SP_BATCH_SIZE, runtime.NPROCS,
                              log, "SP_NROOT", result_key="job_dir", fail_msg="failed")

    log.info(f"[SP_NROOT] {len(successful)}/{len(selected)} completed")
    return successful


# ─────────────────────────────────────────────
#  ADC2 STAGE  (seventh stage, OPTIONAL — requires --adc2 or --start adc2)
# ─────────────────────────────────────────────

def stage_adc2(
    mol_dir: Path,
    charge: int,
    log: logging.Logger,
    mol_name: str = "",
) -> Optional[Path]:
    """
    Stage 07_adc2: ADC2 validation (NRoots 1) on a single conformer —
    the dominant one, defined as the one with the lowest SP energy (FINAL SINGLE POINT
    ENERGY in 04_sp/conf_*/sp.out).

    The geometry is taken directly from 04_sp/<conf_id>/opt_opt.xyz (copied
    there by the SP stage itself from 02_opt/03_numfreq). ADC2 does NOT depend on
    TDDFT or any other stage after SP — so --start adc2 only
    needs 04_sp/ to exist, without requiring 05_tddft or the rest of the
    pipeline (relevant because ADC2 needs ~400GB of disk, so
    the user usually backs up and deletes everything else before running it).

    Only requires that 04_sp/<conf_id>/ exists (out + opt_opt.xyz) for
    the dominant conformer. If the geometry is missing, aborts that stage with
    an explained error.

    mol_name: name of the run (mol_dir.name if not passed explicitly).
              Used to look up the experimental λmax in molecules.yml /
              EXP_LAMBDA_FALLBACK and compute Δλ = λ_ADC2 − λ_exp.

    Returns the 07_adc2/<conf_id>/ directory if the calculation finished well,
    or None if it failed or no conformer could be selected.

    Side effects:
      - Writes 07_adc2/adc2_results.json with the numeric values of the
        S0→S1 transition (λ_nm, E_eV, fosc, λ_exp_nm, delta_lambda_nm).
        The file is overwritten on every successful call with correct parsing.
    """
    # Resolve mol_name from mol_dir if not passed explicitly
    if not mol_name:
        mol_name = mol_dir.name

    sp_root = mol_dir / core.SUBDIR_SP
    if not sp_root.exists():
        log.error("[ADC2] 04_sp/ does not exist — run the SP stage first.")
        return None

    # ── Select dominant conformer: lowest SP energy ───────
    energies: list[tuple[float, Path]] = []
    for conf_dir in sorted(sp_root.glob("conf_*")):
        out_file = conf_dir / "sp.out"
        if not orca_out.check_success(out_file):
            continue
        e = orca_out.extract_sp_energy(out_file)
        if e is not None:
            energies.append((e, conf_dir))
        else:
            log.warning(f"[ADC2] {conf_dir.name}: SP completed but no "
                        f"parseable energy — excluded")

    if not energies:
        log.error("[ADC2] No successful SP conformer with a valid energy. Aborting stage.")
        return None

    energies.sort(key=lambda x: x[0])
    e_min, sp_dir = energies[0]
    conf_id = sp_dir.name

    log.info(f"[ADC2] {len(energies)} SP conf(s) available — "
             f"dominant conformer: {conf_id} (E_SP = {e_min:.10f} Ha)")
    if len(energies) > 1:
        runner_up = energies[1]
        dE = (runner_up[0] - e_min) * core.HARTREE_TO_KCAL
        log.info(f"[ADC2] next most stable: {runner_up[1].name} "
                 f"(ΔE = +{dE:.4f} kcal/mol relative to the dominant one)")

    # ── Locate geometry: directly from 04_sp/<conf_id>/ ─
    # (opt_opt.xyz was already copied there by the SP stage; does not depend on TDDFT)
    geom_src = orca_out.resolve_opt_xyz(sp_dir)
    if geom_src is None:
        log.error(
            f"[ADC2] Neither opt_opt.xyz nor opt.xyz found in {sp_dir} — "
            f"the dominant conformer ({conf_id}) has sp.out but is missing "
            f"the geometry in 04_sp/. Rerun the SP stage for this "
            f"conformer."
        )
        return None

    # ── Prepare and run ADC2 ──────────────────────────────────
    adc2_root = mol_dir / core.ADC2_SUBDIR
    adc2_dir  = adc2_root / conf_id
    out_file  = adc2_dir / "adc2.out"

    task = {
        "conf_id":  conf_id,
        "job_dir":  adc2_dir,
        "inp_name": "adc2.inp",
        "inp_text": pipeline_orca.get_template("adc2").format(
            CHARGE=charge, MULT=config.MULT,
            NPROCS_ADC2=runtime.NPROCS_ADC2, MAXCORE_ADC2=runtime.MAXCORE_ADC2,
        ),
        "xyz_src":  geom_src,
        "nprocs":   runtime.NPROCS_ADC2,
        "tag":      "ADC2",
        "log":      log,
    }
    ok = bool(pipeline_orca._run_batched([task], pipeline_orca._orca_job_worker, 1, runtime.NPROCS_ADC2, log, "ADC2",
                           result_key="job_dir", fail_msg="failed", allow_unpinned=True))
    if ok:
        log.info(f"[ADC2] {conf_id} completed ✓ → {adc2_dir}")

        # ── Extract λmax S0→S1 from the single computed root ────────
        result = orca_out.extract_adc2_lambda(out_file)
        if result is not None:
            lambda_nm, energy_ev, fosc = result

            # Look up the experimental λmax and compute Δλ
            lambda_exp = load_exp_lambda(mol_name, log)
            if lambda_exp is not None:
                delta_lambda = lambda_nm - lambda_exp
                sign = "+" if delta_lambda >= 0 else ""
                log.info(
                    f"[ADC2] λmax(S0→S1) = {lambda_nm:.1f} nm  "
                    f"({energy_ev:.4f} eV)  fosc = {fosc:.6f}  │  "
                    f"λexp = {lambda_exp:.1f} nm  │  "
                    f"Δλ = {sign}{delta_lambda:.1f} nm"
                )
            else:
                delta_lambda = None
                log.info(
                    f"[ADC2] λmax(S0→S1) = {lambda_nm:.1f} nm  "
                    f"({energy_ev:.4f} eV)  fosc = {fosc:.6f}"
                )

            # ── Save results to JSON ──────────────────────────
            results_json = adc2_root / "adc2_results.json"
            record: dict = {
                "mol_name":        mol_name,
                "conf_id":         conf_id,
                "lambda_nm":       round(lambda_nm, 2),
                "energy_eV":       round(energy_ev, 6),
                "fosc":            round(fosc, 8),
                "lambda_exp_nm":   lambda_exp,
                "delta_lambda_nm": (
                    round(delta_lambda, 2) if delta_lambda is not None else None
                ),
                "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
            }
            try:
                jobio.atomic_write(results_json,
                             json.dumps(record, indent=2, ensure_ascii=False) + "\n")
                log.info(f"[ADC2] results saved → {results_json}")
            except OSError as e:
                log.warning(f"[ADC2] could not write {results_json}: {e}")

        else:
            log.warning(
                f"[ADC2] {conf_id}: calculation OK but could not extract λmax "
                f"from the RIGHT spectrum — check {out_file.name}"
            )

        return adc2_dir

    log.error(f"[ADC2] {conf_id} failed.")
    return None
