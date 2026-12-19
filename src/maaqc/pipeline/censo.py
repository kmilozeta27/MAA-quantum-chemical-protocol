"""maaqc.pipeline.censo -- CENSO stage: rc generation for the job, running
CENSO, result completeness checks and the resume/refine logic."""
from __future__ import annotations

from typing import Optional
from pathlib import Path
import configparser
import json
import logging
import os
import re
import shutil
import subprocess
import time

from maaqc import config
from maaqc import core
from maaqc import jobio
from maaqc import orca_out
from maaqc import runtime


# ══════════════════════════════════════════════════════════════════════════════
#  §  COMMON CORE
#     Shared constants and lazy imports
# ══════════════════════════════════════════════════════════════════════════════


# ══════════════════════════════════════════════════════════════════════════════
#  §  PIPELINE
#     Computation stages: CREST → CENSO → OPT → NumFreq → SP → TDDFT → ADC2
# ══════════════════════════════════════════════════════════════════════════════


class CensoUnavailableError(RuntimeError):
    """CENSO unavailable/failed and --allow-no-censo was not passed."""


def _censo_fallback(log: logging.Logger, conformers_xyz: Path, reason: str) -> Path:
    """Aborts (CensoUnavailableError) or, with ALLOW_NO_CENSO, returns the CREST ensemble."""
    if config.ALLOW_NO_CENSO:
        log.warning(f"[CENSO]  ⚠  {reason} — --allow-no-censo: using the "
                    f"unfiltered CREST ensemble")
        return conformers_xyz
    msg = (f"CENSO could not filter the ensemble: {reason}. Aborting to avoid "
           f"continuing with the unfiltered CREST ensemble (use --allow-no-censo "
           f"to explicitly allow it).")
    log.error(f"[CENSO]  ✗  {msg}")
    raise CensoUnavailableError(msg)


def censo_threads_per_job(maxcores: int, omp_min: int = config.CENSO_OMP_MIN) -> int:
    """
    (Approximate) replica of how CENSO distributes maxcores among parallel
    sub-jobs given --omp-min: n_parallel = maxcores // omp_min sub-jobs
    running at once, each with maxcores // n_parallel OpenMP threads.
    This is the value to use as OMP_NUM_THREADS of the env that
    the ENTIRE CENSO tree inherits -- not maxcores -- so that each concurrent
    sub-job requests the amount of threads it actually is entitled to
    and not the whole pool (see comment next to CENSO_OMP_MIN above).
    """
    n_parallel = max(1, maxcores // max(omp_min, 1))
    return max(1, maxcores // n_parallel)


# Reconciles
# (--maxcores, --omp-min) against the REAL size of the reserved cpu_pool —
# which can be smaller than requested, even empty, if another instance
# of pipeline.py already took PUs — instead of assuming it always matches.
def _reconcile_censo_budget(requested_cores: int, omp_min: int,
                             cpu_pool: list[int], log: logging.Logger,
                             tag: str) -> tuple[int, int]:
    """
    Adjusts (effective_maxcores, effective_omp_min) to the REAL size of
    cpu_pool (returned by _acquire_cpu_pool()), which can be smaller than
    requested_cores if another instance of pipeline.py already reserved PUs.

    Returns (0, omp_min) if cpu_pool ended up empty — the caller must
    interpret maxcores == 0 as a signal to abort the launch of
    CENSO (releasing the lock) instead of running it without taskset.
    """
    n_reserved = len(cpu_pool)
    if n_reserved == 0:
        log.error(
            f"[{tag}] CPU pool empty (all reserved by another "
            f"instance of pipeline.py) — aborting the launch of CENSO "
            f"instead of running it unconfined"
        )
        return 0, omp_min
    if n_reserved < requested_cores:
        log.warning(
            f"[{tag}] pool reduced: requested {requested_cores}, "
            f"reserved {n_reserved} (another instance has the rest) — "
            f"adjusting --maxcores/--omp-min/OMP_NUM_THREADS to the real value "
            f"instead of oversubscribing the confined taskset"
        )
    return n_reserved, min(omp_min, n_reserved)


# ─────────────────────────────────────────────
#  CENSO LOCK — avoids duplicate relaunches over the same censo_dir
# ─────────────────────────────────────────────
#
# The contents of censo_dir (CONF*
# folders) do not indicate whether CENSO is still alive, so "recovering" a run
# by looking only at that could relaunch a duplicate CENSO over one that was
# already running. The lockfile below (with the process's real PID) is
# the only source of truth about whether CENSO is still running.
def _censo_lock_file(censo_dir: Path) -> Path:
    return censo_dir / ".censo_pipeline.lock"


def _censo_lock_owner(censo_dir: Path, log: logging.Logger) -> Optional[int]:
    """
    Returns the PID of a CENSO process active on censo_dir, or None if
    none is running (lock absent, stale, or from a PID recycled
    by the OS for another program).

    IMPORTANT: this is the only source of truth about whether CENSO is
    still alive. The state of the CONF*/*.out folders is NOT useful for
    that (see comment above) -- that is why the lock is written with the
    real PID of the Popen, it is not inferred from the directory contents.
    """
    lock = _censo_lock_file(censo_dir)
    if not lock.exists():
        return None
    try:
        pid = int(lock.read_text(encoding="utf-8").strip())
    except (OSError, ValueError):
        log.warning(f"[CENSO-LOCK]  {lock.name} unreadable -- ignored and removed")
        try:
            lock.unlink()
        except OSError:
            pass
        return None

    try:
        os.kill(pid, 0)   # kills nothing, only checks whether the PID exists
    except ProcessLookupError:
        log.debug(f"[CENSO-LOCK]  stale lock (PID {pid} no longer exists) -- removing")
        try:
            lock.unlink()
        except OSError:
            pass
        return None
    except PermissionError:
        # the PID exists but belongs to another user -- assume alive for safety
        return pid

    # PID alive: if psutil is available, confirm that it is indeed a
    # censo process and not a PID recycled by the OS for another program
    # (avoids false positives that would block the pipeline indefinitely).
    try:
        import psutil
        cmdline = " ".join(psutil.Process(pid).cmdline()).lower()
        if "censo" not in cmdline and "maaqc" not in cmdline:
            log.debug(
                f"[CENSO-LOCK]  PID {pid} is alive but does not look like censo "
                f"(no 'censo' in its cmdline) -- stale lock, removing"
            )
            try:
                lock.unlink()
            except OSError:
                pass
            return None
    except Exception:
        pass  # no psutil or process not accessible: trust the PID existing

    return pid


class CensoLockedError(RuntimeError):
    """Another maaqc run holds the CENSO lock of this folder."""


def _run_censo_locked(cmd: list[str], censo_dir: Path, log_file: Path,
                       env: dict, timeout_hours: float,
                       cpu_list: Optional[list[int]] = None) -> subprocess.CompletedProcess:
    """
    Drop-in replacement for subprocess.run() to launch CENSO: same exception
    signature (subprocess.TimeoutExpired, FileNotFoundError) but it also
    writes .censo_pipeline.lock with the real PID as soon as the process
    starts and always removes it on exit (success, timeout, or error), via
    Popen instead of run() so the PID is known before blocking on wait().

    Also registers the process in _active_procs so Ctrl-C
    (_sigint_handler) kills it just like the ORCA processes.

    `cpu_list`: confines the CENSO process (and, by inheritance, ALL the xtb
    it launches internally via its own Dask scheduler) to these logical
    CPUs via `taskset -c`. Without this, CENSO correctly computes
    how many sub-jobs to run in parallel and with how many OpenMP threads
    each (respecting --maxcores), but the kernel is free to spread
    those threads across ANY logical CPU on the machine —
    including landing threads of *different* sub-jobs on the same
    SMT pair of a P-core, or on the slow LP E-cores. Measured
    result: several parallel xtb processes competing for the same
    physical cores, with only ~6/12 cores actually used even though
    CENSO believes it is using 12. See assign_cpu_pool() for why
    this pinning is at the whole-process level and not
    per-sub-job (unlike run_orca()/assign_cpu_lists()).
    """
    if cpu_list and runtime.PINNING_AVAILABLE:
        cpu_str = ",".join(str(c) for c in cpu_list)
        cmd = ["taskset", "-c", cpu_str] + cmd

    # CENSO launches ORCA with stderr=PIPE and does not read the
    # pipe until ORCA finishes. Open MPI 5.0.10 writes ~260 KB of
    # warnings (osc/ucx "priority ... failed", btl/tcp "reachable pairing") per
    # SP: the pipe (64 KB) fills up, prterun blocks on write() and the
    # SP never finishes (CPU at 0%). Also, without MAAQC_PE_LIST each mpirun
    # pins its ranks to cores L0-L3, so the N sub-jobs of CENSO
    # stack on the same 4 cores (several times slower). Single node: shared memory only, no UCX or TCP, and
    # without binding (the kernel distributes within the taskset pool).
    env = dict(env)
    env.setdefault("OMPI_MCA_pml", "ob1")
    env.setdefault("OMPI_MCA_btl", "self,sm")
    env.setdefault("OMPI_MCA_osc", "^ucx")
    env.setdefault("PRTE_MCA_hwloc_default_binding_policy", "none")
    # Concurrent ORCA mpiruns under CENSO can collide on the 16-bit jobid in
    # /dev/shm/sm_segment.* (Open MPI issue #7642): one rank segfaults in
    # mca_btl_sm_poll_handle_frag and the other hangs forever. "." puts the
    # shared-memory backing files in each ORCA job's own cwd (CENSO runs
    # ORCA inside CONFn/), so names no longer clash.
    # A user export still wins.
    env.setdefault("OMPI_MCA_btl_sm_backing_directory", ".")
    env.setdefault("OMPI_MCA_osc_sm_backing_directory", ".")

    lock = _censo_lock_file(censo_dir)
    # Taken atomically before launching (with maaqc's own PID until
    # CENSO's is known), so two runs started at once cannot both launch.
    try:
        with open(lock, "x", encoding="utf-8") as fh:
            fh.write(str(os.getpid()))
    except FileExistsError:
        raise CensoLockedError(f"{lock} was just taken by another maaqc run") from None
    with open(log_file, "w", encoding="utf-8") as flog:
        try:
            proc = subprocess.Popen(
                runtime._apply_nohup(cmd), stdout=flog, stderr=subprocess.STDOUT,
                cwd=censo_dir, env=env, start_new_session=runtime.USE_NOHUP,
            )
        except BaseException:
            lock.unlink(missing_ok=True)
            raise
        try:
            lock.write_text(str(proc.pid), encoding="utf-8")
        except OSError as e:
            logging.getLogger("maaqc").warning(f"[CENSO-LOCK]  could not write {lock}: {e}")
        runtime._register_proc(proc)
        try:
            returncode = proc.wait(timeout=timeout_hours * 3600)
        except subprocess.TimeoutExpired:
            # Full group: CENSO launches ORCA/xTB sub-jobs that used to survive
            # the leader's proc.kill().
            runtime._terminate_group(proc)
            raise
        finally:
            with runtime._procs_lock:
                if proc in runtime._active_procs:
                    runtime._active_procs.remove(proc)
            try:
                lock.unlink(missing_ok=True)
            except OSError:
                pass
    return subprocess.CompletedProcess(cmd, returncode)


_CENSO_FAILED_RE = re.compile(r"(\S+) job failed")


def _record_censo_failed(log_file: Path, log: logging.Logger) -> list[str]:
    """
    With --ignore-failed CENSO drops every conformer whose QM job failed
    (logged as 'CONFn job failed. Error: ...') and carries on. List them in a
    warning and record them in censo_failed.json next to the log, keyed by
    log file name (censo.log / censo_refine.log; each run rewrites its key).
    Never raises: this is reporting only.
    """
    try:
        text = log_file.read_text(encoding="utf-8", errors="replace")
        failed = list(dict.fromkeys(_CENSO_FAILED_RE.findall(text)))
        if failed:
            log.warning(f"[CENSO]  ⚠  {len(failed)} conformer(s) dropped by "
                        f"--ignore-failed (job failed in {log_file.name}): "
                        f"{', '.join(failed)}")
        rec = log_file.parent / "censo_failed.json"
        data = {}
        if rec.exists():
            try:
                data = json.loads(rec.read_text(encoding="utf-8"))
            except ValueError:
                data = {}
            if not isinstance(data, dict):
                data = {}
        data[log_file.name] = failed
        jobio.atomic_write(rec, json.dumps(data, indent=2))
        return failed
    except OSError as e:
        logging.getLogger("maaqc").debug(f"censo_failed.json from {log_file}: {e!r}")
        return []


def _censo_resume_refine(done_out: Path, charge: int, temperature: float,
                          log: logging.Logger):
    """
    Completes optimization/refinement (--censo-refine) from an already
    finished part: 1_SCREENING → runs -O -R, 2_OPTIMIZATION → runs -R, with
    the .xyz of that part as input (CENSO keeps the CONF# names from the
    comment). Console output goes to censo_refine.log so as not to overwrite the
    original censo.log. Returns find_censo_result() after running, or None if
    it could not be launched.
    """
    censo_dir = done_out.parent
    input_xyz = done_out.with_suffix(".xyz")
    if not input_xyz.exists() or input_xyz.stat().st_size == 0:
        log.error(f"[CENSO-REFINE]  ✗  missing {input_xyz.name} to resume")
        return None
    parts = (["--refinement"] if done_out.stem == "2_OPTIMIZATION"
             else ["--optimization", "--refinement"])
    rc = config.CENSO_RC or config.CENSO_REFINE_RC
    cpu_pool = runtime._acquire_cpu_pool(runtime.NPROCS_CREST, log, "CENSO-REFINE")
    eff_maxcores, eff_omp_min = _reconcile_censo_budget(
        runtime.NPROCS_CREST, config.CENSO_OMP_MIN, cpu_pool, log, "CENSO-REFINE"
    )
    if eff_maxcores == 0:
        runtime._cpu_lock_release()
        log.error("[CENSO-REFINE]  ✗  no CPUs available")
        return None
    cmd = [
        str(config._resolve_censo_bin()), *parts, "--ignore-failed", "--inprc", str(rc),
        "-i", input_xyz.name,
        "-c", str(charge), "-u", "0", "--solvent", "water",
        "--maxcores", str(eff_maxcores), "--omp-min", str(eff_omp_min),
        "-T", f"{temperature:.2f}",
    ]
    _materialize_censo_rc(cmd, censo_dir, log)
    log.info(f"[CENSO-REFINE]  ▶  {done_out.name} already present — resuming with "
             f"{' '.join(parts)} on {input_xyz.name}")
    try:
        _run_censo_locked(
            cmd, censo_dir, censo_dir / "censo_refine.log",
            runtime.build_omp_env(censo_threads_per_job(eff_maxcores, eff_omp_min),
                           cpu_list=cpu_pool, set_pe_list=False),
            config.CENSO_TIMEOUT_HOURS_REFINE,
            cpu_list=cpu_pool,
        )
        _record_censo_failed(censo_dir / "censo_refine.log", log)
    except (subprocess.TimeoutExpired, FileNotFoundError, CensoLockedError) as e:
        log.error(f"[CENSO-REFINE]  ✗  {e}")
        return None
    finally:
        runtime._cpu_lock_release()
    res = find_censo_result(censo_dir)
    # The refinement now comes from the refine rc; record it in an
    # existing fingerprint (also when called from resume_censo_refine.py),
    # never create one for a legacy dir.
    fp_path = censo_dir / jobio.STAGE_FINGERPRINT
    if res is not None and censo_result_complete(res[0]) and fp_path.exists():
        try:
            fp = json.loads(fp_path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            fp = None
        if isinstance(fp, dict):
            fp["censo_rc_sha1"] = _censo_rc_file_sha1(rc)
            jobio.write_stage_fingerprint(censo_dir, fp, log)
    return res


def _censo_rebuild(res: tuple[Path, list[str], list[Path]], output_xyz: Path,
                   log: logging.Logger) -> bool:
    """Rebuilds output_xyz (sorted by Gtot) from a find_censo_result() result."""
    out, conf_ids, geoms = res
    for geom in geoms:
        if extract_conformers_by_id(geom, conf_ids, output_xyz, log):
            log.info(f"[CENSO]  ✓  {len(conf_ids)} conformer(s) from {out.name} "
                     f"(geometries: {geom.name}) → {output_xyz.name}")
            return True
    return False


def stage_censo_prescreen(conformers_xyz: Path, mol_dir: Path,
                           charge: int, log: logging.Logger,
                           temperature: float = 274.15,
                           subdir: Optional[str] = None) -> Path:
    """
    Stage 01b_censo: light DFT pre-screening with CENSO before the costly
    OPT (ωB97X-D3/def2-SVP). Discards high-energy conformers with a cheap
    level (functional/basis/threshold defined in ~/.censo2rc,
    not via CLI in CENSO 3.x).

    Fail-closed: if CENSO is not available, fails, or does not produce
    a recognizable ensemble, raises CensoUnavailableError. Only with ALLOW_NO_CENSO
    (--allow-no-censo) is conformers_xyz returned unfiltered.

    Args:
        conformers_xyz : path to the CREST ensemble (multi-XYZ).
        mol_dir        : root directory of the run (<group>/runs/<mol_name>/).
        charge         : formal charge of the molecule.
        log            : pipeline logger.
        temperature    : temperature for CENSO in K (default 274.15 = 1 °C Antarctic).
        subdir         : if specified, CENSO runs in 01b_censo_prescreen/<subdir>/
                         (used in --multitemp mode to isolate each temperature).
                         If None, uses 01b_censo_prescreen/ directly.

    Returns the path to the filtered ensemble (multi-XYZ), or the original
    conformers_xyz if pre-screening could not be applied.
    """
    base_censo_dir = mol_dir / core.SUBDIR_CENSO_PRESCREEN
    censo_dir = (base_censo_dir / subdir) if subdir else base_censo_dir
    censo_dir.mkdir(parents=True, exist_ok=True)

    # ── Concurrency guard: is there already a CENSO alive on censo_dir? ─────
    # Comes before reading CONF*/*.out: its content does not say whether CENSO is still alive.
    _owner_pid = _censo_lock_owner(censo_dir, log)
    if _owner_pid is not None:
        return _censo_fallback(
            log, conformers_xyz,
            f"a CENSO process is already active on {censo_dir.name}/ "
            f"(PID {_owner_pid}); relaunch the pipeline when it finishes")

    output_xyz = censo_dir / "censo_ensemble_sorted.xyz"

    # ── Verification that the ensemble comes from SCREENING, not only from
    # prescreening. output_xyz is a generic name that historically was
    # filled with any .xyz found (including the prescreening one);
    # now we require evidence that 1_SCREENING.out exists and is parseable
    # before considering the run complete. If there is only prescreening (e.g.
    # from an earlier run with --prescreening without --screening), it is treated as
    # incomplete, and CENSO is relaunched with --screening included.
    #
    # With --censo-refine, "complete" means 3_REFINEMENT.out; if the run
    # a previous one only reached screening/optimization, it is resumed from there
    # (CENSO -O -R / -R on the .xyz of that part) instead of redoing P+S.
    _censo_res = find_censo_result(censo_dir, conformers_xyz)
    # Never reuse a result made with another charge/T/rc/ensemble.
    # Resuming screening -> refinement legitimately switches rc (screen ->
    # refine), so the rc is not compared on that path; the fingerprint is
    # rewritten below once the resumed result is complete.
    _fp = _censo_fingerprint(conformers_xyz, charge, temperature)
    _fp_ok = False
    if _censo_res is not None:
        _fp_ok = jobio.check_stage_fingerprint(
            censo_dir, _fp, log, "CENSO",
            ignore=() if censo_result_complete(_censo_res[0]) else ("censo_rc_sha1",))
    if _censo_res is not None and not censo_result_complete(_censo_res[0]):
        _resumed_from = _censo_res[0]
        _censo_res = _censo_resume_refine(_resumed_from, charge, temperature, log)
        if _censo_res is None or not censo_result_complete(_censo_res[0]):
            return _censo_fallback(
                log, conformers_xyz,
                f"could not complete optimization/refinement from "
                f"{_resumed_from.name} (check {censo_dir / 'censo_refine.log'})")
        _censo_res = find_censo_result(censo_dir, conformers_xyz)
    _screening_conf_ids: Optional[list[str]] = _censo_res[1] if _censo_res else None
    _has_screening = _screening_conf_ids is not None

    # ── DIRECT reconstruction from CENSO's .out + .xyz ────────────────────
    # If the requested part already finished, the energies and
    # geometries are on disk (1_SCREENING.* or 3_REFINEMENT.*) and there is no need
    # to invoke CENSO again.
    if _has_screening:
        if _censo_rebuild(_censo_res, output_xyz, log):
            if _fp_ok:
                jobio.write_stage_fingerprint(censo_dir, _fp, log)
            return output_xyz
        log.warning(
            f"[CENSO]  ⚠  {_censo_res[0].name} parseable ({len(_screening_conf_ids)} conf(s)) "
            f"but no geometry ({', '.join(g.name for g in _censo_res[2])}) "
            f"contains those CONF# — checking {output_xyz.name}"
        )

    # ── Cross-check output_xyz ↔ 1_SCREENING.out / conformers_xyz ──────────
    # The real bug: "output_xyz exists" and "a parseable 1_SCREENING.out exists"
    # used to be checked separately, without verifying that both describe the
    # SAME screening. An old censo_ensemble_sorted.xyz (from a run
    # previous run, --multitemp without subdir, etc.) that was left
    # in this same censo_dir could coexist with a fresh 1_SCREENING.out
    # and valid, and this function treated them as a pair without further evidence.
    # Now we require output_xyz to have the same number of atoms per frame
    # as the CREST ensemble of this run (conformers_xyz, already guaranteed
    # correct because it comes from the same mol_dir), and that at least the CONF#
    # with the highest Boltzmann weight from the .out exists as a real frame in output_xyz.
    # If something does not add up, we do not trust the old file: CENSO is re-run.
    if output_xyz.exists() and output_xyz.stat().st_size > 0 and _has_screening:
        _stale_reason = None
        try:
            _crest_atoms = core.read(str(conformers_xyz), index="0")
            _expected_n = len(_crest_atoms)
            _out_atoms = core.read(str(output_xyz), index=":")
            if not isinstance(_out_atoms, list):
                _out_atoms = [_out_atoms]
            if not _out_atoms:
                _stale_reason = f"{output_xyz.name} has no frames"
            elif len(_out_atoms[0]) != _expected_n:
                _stale_reason = (
                    f"{output_xyz.name} has {len(_out_atoms[0])} atoms/frame, "
                    f"but the CREST ensemble of this run ({conformers_xyz.name}) "
                    f"has {_expected_n} — they cannot be from the same screening"
                )
            else:
                _out_text = output_xyz.read_text(encoding="utf-8", errors="replace")
                _top_conf = _screening_conf_ids[0] if _screening_conf_ids else None
                if _top_conf and _top_conf not in _out_text:
                    _stale_reason = (
                        f"the conformer with the highest weight according to 1_SCREENING.out "
                        f"({_top_conf}) does not appear in {output_xyz.name}"
                    )
        except Exception as e:
            _stale_reason = f"could not check consistency ({e})"

        if _stale_reason is None:
            log.info(f"[CENSO]  ↩  screening already completed — skipping ({output_xyz.name})")
            if _fp_ok:
                jobio.write_stage_fingerprint(censo_dir, _fp, log)
            return output_xyz
        else:
            log.warning(
                f"[CENSO]  ⚠  {output_xyz.name} exists and there is a 1_SCREENING.out "
                f"that is parseable, but they are NOT consistent with each other: {_stale_reason}. "
                f"This indicates a stale {output_xyz.name} from another run "
                f"(possibly another protonation state) that was left in "
                f"{censo_dir} and was not overwritten. It is discarded and "
                f"CENSO is relaunched from scratch to regenerate it correctly."
            )
            try:
                output_xyz.unlink()
            except OSError:
                pass
            _has_screening = False

    if output_xyz.exists() and output_xyz.stat().st_size > 0 and not _has_screening:
        log.warning(
            f"[CENSO]  ⚠  {output_xyz.name} exists but comes only from "
            f"prescreening (no parseable 1_SCREENING.out was found) — "
            f"it is considered incomplete. Relaunching CENSO with --screening."
        )

    # Interrupted prescreening: set aside (not deleted) and CENSO runs clean.
    _prev = censo_dir / "0_PRESCREENING"
    if _prev.is_dir():
        _aside = censo_dir / f"0_PRESCREENING.interrupted_{time.strftime('%Y%m%d_%H%M%S')}"
        _prev.rename(_aside)
        log.warning(f"[CENSO]  ⚠  incomplete prescreening set aside in {_aside.name}")

    # CENSO writes to cwd; copy the input ensemble there and reference it
    # by relative name to avoid ambiguity about absolute paths in -i.
    local_input = censo_dir / conformers_xyz.name
    if not orca_out.safe_copy(conformers_xyz, local_input):
        return _censo_fallback(log, conformers_xyz,
                               f"could not copy {conformers_xyz.name} to {censo_dir}")

    log.info(f"[CENSO]  ▶  launching pre-screening on {conformers_xyz.name} "
             f"(charge={charge}, T={temperature:.2f} K)"
             + ("  [nohup]" if runtime.USE_NOHUP else ""))
    t0 = time.time()
    try:
        # Reserve the pool BEFORE building --maxcores/--omp-min —
        # see _reconcile_censo_budget() above. Otherwise --maxcores would be
        # the nominal NPROCS_CREST even if censo_cpu_pool came
        # smaller (another instance of pipeline.py with PUs already reserved),
        # causing CENSO to schedule more concurrent sub-jobs / more
        # threads per sub-job than the confined taskset actually
        # supports.
        censo_cpu_pool = runtime._acquire_cpu_pool(runtime.NPROCS_CREST, log, "CENSO")
        eff_maxcores, eff_omp_min = _reconcile_censo_budget(
            runtime.NPROCS_CREST, config.CENSO_OMP_MIN, censo_cpu_pool, log, "CENSO"
        )
        if eff_maxcores == 0:
            runtime._cpu_lock_release()
            return _censo_fallback(log, conformers_xyz, "no CPUs available")

        cmd = [
            str(config._resolve_censo_bin()),
            *censo_cli_parts(),          # --prescreening --screening [-O -R] [--inprc]
                                          # (without --screening CENSO 3.x runs ONLY
                                          # prescreening and 1_SCREENING.out never exists)
            "-i", local_input.name,
            "-c", str(charge),
            "-u", "0",                  # global MULT is always 1 → closed-shell singlet
            "--solvent", "water",
            # prog/func/basis are read from --inprc (censo2rc_screen by
            # default, NO LONGER ~/.censo2rc -- see _apply_censo_args/censo_cli_parts).
            # --prog was removed in CENSO 2.x; it is no longer passed via CLI
            "--maxcores", str(eff_maxcores),    # Aug 2026: reconciled against
                                                 # the real len(censo_cpu_pool), not
                                                 # the nominal NPROCS_CREST — see
                                                 # _reconcile_censo_budget()
            "--omp-min", str(eff_omp_min),      # same — previously fixed CENSO_OMP_MIN,
                                                 # now bounded by the real pool
            "-T", f"{temperature:.2f}",             # configurable temperature (default 274.15 K = 1°C Antarctic)
        ]
        # censo_cpu_pool only fixes the OUTER LIMIT of the whole CENSO tree via
        # taskset, which coordinates with other maaqc processes running in
        # parallel (CPU_LOCK_FILE). Within that pool, the distribution among
        # CENSO's own sub-jobs (Dask + xtb --parallel) is left to the kernel
        # scheduler: set_pe_list=False avoids imposing on them one shared
        # MAAQC_PE_LIST, which would make them overlap.
        #
        # (eff_maxcores, eff_omp_min) follow the REAL size of the pool, which
        # can be smaller than NPROCS_CREST if another process already
        # reserved PUs -- see _reconcile_censo_budget() above.
        _materialize_censo_rc(cmd, censo_dir, log)
        proc = _run_censo_locked(
            cmd, censo_dir, censo_dir / "censo.log",
            runtime.build_omp_env(censo_threads_per_job(eff_maxcores, eff_omp_min),
                           cpu_list=censo_cpu_pool,
                           set_pe_list=False),
            censo_timeout_hours(),
            cpu_list=censo_cpu_pool,
        )
        returncode = proc.returncode
    except CensoLockedError as e:
        return _censo_fallback(log, conformers_xyz, str(e))
    except subprocess.TimeoutExpired:
        return _censo_fallback(log, conformers_xyz,
                               f"TIMEOUT ({censo_timeout_hours()} h)")
    except FileNotFoundError as e:
        if "taskset" in str(e):
            log.error("  ✗  'taskset' not found in PATH — install it "
                      "(util-linux package) or call stage_censo_prescreen "
                      "without cpu pinning")
        else:
            return _censo_fallback(
                log, conformers_xyz,
                f"executable not found ({config._resolve_censo_bin()}) — "
                f"set MAAQC_CENSO to its full path, or put it on PATH")
        return _censo_fallback(log, conformers_xyz, "'taskset' missing")
    except Exception as e:
        return _censo_fallback(log, conformers_xyz, f"unexpected error: {e}")
    finally:
        runtime._cpu_lock_release()

    elapsed = (time.time() - t0) / 60

    # ── Early diagnosis: parse censo.log for config errors ──────────────────
    censo_log_path = censo_dir / "censo.log"
    _censo_log_snippet = ""
    if censo_log_path.exists():
        try:
            _tail = censo_log_path.read_text(encoding="utf-8", errors="replace").splitlines()
            # Look for CENSO 3.x configuration error indicators
            _error_lines = [l for l in _tail if any(kw in l for kw in (
                "validation error", "Path for", "is required", "is not set",
                "UserWarning", "No context found",
            ))]
            if _error_lines:
                _censo_log_snippet = " | ".join(_error_lines[-4:])
                log.warning(
                    f"[CENSO]  ✗  CENSO finished with configuration errors "
                    f"(returncode={returncode}) — possible cause: incomplete ~/.censo2rc "
                    f"or missing 'tm'/'orca' in [paths]. Detail: {_censo_log_snippet}"
                )
        except Exception as _exc:
            logging.getLogger("maaqc").debug(f"diagnosis of the CENSO log: {_exc!r}")
    _record_censo_failed(censo_log_path, log)

    _censo_res = find_censo_result(censo_dir, conformers_xyz)
    if _censo_res is not None and censo_result_complete(_censo_res[0]):
        if _censo_rebuild(_censo_res, output_xyz, log):
            log.info(f"[CENSO]  ✓  CENSO finished in {elapsed:.1f} min")
            jobio.write_stage_fingerprint(censo_dir, _fp, log)
            return output_xyz
    # No loose prescreening or raw .xyz: the requested protocol is a different one.
    return _censo_fallback(
        log, conformers_xyz,
        f"CENSO did not produce a usable {'3_REFINEMENT' if config.CENSO_REFINE else '1_SCREENING'}.out "
        f"(returncode={returncode}, check {censo_log_path})"
        + (f"; {_censo_log_snippet}" if _censo_log_snippet else ""))


def _censo_rc_sha1_no_paths(cfg: configparser.ConfigParser) -> str:
    """sha1 of the content of `cfg` WITHOUT the [paths] section -- those are
    local paths (ORCA/xTB binaries), not part of the chemical/numerical
    specification of CENSO, so they should not change the provenance
    fingerprint recorded in the log."""
    import io
    cfg2 = configparser.ConfigParser(interpolation=None)
    cfg2.read_dict(cfg)
    if cfg2.has_section("paths"):
        cfg2.remove_section("paths")
    buf = io.StringIO()
    cfg2.write(buf)
    return jobio._sha1_bytes(buf.getvalue().encode())


def _censo_rc_file_sha1(rc: Optional[Path]) -> Optional[str]:
    """sha1 of the rc without [paths] (raw bytes if not INI); None if absent."""
    if rc is None or not Path(rc).is_file():
        return None
    cfg = configparser.ConfigParser(interpolation=None)
    try:
        cfg.read(rc, encoding="utf-8")
        return _censo_rc_sha1_no_paths(cfg)
    except configparser.Error:
        return jobio._sha1_bytes(Path(rc).read_bytes())


def _censo_fingerprint(conformers_xyz: Path, charge: int,
                       temperature: float) -> dict:
    """Inputs that define a CENSO stage dir (rc hashed without [paths])."""
    rc = config.CENSO_RC or (config.CENSO_REFINE_RC if config.CENSO_REFINE else None)
    return {
        "stage": "censo",
        "charge": charge,
        "uhf": 0,
        "temperature_K": f"{temperature:.2f}",
        "solvent": "water",
        "censo_rc_sha1": _censo_rc_file_sha1(rc),
        "input_xyz_sha1": jobio.xyz_sha1(conformers_xyz),
    }


def _materialize_censo_rc(cmd: list[str], work_dir: Path,
                          log: logging.Logger) -> None:
    """If `cmd` carries `--inprc <rc>`, copies that rc to `work_dir` with
    the EMPTY [paths] orca/xtb entries filled in, and replaces the
    `cmd` argument with the copy (in-place). Does nothing if there is no
    --inprc, or if the rc does not exist or cannot be read as INI (it is
    passed as-is).

    Filling:
      orca ← _resolve_orca_bin() (MAAQC_ORCA, else the legacy
             PIPELINE_ORCA_BIN, e.g. a wrapper script).
      xtb  ← env MAAQC_XTB_BIN, else `shutil.which("xtb")`, else it is left
             empty (CENSO does its own `which` at startup).
    NEVER overwrites an entry that is NO LONGER empty (e.g. personal paths set
    by hand in a custom --censo-rc).
    """
    try:
        idx = cmd.index("--inprc")
    except ValueError:
        return
    rc_path = Path(cmd[idx + 1])
    if not rc_path.is_file():
        log.warning(f"[CENSO]  ⚠  --inprc {rc_path} does not exist — passed as is")
        return
    cfg = configparser.ConfigParser(interpolation=None)
    try:
        cfg.read(rc_path, encoding="utf-8")
    except configparser.Error as e:
        log.warning(f"[CENSO]  ⚠  {rc_path} could not be read as INI ({e}) "
                    f"— passed as is")
        return
    sha1 = _censo_rc_sha1_no_paths(cfg)
    if not cfg.has_section("paths"):
        cfg.add_section("paths")
    if not cfg.get("paths", "orca", fallback="").strip():
        cfg.set("paths", "orca", str(config._resolve_orca_bin()))
    if not cfg.get("paths", "xtb", fallback="").strip():
        # Not found -> leave empty; CENSO does its own `which` at startup.
        xtb = os.environ.get("MAAQC_XTB_BIN") or shutil.which("xtb") or ""
        cfg.set("paths", "xtb", xtb)
    dest = work_dir / rc_path.name
    work_dir.mkdir(parents=True, exist_ok=True)
    with open(dest, "w", encoding="utf-8") as f:
        cfg.write(f)
    cmd[idx + 1] = str(dest)
    log.info(f"[CENSO]  effective rc: {rc_path.name}  "
             f"(sha1 without [paths]={sha1[:12]})  → {dest}")


# ─────────────────────────────────────────────
#  PARSING OF CENSO's 1_SCREENING.out
# ─────────────────────────────────────────────

def censo_cli_parts() -> list[str]:
    """CENSO part flags (+ --inprc) according to CENSO_REFINE / CENSO_RC."""
    parts = ["--prescreening", "--screening"]
    if config.CENSO_REFINE:
        # --ignore-failed is store_true in CENSO and its False overwrites the
        # ignore_failed = True from the rc: in multi-day runs an SCF that does not
        # converge must not abort everything.
        parts += ["--optimization", "--refinement", "--ignore-failed"]
    rc = config.CENSO_RC or (config.CENSO_REFINE_RC if config.CENSO_REFINE else None)
    if rc is not None:
        parts += ["--inprc", str(rc)]
    return parts


def censo_timeout_hours() -> float:
    return config.CENSO_TIMEOUT_HOURS_REFINE if config.CENSO_REFINE else config.CENSO_TIMEOUT_HOURS


# CENSO parts whose .out has the CONF#/E/ΔGsolv/GmRRHO/Gtot/ΔGtot/
# Boltzmann, from the most refined to the least. The bool indicates whether the .xyz of that
# part carries DFT-optimized geometries (and then the geometry of the CREST
# ensemble CANNOT be used for those CONF#).
CENSO_RESULT_PARTS = (
    ("3_REFINEMENT", True),
    ("2_OPTIMIZATION", True),
    ("1_SCREENING", False),
)


def find_censo_result(
    censo_dir: Path,
    conformers_xyz: Optional[Path] = None,
    newer_than: Optional[float] = None,
) -> Optional[tuple[Path, list[str], list[Path]]]:
    """
    Looks for the most advanced parseable CENSO result in censo_dir (or in
    its CENSO/ and prescreening/ subfolders from older versions).

    Returns (out, conf_ids sorted by Gtot, geometry sources in priority
    order) or None. For refinement/optimization the only valid source is
    the .xyz of that part (r2SCAN-3c geometries); for
    screening the historical order is kept (CREST first, then
    1_SCREENING.xyz).

    With `newer_than` (epoch seconds), any .out last modified before it is
    ignored as stale output from an earlier run in the same directory.
    """
    dirs = [censo_dir, censo_dir / "CENSO", censo_dir / "prescreening"]
    for stem, optimized in CENSO_RESULT_PARTS:
        for d in dirs:
            out = d / f"{stem}.out"
            if (newer_than is not None and out.exists()
                    and out.stat().st_mtime < newer_than):
                continue
            conf_ids = parse_censo_screening_out(out)
            if not conf_ids:
                continue
            if optimized:
                candidates = [d / f"{stem}.xyz"]
            else:
                candidates = [conformers_xyz, d / f"{stem}.xyz",
                              d.parent / f"{stem}.xyz"]
            geoms: list[Path] = []
            for g in candidates:
                if (g is not None and g not in geoms and g.exists()
                        and g.stat().st_size > 0):
                    geoms.append(g)
            return out, conf_ids, geoms
    return None


def censo_result_complete(out: Path) -> bool:
    """Is the `out` result the last requested part (refinement with --censo-refine)?"""
    return out.stem == "3_REFINEMENT" or not config.CENSO_REFINE


def parse_censo_screening_out(screening_out: Path) -> list[str] | None:
    """
    Parses CENSO's 1_SCREENING.out file and returns the list of
    conformer identifiers that survived the pre-screening,
    sorted by Gtot (most stable first).

    Expected format (CENSO 2.x / 3.x):
        CONF#      E (DFT)   ΔGsolv   GmRRHO   Gtot   ΔGtot   Boltzmann weight
        CONF7     ...                           ...    0.00      41.71
        CONF290   ...                           ...    0.11      34.76
        ...

    Returns a list of strings like ["CONF7", "CONF290", ...] or None if
    no data line could be parsed.
    """
    if not screening_out.exists():
        return None

    conf_ids: list[tuple[float, str]] = []  # (Gtot, conf_id)

    try:
        lines = screening_out.read_text(encoding="utf-8", errors="replace").splitlines()
    except Exception:
        return None

    for line in lines:
        line = line.strip()
        # Data line: starts with CONF followed by digits
        m = re.match(
            r'^(CONF\d+)\s+'           # CONF#
            r'[\-\d.]+\s+'             # E (DFT)
            r'[\-\d.]+\s+'             # ΔGsolv
            r'[\-\d.]+\s+'             # GmRRHO
            r'([\-\d.]+)\s+'           # Gtot  ← we use this one to sort
            r'([\-\d.]+)\s+'           # ΔGtot
            r'[\d.]+',                 # Boltzmann weight
            line,
        )
        if m:
            conf_id = m.group(1)       # "CONF7"
            gtot    = float(m.group(2))
            conf_ids.append((gtot, conf_id))

    if not conf_ids:
        return None

    # Sort by Gtot (they already come sorted in the .out, but just in case)
    conf_ids.sort(key=lambda x: x[0])
    return [cid for _, cid in conf_ids]


def extract_conformers_by_id(
    source_xyz: Path,
    conf_ids: list[str],
    output_xyz: Path,
    log: logging.Logger,
) -> bool:
    """
    Extracts from CREST's multi-XYZ the frames whose comment contains
    one of the identifiers in conf_ids (e.g. "CONF7"), and writes them
    to output_xyz in the same order as conf_ids.

    CREST numbers the frames sequentially in the comment of each XYZ
    block (e.g.: "CONF7  -100.000000"). It looks for the first token of
    the comment as the key.

    Returns True only if ALL conf_ids were found and written.
    A partial match returns False (with a warning listing the missing ids)
    so _censo_rebuild tries the next geometry source instead of silently
    continuing with fewer conformers than CENSO selected.
    """
    try:
        frame_index = core.index_frames_by_conf_id(source_xyz)
    except Exception as e:
        log.warning(f"[CENSO] could not read {source_xyz}: {e}")
        return False

    selected = []
    missing  = []
    for cid in conf_ids:
        if cid in frame_index:
            selected.append(frame_index[cid])
        else:
            missing.append(cid)

    if missing:
        log.warning(
            f"[CENSO]  ⚠  {len(missing)} of {len(conf_ids)} CENSO conf(s) not found "
            f"in {source_xyz.name}; rejecting this geometry source: {missing[:10]}"
            f"{' ...' if len(missing) > 10 else ''}"
        )
        return False

    if not selected:
        return False

    # Atomic write: temp file in the same directory, then os.replace.
    tmp = output_xyz.with_name(f".{output_xyz.stem}.tmp{output_xyz.suffix}")
    try:
        core.write(str(tmp), selected)
        os.replace(tmp, output_xyz)
        return True
    except Exception as e:
        tmp.unlink(missing_ok=True)
        log.warning(f"[CENSO] error writing the filtered ensemble: {e}")
        return False


# ─────────────────────────────────────────────
#  CENSO STANDALONE (--censo-standalone)
# ─────────────────────────────────────────────
#
# Runs a loose ensemble, outside the CREST->pipeline flow, with the same core
# isolation as stage_censo_prescreen(): _acquire_cpu_pool() +
# build_omp_env(..., set_pe_list=False) + _run_censo_locked(). Unlike that
# stage, on purpose it does NOT reuse or resume earlier results: it is for
# occasional manual invocations.
def run_censo_standalone(input_xyz: Path, charge: int, out_dir: Path,
                          temperature: float, maxcores: int,
                          log: logging.Logger,
                          omp_min: int = config.CENSO_OMP_MIN) -> bool:
    """
    Runs CENSO (--prescreening --screening) on `input_xyz` inside
    `out_dir`, with the same core isolation used by the full pipeline
    for CENSO. Returns True if CENSO finished with returncode 0 and
    left the result of the requested part.
    """
    owner_pid = _censo_lock_owner(out_dir, log)
    if owner_pid is not None:
        log.error(
            f"[CENSO-STANDALONE]  ✗  a CENSO process is already active on "
            f"{out_dir} (PID {owner_pid}) — it is not relaunched to avoid stepping on "
            f"its work (this was exactly the duplicate-relaunch bug "
            f"already diagnosed before). Wait for it to finish or "
            f"check whether the lock was left orphaned."
        )
        return False

    local_input = out_dir / input_xyz.name
    if not orca_out.safe_copy(input_xyz, local_input):
        log.error(f"[CENSO-STANDALONE]  ✗  could not copy {input_xyz.name} "
                  f"to {out_dir}")
        return False

    # Reserve and reconcile the pool BEFORE building --maxcores/
    # --omp-min — see _reconcile_censo_budget(). Otherwise --maxcores would be
    # the requested `maxcores` even if cpu_pool came smaller (another
    # instance of pipeline.py with PUs already reserved).
    cpu_pool = runtime._acquire_cpu_pool(maxcores, log, "CENSO-STANDALONE")
    eff_maxcores, eff_omp_min = _reconcile_censo_budget(
        maxcores, omp_min, cpu_pool, log, "CENSO-STANDALONE"
    )
    if eff_maxcores == 0:
        runtime._cpu_lock_release()
        log.error("[CENSO-STANDALONE]  ✗  no CPUs available — aborting")
        return False

    cmd = [
        str(config._resolve_censo_bin()),
        *censo_cli_parts(),               # without --screening, CENSO 3.x
                                            # stops after prescreening
        "-i", local_input.name,
        "-c", str(charge),
        "-u", "0",                        # global MULT always 1 (singlet)
        "--solvent", "water",
        "--maxcores", str(eff_maxcores),  # Aug 2026: reconciled against
                                           # real len(cpu_pool), not the
                                           # nominal `maxcores` requested
        "--omp-min", str(eff_omp_min),    # same
        "-T", f"{temperature:.2f}",
    ]
    _materialize_censo_rc(cmd, out_dir, log)

    log.info(f"[CENSO-STANDALONE]  ▶  launching on {input_xyz.name} "
             f"(charge={charge}, T={temperature:.2f} K, maxcores={eff_maxcores}, "
             f"omp-min={eff_omp_min}) in {out_dir}"
             + ("  [nohup]" if runtime.USE_NOHUP else ""))

    # out_dir may be reused, so only accept N_PART.out files written by
    # this run. The 2 s margin covers coarse filesystem timestamps (FAT/exFAT).
    started = time.time() - 2.0
    try:
        # OMP_NUM_THREADS = threads-per-sub-job (censo_threads_per_job), NOT
        # maxcores — see CENSO_OMP_MIN above. With maxcores the pool
        # whole, each of the N parallel sub-jobs that CENSO runs at
        # once used to request the whole pool for itself (CENSO freezes
        # ENVIRON once and does not distribute OMP_NUM_THREADS among
        # sub-jobs), oversubscribing the pool confined by taskset.
        proc = _run_censo_locked(
            cmd, out_dir, out_dir / "censo.log",
            runtime.build_omp_env(censo_threads_per_job(eff_maxcores, eff_omp_min),
                           cpu_list=cpu_pool, set_pe_list=False),
            censo_timeout_hours(),
            cpu_list=cpu_pool,
        )
    except CensoLockedError as e:
        log.error(f"[CENSO-STANDALONE]  ✗  {e}")
        return False
    except subprocess.TimeoutExpired:
        log.error(f"[CENSO-STANDALONE]  ✗  TIMEOUT ({censo_timeout_hours()} h)")
        return False
    except FileNotFoundError as e:
        if "taskset" in str(e):
            log.error("[CENSO-STANDALONE]  ✗  'taskset' not found in PATH "
                      "(util-linux package)")
        else:
            log.error(f"[CENSO-STANDALONE]  ✗  executable not found "
                      f"({config._resolve_censo_bin()}) — set MAAQC_CENSO to its "
                      f"full path, or put it on PATH")
        return False
    finally:
        runtime._cpu_lock_release()

    _record_censo_failed(out_dir / "censo.log", log)
    if proc.returncode != 0:
        log.error(f"[CENSO-STANDALONE]  ✗  CENSO finished with returncode="
                  f"{proc.returncode} — check {out_dir / 'censo.log'}")
        return False

    _res = find_censo_result(out_dir, newer_than=started)
    if _res is not None:
        log.info(f"[CENSO-STANDALONE]  ✓  {_res[0].name}: {len(_res[1])} conf(s) "
                 f"(geometries: {', '.join(g.name for g in _res[2])})")
        if not censo_result_complete(_res[0]):
            log.warning("[CENSO-STANDALONE]  ⚠  --censo-refine requested but there is "
                        "no 3_REFINEMENT.out — check censo.log")
            return False
        return True

    log.error(
        f"[CENSO-STANDALONE]  ✗  CENSO finished (returncode=0) but did not leave a "
        f"parseable N_PART.out in {out_dir} — check censo.log"
    )
    return False


def _apply_censo_args(args) -> None:
    """Sets CENSO_REFINE / CENSO_RC from --censo-refine / --censo-rc.

    without --censo-rc, the default is NO LONGER "no --inprc" (which
    used to make CENSO fall back to ~/.censo2rc, unversioned and unlogged) --
    it is censo2rc_screen (or censo2rc_refine with --censo-refine), both
    bundled with the maaqc package. CENSO_RC always ends up
    resolved to a real Path.
    """
    config.CENSO_REFINE = bool(getattr(args, "censo_refine", False))
    rc = getattr(args, "censo_rc", None)
    config.CENSO_RC = rc.resolve() if rc else (config.CENSO_REFINE_RC if config.CENSO_REFINE else config.CENSO_SCREEN_RC)
    if not config.CENSO_RC.is_file():
        raise SystemExit(f"ERROR: CENSO configuration does not exist {config.CENSO_RC}")


def _run_censo_standalone_cli(args) -> None:
    """Entry point for --censo-standalone: validates args, prepares out_dir
    and logger, and delegates to run_censo_standalone(). Exits the process with
    code 0/1 depending on success."""
    input_xyz = args.censo_standalone.resolve()
    if not input_xyz.is_file():
        print(f"ERROR: the ensemble {input_xyz} does not exist")
        raise SystemExit(1)

    out_dir = (args.out.resolve() if args.out
               else input_xyz.parent / f"{input_xyz.stem}_censo")
    out_dir.mkdir(parents=True, exist_ok=True)

    _apply_censo_args(args)
    log = jobio.setup_logging(out_dir)
    runtime.check_required_bins(log)

    charge = config.resolve_charge(input_xyz.stem, args.charge, log)

    maxcores = args.cores if args.cores else runtime.NPROCS_CREST
    ok = run_censo_standalone(
        input_xyz=input_xyz, charge=charge, out_dir=out_dir,
        temperature=args.temperature, maxcores=maxcores, log=log,
        omp_min=args.omp_min,
    )
    raise SystemExit(0 if ok else 1)


# ─────────────────────────────────────────────
#  MULTI-TEMPERATURE CENSO
# ─────────────────────────────────────────────

def stage_censo_multitemp(
    conformers_xyz: Path,
    mol_dir: Path,
    charge: int,
    log: logging.Logger,
    temperatures: list[float],
) -> dict[float, Path]:
    """
    Runs stage_censo_prescreen() for each temperature in `temperatures`.

    Each temperature produces its own subdirectory inside
    01b_censo_prescreen/:

        01b_censo_prescreen/
        └── T274.15K/
        │   ├── censo.log
        │   └── censo_ensemble_sorted.xyz
        └── T283.00K/
            ├── censo.log
            └── censo_ensemble_sorted.xyz
        ...

    The subdirectory name has the format "T{temp:.2f}K" rounded
    to 2 decimals (e.g. "T274.15K", "T298.00K").

    Returns a dict {temperature_K → ensemble_path}. If CENSO fails for
    a temperature, the unfiltered CREST ensemble path is recorded
    (fail-open, consistent with stage_censo_prescreen()).

    The results are also saved in:
        01b_censo_prescreen/multitemp_summary.json
    to facilitate later analysis with results_collector.py.
    """
    base_censo_dir = mol_dir / core.SUBDIR_CENSO_PRESCREEN
    base_censo_dir.mkdir(parents=True, exist_ok=True)

    results: dict[float, Path] = {}

    log.info(
        f"[CENSO-MULTITEMP]  ▶  {len(temperatures)} temperatures: "
        f"{temperatures[0]:.2f} K … {temperatures[-1]:.2f} K"
    )

    for temp in temperatures:
        subdir_name = f"T{temp:.2f}K"
        log.info(f"[CENSO-MULTITEMP]  ── T = {temp:.2f} K ({subdir_name})")

        result_xyz = stage_censo_prescreen(
            conformers_xyz=conformers_xyz,
            mol_dir=mol_dir,
            charge=charge,
            log=log,
            temperature=temp,
            subdir=subdir_name,
        )
        results[temp] = result_xyz

    # ── JSON summary ─────────────────────────────────────────────────────────
    summary_path = base_censo_dir / "multitemp_summary.json"
    summary_data = {
        "temperatures_K": temperatures,
        "results": {
            f"{temp:.2f}": str(path)
            for temp, path in results.items()
        },
        "n_temperatures": len(temperatures),
        "ensemble_input": str(conformers_xyz),
    }
    try:
        jobio.atomic_write(summary_path, json.dumps(summary_data, indent=2))
        log.info(f"[CENSO-MULTITEMP]  ✓  summary saved to {summary_path.name}")
    except OSError as e:
        log.warning(f"[CENSO-MULTITEMP]  ⚠  could not save JSON summary: {e}")

    n_ok = sum(1 for p in results.values() if p != conformers_xyz)
    log.info(
        f"[CENSO-MULTITEMP]  ✓  done — {n_ok}/{len(temperatures)} "
        f"temperatures with a filtered ensemble, "
        f"{len(temperatures) - n_ok} using unfiltered CREST (fail-open)"
    )

    return results
