"""maaqc.pipeline.orca -- ORCA execution layer: input templates, run_orca,
and the per-stage workers (opt, numfreq, sp, solvent sp, tddft)."""
from __future__ import annotations

from typing import Optional
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import logging
import os
import platform
import re
import shutil
import subprocess
import sys
import time

from maaqc import config
from maaqc import core
from maaqc import jobio
from maaqc import orca_out
from maaqc import runtime


# ─────────────────────────────────────────────
#  TEMPLATES
# ─────────────────────────────────────────────

TEMPLATE_OPT = """\
! wB97X-D3 def2-SVP CPCM(water) RIJCOSX TightSCF TightOpt
%method
  Grid 4
end
%scf
  MaxIter 300
end
%maxcore {MAXCORE}
%pal
  nprocs {NPROCS}
end

* xyz {CHARGE} {MULT}
{COORDS}
*
"""


# Analytic Hessian DEFGRID2: benchmark (NumFreq Grid 4 deviated 0.3-0.8 kcal/mol in ΔΔGcorr, ~10× slower).
# shortcut: the analytic Hessian is not resumable; TEMPLATE_NUMFREQ_RESTART is only used if freq_D*.res.Gradients exists (old NumFreq).
TEMPLATE_NUMFREQ = """\
! wB97X-D3 def2-SVP CPCM(water) RIJCOSX TightSCF DEFGRID2 Freq
%scf
  MaxIter 300
end
%maxcore {MAXCORE_NUMFREQ}
%pal
  nprocs {NPROCS_NUMFREQ}
end

* xyzfile {CHARGE} {MULT} opt_opt.xyz
"""


TEMPLATE_NUMFREQ_RESTART = """\
! wB97X-D3 def2-SVP CPCM(water) RIJCOSX TightSCF NumFreq
%method
  Grid 4
end
%scf
  MaxIter 300
end
%maxcore {MAXCORE_NUMFREQ}
%pal
  nprocs {NPROCS_NUMFREQ}
end
%freq
  Restart true
end

* xyzfile {CHARGE} {MULT} opt_opt.xyz
"""


TEMPLATE_SP = """\
! wB97X-D3 def2-TZVPD def2/J CPCM(water) RIJCOSX TightSCF defgrid3
%scf
  MaxIter 300
end
%maxcore {MAXCORE}
%pal
  nprocs {NPROCS}
end

* xyzfile {CHARGE} {MULT} opt_opt.xyz
"""


TEMPLATE_SP_GAS = """\
! wB97X-D3 def2-TZVPD def2/J RIJCOSX TightSCF defgrid3
%scf
  MaxIter 300
end
%maxcore {MAXCORE}
%pal
  nprocs {NPROCS}
end

* xyzfile {CHARGE} {MULT} opt_opt.xyz
"""


TEMPLATE_SP_SMD = """\
! wB97X-D3 def2-TZVPD def2/J SMD(water) RIJCOSX TightSCF defgrid3
%scf
  MaxIter 300
end
%maxcore {MAXCORE}
%pal
  nprocs {NPROCS}
end

* xyzfile {CHARGE} {MULT} opt_opt.xyz
"""


TEMPLATE_SP_NROOT = """\
! wB97X-D3 def2-TZVPD def2/J CPCM(water) RIJCOSX TightSCF defgrid3
%scf
  MaxIter 300
end
%tddft
  NRoots    1
  MaxDim    20
  ETol      1e-6
  RTol      1e-6
  TDA       false
  Triplets  false
  PrintLevel 3
end
%maxcore {MAXCORE}
%pal
  nprocs {NPROCS}
end

* xyzfile {CHARGE} {MULT} opt_opt.xyz
"""


TEMPLATE_TDDFT = """\
! wB97X-D3 def2-TZVPD def2-TZVPD/C CPCM(water) RIJCOSX TightSCF
%pal
  nprocs {NPROCS}
end
%maxcore {MAXCORE}
%scf
  MaxIter 300
  Guess   MORead
  MOInp "{GBW_PATH}"
end
%tddft
  NRoots    15
  MaxDim    150
  ETol      1e-6
  RTol      1e-6
  TDA       false
  Triplets  false
  PrintLevel 3
  DoCD      true
  DoNTO     true
end

* xyzfile {CHARGE} {MULT} sp_opt.xyz
"""


TEMPLATE_ADC2 = """\
! ADC2 def2-SVP def2-SVP/C RIJCOSX TightSCF
%scf
  MaxIter 500
end
%maxcore {MAXCORE_ADC2}
%pal
  nprocs {NPROCS_ADC2}
end
%mdci
  nroots 1
  trafotype trafo_ri
  maxiter 50
  MaxCore {MAXCORE_ADC2}
end

* xyzfile {CHARGE} {MULT} adc2_geom.xyz
"""


_TEMPLATE_OVERRIDES_SEEN: set[str] = set()


def get_template(step: str) -> str:
    """Returns the inline template. If a .tmpl exists in templates/, it takes precedence."""
    for d in config._resolve_tmpl_dirs():
        tmpl_file = d / f"{step}.inp.tmpl"
        if tmpl_file.exists():
            text = tmpl_file.read_text(encoding="utf-8")
            if step not in _TEMPLATE_OVERRIDES_SEEN:
                _TEMPLATE_OVERRIDES_SEEN.add(step)
                print(f"WARNING: template '{step}' taken from {tmpl_file} "
                      f"(sha1 {jobio._sha1_bytes(text.encode())[:12]}), not from inline",
                      file=sys.stderr)
            return text
    mapping = {
        "opt":             TEMPLATE_OPT,
        "numfreq":         TEMPLATE_NUMFREQ,
        "numfreq_restart": TEMPLATE_NUMFREQ_RESTART,
        "sp":              TEMPLATE_SP,
        "sp_gas":          TEMPLATE_SP_GAS,
        "sp_smd":          TEMPLATE_SP_SMD,
        "sp_nroot":        TEMPLATE_SP_NROOT,
        "tddft":           TEMPLATE_TDDFT,
        "adc2":            TEMPLATE_ADC2,
    }
    return mapping[step]


# ─────────────────────────────────────────────
#  RUNNER ORCA
# ─────────────────────────────────────────────

ORCA_LOCK_NAME = ".orca.lock"


def _pid_alive(pid: int) -> bool:
    """True if `pid` exists on this host. Never sends a signal on Windows,
    where os.kill(pid, 0) would terminate the process."""
    if pid <= 0:
        return False
    if os.name == "nt":
        import ctypes
        k32 = ctypes.windll.kernel32
        h = k32.OpenProcess(0x1000, False, pid)   # PROCESS_QUERY_LIMITED_INFORMATION
        if not h:
            return k32.GetLastError() == 5        # ERROR_ACCESS_DENIED: exists
        try:
            code = ctypes.c_ulong()
            if not k32.GetExitCodeProcess(h, ctypes.byref(code)):
                return True
            return code.value == 259              # STILL_ACTIVE
        finally:
            k32.CloseHandle(h)
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True        # exists, owned by another user
    except OSError:
        return False
    return True


def _write_orca_lock(fd: int, **extra) -> None:
    data = {"pid": os.getpid(), "host": platform.node(),
            "created": jobio._now_iso(), **extra}
    os.ftruncate(fd, 0)
    os.lseek(fd, 0, os.SEEK_SET)
    os.write(fd, json.dumps(data).encode("utf-8"))


def _acquire_orca_lock(job_dir: Path, log: logging.Logger) -> Optional[int]:
    """
    Per-job_dir lock (<job_dir>/.orca.lock, created with O_CREAT|O_EXCL) so
    two maaqc processes, or a new maaqc and an orphaned ORCA left by a dead
    one (nohup/start_new_session), never run the same job_dir. Returns the
    open fd, or None if another live process holds the lock. A lock whose
    maaqc pid and ORCA pid are both dead on this host is taken over with a
    warning; a lock from another host is always treated as live.
    """
    lock = job_dir / ORCA_LOCK_NAME
    for _ in range(2):
        try:
            fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_RDWR, 0o644)
        except FileExistsError:
            pass
        else:
            _write_orca_lock(fd)
            return fd
        try:
            info = json.loads(lock.read_text(encoding="utf-8"))
            pids = [int(info.get(k) or 0) for k in ("pid", "orca_pid")]
            host = str(info.get("host", ""))
        except FileNotFoundError:
            continue           # released between open() and read: retry
        except (OSError, ValueError, TypeError, AttributeError):
            # Unreadable: stale, unless just created and not yet written.
            info, pids, host = {}, [], platform.node()
            try:
                if time.time() - lock.stat().st_mtime < 60:
                    pids = [os.getpid()]
            except OSError:
                pass
        if host != platform.node() or any(_pid_alive(p) for p in pids):
            log.error(f"  ✗  {job_dir}: ORCA job already running (lock {lock.name}: "
                      f"pid {info.get('pid')}, ORCA pid {info.get('orca_pid')}, "
                      f"host {host or '?'}) — skipping. If no process is running "
                      f"it, delete {lock}")
            return None
        log.warning(f"  ⚠  {job_dir}: stale ORCA lock (pid {info.get('pid')}, "
                    f"ORCA pid {info.get('orca_pid')} no longer running) — taking over")
        try:
            lock.unlink()
        except FileNotFoundError:
            pass
    log.error(f"  ✗  {job_dir}: could not acquire {lock.name} — skipping")
    return None


def _release_orca_lock(job_dir: Path, fd: int) -> None:
    try:
        os.close(fd)
    except OSError:
        pass
    try:
        (job_dir / ORCA_LOCK_NAME).unlink()
    except OSError:
        pass

def run_orca(inp_file: Path, out_file: Path, log: logging.Logger,
             timeout_hours: float = 24.0,
             env: Optional[dict] = None,
             cpu_list: Optional[list[int]] = None) -> bool:
    """
    Launches ORCA synchronously. Returns True if it finished well.
    If the .out already exists and has TERMINATED NORMALLY, skips execution.
    `env` allows passing a custom process environment; if None
    it is built dynamically from the current NPROCS globals (never
    goes stale).

    `cpu_list`: explicit list of logical CPUs (not necessarily
    contiguous) to confine the process to via `taskset -c cpu1,cpu2,...`.
    A list is used instead of a lo-hi range because the real
    topology (e.g. a hybrid P-core/E-core CPU, see `assign_cpu_lists`) does not
    always allow assigning contiguous ranges without splitting a physical
    SMT core between two different jobs — confining 2 MPI ranks to the 2 SMT
    threads of the SAME P-core (e.g. CPUs 0,1) is not a problem by itself, but mixing
    that with assumptions of "contiguous cores = distinct physical cores"
    can crash hwloc in LEANSCF ("intersection without inclusion").
    """
    if orca_out.check_success(out_file):
        log.info(f"  ↩  already completed: {out_file.name} — skipping")
        return True

    if not inp_file.exists():
        log.error(f"  ✗  input does not exist: {inp_file}")
        return False

    if runtime._shutting_down.is_set():
        log.warning(f"  ✗  {inp_file.name} not launched: maaqc is being stopped")
        return False

    orca_bin = config._resolve_orca_bin()
    if not orca_bin.exists():
        log.error(f"  ✗  ORCA executable not found at: {orca_bin}")
        return False

    cmd = [str(orca_bin), str(inp_file.resolve())]
    if cpu_list and runtime.PINNING_AVAILABLE:
        cpu_str = ",".join(str(c) for c in cpu_list)
        cmd = ["taskset", "-c", cpu_str] + cmd
        log.info(f"  ▶  launching ORCA: {inp_file.name}  (cores {cpu_str})"
                 + ("  [nohup]" if runtime.USE_NOHUP else ""))
    else:
        log.info(f"  ▶  launching ORCA: {inp_file.name}"
                 + ("  [nohup]" if runtime.USE_NOHUP else ""))

    t0       = time.time()
    timeout  = timeout_hours * 3600
    proc_env = env if env is not None else runtime.build_omp_env(runtime.NPROCS, cpu_list=cpu_list)
    job_dir  = inp_file.parent

    lock_fd = _acquire_orca_lock(job_dir, log)
    if lock_fd is None:
        return False

    # start_new_session=True places the process in a new process group,
    # preventing it from receiving SIGHUP when the parent terminal closes — complements
    # the command's nohup when USE_NOHUP is True.  With USE_NOHUP=False,
    # keeps the original behaviour: Ctrl-C propagates to the group and
    # _sigint_handler can terminate jobs without a pending wait().
    try:
        # A .out from a previous failed attempt is archived, not overwritten: it is the
        # only diagnostic for why it failed (SCF, memory, MPI...).
        if out_file.exists() and out_file.stat().st_size > 0:
            dest = jobio.archive_files(job_dir, [out_file], "failed")
            if dest is not None:
                log.info(f"  ⤷  previous failed output archived in {dest}")
        jobio.update_manifest(job_dir, status="running", started=jobio._now_iso(),
                        cpu_list=cpu_list, host=jobio._host())

        with open(out_file, "w", encoding="utf-8") as fout:
            proc = subprocess.Popen(
                runtime._apply_nohup(cmd),
                stdout=fout,
                stderr=subprocess.STDOUT,
                cwd=inp_file.parent,
                env=proc_env,
                start_new_session=runtime.USE_NOHUP,
            )
        # Record ORCA's pid too: if maaqc dies, a surviving (nohup) ORCA
        # keeps the lock live for the next run.
        _write_orca_lock(lock_fd, orca_pid=proc.pid)

        # Register so _sigint_handler can kill the process
        runtime._register_proc(proc)

        try:
            proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            # Signal to the WHOLE group: proc.kill() only killed the leader and the
            # mpirun workers were left orphaned, occupying the CPUs.
            runtime._terminate_group(proc)
            log.error(f"  ✗  {inp_file.name} TIMEOUT ({timeout_hours} h)")
            jobio.update_manifest(job_dir, status="timeout", finished=jobio._now_iso())
            return False
        finally:
            with runtime._procs_lock:
                try:
                    runtime._active_procs.remove(proc)
                except ValueError:
                    pass

        elapsed = (time.time() - t0) / 60
        if orca_out.check_success(out_file):
            log.info(f"  ✓  {inp_file.name} finished in {elapsed:.1f} min")
            jobio.update_manifest(job_dir, status="ok", finished=jobio._now_iso(),
                            elapsed_min=round(elapsed, 2))
            return True
        else:
            # Extract the last lines of the .out for quick diagnosis
            try:
                tail = out_file.read_text(encoding="utf-8", errors="replace").splitlines()[-10:]
                log.debug(f"  last lines of {out_file.name}:\n" +
                          "\n".join(f"    {l}" for l in tail))
            except OSError:
                pass
            log.error(f"  ✗  {inp_file.name} FAILED (returncode={proc.returncode}, "
                      f"{elapsed:.1f} min) — check {out_file}")
            jobio.update_manifest(job_dir, status="failed", finished=jobio._now_iso(),
                            returncode=proc.returncode, elapsed_min=round(elapsed, 2))
            return False
    except FileNotFoundError as e:
        if cpu_list and "taskset" in str(e):
            log.error("  ✗  'taskset' not found in PATH — install it "
                      "(util-linux package) or call run_orca without cpu_list")
        else:
            log.error(f"  ✗  could not run ORCA — check MAAQC_ORCA: {orca_bin}")
        jobio.update_manifest(job_dir, status="failed", finished=jobio._now_iso())
        return False
    except Exception as e:
        log.error(f"  ✗  unexpected error launching ORCA: {e}")
        jobio.update_manifest(job_dir, status="failed", finished=jobio._now_iso())
        return False
    finally:
        _release_orca_lock(job_dir, lock_fd)


# ─────────────────────────────────────────────
#  BATCH EXECUTION (common to OPT/NumFreq/SP/SP_GAS/SP_SMD/TDDFT/NRoot)
# ─────────────────────────────────────────────

def _run_batched(tasks: list[dict], worker, batch_size: int, nprocs: int,
                 log: logging.Logger, tag: str, result_key: str,
                 label=None, fail_msg: str = "failed — excluded",
                 allow_unpinned: bool = False) -> list[Path]:
    """
    Runs `worker(task)` over `tasks` in batches of ≤batch_size parallel
    jobs, each confined to its own cpu_list (taskset +
    MAAQC_PE_LIST). Returns the `res[result_key]` of the successful jobs.

    assign_cpu_lists() may return FEWER lists than requested: the actual
    batch is trimmed to the lists obtained, so no job runs without
    taskset. The CPU reservation is released in `finally`, also on
    Ctrl-C/SIGTERM (which _sigint_handler turns into SystemExit after killing
    the ORCA processes) or on an exception inside a worker.
    """
    results: dict[int, Path] = {}   # task index → result (stable order)
    if not tasks:
        return []
    label = label or (lambda t: t["conf_id"])
    batch_size = max(1, batch_size)
    n_batches_est = -(-len(tasks) // batch_size)
    runtime._check_cpu_budget(batch_size, nprocs, log)

    idx, batch_num = 0, 0
    while idx < len(tasks):
        want        = min(batch_size, len(tasks) - idx)
        nprocs_want = tasks[idx].get("nprocs", nprocs)
        cpu_lists   = runtime._acquire_cpu_lists(want, nprocs_want, log, tag)
        if not cpu_lists and allow_unpinned and not runtime._cpu_lock_busy_cpus():
            # Job wider than the independent physical cores (e.g.
            # NumFreq with 12 ranks on a laptop) and no one else using the machine:
            # it runs without taskset, one at a time.
            log.warning(f"[{tag}] {nprocs_want} ranks do not fit in independent physical "
                        f"cores — running without pinning (1 job at a time)")
            cpu_lists = [None]
        if not cpu_lists:
            log.error(f"[{tag}] not enough independent physical cores "
                      f"to assign even a single job — aborting stage {tag}")
            runtime._PARTIAL_FAILURES += len(tasks) - idx   # tasks never attempted
            break
        batch = tasks[idx: idx + len(cpu_lists)]
        batch_num += 1
        for t, cl in zip(batch, cpu_lists, strict=False):
            t["cpu_list"] = cl
        log.info(f"[{tag}] ── Batch {batch_num}/~{n_batches_est}: {[label(t) for t in batch]}  "
                 f"(cores: {[','.join(map(str, cl)) if cl else 'unpinned' for cl in cpu_lists]})")
        try:
            with ThreadPoolExecutor(max_workers=len(batch)) as pool:
                futures = {pool.submit(worker, t): (idx + k, label(t))
                           for k, t in enumerate(batch)}
                for fut in as_completed(futures):
                    pos, lbl = futures[fut]
                    try:
                        res = fut.result()
                    except Exception as e:
                        log.error(f"[{tag}] {lbl}: unexpected error in the worker: {e}",
                                  exc_info=True)
                        runtime._PARTIAL_FAILURES += 1
                        continue
                    ok = bool(res.get("success")) and res.get(result_key) is not None
                    log.info(f"[{tag}]   {'✓' if ok else '✗'} {lbl}  "
                             f"({res.get('elapsed', 0.0):.1f} min)")
                    if ok:
                        results[pos] = res[result_key]
                    else:
                        log.warning(f"[{tag}] {lbl} {fail_msg}")
        finally:
            runtime._cpu_lock_release()
        idx += len(cpu_lists)
    return [results[k] for k in sorted(results)]


def _orca_job_worker(task: dict) -> dict:
    """Generic worker: prepares (prepare_orca_job) and runs a single input.

    task: conf_id, job_dir, inp_name, inp_text, nprocs, tag, log;
          optional: xyz_src, extra_copies, cpu_list.
    """
    log      = task["log"]
    job_dir  = task["job_dir"]
    cpu_list = task.get("cpu_list")
    inp_file = jobio.prepare_orca_job(job_dir, task["inp_name"], task["inp_text"], log,
                                task["tag"], xyz_src=task.get("xyz_src"),
                                extra_copies=task.get("extra_copies", ()))
    if inp_file is None:
        return {"conf_id": task["conf_id"], "job_dir": None, "success": False, "elapsed": 0.0}
    t0 = time.time()
    ok = run_orca(inp_file, inp_file.with_suffix(".out"), log,
                  env=runtime.build_omp_env(task["nprocs"], cpu_list=cpu_list), cpu_list=cpu_list)
    return {"conf_id": task["conf_id"], "job_dir": job_dir if ok else None,
            "success": ok, "elapsed": (time.time() - t0) / 60}


def _opt_restart_input(conf_dir: Path, inp_text: str, natoms: int,
                       log: logging.Logger, conf_id: str) -> Optional[str]:
    """
    If there is a previous interrupted or unconverged OPT OF THE SAME job (same
    fingerprint in job.json, or same opt.inp for runs predating the manifest),
    returns an input that starts from the last geometry (opt.xyz, which ORCA
    rewrites on every cycle) and from the opt.gbw orbitals if they exist. If not,
    None (starts from the CREST/CENSO geometry).
    """
    partial = conf_dir / "opt.xyz"
    if not partial.exists():
        return None
    spec = jobio.job_spec_sha1(inp_text)
    man  = jobio.read_manifest(conf_dir)
    same_job = man.get("spec_sha1") == spec
    if not man.get("spec_sha1") and (conf_dir / "opt.inp").exists():
        same_job = jobio.job_spec_sha1((conf_dir / "opt.inp").read_text(encoding="utf-8", errors="replace")) == spec
    if not same_job:
        return None
    try:
        lines = partial.read_text(encoding="utf-8", errors="replace").splitlines()
        coords = [ln for ln in lines[2:] if ln.strip()]
    except OSError:
        return None
    if len(coords) != natoms:
        log.warning(f"[OPT] {conf_id}: partial opt.xyz has {len(coords)} atoms "
                    f"(expected {natoms}) — ignoring, starting from CREST")
        return None

    text = re.sub(r"(^\*\s*xyz\s+-?\d+\s+\d+\s*\n).*?(^\*\s*$)",
                  lambda m: m.group(1) + "\n".join(coords) + "\n" + m.group(2),
                  inp_text, count=1, flags=re.MULTILINE | re.DOTALL)
    gbw = conf_dir / "opt.gbw"
    if gbw.exists() and gbw.stat().st_size > 0:
        # ORCA cannot read the guess from the same .gbw it is going to rewrite.
        shutil.copy2(gbw, conf_dir / "opt_restart.gbw")
        first, _, rest = text.partition("\n")
        text = f'{first}\n! MORead\n%moinp "opt_restart.gbw"\n{rest}'
    log.info(f"[OPT] {conf_id}: resuming from the last opt.xyz geometry"
             + (" + opt.gbw orbitals" if gbw.exists() else ""))
    return text


def _opt_worker(task: dict) -> dict:
    """
    Worker for a single OPT, designed to run in a
    ThreadPoolExecutor thread.  ORCA runs as an external subprocess (releases the GIL),
    so the actual parallelism is effective.

    task must contain:
        conf_id, conf_dir, atoms, charge, template, nprocs, maxcore, log
    Optional:
        cpu_list: list[int] of logical CPUs exclusive to this worker,
                  assigned by the batch orchestrator via assign_cpu_lists()
                  to prevent OpenMPI from misdistributing processes among
                  concurrent workers.

    Returns:
        dict with conf_id, conf_dir, energy (Ha or None), success, elapsed (min)
    """
    conf_id  : str           = task["conf_id"]
    conf_dir : Path          = task["conf_dir"]
    atoms                    = task["atoms"]
    charge   : int           = task["charge"]
    template : str           = task["template"]
    nprocs   : int           = task["nprocs"]
    maxcore  : int           = task["maxcore"]
    log      : logging.Logger = task["log"]
    cpu_list : Optional[list[int]] = task.get("cpu_list")

    out_file = conf_dir / "opt.out"
    conf_dir.mkdir(parents=True, exist_ok=True)

    fail = {"conf_id": conf_id, "conf_dir": conf_dir, "energy": None,
            "success": False, "elapsed": 0.0}

    inp_text = template.format(
        CHARGE=charge, MULT=config.MULT,
        NPROCS=nprocs, MAXCORE=maxcore,
        COORDS=core.atoms_to_xyz_block(atoms),
    )

    # Finished "normally" but ran out of MaxIter without converging: the .out is
    # archived and the OPT resumes from the last geometry (below).
    if orca_out.check_success(out_file) and not orca_out.check_opt_converged(out_file):
        dest = jobio.archive_files(conf_dir, [out_file], "notconverged")
        log.warning(f"[OPT] {conf_id}: the geometry did NOT converge (MaxIter) — "
                    f"output archived at {dest}; resuming the optimization")

    restart_text = None
    if not orca_out.check_success(out_file):
        restart_text = _opt_restart_input(conf_dir, inp_text, len(atoms), log, conf_id)

    inp_file = jobio.prepare_orca_job(conf_dir, "opt.inp", inp_text, log, "OPT",
                                write_text=restart_text)
    if inp_file is None:
        return fail

    t0      = time.time()
    # Per-worker env: built with the task's nprocs, not the global one.
    # Avoids race conditions when changing os.environ from concurrent threads.
    worker_env = runtime.build_omp_env(nprocs, cpu_list=cpu_list)
    success = run_orca(inp_file, out_file, log, env=worker_env, cpu_list=cpu_list)
    elapsed = (time.time() - t0) / 60

    energy: Optional[float] = None
    if success:
        if not orca_out.check_opt_converged(out_file):
            log.warning(f"[OPT] {conf_id}: ORCA finished but the geometry did NOT "
                        f"converge — excluded (will resume on the next run)")
            success = False
        elif orca_out.resolve_opt_xyz(conf_dir) is None:
            log.warning(f"[OPT] {conf_id}: ORCA OK but without optimized geometry")
            success = False
        else:
            energy = orca_out.extract_sp_energy(out_file)

    return {
        "conf_id":  conf_id,
        "conf_dir": conf_dir,
        "energy":   energy,
        "success":  success,
        "elapsed":  elapsed,
    }


def _sp_worker(task: dict) -> dict:
    """
    Worker for a single SP, designed to run in a
    ThreadPoolExecutor thread.  ORCA runs as an external subprocess (releases the GIL),
    so the actual parallelism is effective.

    task must contain:
        conf_id, freq_dir, charge, template, nprocs, maxcore, mol_dir, log
    Optional:
        cpu_list: list[int] of logical CPUs exclusive to this worker.

    Returns:
        dict with conf_id, sp_dir (Path or None), success, elapsed (min)
    """
    conf_id  : str            = task["conf_id"]
    freq_dir : Path           = task["freq_dir"]
    charge   : int            = task["charge"]
    template : str            = task["template"]
    nprocs   : int            = task["nprocs"]
    maxcore  : int            = task["maxcore"]
    mol_dir  : Path           = task["mol_dir"]
    log      : logging.Logger = task["log"]
    cpu_list : Optional[list[int]] = task.get("cpu_list")

    opt_xyz = orca_out.resolve_opt_xyz(freq_dir)
    if opt_xyz is None:
        log.warning(f"[SP] {conf_id}: neither opt_opt.xyz nor opt.xyz found — skipping")
        return {"conf_id": conf_id, "sp_dir": None, "success": False, "elapsed": 0.0}

    sp_dir   = mol_dir / core.SUBDIR_SP / conf_id
    out_file = sp_dir / "sp.out"
    inp_text = template.format(
        CHARGE=charge, MULT=config.MULT,
        NPROCS=nprocs, MAXCORE=maxcore,
    )
    inp_file = jobio.prepare_orca_job(sp_dir, "sp.inp", inp_text, log, "SP", xyz_src=opt_xyz)
    if inp_file is None:
        return {"conf_id": conf_id, "sp_dir": None, "success": False, "elapsed": 0.0}

    t0         = time.time()
    worker_env = runtime.build_omp_env(nprocs, cpu_list=cpu_list)
    success    = run_orca(inp_file, out_file, log, env=worker_env, cpu_list=cpu_list)
    elapsed    = (time.time() - t0) / 60

    return {
        "conf_id": conf_id,
        "sp_dir":  sp_dir if success else None,
        "success": success,
        "elapsed": elapsed,
    }


def _sp_solv_worker(task: dict, kind: str) -> dict:
    """
    Worker for a single gas-phase SP (kind="gas", no solvent) or with
    SMD(water) (kind="smd", instead of the original SP's CPCM(water)),
    designed to run in a ThreadPoolExecutor thread. Same pattern
    as _sp_worker, but:
      - starts from an already successful 04_sp/<conf_id>/ (sp_dir), not from a freq_dir.
      - charge/mult are read from sp_dir/"sp.inp" (not from task["charge"]), to
        guarantee an exact match with the originating CPCM SP.
      - the geometry is copied from sp_dir/"opt_opt.xyz" (the same one used by
        the CPCM SP), not directly from 02_opt/ or 03_numfreq/ — this way the
        SP_GAS/SP_SMD remains 100% traceable to the same SP.

    Writes to 04b_sp_gas/ or 04c_sp_smd/ depending on kind, with sp_{kind}.inp/.out.

    task must contain:
        conf_id, sp_dir, template, nprocs, maxcore, mol_dir, log
    Optional:
        cpu_list: list[int] of logical CPUs exclusive to this worker.

    Returns:
        dict with conf_id, sp_{kind}_dir (Path or None), success, elapsed (min)
    """
    conf_id  : str            = task["conf_id"]
    sp_dir   : Path           = task["sp_dir"]
    template : str            = task["template"]
    nprocs   : int            = task["nprocs"]
    maxcore  : int            = task["maxcore"]
    mol_dir  : Path           = task["mol_dir"]
    log      : logging.Logger = task["log"]
    cpu_list : Optional[list[int]] = task.get("cpu_list")

    tag = f"SP_{kind.upper()}"
    key = f"sp_{kind}_dir"
    fail = {"conf_id": conf_id, key: None, "success": False, "elapsed": 0.0}

    sp_inp = sp_dir / "sp.inp"
    charge_mult = orca_out._parse_charge_mult_from_sp_inp(sp_inp)
    if charge_mult is None:
        log.warning(f"[{tag}] {conf_id}: could not read charge/mult from "
                    f"{sp_inp} — skipping")
        return fail
    charge, mult = charge_mult

    opt_xyz = sp_dir / "opt_opt.xyz"
    if not opt_xyz.exists():
        log.warning(f"[{tag}] {conf_id}: {opt_xyz} not found — skipping")
        return fail

    out_dir  = mol_dir / {"gas": core.SUBDIR_SP_GAS, "smd": core.SUBDIR_SP_SMD}[kind] / conf_id
    out_file = out_dir / f"sp_{kind}.out"
    inp_text = template.format(
        CHARGE=charge, MULT=mult,
        NPROCS=nprocs, MAXCORE=maxcore,
    )
    inp_file = jobio.prepare_orca_job(out_dir, f"sp_{kind}.inp", inp_text, log, tag,
                                xyz_src=opt_xyz)
    if inp_file is None:
        return fail

    t0         = time.time()
    worker_env = runtime.build_omp_env(nprocs, cpu_list=cpu_list)
    success    = run_orca(inp_file, out_file, log, env=worker_env, cpu_list=cpu_list)
    elapsed    = (time.time() - t0) / 60

    return {
        "conf_id":    conf_id,
        key:          out_dir if success else None,
        "success":    success,
        "elapsed":    elapsed,
    }
