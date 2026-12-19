"""maaqc.runtime -- hardware/resource autodetection (CPU topology,
ResourceProfile), nohup/signal handling, and the cross-process CPU lock
used to pin ORCA/CREST/CENSO jobs."""
from __future__ import annotations

import getpass
import json
import logging
import os
import shutil
import signal
import stat
import subprocess
import sys
import tempfile
import threading
from contextlib import contextmanager as _contextmanager
from pathlib import Path
from typing import Optional

from maaqc import config


def check_required_bins(log: logging.Logger) -> None:
    """
    Checks at pipeline startup (before launching CREST) that the required
    binaries exist and are executable, with a clear diagnostic message.
    Avoids discovering a 'censo: command not found' after 70+ min of CREST.
    """
    _install_signal_handlers()
    missing = []
    for bin_name, env_var, bin_path in (
        ("CREST", "MAAQC_CREST", config._resolve_crest_bin()),
        ("CENSO", "MAAQC_CENSO", config._resolve_censo_bin()),
    ):
        resolved = shutil.which(str(bin_path)) or (
            str(bin_path) if bin_path.is_absolute() and bin_path.is_file() else None
        )
        if resolved is None:
            missing.append((bin_name, env_var, bin_path))
        else:
            log.debug(f"[CHECK-BIN] {bin_name} → {resolved}")
    if config.ALLOW_NO_CENSO and any(n == "CENSO" for n, _, _ in missing):
        log.warning("[CHECK-BIN] CENSO missing but --allow-no-censo is active: "
                    "continuing with the unfiltered CREST ensemble.")
        missing = [(n, v, b) for n, v, b in missing if n != "CENSO"]
    if missing:
        for bin_name, env_var, bin_path in missing:
            log.error(
                f"[CHECK-BIN]  ✗  {bin_name} not found ({bin_path}). "
                f"Set {env_var} to its full path, or put it on PATH."
            )
        raise SystemExit(
            "ERROR: missing required executables: "
            + ", ".join(n for n, _, _ in missing)
            + ". Pipeline aborted BEFORE CREST to avoid wasting compute hours."
        )


# Resource defaults (NPROCS, MAXCORE, etc.) are initialized further
# below by ResourceProfile.detect() after reading the real system topology.
# These values are placeholders that main() always overrides.
NPROCS_CREST    = 12   # CREST/CENSO: xTB scales well, prioritize more cores
NPROCS          = 4
NPROCS_NUMFREQ  = 8
NPROCS_TDDFT    = 6
MAXCORE         = 3500
MAXCORE_NUMFREQ = 2800
MAXCORE_TDDFT   = 2000
NPROCS_ADC2     = 4
MAXCORE_ADC2    = 5500
# Batch sizes for normal mode (overridden by ResourceProfile in main())
OPT_BATCH_SIZE  = 3
SP_BATCH_SIZE   = 3
TDDFT_BATCH_SIZE = 2
NUMFREQ_BATCH_SIZE = 1   # recomputed in _setup_run_resources() from cores and RAM

# ── REAL topology of the reference laptop, confirmed with
#    `lscpu -e`. Raised to module level because both assign_cpu_lists()
#    (per-job pinning, used by ORCA) and assign_cpu_pool() (pinning of
#    a single process with its own internal parallelism, used by CENSO)
#    need to start from the same logical-CPU → physical-core table. It is
#    also the table build_omp_env() uses to translate PU→Core when
#    building MAAQC_PE_LIST.
#
#    logical CPU  →  physical CORE   →  type
#    0, 1        →  CORE 0        →  P-core (2 SMT threads, same L2)
#    2, 3        →  CORE 1        →  P-core (2 SMT threads, same L2)
#    4           →  CORE 2        →  E-core
#    5           →  CORE 3        →  E-core
#    6           →  CORE 4        →  E-core
#    7           →  CORE 5        →  E-core
#    8           →  CORE 6        →  E-core
#    9           →  CORE 7        →  E-core
#    10          →  CORE 8        →  E-core
#    11          →  CORE 9        →  E-core
#    12          →  CORE 10       →  LP E-core (max 400 MHz -- avoid)
#    13          →  CORE 11       →  LP E-core (max ~1.3 GHz -- avoid)
P_CORE_BLOCKS   = [[0, 1], [2, 3]]                 # CORE 0, CORE 1 (SMT)
E_CORE_SINGLES  = [4, 5, 6, 7, 8, 9, 10, 11]        # CORE 2-9
LP_CORE_SINGLES = [12, 13]                          # CORE 10-11 (slow)

# ── PU (OS logical CPU) → Core index translation, for PRTE ─────────────
# PRTE interprets the numbers in
# `pe-list=`/`rankfile` as CORE INDEX, never as a hardware PU/thread --
# taskset -c, by contrast, does use the raw PU, which is why only what
# gets sent to MAAQC_PE_LIST needs this translation.
#
# Since the 2 P-cores have 2 PUs each (SMT) and the rest of the cores have
# 1 PU each, the table is not a constant offset. IMPORTANT: this
# translation does NOT deduplicate -- if cpu_list carries both SMT threads of the
# same P-core (e.g. [0, 1]), both must translate to the SAME Core index, so
# that `--bind-to hwthread` + `:ORDERED` gives each rank a different SMT
# thread within the same core. Deduplicating here would break that assignment.
CORE_TO_PUS: dict[int, list[int]] = {
    0: [0, 1], 1: [2, 3],                        # P-cores, SMT
    2: [4], 3: [5], 4: [6], 5: [7],
    6: [8], 7: [9], 8: [10], 9: [11],            # E-cores
    10: [12], 11: [13],                          # LP E-cores
}


def _detect_cpu_topology() -> Optional[tuple[list[list[int]], list[int], list[int],
                                              dict[int, list[int]]]]:
    """
    Reads the real topology from /sys (only the sched_getaffinity PUs):

      · cores with ≥2 SMT threads on a hybrid CPU  → P_CORE_BLOCKS
      · single-thread cores that share the main L3 → E_CORE_SINGLES
      · single-thread cores outside that L3 (LP E-cores) → LP_CORE_SINGLES

    On a homogeneous CPU with SMT, one PU per physical core is used as a
    "single" (the SMT siblings are left out), so that jobs with ≥3
    ranks still get real physical cores. The Core index for
    PRTE is the cores' order by their first PU (hwloc order).
    Returns None if /sys is not readable (the fixed table is used instead).
    """
    base = Path("/sys/devices/system/cpu")
    try:
        pus = sorted(os.sched_getaffinity(0))
        groups: dict[tuple[int, ...], None] = {}
        l3_of: dict[int, str] = {}
        for pu in pus:
            sib = (base / f"cpu{pu}" / "topology" / "thread_siblings_list").read_text(encoding="utf-8").strip()
            groups[tuple(sorted(_parse_cpu_list(sib) & set(pus)))] = None
            l3 = ""
            for idx in (base / f"cpu{pu}" / "cache").glob("index*"):
                if (idx / "level").read_text(encoding="utf-8").strip() == "3":
                    l3 = (idx / "shared_cpu_list").read_text(encoding="utf-8").strip()
            l3_of[pu] = l3
    except (OSError, ValueError, AttributeError):
        return None
    cores = sorted(groups, key=lambda g: g[0])
    if not cores:
        return None
    from collections import Counter
    main_l3 = Counter(v for v in l3_of.values() if v).most_common(1)
    main_l3 = main_l3[0][0] if main_l3 else ""
    hybrid = any(len(g) >= 2 for g in cores) and any(len(g) == 1 for g in cores)

    p_blocks, e_singles, lp_singles = [], [], []
    for g in cores:
        if len(g) >= 2:
            if hybrid:
                p_blocks.append(list(g))
            else:
                e_singles.append(g[0])
        elif main_l3 and l3_of.get(g[0]) != main_l3:
            lp_singles.append(g[0])
        else:
            e_singles.append(g[0])
    core_to_pus = {i: list(g) for i, g in enumerate(cores)}
    return p_blocks, e_singles, lp_singles, core_to_pus


def _parse_cpu_list(text: str) -> set[int]:
    """'0-3,8,10-11' → {0,1,2,3,8,10,11}"""
    out: set[int] = set()
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            lo, hi = part.split("-")
            out.update(range(int(lo), int(hi) + 1))
        else:
            out.add(int(part))
    return out


def _pinning_available() -> bool:
    """Whether `taskset -c` pinning can be used at all: Linux,
    `os.sched_getaffinity`, and the `taskset` binary in PATH.
    False on macOS/Windows, or on a Linux host without util-linux's
    taskset -- in which case the two `taskset` call sites below
    (run_orca, _run_censo_locked) skip the prefix instead of crashing
    with FileNotFoundError, and the fixed topology table of the
    reference laptop (below) is never used for a host it doesn't
    describe.
    """
    return (sys.platform.startswith("linux")
            and hasattr(os, "sched_getaffinity")
            and shutil.which("taskset") is not None)


PINNING_AVAILABLE = _pinning_available()

# The table above is the fallback; if /sys is readable the real topology
# is used instead, so the script does not raise KeyError in PU_TO_CORE on another machine.
if PINNING_AVAILABLE:
    _topo = _detect_cpu_topology()
    if _topo is not None:
        P_CORE_BLOCKS, E_CORE_SINGLES, LP_CORE_SINGLES, CORE_TO_PUS = _topo
        CPU_TOPOLOGY_SOURCE = "sysfs"
    else:
        CPU_TOPOLOGY_SOURCE = "fixed table (reference laptop)"
    del _topo
else:
    # No taskset pinning possible: a homogeneous topology of
    # os.cpu_count() PUs, no P/E/LP-core distinction -- nothing gets
    # pinned with taskset anyway, so the distinction would go unused.
    _n = os.cpu_count() or 4
    P_CORE_BLOCKS, E_CORE_SINGLES, LP_CORE_SINGLES = [], list(range(_n)), []
    CORE_TO_PUS = {i: [i] for i in range(_n)}
    CPU_TOPOLOGY_SOURCE = "homogeneous (no taskset)"
    del _n

PU_TO_CORE: dict[int, int] = {
    pu: core for core, pus in CORE_TO_PUS.items() for pu in pus
}


def usable_pus() -> list[int]:
    """PUs the pipeline actually distributes (P + E; LP E-cores don't count)."""
    return sorted({pu for b in P_CORE_BLOCKS for pu in b} | set(E_CORE_SINGLES))

# The OMP environment is built on demand in build_omp_env() so it always
# reflects the current value of NPROCS (never stale if the
# user passes --nprocs from the CLI). In short:
#   - taskset -c (applied by the caller) always receives raw PUs.
#   - MAAQC_PE_LIST (read by the mpirun wrapper) needs CORE
#     indices, not PU, so it is translated via PU_TO_CORE.
#   - set_pe_list=False (used by the CENSO path) omits
#     MAAQC_PE_LIST so as not to force the same fixed list onto N parallel
#     sub-jobs that CENSO launches with the same inherited ENVIRON.
#   - MAAQC_CENSO_SLOTS is no longer emitted; it is only cleared if inherited.
def build_omp_env(nprocs: int, cpu_list: Optional[list[int]] = None,
                   set_pe_list: bool = True) -> dict:
    env = {
        **os.environ,
        "OMP_NUM_THREADS": str(nprocs),
        "MKL_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
    }
    # Clean up the old namespace variables if they were inherited from the
    # parent process's environment -- PRTE silently ignores them, but
    # leaving them around is noise and could confuse whoever reads the
    # environment of an ORCA process with `/proc/<pid>/environ` in the future.
    for stale_var in (
        "OMPI_MCA_hwloc_base_binding_policy",
        "OMPI_MCA_rmaps_base_mapping_policy",
        "OMPI_MCA_hwloc_base_use_hwthreads_as_cpus",
    ):
        env.pop(stale_var, None)

    if cpu_list and set_pe_list:
        # `cpu_list` are OS logical PUs/CPUs -- the SAME list used
        # for `taskset -c` in run_orca()/_run_censo_locked(). But PRTE
        # expects CORE indices in pe-list, not PUs (see PU_TO_CORE next to P_CORE_BLOCKS), so it must be translated
        # before setting the env var. Without deduplicating: if two PUs from
        # cpu_list land on the same physical core (SMT threads of a P-core),
        # that core's index must be repeated once per PU/rank so that
        # PRTE gives each rank a different SMT thread within the
        # same core (--bind-to hwthread + :ORDERED in the wrapper).
        pe_list = [PU_TO_CORE[pu] for pu in cpu_list]
        env["MAAQC_PE_LIST"] = ",".join(str(c) for c in pe_list)
    elif cpu_list and not set_pe_list:
        # cpu_list is used only for taskset (applied by the caller, see
        # _run_censo_locked), NOT for MAAQC_PE_LIST.
        # If the parent process inherited a MAAQC_PE_LIST from a previous
        # invocation (it shouldn't, but just in case), clear it so that
        # the mpirun wrapper doesn't use it by accident.
        env.pop("MAAQC_PE_LIST", None)

    env.pop("MAAQC_CENSO_SLOTS", None)

    return env

STEPS = ["crest", "opt", "numfreq", "sp", "tddft", "adc2"]


# ─────────────────────────────────────────────
#  NOHUP -- HUP-immune launch
# ─────────────────────────────────────────────

# Controls whether every compute subprocess (CREST, CENSO, ORCA)
# is launched with `nohup`. When active, the child process ignores
# SIGHUP and survives the terminal closing or an SSH disconnect.
#
# Default value: True (recommended behavior for long calculations).
#
# How to change it without touching the code:
#   -- In the future it will be read from environment.yml or pipeline_config.local.yml.
#     For now, the only way to disable it is to set USE_NOHUP = False
#     here, or override the variable before importing the module.
#
# Implementation:
#   _apply_nohup(cmd) prepends ["nohup"] to the command if USE_NOHUP is True.
#   For subprocess.Popen (ORCA) it is combined with start_new_session=True to
#   ensure the child process ends up in its own process group and does not
#   receive SIGHUP from the parent terminal.
USE_NOHUP: bool = True


def _apply_nohup(cmd: list[str]) -> list[str]:
    """
    Prepends 'nohup' to the command if USE_NOHUP is active.

    Example:
        ["orca", "calc.inp"]  →  ["nohup", "orca", "calc.inp"]

    Does not modify the command if USE_NOHUP is False, which allows
    recovering the previous behavior without touching the subprocess
    calls in the rest of the script.
    """
    if USE_NOHUP:
        return ["nohup"] + cmd
    return cmd


# ─────────────────────────────────────────────
#  SIGNAL HANDLING / CTRL-C
# ─────────────────────────────────────────────

_active_procs: list[subprocess.Popen] = []   # active ORCA processes
# Reentrant: _sigint_handler takes it in the main thread, which may already hold it.
_procs_lock   = threading.RLock()
_shutting_down = threading.Event()           # set on Ctrl-C/SIGTERM: launch nothing more

# Counter of PARTIAL failures (the ones that today get swallowed
# with a log and continue) so main() can exit with a non-zero code without
# having to change the signature of _main_run/_main_collect/_run_batched. Reset
# in main() before dispatching each subcommand and checked afterward. Counts
# ONLY failures of the orchestrator itself (a queued molecule or
# `collect` entry that is unreadable, an ORCA batch aborted for lack of CPUs, a
# worker with an uncaught exception) -- NEVER a conformer/state that simply did not
# converge (that is a normal result, not a tool failure).
_PARTIAL_FAILURES = 0

def _signal_process_group(p: subprocess.Popen, sig: int) -> None:
    """Sends `sig` to p's ENTIRE process group, not just its leader PID.

    ORCA processes are launched with start_new_session=True, which makes
    them leaders of their own group (pgid == pid). When the actual
    command is mpirun (parallel ORCA), mpirun launches its workers as its
    own children within that same group. p.terminate()/p.kill() only
    signal mpirun's PID: if mpirun does not manage to forward the signal
    to its workers before dying (e.g. because it gets a SIGKILL after
    3s), those workers are left orphaned and still alive consuming CPU --
    exactly the symptom of "Ctrl-C stops the pipeline but the processes
    stay alive". os.killpg() avoids this by signaling the whole group.
    """
    try:
        pgid = os.getpgid(p.pid)
        if pgid == os.getpgrp():
            # Without start_new_session the child shares OUR group: killpg
            # would also kill maaqc.py. Fall back to the direct PID.
            raise OSError("same process group as the parent")
        os.killpg(pgid, sig)
    except (ProcessLookupError, PermissionError, OSError):
        # The process no longer exists, or the pgid could not be resolved (e.g. if
        # USE_NOHUP/start_new_session is ever set to False) -- fall back to the
        # previous behavior of signaling only the direct PID.
        try:
            if sig == signal.SIGKILL:
                p.kill()
            else:
                p.terminate()
        except OSError:
            pass


def _terminate_group(p: subprocess.Popen, grace: float = 10.0) -> None:
    """SIGTERM to p's process group; SIGKILL if it does not die within `grace` s."""
    _signal_process_group(p, signal.SIGTERM)
    try:
        p.wait(timeout=grace)
    except subprocess.TimeoutExpired:
        _signal_process_group(p, signal.SIGKILL)
        try:
            p.wait(timeout=30)
        except subprocess.TimeoutExpired:
            pass


def _register_proc(p: subprocess.Popen) -> None:
    """Adds p to _active_procs; kills it if Ctrl-C arrived while it was starting
    (too late for _kill_active_procs to have seen it)."""
    with _procs_lock:
        _active_procs.append(p)
    if _shutting_down.is_set():
        _terminate_group(p)


def _kill_active_procs() -> None:
    """Kills every ORCA/taskset subprocess registered in _active_procs,
    including any child workers they launched (e.g. mpirun), via
    signals to the whole process group."""
    with _procs_lock:
        procs = list(_active_procs)
    for p in procs:
        _signal_process_group(p, signal.SIGTERM)
    # Brief wait, then SIGKILL if still alive
    for p in procs:
        try:
            p.wait(timeout=3)
        except subprocess.TimeoutExpired:
            _signal_process_group(p, signal.SIGKILL)

def _sigint_handler(signum, frame) -> None:  # noqa: ANN001
    print("\n[pipeline] Ctrl-C received -- terminating active ORCA processes...",
          file=sys.stderr)
    _shutting_down.set()
    _kill_active_procs()
    sys.exit(130)   # standard exit code for Ctrl-C (128 + SIGINT)


# Installing this at module level would replace the
# importing process's own SIGINT/SIGTERM handler as a side effect of a
# plain `import maaqc` (pytest, a notebook, an external script that only
# reads a .out). Installed lazily instead, from check_required_bins() --
# the one call every subprocess-launching path makes before it can spawn
# ORCA/CREST/CENSO (both `run`'s _run_one() and the external
# resume_censo_refine.py pattern call it first), so Ctrl-C still reaches
# every process group that could otherwise be orphaned.
_SIGNAL_HANDLERS_INSTALLED = False


def _install_signal_handlers() -> None:
    global _SIGNAL_HANDLERS_INSTALLED
    if _SIGNAL_HANDLERS_INSTALLED:
        return
    if threading.current_thread() is not threading.main_thread():
        return   # signal.signal() only works from the main thread
    try:
        signal.signal(signal.SIGINT,  _sigint_handler)
        signal.signal(signal.SIGTERM, _sigint_handler)
    except ValueError:
        return
    _SIGNAL_HANDLERS_INSTALLED = True

# ─────────────────────────────────────────────
#  RESOURCE AUTODETECTION
# ─────────────────────────────────────────────

class ResourceProfile:
    """
    Detects the real system topology and computes the optimal
    resource parameters for each stage of the ORCA pipeline.

    Distribution rules by calculation type
    ──────────────────────────────────────────
    CREST → xTB has no MPI bottleneck like ORCA.
            The --T N flag spreads independent iMTD-GC explorations across
            cores in a near-perfectly linear way until memory BW is
            saturated (~12 cores on the reference laptop).
            MAX_CREST_NPROCS (default 12) is used to prioritize throughput.

    OPT  → 3 conformers in parallel × 4 cores/job = 12 total cores.
            Parallelism across conformers is perfect (no communication
            between jobs); each job's internal MPI still has its own
            bottleneck, but at 4 cores efficiency stays high.
            OPT_BATCH_SIZE = 3, MAX_OPT_NPROCS_PER_JOB = 4.

    NUMFREQ → ideal parallelism: each displacement is an independent SCF.
              Uses up to MAX_NUMFREQ_NPROCS in a single sequential job.
              No MPI communication between displacements → linear scaling.

    SP   → same scheme as OPT: 3 × 4 cores = 12 total cores.
           SP_BATCH_SIZE = 3, MAX_SP_NPROCS = 4.

    TDDFT → 2 conformers in parallel × 6 cores/job = 12 total cores.
            With NRoots 15 the RAM consumption per job is higher than SP,
            which is why 2 jobs are used instead of 3.
            RAM_PENALTY_TDDFT is applied to the computed maxcore.
            TDDFT_BATCH_SIZE = 2, TDDFT_NPROCS_PER_JOB = 6.

    ADC2  → very memory-expensive (4-index integral transformation).
            Explicitly limited to NPROCS_ADC2_MAX cores, with generous
            RAM allocated per core.

    maxcore (MB/core) is computed as:
        floor(RAM_usable_MB / total_active_cores / SAFETY)
    where RAM_usable_MB = RAM_total × 0.85 (margin for the OS and buffers).

    Parameters tunable at the top of the class:
        SAFETY_FACTOR          — fraction of RAM reserved for the OS
        MAX_CREST_NPROCS       — core limit for CREST/CENSO (xTB)
        MAX_NUMFREQ_NPROCS     — core limit for NUMFREQ
        MAX_OPT_NPROCS_PER_JOB — cores/job in OPT
        OPT_BATCH_SIZE         — parallel jobs in OPT
        MAX_SP_NPROCS          — cores/job in SP
        SP_BATCH_SIZE          — parallel jobs in SP normal mode
        TDDFT_NPROCS_PER_JOB   — cores/job in TDDFT
        TDDFT_BATCH_SIZE       — parallel jobs in TDDFT
        RAM_PENALTY_TDDFT      — extra maxcore divisor for TDDFT
        NPROCS_ADC2_MAX        — maximum cores for ADC2
        MAXCORE_ADC2_MIN       — minimum MB/core for ADC2
    """

    # ── Policy parameters (adjust here if the hardware changes) ──────
    SAFETY_FACTOR          = 0.85   # fraction of RAM ORCA may use
    MAX_CREST_NPROCS       = 12    # CREST/xTB parallelizes well (--T N): prioritize up to 12 cores
    MAX_NUMFREQ_NPROCS     = 12    # NUMFREQ: linear scaling until memory BW saturates (~12 cores)
    MAX_OPT_NPROCS_PER_JOB = 4     # OPT: 3 jobs × 4 cores = 12 cores in parallel
    OPT_BATCH_SIZE         = 3     # OPT normal mode: always 3 conformers in parallel
    MAX_SP_NPROCS          = 4     # SP: 3 jobs × 4 cores = 12 cores in parallel
    SP_BATCH_SIZE          = 3     # SP normal mode: always 3 conformers in parallel
    TDDFT_NPROCS_PER_JOB   = 6     # TDDFT: 2 jobs × 6 cores = 12 cores in parallel
    TDDFT_BATCH_SIZE       = 2     # TDDFT: 2 conformers in parallel
    RAM_PENALTY_TDDFT      = 1.4   # TDDFT uses ~40% more RAM than SP due to NRoots
    NPROCS_ADC2_MAX        = 4     # ADC2: more cores doesn't help, just wastes RAM
    MAXCORE_ADC2_MIN       = 5000  # minimum MB/core for ADC2 (4-index transformation)

    def __init__(
        self,
        total_cores : int,
        ram_mb      : int,
        batch_size  : int = 1,
    ) -> None:
        """
        Args:
            total_cores  : available logical CPUs (from os.cpu_count() or --cores).
            ram_mb       : total RAM in MB (from psutil or estimated).
            batch_size   : simultaneous jobs per batch (default 1).
        """
        self.total_cores = total_cores
        self.ram_mb      = ram_mb
        self.batch_size  = batch_size
        self._compute()

    # ── Public interface ────────────────────────────────────────────────

    @classmethod
    def detect(cls, batch_size: int = 1) -> "ResourceProfile":
        """
        Builds a ResourceProfile by reading the real system topology.

        Uses psutil for RAM (more reliable than /proc/meminfo on some
        kernels). If psutil is not available, estimates 28 GB (a
        conservative value for a laptop with 32 GB).
        """
        # Not os.cpu_count(): it also counts the LP E-cores that
        # assign_cpu_lists() avoids, which are never assigned.
        total_cores = len(usable_pus()) or os.cpu_count() or 4

        try:
            import psutil
            ram_mb = psutil.virtual_memory().total // (1024 * 1024)
        except ImportError:
            # Fallback: read /proc/meminfo directly
            try:
                with open("/proc/meminfo", encoding="utf-8") as f:
                    for line in f:
                        if line.startswith("MemTotal"):
                            ram_mb = int(line.split()[1]) // 1024
                            break
                    else:
                        ram_mb = 28_000
            except OSError:
                ram_mb = 28_000

        return cls(total_cores=total_cores, ram_mb=ram_mb, batch_size=batch_size)

    @classmethod
    def detect_with_batch(cls, total_cores: int, batch_size: int, ram_mb: int = 0) -> "ResourceProfile":
        """
        Variant that takes an explicit total_cores (from --cores)
        and batch_size (from --parallel); recomputes the resource profile.
        """
        if ram_mb <= 0:
            try:
                import psutil
                ram_mb = psutil.virtual_memory().total // (1024 * 1024)
            except (ImportError, Exception):
                try:
                    with open("/proc/meminfo", encoding="utf-8") as f:
                        for line in f:
                            if line.startswith("MemTotal"):
                                ram_mb = int(line.split()[1]) // 1024
                                break
                        else:
                            ram_mb = 28_000
                except OSError:
                    ram_mb = 28_000

        return cls(total_cores=total_cores, ram_mb=ram_mb, batch_size=batch_size)

    def summary(self) -> str:
        """Returns a human-readable text block for the startup log."""
        ram_opt    = self.nprocs_opt    * self.maxcore_opt    / 1024
        ram_nf     = self.nprocs_numfreq * self.maxcore_numfreq / 1024
        ram_sp     = self.nprocs_sp     * self.maxcore_sp     / 1024
        ram_tddft  = self.nprocs_tddft  * self.maxcore_tddft  / 1024
        ram_adc2   = self.nprocs_adc2   * self.maxcore_adc2   / 1024
        ram_total  = self.ram_mb / 1024
        ram_usable = ram_total * self.SAFETY_FACTOR

        opt_batch  = self.batch_size if self.batch_size > 1 else self.OPT_BATCH_SIZE
        sp_batch   = self.batch_size if self.batch_size > 1 else self.SP_BATCH_SIZE

        return (
            f"  System          : {self.total_cores} logical CPUs  "
            f"RAM {ram_total:.0f} GB total / {ram_usable:.0f} GB usable\n"
            f"  CREST/CENSO     : {self.nprocs_crest} cores  (xTB --T, linear scaling)\n"
            f"  OPT             : {opt_batch} jobs × {self.nprocs_opt} cores / {self.maxcore_opt} MB  "
            f"→ {ram_opt:.1f} GB/job\n"
            f"  SP              : {sp_batch} jobs × {self.nprocs_sp} cores / {self.maxcore_sp} MB  "
            f"→ {ram_sp:.1f} GB/job\n"
            f"  TDDFT           : {self.TDDFT_BATCH_SIZE} jobs × {self.nprocs_tddft} cores / {self.maxcore_tddft} MB  "
            f"→ {ram_tddft:.1f} GB/job  (×{self.RAM_PENALTY_TDDFT} RAM penalty, NRoots 15)\n"
            f"  NumFreq         : 1 job × {self.nprocs_numfreq} cores / {self.maxcore_numfreq} MB  "
            f"→ {ram_nf:.1f} GB  (linear scaling)\n"
            f"  ADC2            : 1 job × {self.nprocs_adc2} cores / {self.maxcore_adc2} MB  "
            f"→ {ram_adc2:.1f} GB"
        )

    # ── Internal computation ──────────────────────────────────────────────────

    def _compute(self) -> None:
        """Computes all resource parameters according to the policy rules."""
        c   = self.total_cores
        p   = self.batch_size
        ram = int(self.ram_mb * self.SAFETY_FACTOR)

        # ── CREST / CENSO ─────────────────────────────────────────────────
        # xTB parallelizes well (--T N): each core runs an independent
        # iMTD-GC exploration → near-linear scaling until memory BW saturates.
        # MAX_CREST_NPROCS is used to prioritize throughput without wasting cores
        # that would benefit ORCA (which scales worse).
        self.nprocs_crest = min(c, self.MAX_CREST_NPROCS)

        # ── OPT ──────────────────────────────────────────────────────────
        # Always OPT_BATCH_SIZE jobs × MAX_OPT_NPROCS_PER_JOB cores.
        effective_opt_batch = p if p > 1 else self.OPT_BATCH_SIZE
        if p <= 1:
            self.nprocs_opt = min(max(1, c // max(self.OPT_BATCH_SIZE, 1)),
                                  self.MAX_OPT_NPROCS_PER_JOB)
        else:
            self.nprocs_opt = min(max(1, c // p), self.MAX_OPT_NPROCS_PER_JOB)

        active_opt_cores = self.nprocs_opt * effective_opt_batch
        self.maxcore_opt = max(500, ram // max(active_opt_cores, 1))

        # ── NUMFREQ ──────────────────────────────────────────────────────
        # Always 1 job; linear scaling until MAX_NUMFREQ_NPROCS (memory BW saturation).
        self.nprocs_numfreq  = min(c, self.MAX_NUMFREQ_NPROCS)
        self.maxcore_numfreq = max(500, ram // max(self.nprocs_numfreq, 1))

        # ── SP ───────────────────────────────────────────────────────────
        # Always SP_BATCH_SIZE jobs × MAX_SP_NPROCS cores.
        if p <= 1:
            self.nprocs_sp = min(max(1, c // max(self.SP_BATCH_SIZE, 1)),
                                 self.MAX_SP_NPROCS)
        else:
            self.nprocs_sp = min(max(1, c // p), self.MAX_SP_NPROCS)

        effective_sp_batch = p if p > 1 else self.SP_BATCH_SIZE
        active_sp_cores = self.nprocs_sp * effective_sp_batch
        self.maxcore_sp = max(500, ram // max(active_sp_cores, 1))

        # ── TDDFT ────────────────────────────────────────────────────────
        # Always TDDFT_BATCH_SIZE jobs × TDDFT_NPROCS_PER_JOB cores.
        # maxcore reduced by RAM_PENALTY_TDDFT to accommodate excitation
        # vectors (NRoots 15).
        self.nprocs_tddft  = min(max(1, c // max(self.TDDFT_BATCH_SIZE, 1)),
                                 self.TDDFT_NPROCS_PER_JOB)
        active_tddft_cores = self.nprocs_tddft * self.TDDFT_BATCH_SIZE
        raw_maxcore_tddft  = max(500, ram // max(active_tddft_cores, 1))
        self.maxcore_tddft = max(500, int(raw_maxcore_tddft / self.RAM_PENALTY_TDDFT))

        # ── ADC2 ─────────────────────────────────────────────────────────
        # Memory-expensive; limited to NPROCS_ADC2_MAX, prioritizing RAM/core.
        self.nprocs_adc2  = min(c, self.NPROCS_ADC2_MAX)
        self.maxcore_adc2 = max(
            self.MAXCORE_ADC2_MIN,
            ram // max(self.nprocs_adc2, 1),
        )


# ── CPU coordination ACROSS PROCESSES ──────────────────────
#
# assign_cpu_lists()/assign_cpu_pool() distribute cores correctly WITHIN
# a single process (all workers of a ThreadPoolExecutor share the
# same computation), but each `python3 pipeline.py` invocation is an
# independent process that ALWAYS starts its computation from the same static
# pool (E_CORE_SINGLES = [4,5,6,7,8,9,10,11], starting from the front).
#
# Without coordination, two processes started in parallel claim the same
# PUs and leave others unused.
#
# Solution: lock file with per-PID reservations, protected by flock for atomic
# access. Each process, before computing its own assignment, reads which
# PUs are reserved by OTHER live PIDs (pruning dead ones) and excludes
# them from the pool; after computing, it registers its own reservation.
# Fail-open: if the lock file can't be read/written for any reason, the
# pipeline keeps working as before (risking a collision, but not aborting).
#
# The file lives in a directory scoped to the current user, mode 0o700,
# under the OS temp dir: a fixed, world-writable path would be shared by
# every user of the machine, and a symlink planted there could make
# json.dump() truncate an arbitrary file.
CPU_LOCK_FILE: Optional[Path] = None  # resolved lazily, see _resolve_cpu_lock_file()


def _resolve_cpu_lock_file() -> Path:
    """Default per-user CPU lock file path, resolved on first use (not at
    import time): creates its parent directory (mode
    0o700) if missing. CPU_LOCK_FILE stays the override point for tests
    and callers that want a different path -- set it directly.
    """
    if CPU_LOCK_FILE is not None:
        return CPU_LOCK_FILE
    try:
        user = getpass.getuser()
    except Exception:
        user = f"uid{os.getuid()}" if hasattr(os, "getuid") else "unknown"
    lock_dir = Path(tempfile.gettempdir()) / f"maaqc-{user}"
    lock_dir.mkdir(mode=0o700, parents=True, exist_ok=True)
    # The temp dir is shared: refuse a dir someone else created (or a symlink).
    if hasattr(os, "getuid"):
        st = os.lstat(lock_dir)
        if stat.S_ISLNK(st.st_mode) or st.st_uid != os.getuid():
            raise PermissionError(f"{lock_dir} is not a directory owned by this user")
    return lock_dir / "cpu_lock.json"


@_contextmanager
def _cpu_lock_txn():
    """
    Transaction over CPU_LOCK_FILE under a SINGLE exclusive flock: yields the
    {pid: [cpus]} dict already pruned of dead PIDs and rewrites it on exit.

    Previously, reading other reservations → computing the assignment → registering
    its own were three separate flocks: two instances starting at the same time could
    read the same state and reserve the SAME PUs. Fail-open: if the file
    cannot be used, yields an empty dict and persists nothing.

    `fcntl` doesn't exist on Windows. It's imported here, lazily,
    instead of at module level, so the rest of maaqc.py (including
    collect/pka/calibrate/cubes, which never need this lock) still
    imports fine there; the lock itself becomes a no-op (fail-open, same
    as the existing OSError path) on any platform without it. `run`
    isn't supported on Windows at all (see the OS guard in _main_run), so
    this never actually runs there outside of direct, defensive calls.
    """
    try:
        import fcntl
    except ImportError:
        yield {}
        return
    try:
        lock_file = _resolve_cpu_lock_file()
        fd = os.open(lock_file,
                     os.O_RDWR | os.O_CREAT | getattr(os, "O_NOFOLLOW", 0),
                     0o600)
    except OSError:
        yield {}
        return
    with os.fdopen(fd, "r+") as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        try:
            try:
                raw  = f.read().strip()
                data = json.loads(raw) if raw else {}
                if not isinstance(data, dict):
                    data = {}
            except ValueError:
                data = {}
            alive: dict[str, list[int]] = {}
            for pid_str, cpus in data.items():
                try:
                    os.kill(int(pid_str), 0)
                except ProcessLookupError:
                    continue            # dead PID -- pruned
                except PermissionError:
                    pass                # alive, from another user
                except (OSError, ValueError):
                    continue
                alive[pid_str] = list(cpus)
            yield alive
            f.seek(0)
            json.dump(alive, f)
            f.truncate()
        finally:
            fcntl.flock(f, fcntl.LOCK_UN)


def _cpu_lock_busy_cpus() -> set[int]:
    """CPUs reserved RIGHT NOW by OTHER live processes (never its own)."""
    my_pid = str(os.getpid())
    with _cpu_lock_txn() as data:
        return {c for pid, cpus in data.items() if pid != my_pid for c in cpus}


def _cpu_lock_release() -> None:
    """Releases the current process's CPU reservation (call when each batch ends)."""
    try:
        if not _resolve_cpu_lock_file().exists():
            return
    except OSError:
        return
    with _cpu_lock_txn() as data:
        data.pop(str(os.getpid()), None)


def _acquire_cpu_lists(want: int, nprocs_per_job: int,
                        log: logging.Logger, tag: str) -> list[list[int]]:
    """
    Wrapper around assign_cpu_lists() that coordinates with OTHER
    maaqc.py instances via CPU_LOCK_FILE: excludes the PUs another live process
    already has reserved, computes the assignment over the rest, and registers its
    own reservation -- all within the SAME locked transaction.

    The caller is responsible for calling _cpu_lock_release() when the batch
    ends (success, failure, or Ctrl-C) to free the PUs for other processes.
    """
    my_pid = str(os.getpid())
    with _cpu_lock_txn() as data:
        busy_others = {c for pid, cpus in data.items() if pid != my_pid for c in cpus}
        cpu_lists = assign_cpu_lists(want, nprocs_per_job, exclude=busy_others)
        if cpu_lists:
            data[my_pid] = sorted({c for cl in cpu_lists for c in cl})
    if busy_others:
        log.info(f"[{tag}] excluding PUs reserved by other "
                 f"maaqc.py instance(s): {sorted(busy_others)}")
    return cpu_lists


def _acquire_cpu_pool(n_cores: int, log: logging.Logger, tag: str) -> list[int]:
    """
    Wrapper around assign_cpu_pool() -- analogous to _acquire_cpu_lists() but for
    the "flat" pool used by CENSO (a single long-running process, not
    a batch of workers). Same atomic transaction as _acquire_cpu_lists().

    The caller is responsible for calling _cpu_lock_release() when CENSO
    ends (success, timeout, error, or Ctrl-C) to free the PUs.
    """
    my_pid = str(os.getpid())
    with _cpu_lock_txn() as data:
        busy_others = {c for pid, cpus in data.items() if pid != my_pid for c in cpus}
        cpu_pool = assign_cpu_pool(n_cores, exclude=busy_others)
        if cpu_pool:
            data[my_pid] = sorted(set(cpu_pool))
    if busy_others:
        log.info(f"[{tag}] excluding PUs reserved by other "
                 f"maaqc.py instance(s): {sorted(busy_others)}")
    return cpu_pool


def assign_cpu_lists(batch_size: int, nprocs_per_job: int,
                      exclude: Optional[set[int]] = None) -> list[list[int]]:
    """
    Computes explicit logical-CPU lists (not necessarily
    contiguous) for each worker of a batch, based on the REAL
    topology of the reference laptop, confirmed with `lscpu -e`:

        logical CPU  →  physical CORE   →  type
        0, 1        →  CORE 0        →  P-core (2 SMT threads, same L2)
        2, 3        →  CORE 1        →  P-core (2 SMT threads, same L2)
        4           →  CORE 2        →  E-core
        5           →  CORE 3        →  E-core
        6           →  CORE 4        →  E-core
        7           →  CORE 5        →  E-core
        8           →  CORE 6        →  E-core
        9           →  CORE 7        →  E-core
        10          →  CORE 8        →  E-core
        11          →  CORE 9        →  E-core
        12          →  CORE 10       →  LP E-core (max 400 MHz -- avoid)
        13          →  CORE 11       →  LP E-core (max ~1.3 GHz -- avoid)

    Why naive arithmetic (i*n, (i+1)*n-1) or contiguous lo-hi ranges
    cannot be used: pairs (0,1) and (2,3) are SMT threads of the SAME physical
    core, not two distinct cores. Confining 2 MPI ranks there is not
    problematic by itself, but assuming "contiguous range == independent
    physical cores" on a hybrid CPU made hwloc (used
    internally by the mpirun that ORCA launches for LEANSCF) read an
    L1d/L2 cluster topology inconsistent with the cpuset inherited from
    taskset, producing "intersection without inclusion" and aborting the
    calculation right as Fock formation started (seen in conf_008).

    Strategy: each worker receives an explicit set of logical CPUs
    that correspond to real physical units -- either 1 whole P-core (its 2
    SMT threads together, never split between two different workers) or
    individual E-cores. LP E-cores are used only as a last resort
    because they run at much lower clocks and unbalance the batch
    (every worker in a batch waits for the slowest one).

    nprocs_per_job determines how many logical CPUs each worker receives:
      - == 2: preferably 2 individual E-cores (physically
        independent); P-core blocks (2 SMT threads of ONE physical
        core) are used only as a last resort -- see below.
      - == 1: 1 E-core (preferred) or, if not enough, 1 SMT thread of a P-core.
      - any other value (e.g. 6 for NumFreq): sequential distribution over the
        whole pool in the same priority order.

    Returns a list of CPU lists, one per worker, in the same
    order as `batch`. If there are not enough physical CPUs to satisfy
    batch_size workers, the returned list is shorter than batch_size
    (the caller must handle this, or rely on _check_cpu_budget to warn
    before reaching this point).

    `exclude`, if given, is a set of PUs NOT to use -- normally
    the PUs that another pipeline.py instance already has reserved RIGHT
    NOW (see _acquire_cpu_lists() / CPU_LOCK_FILE). A P_CORE_BLOCK is
    discarded entirely if either of its 2 PUs is excluded (it makes no
    sense to split an SMT block between two different processes).
    """
    excl        = exclude or set()
    p_blocks    = [b for b in P_CORE_BLOCKS if not (set(b) & excl)]
    e_singles   = [c for c in E_CORE_SINGLES if c not in excl]
    lp_singles  = [c for c in LP_CORE_SINGLES if c not in excl]

    lists: list[list[int]] = []

    if nprocs_per_job == 2:
        # This affects ANY stage with nprocs_per_job==2.
        #
        # The obvious choice would be to give each 2-rank job (mpirun -np 2) a
        # whole P-core (its 2 SMT threads), assuming that
        # --map-by pe-list=<core>,<core>:ORDERED:hwtcpus --bind-to hwthread
        # (injected by the mpirun wrapper via MAAQC_PE_LIST) gives
        # each rank a different SMT thread of the SAME Core index.
        #
        # In practice, PRTE round-robin-maps by CORE by default: with
        # pe-list="0,0" (2 entries repeating the same Core index),
        # PRTE sees a single Core object available for 2 ranks and aborts with
        # "prte-rmaps-rr:not-enough-cpus" at Startup -- the current wrapper does not
        # force --map-by to hwthread granularity, only --bind-to hwthread
        # (which only controls binding AFTER mapping, not the mapping
        # unit). Confirmed with conf_001/conf_002 (cores 0,1 and 2,3 -- both
        # P_CORE_BLOCKS) failing, while conf_003 (cores 4,5 -- 2 physically
        # independent E-cores) ran fine.
        #
        # Fix: for nprocs_per_job==2 prioritize 2 physically
        # independent E-cores (same pattern already used for nprocs_per_job>=3, see
        # the comment below) and leave the P_CORE_BLOCKS (1 core's SMT)
        # as a last resort, with a warning -- until the mpirun wrapper
        # supports explicit --map-by hwthread for this case.
        e_pool = list(e_singles)
        while len(lists) < batch_size and len(e_pool) >= 2:
            lists.append([e_pool.pop(0), e_pool.pop(0)])

        for block in p_blocks:
            if len(lists) >= batch_size:
                break
            lists.append(list(block))

        lp_pool = list(lp_singles)
        while len(lists) < batch_size and len(lp_pool) >= 2:
            lists.append([lp_pool.pop(0), lp_pool.pop(0)])

    elif nprocs_per_job == 1:
        pool = list(e_singles) + list(lp_singles) + \
               [c for block in p_blocks for c in block]
        for cpu in pool:
            if len(lists) >= batch_size:
                break
            lists.append([cpu])

    else:
        # For nprocs_per_job >= 3 the P_CORE_BLOCKS CANNOT be mixed
        # into the same sequential pool as the E-cores. Each P-core
        # block is 2 logical CPUs (SMT) backed by a single physical core;
        # the two blocks together ([0,1,2,3]) are 4 logical CPUs but only 2
        # physical cores. Chunking that pool into nprocs_per_job=4 pieces
        # assigned a job 4 "cores" that are actually 2 physical ones with HT,
        # producing 2x oversubscription (the observed 66/33 utilization
        # pattern: that job competes with itself for 2 real cores
        # while the other jobs, on real E-cores, do perform at ~100%).
        # For wide jobs (nprocs_per_job >= 3) only physically
        # independent cores are distributed: E-cores first, LP E-cores as a
        # last resort. P-core blocks are excluded here -- there is no
        # way to give 3+ threads to a job and have them still be physically
        # real within a block of 2 SMT threads.
        full_pool = list(e_singles) + list(lp_singles)
        idx = 0
        for _ in range(batch_size):
            chunk = full_pool[idx: idx + nprocs_per_job]
            if len(chunk) < nprocs_per_job:
                break
            lists.append(chunk)
            idx += nprocs_per_job

    return lists


def assign_cpu_pool(n_cores: int, exclude: Optional[set[int]] = None) -> list[int]:
    """
    Computes a single flat list of logical CPUs -- not a list per
    worker like assign_cpu_lists() -- to confine via `taskset -c` a
    PARENT process that distributes its own core budget among
    sub-processes internally (the CENSO case).

    Why this differs from assign_cpu_lists():
    assign_cpu_lists() distributes cores AMONG sibling jobs that the pipeline
    launches separately (e.g. 3 parallel SPs), which is why from
    nprocs_per_job >= 3 it excludes the P_CORE_BLOCKS: a single job of that
    size cannot receive 2 SMT threads of the same physical core and still
    be "N independent physical cores" for its own MPI/OpenMP.

    CENSO is different: the `censo` process we launch here is NOT a
    single monolithic calculation -- it is a scheduler (Dask) that itself
    decides how many conformers run in parallel and with how many OpenMP
    threads each one (see censo/parallel.py: get_cluster()/set_omp()),
    and calls xtb with `--parallel N` for each sub-job. All that is
    needed is to confine the WHOLE process tree (censo +
    every xtb it launches) to a fixed set of N physically real
    cores -- without this, the kernel is free to spread the OpenMP threads
    of *different* sub-jobs over the same SMT pair of a P-core (or
    over the slow LP E-cores), which is exactly the measured pattern
    of "several processes competing for the same cores, 6/12 cores
    used" -- the same structural problem as the historical ORCA bug
    (see the comment in assign_cpu_lists), but at the level of the whole
    process instead of per-job.

    That is why here the full P_CORE_BLOCKS CAN be included as
    atomic units (2 SMT threads together, never split): it does not matter
    that they are "only" 1 physical core with 2 threads, because it is CENSO's
    own internal scheduler (Dask + xtb --parallel) that decides
    how to subdivide the budget among sub-jobs -- our taskset only
    sets the outer limit, just as --maxcores sets the logical limit.

    Priority order: full P-core blocks first (higher
    frequency), then E-cores, and LP E-cores only if the above is not
    enough (the caller logs a warning if this happens).

    `exclude`, if given, are PUs reserved by ANOTHER pipeline.py
    instance RIGHT NOW (see _acquire_cpu_lists()/CPU_LOCK_FILE) --
    they are dropped from the pool before distributing. Just as in
    assign_cpu_lists(), a P_CORE_BLOCK is discarded entirely if
    either of its 2 PUs is excluded.

    Returns a list of up to n_cores logical CPUs. If n_cores exceeds
    the machine's real physical CPUs (12 on the reference laptop: 2
    P-cores + 8 E-cores, not counting LP), the list also includes the
    LP E-cores as a last resort and, if still not enough, it is truncated
    to the logical CPUs available on the system.
    """
    excl = exclude or set()
    p_blocks   = [b for b in P_CORE_BLOCKS if not (set(b) & excl)]
    e_singles  = [c for c in E_CORE_SINGLES if c not in excl]
    lp_singles = [c for c in LP_CORE_SINGLES if c not in excl]

    pool: list[int] = []
    for block in p_blocks:
        if len(pool) >= n_cores:
            break
        pool.extend(block)

    for cpu in e_singles:
        if len(pool) >= n_cores:
            break
        pool.append(cpu)

    for cpu in lp_singles:
        if len(pool) >= n_cores:
            break
        pool.append(cpu)

    total_logical = os.cpu_count() or len(pool)
    return [c for c in pool if c < total_logical][:n_cores]


def _check_cpu_budget(batch_size: int, nprocs_per_job: int, log: logging.Logger) -> None:
    """Warns (does not block) if the batch requests more cores than are physically available."""
    requested = batch_size * nprocs_per_job
    available = os.cpu_count() or 0
    if requested > available:
        log.warning(
            f"  ⚠  the batch requests {requested} cores ({batch_size}×{nprocs_per_job}) "
            f"but the machine only has {available} -- the taskset ranges "
            f"will overlap or exceed the real cores. Reduce --parallel or "
            f"--nprocs-per-job."
        )
