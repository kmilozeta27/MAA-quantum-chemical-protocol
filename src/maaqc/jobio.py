"""maaqc.jobio -- atomic writes, the per-job manifest/fingerprint
(job_spec_sha1), archiving, GoodVibes-independent logging setup, and the
maaqc_sha1/git-commit provenance block."""
from __future__ import annotations

import json
import logging
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime as _dt_datetime
from pathlib import Path
from typing import Optional

from maaqc import __version__
from maaqc import config
from maaqc import orca_out
from maaqc import runtime


# ─────────────────────────────────────────────
#  LOGGING
# ─────────────────────────────────────────────

def setup_logging(mol_dir: Path) -> logging.Logger:
    """
    Creates a logger with a name unique per molecule, so that two
    parallel instances of the script do not share handlers and duplicate lines.
    """
    # The logger name is the FULL PATH: with just mol_dir.name, two
    # groups with the same state (MOL1/runs/A and MOL2/runs/A) in the same
    # process (--mol repeated) would share handlers and the second one would write to
    # the first one's pipeline.log.
    logger_name = f"pipeline.{mol_dir.resolve()}"
    log = logging.getLogger(logger_name)

    # Avoid adding duplicate handlers if called more than once
    if log.handlers:
        return log

    log.setLevel(logging.DEBUG)
    log.propagate = False
    # Full date: CREST/CENSO/NumFreq take > 24 h and the log accumulates
    # across runs; with just HH:MM:SS it was ambiguous.
    fmt = logging.Formatter("%(asctime)s  %(levelname)-8s  %(message)s",
                            datefmt="%Y-%m-%d %H:%M:%S")
    # console
    ch = logging.StreamHandler(sys.stdout)
    ch.setLevel(logging.INFO)
    ch.setFormatter(fmt)
    # file
    mol_dir.mkdir(parents=True, exist_ok=True)
    fh = logging.FileHandler(mol_dir / "pipeline.log")
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(fmt)

    log.addHandler(ch)
    log.addHandler(fh)

    # Internal diagnostics (logger "maaqc": tolerated exceptions,
    # caches, manifests) go to the current run's pipeline.log.
    core = logging.getLogger("maaqc")
    core.setLevel(logging.DEBUG)
    core.propagate = False
    for h in [h for h in core.handlers if isinstance(h, logging.FileHandler)]:
        core.removeHandler(h)
    core.addHandler(fh)

    # Traceability header (file only): which script version,
    # with which arguments and over which binaries/topology this ran.
    prov = _provenance()
    fh.handle(log.makeRecord(log.name, logging.INFO, __file__, 0,
        "── maaqc.py  commit=%s%s  sha1=%s  argv=%s  orca=%s  cpu_topo=%s  host=%s",
        (prov["maaqc_git"] or "?", " (modified)" if prov["maaqc_dirty"] else "",
         prov["maaqc_sha1"], _tilde(" ".join(sys.argv)), prov["orca_bin"],
         runtime.CPU_TOPOLOGY_SOURCE, _host() or "(not recorded)"), None))
    return log


# ─────────────────────────────────────────────
#  ATOMIC WRITES / PER-JOB MANIFEST / ARCHIVING
# ─────────────────────────────────────────────
#
# Every ORCA job directory carries a job.json with the calculation's
# "fingerprint" (spec_sha1): the normalized .inp (without %pal/%maxcore or
# restart blocks, which do not change the chemistry) + the geometry referenced by
# `* xyzfile`. A "TERMINATED NORMALLY" .out is only reused if the fingerprint
# matches; if it does not match (--charge changed, the template, the source
# geometry...) a warning is issued and, with --rerun-stale, it is archived and recomputed.
# Outputs that get replaced are never deleted: they go to <job>/_archive/.

JOB_MANIFEST = "job.json"

_XYZFILE_RE = re.compile(r"^\*\s*xyzfile\s+-?\d+\s+\d+\s+(\S+)", re.MULTILINE)
_SPEC_STRIP_RES = (
    re.compile(r"^%pal\b.*?^\s*end\s*$", re.MULTILINE | re.DOTALL | re.IGNORECASE),
    re.compile(r"^%maxcore\b.*$", re.MULTILINE | re.IGNORECASE),
    re.compile(r"^\s*Restart\s+true\s*$", re.MULTILINE | re.IGNORECASE),
    re.compile(r"^%freq\s*\n\s*end\s*$", re.MULTILINE | re.IGNORECASE),
    re.compile(r"^!\s*MORead\s*$", re.MULTILINE | re.IGNORECASE),
    re.compile(r"^%moinp\b.*$", re.MULTILINE | re.IGNORECASE),
    # The orbital guess and per-block memory do not change the chemistry:
    re.compile(r"^\s*MOInp\b.*$", re.MULTILINE | re.IGNORECASE),
    re.compile(r"^\s*Guess\s+MORead\s*$", re.MULTILINE | re.IGNORECASE),
    re.compile(r"^\s*MaxCore\s+\d+\s*$", re.MULTILINE),
)


def atomic_write(path: Path, text: str, encoding: str = "utf-8") -> None:
    """Writes `text` to `path` via a temp file + os.replace.

    A crash mid-write leaves the previous file intact instead of a
    truncated JSON/.inp. `newline="\\n"` pins the line ending to LF on
    every platform: without it, Windows translates every '\\n' in `text`
    to CRLF, and if `text` already had CRLF (e.g. re-writing bytes read
    from an .xyz/.inp that was itself written through a platform-default
    text open) that CRLF gets doubled into "\\r\\r\\n" -- changing
    job_spec_sha1/the on-disk .inp content relative to Linux.
    """
    path = Path(path)
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding=encoding, newline="\n") as f:
            f.write(text)
            f.flush()
            os.fsync(f.fileno())
        os.replace(tmp, path)
    except BaseException:
        try:
            os.unlink(tmp)
        except OSError:
            pass
        raise


def _sha1_bytes(data: bytes) -> str:
    import hashlib
    return hashlib.sha1(data).hexdigest()


def _normalize_inp(inp_text: str) -> str:
    for rx in _SPEC_STRIP_RES:
        inp_text = rx.sub("", inp_text)
    lines = [ln.rstrip() for ln in inp_text.splitlines()]
    return "\n".join(ln for ln in lines if ln.strip())


def _normalize_xyz(data: bytes) -> bytes:
    """Only the atom lines (the ORCA comment carries the energy)."""
    lines = data.decode(errors="replace").splitlines()
    return "\n".join(" ".join(ln.split()) for ln in lines[2:] if ln.strip()).encode()


def xyz_sha1(path: Path) -> Optional[str]:
    try:
        return _sha1_bytes(_normalize_xyz(Path(path).read_bytes()))
    except OSError:
        return None


def job_spec_sha1(inp_text: str, xyz_bytes: Optional[bytes] = None) -> str:
    payload = _normalize_inp(inp_text).encode()
    if xyz_bytes is not None:
        payload += b"\0xyz\0" + _normalize_xyz(xyz_bytes)
    return _sha1_bytes(payload)


def _now_iso() -> str:
    return _dt_datetime.now().isoformat(timespec="seconds")


def read_manifest(job_dir: Path) -> dict:
    try:
        return json.loads((Path(job_dir) / JOB_MANIFEST).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def update_manifest(job_dir: Path, **fields) -> None:
    """Merges `fields` into <job_dir>/job.json (atomic write, never raises)."""
    try:
        data = read_manifest(job_dir)
        data.update(fields)
        atomic_write(Path(job_dir) / JOB_MANIFEST,
                     json.dumps(data, indent=2, ensure_ascii=False, default=str) + "\n")
    except OSError as e:
        logging.getLogger("maaqc").debug(f"could not write {job_dir}/{JOB_MANIFEST}: {e}")


# CREST/CENSO stage dirs are reused across runs; this file records
# the inputs that produced them (separate from the ORCA job.json/spec_sha1).
STAGE_FINGERPRINT = "maaqc_fingerprint.json"


def check_stage_fingerprint(stage_dir: Path, fp: dict, log: logging.Logger,
                            tag: str, ignore: tuple = ()) -> bool:
    """Compares `fp` with <stage_dir>/maaqc_fingerprint.json before reuse.

    True if it matches; False (with a warning) if there is none (legacy dir,
    reused as before, no fingerprint written retroactively). Raises
    SystemExit if the stored inputs differ (keys in `ignore` are skipped).
    """
    path = Path(stage_dir) / STAGE_FINGERPRINT
    if not path.exists():
        log.warning(f"[{tag}]  ⚠  {stage_dir} has no {STAGE_FINGERPRINT} (made "
                    f"before fingerprints): reusing it without checking that "
                    f"charge/mode/T/rc/input match this run")
        return False
    try:
        old = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        old = None
    if isinstance(old, dict):
        diffs = [f"{k}: {old.get(k)!r} -> {fp.get(k)!r}"
                 for k in sorted(set(old) | set(fp))
                 if k not in ignore and old.get(k) != fp.get(k)]
    else:
        diffs = [f"{STAGE_FINGERPRINT} unreadable"]
    if not diffs:
        return True
    msg = (f"ERROR: [{tag}] {stage_dir} was produced with different inputs "
           f"({'; '.join(diffs)}). Use a fresh mol dir, or delete {stage_dir} "
           f"(and the stages after it) to recompute.")
    log.error(msg)
    raise SystemExit(msg)


def write_stage_fingerprint(stage_dir: Path, fp: dict, log: logging.Logger) -> None:
    """Writes <stage_dir>/maaqc_fingerprint.json atomically (never raises)."""
    try:
        atomic_write(Path(stage_dir) / STAGE_FINGERPRINT,
                     json.dumps(fp, indent=2, sort_keys=True) + "\n")
    except OSError as e:
        log.warning(f"could not write {stage_dir}/{STAGE_FINGERPRINT}: {e}")


def archive_files(job_dir: Path, files: list[Path], reason: str) -> Optional[Path]:
    """Moves `files` to <job_dir>/_archive/<timestamp>_<reason>/ (never deletes)."""
    files = [f for f in files if f.exists()]
    if not files:
        return None
    dest = Path(job_dir) / "_archive" / f"{_dt_datetime.now():%Y%m%d-%H%M%S}_{reason}"
    n = 1
    base = dest
    while dest.exists():
        n += 1
        dest = base.with_name(f"{base.name}.{n}")
    dest.mkdir(parents=True)
    for f in files:
        shutil.move(str(f), dest / f.name)
    return dest


def prepare_orca_job(job_dir: Path, inp_name: str, inp_text: str,
                     log: logging.Logger, tag: str,
                     xyz_src: Optional[Path] = None,
                     extra_copies: tuple = (),
                     write_text: Optional[str] = None) -> Optional[Path]:
    """
    Prepares <job_dir>/<inp_name> reproducibly and returns its path
    (or None if copying some input failed). Replaces the
    `if not check_success(out): write inp` pattern that silently reused an
    .out computed with other parameters.

      inp_text     : canonical input (defines the job's fingerprint).
      xyz_src      : geometry copied as the input's `* xyzfile`.
      extra_copies : (src, dest_name) pairs to copy alongside the input
                     (e.g. sp.gbw for the TDDFT guess).
      write_text   : if given, this is what is actually written (e.g. a
                     restart input); the fingerprint is still that of inp_text.
    """
    job_dir.mkdir(parents=True, exist_ok=True)
    inp_file = job_dir / inp_name
    out_file = inp_file.with_suffix(".out")
    m = _XYZFILE_RE.search(inp_text)
    xyz_name = m.group(1) if m else None

    try:
        xyz_bytes = Path(xyz_src).read_bytes() if xyz_src is not None else None
    except OSError as e:
        log.warning(f"[{tag}] {job_dir.name}: could not read {xyz_src}: {e}")
        return None
    spec = job_spec_sha1(inp_text, xyz_bytes)
    man = read_manifest(job_dir)

    if orca_out.check_success(out_file):
        old = man.get("spec_sha1")
        legacy = old is None
        if legacy and inp_file.exists():
            # Job predating the manifest: rebuild the fingerprint from disk.
            disk_xyz = None
            if xyz_src is not None and xyz_name and (job_dir / xyz_name).exists():
                disk_xyz = (job_dir / xyz_name).read_bytes()
            old = job_spec_sha1(inp_file.read_text(encoding="utf-8", errors="replace"), disk_xyz)
        if old is None or old == spec:
            if legacy:
                update_manifest(job_dir, spec_sha1=spec, inp=inp_name,
                                xyz_sha1=xyz_sha1(job_dir / xyz_name) if xyz_name else None,
                                status="ok", backfilled=_now_iso(),
                                **_provenance())
            return inp_file
        if not config.RERUN_STALE:
            log.warning(
                f"[{tag}] {job_dir.name}: the existing result was calculated with "
                f"different parameters than the current ones (input or source geometry "
                f"changed). REUSING it as-is; run with --rerun-stale to "
                f"archive it and recompute."
            )
            update_manifest(job_dir, stale_detected=_now_iso(), stale_spec_sha1=spec)
            return inp_file
        moved = archive_files(job_dir, [p for p in job_dir.iterdir()
                                        if p.is_file() and p.name != JOB_MANIFEST],
                              "stale")
        log.warning(f"[{tag}] {job_dir.name}: stale result archived at "
                    f"{moved} -- recomputing (--rerun-stale)")

    try:
        if xyz_src is not None and xyz_name:
            dst = job_dir / xyz_name
            if not (dst.exists() and dst.read_bytes() == xyz_bytes):
                atomic_write(dst, xyz_bytes.decode(errors="replace"))
        for src, dst_name in extra_copies:
            if not orca_out.safe_copy(Path(src), job_dir / dst_name):
                log.warning(f"[{tag}] {job_dir.name}: error copying {src} -- skipping")
                return None
        atomic_write(inp_file, write_text if write_text is not None else inp_text)
    except OSError as e:
        log.warning(f"[{tag}] {job_dir.name}: error preparing the input: {e}")
        return None

    # Fresh manifest per attempt; the previous one stays in "history" (the last
    # 10) so fields from another run (stale_detected...) don't carry over.
    history = (man.pop("history", []) + [man])[-10:] if man else []
    fresh = {"spec_sha1": spec, "inp": inp_name,
             "xyz_sha1": _sha1_bytes(_normalize_xyz(xyz_bytes)) if xyz_bytes else None,
             "xyz_src": str(xyz_src) if xyz_src else None,
             "status": "prepared", "prepared": _now_iso(),
             "restart": write_text is not None, **_provenance(),
             "history": history}
    try:
        atomic_write(job_dir / JOB_MANIFEST,
                     json.dumps(fresh, indent=2, ensure_ascii=False, default=str) + "\n")
    except OSError as e:
        log.debug(f"[{tag}] could not write {job_dir}/{JOB_MANIFEST}: {e}")
    return inp_file


def _package_sha1() -> str:
    """sha1 over every *.py file of the maaqc package (sorted by
    relative POSIX path, each file fed as relpath + b'\\0' + its bytes),
    not just this one module -- now that the pipeline is an installable
    package (src/maaqc/) rather than a single script, maaqc_sha1 has to
    cover all of it to still mean "this is the exact code that ran"."""
    import hashlib
    pkg_dir = Path(__file__).resolve().parent
    h = hashlib.sha1()
    for p in sorted(pkg_dir.rglob("*.py")):
        relpath = p.relative_to(pkg_dir).as_posix()
        h.update(relpath.encode() + b"\0" + p.read_bytes())
    return h.hexdigest()[:12]


def _tilde(text: str) -> str:
    """The user's home directory as '~', so that published results
    do not carry the account name."""
    home = str(Path.home())
    if len(home) < 2:      # '/' (containers without a home)
        return text
    for h in {home, json.dumps(home)[1:-1]}:   # JSON escapes Windows backslashes
        text = re.sub(re.escape(h) + r"(?![\w.-])", "~", text)
    return text


def _host() -> Optional[str]:
    """The host name is recorded only with MAAQC_RECORD_HOST=1."""
    return platform.node() if os.environ.get("MAAQC_RECORD_HOST") == "1" else None


def _provenance() -> dict:
    """Git commit + code fingerprint, cached (for manifests and logs).
    maaqc_sha1/maaqc_dirty cover the whole package (src/maaqc/), as
    maaqc_sha1_scope records. These fields are only logged/written; never
    compared to decide whether a job is reused (that's spec_sha1)."""
    global _PROVENANCE_CACHE
    if _PROVENANCE_CACHE is None:
        pkg_dir = Path(__file__).resolve().parent
        commit, dirty = None, None
        try:
            # Installed in a venv inside another repo, HEAD would be that
            # repo's commit: only trust it if the package itself is tracked.
            tracked = subprocess.run(["git", "-C", str(pkg_dir), "ls-files",
                                      "--error-unmatch", "__init__.py"],
                                     capture_output=True, timeout=5, check=False)
            r = subprocess.run(["git", "-C", str(pkg_dir), "rev-parse", "HEAD"],
                               capture_output=True, text=True, encoding="utf-8", errors="replace",
                               timeout=5, check=False)
            if tracked.returncode == 0 and r.returncode == 0:
                commit = r.stdout.strip()
                s = subprocess.run(["git", "-C", str(pkg_dir), "status",
                                    "--porcelain", "--", str(pkg_dir)],
                                   capture_output=True, text=True, encoding="utf-8", errors="replace",
                                   timeout=5, check=False)
                dirty = bool(s.stdout.strip())
        except (OSError, subprocess.TimeoutExpired):
            pass
        try:
            script_sha1 = _package_sha1()
        except OSError:
            script_sha1 = None
        _PROVENANCE_CACHE = {"maaqc_git": commit, "maaqc_dirty": dirty,
                             "maaqc_sha1": script_sha1,
                             "maaqc_sha1_scope": "package",
                             "maaqc_version": __version__,
                             "orca_bin": _tilde(str(config._resolve_orca_bin()))}
    return dict(_PROVENANCE_CACHE)


_PROVENANCE_CACHE: Optional[dict] = None


def has_numfreq_restart(freq_dir: Path) -> bool:
    """
    Returns True if there are partial-gradient files from an interrupted
    NumFreq. ORCA 6 saves each displacement as freq_D#####.res.Gradients.
    With that, Restart true can resume without recomputing anything.
    """
    gradients = list(freq_dir.glob("freq_D*.res.Gradients"))
    return len(gradients) > 0
