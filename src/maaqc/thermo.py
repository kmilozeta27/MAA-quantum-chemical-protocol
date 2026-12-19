"""maaqc.thermo -- thermochemistry: ORCA's own THERMOCHEMISTRY block
parser, and the GoodVibes (quasi-harmonic) driver with its disk/memory
cache and the pH reference constants."""
from __future__ import annotations

import json
import logging
import os
import re
import subprocess
import sys
import tempfile
import threading
import warnings
from pathlib import Path
from typing import Optional

from maaqc import core
from maaqc import config
from maaqc import jobio
from maaqc import orca_out


# ─────────────────────────────────────────────
#  THERMOCHEMISTRY PARSER (NUMFREQ ORCA 6)
# ─────────────────────────────────────────────

def rc_parse_thermochem(freq_out: Path, T: float = core.T_STD) -> dict:
    """
    Extracts the thermochemistry corrections from ORCA 6's THERMOCHEMISTRY block.

    ORCA 6 reports a full block at the temperature specified in the input
    (298.15 K by default). This parser extracts all the contributions
    relevant to the composite thermodynamic cycle:

        G_total_i = E_SP(TZVPD/CPCM) + G_corr(SVP/CPCM)

    where G_corr = H_corr + ZPE - T·S_total is obtained as:
        G_corr = G_total_freq - E_elec_freq
    with G_total_freq being the 'Total Gibbs free energy' of the NumFreq
    and E_elec_freq the electronic energy of the same NumFreq (def2-SVP).

    Returns a dict with the following keys (all in Hartree unless noted):
        E_elec_freq    : electronic energy of the NumFreq (cycle reference)
        ZPE            : zero-point correction
        H_corr         : total enthalpic correction (ZPE + thermal contributions)
        TS_total       : T·S term at T_parsed, exactly as printed by ORCA
                         ('Final entropy term'), in Eh
        S_total        : derived pure entropy, S = TS_total / T_parsed (Eh/K)
        G_corr         : H_corr - TS_total  (Gibbs correction at T_parsed)
        G_total_freq   : E_elec_freq + G_corr (total Gibbs at SVP level)
        T_parsed       : temperature at which ORCA computed the thermochemistry (K)
        n_imag         : number of imaginary frequencies detected
        imag_freqs_cm1 : list of imaginary values (cm⁻¹, negative)
        ok             : True if all critical fields were found

    If the file does not exist or the block cannot be parsed, returns a dict
    with ok=False and None in all numeric fields.

    Notes on the ORCA 6 format:
    ─────────────────────────────
    The thermochemistry block in ORCA 6 (NumFreq + CPCM, with Quasi-RRHO) has
    this structure:

        THERMOCHEMISTRY AT 298.15K
        Zero point energy                   ...      0.123456 Eh
        Total thermal correction                     0.000789 Eh     (ZPE already included)
        Total Enthalpy                      ...    -500.123456 Eh
        Final entropy term                  ...      0.045678 Eh   48.42 kcal/mol
        Final Gibbs free energy             ...    -500.234567 Eh

    ⚠️ IMPORTANT: ORCA 6's 'Final entropy term' is NOT the entropy S in
    Eh/K. It is the T·S term already evaluated at the block's temperature
    (T_ref = 298.15 K by default), expressed in Eh. This can be confirmed
    by dividing the kcal/mol value ORCA prints next to it: for example
    0.07716168 Eh × 627.509 kcal/mol/Eh ≈ 48.42 kcal/mol, which is exactly
    the value ORCA shows on that same line — if it were pure S (Eh/K),
    multiplying by T=298.15 would give ~23 Eh, far above the reasonable
    physical range for this correction.

    Therefore:
        G = H - T·S  →  G_corr = H_corr - TS_ref
    where H_corr = Total Enthalpy - E_elec, TS_ref = 'Final entropy term'
    (already T·S at T_ref, do NOT multiply by T again).

    If pure S in Eh/K is needed (e.g. to recompute G_corr at another T),
    it must be derived as S = TS_ref / T_ref.
    """
    null = {
        "E_elec_freq":    None,
        "ZPE":            None,
        "H_corr":         None,
        "TS_total":       None,
        "S_total":        None,
        "G_corr":         None,
        "G_total_freq":   None,
        "T_parsed":       None,
        "n_imag":         0,
        "imag_freqs_cm1": [],
        "ok":             False,
    }

    if not freq_out.exists():
        return null

    try:
        text = freq_out.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return null

    lines = text.splitlines()

    # ── 1. Imaginary frequencies ────────────────────────────────────────
    imag_freqs: list[float] = []
    for line in lines:
        m = re.match(r"\s+\d+:\s+(-\d+\.\d+)\s+cm", line)
        if m:
            imag_freqs.append(float(m.group(1)))

    # ── 2. Electronic energy of the NumFreq (FINAL SINGLE POINT ENERGY) ──
    # Take the FIRST occurrence: it is the initial SP of the freq job,
    # before the numerical displacements.
    E_elec_freq: Optional[float] = None
    for line in lines:
        if "FINAL SINGLE POINT ENERGY" in line:
            try:
                E_elec_freq = float(line.split()[-1])
                break
            except ValueError:
                pass

    # ── 3. THERMOCHEMISTRY block ─────────────────────────────────────────
    # Look for the most recent block (last occurrence, in case there is more than one)
    thermo_start = -1
    for idx, line in enumerate(lines):
        if re.search(r"THERMOCHEMISTRY AT\s+[\d.]+\s*K", line, re.IGNORECASE):
            thermo_start = idx

    if thermo_start < 0:
        warnings.warn(
            f"[THERMOCHEM] No THERMOCHEMISTRY block found in {freq_out}. "
            f"Did the calculation finish normally? Is it a NumFreq?"
        )
        result = dict(null)
        result.update({
            "E_elec_freq":    E_elec_freq,
            "n_imag":         len(imag_freqs),
            "imag_freqs_cm1": imag_freqs,
        })
        return result

    # Read the temperature from the block header
    T_parsed: Optional[float] = None
    m = re.search(r"THERMOCHEMISTRY AT\s+([\d.]+)\s*K",
                  lines[thermo_start], re.IGNORECASE)
    if m:
        try:
            T_parsed = float(m.group(1))
        except ValueError:
            pass

    # Parse the block lines until the next separator or end of file
    ZPE:          Optional[float] = None
    H_total:      Optional[float] = None   # Total Enthalpy (Eh)  = E_elec + H_corr
    TS_total:     Optional[float] = None   # Final entropy term = T·S a T_parsed (Eh)
    G_total_freq: Optional[float] = None   # Total/Final Gibbs free energy (Eh)

    # Robust patterns for ORCA 6 (variable spacing, variable units)
    _pat_zpe    = re.compile(r"Zero point energy\s+\.\.\.\s+([-\d.]+)\s*Eh", re.I)
    _pat_h      = re.compile(r"Total [Ee]nthalpy\s+\.\.\.\s+([-\d.]+)\s*Eh", re.I)
    _pat_s      = re.compile(r"Final entropy term\s+\.\.\.\s+([-\d.]+)\s*Eh", re.I)
    # ORCA 6.1.1 with Quasi-RRHO (Quasi RRHO ... True) prints this line as
    # "Final Gibbs free energy", not "Total Gibbs free energy". Without Quasi-RRHO
    # (or in other versions/annotations) the other form may appear.
    # We accept both so the parser is robust to both modes.
    _pat_g      = re.compile(r"(?:Total|Final) Gibbs free energy\s+\.\.\.\s+([-\d.]+)\s*Eh", re.I)

    for line in lines[thermo_start:]:
        if ZPE is None:
            m = _pat_zpe.search(line)
            if m:
                try: ZPE = float(m.group(1))
                except ValueError: pass
        if H_total is None:
            m = _pat_h.search(line)
            if m:
                try: H_total = float(m.group(1))
                except ValueError: pass
        if TS_total is None:
            m = _pat_s.search(line)
            if m:
                try: TS_total = float(m.group(1))
                except ValueError: pass
        if G_total_freq is None:
            m = _pat_g.search(line)
            if m:
                try: G_total_freq = float(m.group(1))
                except ValueError: pass

    # ── 4. Derive corrections ───────────────────────────────────────────
    H_corr:  Optional[float] = None
    G_corr:  Optional[float] = None
    S_total: Optional[float] = None   # derived pure entropy (Eh/K)

    if E_elec_freq is not None and H_total is not None:
        H_corr = H_total - E_elec_freq

    if TS_total is not None and T_parsed is not None and T_parsed != 0:
        # TS_total ('Final entropy term') is T·S evaluated at T_parsed (Eh).
        # We solve for pure S so it can be rescaled to the T requested by the
        # caller (T parameter), which can differ from T_parsed.
        S_total = TS_total / T_parsed

    if H_corr is not None and S_total is not None:
        # G_corr at the requested temperature T (not necessarily T_parsed).
        # If T == T_parsed, this reproduces exactly G_corr = H_corr - TS_total.
        G_corr = H_corr - T * S_total

    # Consistency check (only valid if T == T_parsed, since
    # ORCA's G_total_freq is fixed at T_parsed):
    if (G_corr is not None and G_total_freq is not None
            and E_elec_freq is not None and T_parsed is not None
            and abs(T - T_parsed) < 1e-6):
        G_reconstructed = E_elec_freq + G_corr
        discrepancy = abs(G_reconstructed - G_total_freq)
        if discrepancy > 1e-5:  # > 6 kcal/mol: something is very wrong
            warnings.warn(
                f"[THERMOCHEM] Discrepancy between reconstructed G and ORCA: "
                f"{discrepancy*core.HARTREE_TO_KCAL:.4f} kcal/mol in {freq_out}. "
                f"Check the output by hand."
            )

    ok = all(x is not None for x in [ZPE, H_corr, TS_total, G_corr, G_total_freq])

    return {
        "E_elec_freq":    E_elec_freq,
        "ZPE":            ZPE,
        "H_corr":         H_corr,
        "TS_total":       TS_total,          # Eh, T·S at T_parsed (as in ORCA)
        "S_total":        S_total,           # Eh/K, derived = TS_total / T_parsed
        "G_corr":         G_corr,            # Eh, at the requested temperature T
        "G_total_freq":   G_total_freq,      # Eh
        "T_parsed":       T_parsed,
        "n_imag":         len(imag_freqs),
        "imag_freqs_cm1": imag_freqs,
        "ok":             ok,
    }


# ─────────────────────────────────────────────
#  GOODVIBES  (optional quasi-harmonic correction)
# ─────────────────────────────────────────────
# standard G_corr (rc_parse_thermochem) uses the pure harmonic oscillator for
# ALL vibrational modes, including low-frequency internal rotors
# (<100 cm⁻¹) — typical in M-Gly:Val (Gly/Val side chains,
# free OH/NH groups). There the harmonic approximation overestimates the entropy
# and can therefore skew G_corr considerably. GoodVibes (Grimme, Head-Gordon)
# fixes this with a quasi-harmonic (mRRHO) treatment for those modes.

# Inversion of small imaginary modes. Without the option, GoodVibes
# REMOVES the imaginary modes from the vibrational sums (changes the number of
# degrees of freedom and, under qRRHO, loses the free-rotor entropy of a
# soft mode: ~1 kcal/mol per conformer). With --invert they are
# treated as real with equal |ν| (Luchini et al. 2020; Bursch et al. 2022). Only
# modes with ν > GV_INVERT_IFREQ (cm⁻¹, negative) are inverted; a more
# negative mode indicates an optimization to review and is left as GoodVibes treats it.
# None = do not invert.
GV_INVERT_IFREQ: Optional[float] = -orca_out.IMAG_TOL_CM1
_GV_INVERT_FLAG: dict = {}


def _gv_subprocess_env() -> dict:
    """Environment for subprocess calls that launch GoodVibes.

    GoodVibes itself does file I/O without an explicit `encoding=`:
    `goodvibes/utils.py`'s `setup_logging()` opens its `.dat` log with
    `open(path, 'w')`, and `goodvibes/media.py` (imported when
    `goodvibes.GoodVibes` loads) reads `solvents.json` with a bare
    `open()`. Both then fall back to the platform's default encoding
    (cp1252 on Windows), which can't encode the box-drawing characters
    (─, ═, etc.) GoodVibes writes to that `.dat` log, or can't decode
    the UTF-8 bytes already in `solvents.json` -- either way the
    subprocess crashes with a non-zero returncode. PYTHONUTF8=1 forces
    those implicit `open()` calls to UTF-8 without touching the
    installed package.
    """
    return {**os.environ, "PYTHONUTF8": "1", "PYTHONIOENCODING": "utf-8"}


def _gv_invert_args(python_exe: str) -> list[str]:
    """GoodVibes arguments to invert small imaginary modes.

    Detects the option name according to the installed version (`--invert` in
    v4, `--invertifreq` in v3) and passes it |GV_INVERT_IFREQ| (GoodVibes
    converts it to negative). Empty list if GV_INVERT_IFREQ is None or if the
    version does not have the option (with a warning, only once).
    """
    if GV_INVERT_IFREQ is None:
        return []
    if python_exe not in _GV_INVERT_FLAG:
        flag = None
        try:
            r = subprocess.run([python_exe, "-m", "goodvibes", "--help"],
                               capture_output=True, text=True, encoding="utf-8", errors="replace",
                               timeout=15, check=False, env=_gv_subprocess_env())
            text = r.stdout + r.stderr
            if re.search(r"--invert(?!ifreq)\b", text):
                flag = "--invert"
            elif "--invertifreq" in text:
                flag = "--invertifreq"
        except (subprocess.TimeoutExpired, OSError):
            flag = None
        _GV_INVERT_FLAG[python_exe] = flag
        if flag is None:
            logging.getLogger("maaqc").warning(
                "GoodVibes installed without an option to invert imaginary modes; "
                "using its default treatment (it removes them).")
    flag = _GV_INVERT_FLAG[python_exe]
    return [flag, f"{abs(GV_INVERT_IFREQ):g}"] if flag else []

# The GoodVibes interpreter is MAAQC_GV_PYTHON if set,
# else sys.executable -- see _resolve_gv_python() below. Cached in
# _GV_PYTHON_CACHE (avoids repeating the lookup on every run_goodvibes()
# call, which happens once per conformer -- potentially dozens of times
# per run).
_GV_PYTHON_CACHE: Optional[str] = None

# Antarctic ocean reference pH (surface WAP, summer)
PH_ANTARCTIC   = 8.1
PH_STANDARD    = 7.0


def _resolve_gv_python(force: bool = False) -> str:
    """
    Absolute path to the Python interpreter used to run GoodVibes.

    MAAQC_GV_PYTHON if set, else sys.executable -- no
    conda-env lookup, no hard-coded personal env name. Whether that
    interpreter can actually `import goodvibes` is checked separately by
    the caller (_gv_importable()), which reports a clear error naming
    MAAQC_GV_PYTHON if it can't.

    Cached in _GV_PYTHON_CACHE because run_goodvibes() calls this once per
    conformer -- re-reading the env var on every call would be wasteful.
    """
    global _GV_PYTHON_CACHE
    if _GV_PYTHON_CACHE is not None and not force:
        return _GV_PYTHON_CACHE
    _GV_PYTHON_CACHE = os.environ.get("MAAQC_GV_PYTHON") or sys.executable
    return _GV_PYTHON_CACHE


def run_goodvibes(
    freq_out: Path,
    T: float = core.T_STD,
    cutoff: float = config.GV_CUTOFF,
    qs: str = config.GV_QS,
    qh: bool = config.GV_QH,
) -> dict:
    """
    Runs GoodVibes ONCE on an ORCA freq.out and extracts from the SAME
    table two parallel sets of values:

      • "pure harmonic"     → T.S / G(T) columns       (never damped
                               by the cutoff — as GoodVibes defines them; T.S
                               is the standard RRHO, without mRRHO)
      • "quasi-harmonic"    → T.qh-S / qh-G(T) columns  (Grimme's mRRHO,
                               damped with `cutoff`, default 100 cm⁻¹)

    This is key for the script's "harmonic vs. GoodVibes" comparison to be
    clean: before, the "harmonic" pass came from rc_parse_thermochem()
    (ORCA's THERMOCHEMISTRY block, which already comes with `Quasi RRHO = True`
    and its own internal cutoff ~1 cm⁻¹) while the "GoodVibes" pass
    came from a separate calculation — two different, not cleanly
    comparable data sources. Now both passes come from the same frequency
    calculation, the same symmetry detection, etc.; the only real
    difference between them is whether Grimme's damping is applied or not.

    Invocation (identical to the terminal one):

        python -m goodvibes.GoodVibes <freq.out> \\
            --qs grimme --freq_cutoff 100 --temp 298.15

    The stdout table is parsed (not `--json`/`--output_format`, whose output
    file name varies between GoodVibes versions) — simpler, somewhat
    slower but robust to those flag changes.

    Returns a dict with:
        scf_energy, ZPE, n_imag, ok, warning
        G_corr_harmonic, H_corr_harmonic, S_total_harmonic, G_total_harmonic
        G_corr_qh,       H_corr_qh,       S_total_qh,       G_total_qh
    plus backward-compatible aliases G_corr/H_corr/S_total/qh_gibbs_free_energy
    (= the *_qh ones, which is what the "goodvibes" pass used to use before).
    """
    null = {
        "G_corr": None, "H_corr": None, "S_total": None,
        "scf_energy": None, "ZPE": None, "qh_gibbs_free_energy": None,
        "G_corr_harmonic": None, "H_corr_harmonic": None,
        "S_total_harmonic": None, "G_total_harmonic": None,
        "G_corr_qh": None, "H_corr_qh": None,
        "S_total_qh": None, "G_total_qh": None,
        "n_imag": 0, "ok": False, "warning": None,
    }

    if not freq_out.exists():
        return {**null, "warning": f"{freq_out} does not exist"}

    # The interpreter is resolved BEFORE building the cache key: the
    # key must fix the GoodVibes version and the inversion flag
    # EFFECTIVE one (not the requested value, GV_INVERT_IFREQ, which --invert_args()
    # might not be able to apply if that installation does not have the option), so
    # that a version change or a failed `--help` never reuses a
    # result computed with another treatment.
    python_exe = _resolve_gv_python()
    if not _gv_importable(python_exe):
        return {**null, "warning": (
            f"Cannot import goodvibes with {python_exe}. Set "
            f"MAAQC_GV_PYTHON to a python that has it installed, or: "
            f"{python_exe} -m pip install goodvibes==4.3.0 (on Windows add --no-deps: its pymsym dependency does not build there)"
        )}

    # Cache: memory (per process) + disk (<freq>.gv_cache.json next to the
    # freq.out, invalidated if the .out changes). Before, each call launched
    # TWO Python processes (a verification `import goodvibes` + the
    # calculation), per conformer × T × pair × source: in `pka` with T scanning
    # and Monte Carlo these were hundreds of identical calls.
    st = freq_out.stat()
    gv_version = _gv_version_str(python_exe)
    invert_args = _gv_invert_args(python_exe)
    key = (f"schema={_GV_CACHE_SCHEMA}|gv={gv_version}"
           f"|T={T:.4f}|qs={qs}|cutoff={float(cutoff):.2f}|qh={bool(qh)}"
           f"|invert={' '.join(invert_args) or 'none'}")
    mem_key = (str(freq_out.resolve()), st.st_mtime_ns, st.st_size, key)
    with _GV_CACHE_LOCK:
        hit = _GV_MEM_CACHE.get(mem_key)
    if hit is not None:
        return dict(hit)
    disk = _gv_disk_cache_load(freq_out, st)
    if key in disk:
        res = {**null, **disk[key]}
        with _GV_CACHE_LOCK:
            _GV_MEM_CACHE[mem_key] = res
        return dict(res)

    res = _run_goodvibes_uncached(freq_out, T, cutoff, qs, qh, python_exe, null)
    if res.get("ok"):
        with _GV_CACHE_LOCK:
            _GV_MEM_CACHE[mem_key] = res
        _gv_disk_cache_store(freq_out, st, key, res, python_exe)
    return dict(res)


# It is included in the cache key (not only in the blob) so that a change
# in behavior invalidates ALL the old entries unambiguously,
# even if _gv_disk_cache_store merges them with an existing blob of the
# same freq.out. Bump when what is passed to GoodVibes changes.
# v2: -t -> --temp (GoodVibes 4.x ignores -t via parse_known_args and
# always computes at 298.15 K).
_GV_CACHE_SCHEMA = 2

_GV_CACHE_LOCK = threading.Lock()
_GV_MEM_CACHE: dict = {}
_GV_IMPORTABLE: dict[str, bool] = {}
_GV_VERSION: dict[str, Optional[str]] = {}


def _gv_importable(python_exe: str) -> bool:
    if python_exe not in _GV_IMPORTABLE:
        try:
            r = subprocess.run([python_exe, "-c", "import goodvibes"],
                               capture_output=True, timeout=10, check=False)
            _GV_IMPORTABLE[python_exe] = r.returncode == 0
        except (subprocess.TimeoutExpired, OSError):
            _GV_IMPORTABLE[python_exe] = False
    return _GV_IMPORTABLE[python_exe]


def _gv_cache_path(freq_out: Path) -> Path:
    return freq_out.with_name(freq_out.name + ".gv_cache.json")


def _gv_disk_cache_load(freq_out: Path, st) -> dict:
    try:
        blob = json.loads(_gv_cache_path(freq_out).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    if blob.get("freq_mtime_ns") != st.st_mtime_ns or blob.get("freq_size") != st.st_size:
        return {}
    return blob.get("entries", {})


def _gv_disk_cache_store(freq_out: Path, st, key: str, res: dict, python_exe: str) -> None:
    path = _gv_cache_path(freq_out)
    version = _gv_version_str(python_exe)
    with _GV_CACHE_LOCK:
        try:
            blob = json.loads(path.read_text(encoding="utf-8"))
            if blob.get("freq_mtime_ns") != st.st_mtime_ns or blob.get("freq_size") != st.st_size:
                blob = {}
        except (OSError, ValueError):
            blob = {}
        blob.update(freq_mtime_ns=st.st_mtime_ns, freq_size=st.st_size, goodvibes=version)
        blob.setdefault("entries", {})[key] = res
        try:
            jobio.atomic_write(path, json.dumps(blob, indent=1, default=str))
        except OSError as e:
            logging.getLogger("maaqc").debug(f"could not write {path}: {e}")


def _gv_version_str(python_exe: str) -> Optional[str]:
    if python_exe not in _GV_VERSION:
        try:
            r = subprocess.run(
                [python_exe, "-c",
                 "import importlib.metadata as m; print(m.version('goodvibes'))"],
                capture_output=True, text=True, encoding="utf-8", errors="replace",
                timeout=10, check=False)
            _GV_VERSION[python_exe] = r.stdout.strip() or None
        except (subprocess.TimeoutExpired, OSError):
            _GV_VERSION[python_exe] = None
    return _GV_VERSION[python_exe]


def _run_goodvibes_uncached(freq_out: Path, T: float, cutoff: float, qs: str,
                            qh: bool, python_exe: str, null: dict) -> dict:
    """Actual execution of GoodVibes (without cache) — see run_goodvibes()."""
    cmd = [
        # ABSOLUTE path: GoodVibes runs with cwd in a temporary directory,
        # so a relative path (e.g. from `collect`) was not found.
        python_exe, "-m", "goodvibes.GoodVibes", str(freq_out.resolve()),
        "--qs", qs, "--freq_cutoff", str(cutoff), "--temp", str(T),
    ]
    if qh:
        cmd.append("--qh")
    cmd += _gv_invert_args(python_exe)

    try:
        with tempfile.TemporaryDirectory() as tmp:
            proc = subprocess.run(
                cmd, cwd=tmp, capture_output=True, text=True, timeout=180,
                encoding="utf-8", errors="replace", env=_gv_subprocess_env(),
            )
    except (subprocess.TimeoutExpired, OSError) as e:
        return {**null, "warning": (
            f"Failed to run goodvibes ({python_exe} -m goodvibes.GoodVibes): {e}"
        )}

    if proc.returncode != 0:
        stderr_tail = (proc.stderr or "").strip()[-400:]
        return {**null, "warning": (
            f"goodvibes ({python_exe}) finished with returncode={proc.returncode}. "
            f"{stderr_tail}"
        )}

    stdout = proc.stdout or ""
    parsed = _parse_goodvibes_table(stdout, freq_out.stem)
    if parsed is None:
        stdout_tail = stdout.strip()[-600:]
        return {**null, "warning": (
            f"Could not parse the goodvibes output table for "
            f"{freq_out.name}. Output (tail):\n{stdout_tail}"
        )}

    scf_energy = parsed.get("E")
    ZPE        = parsed.get("ZPE")
    G_qh       = parsed.get("qh-G(T)")
    G_harm     = parsed.get("G(T)")
    if scf_energy is None or G_qh is None or G_harm is None:
        return {**null, "warning": (
            "goodvibes did not report E / G(T) / qh-G(T) columns in the table "
            "(freq.out possibly incomplete or malformed)."
        )}

    # Pure harmonic enthalpy: always the standard H column.
    H_harm = parsed.get("H")
    H_corr_harmonic = (H_harm - scf_energy) if H_harm is not None else None

    # Quasi-harmonic enthalpy: qh-H column (Head-Gordon) if --qh is
    # active; if not, GoodVibes does not damp the enthalpy and
    # H_corr_qh == H_corr_harmonic.
    H_qh = parsed.get("qh-H") if "qh-H" in parsed else H_harm
    H_corr_qh = (H_qh - scf_energy) if H_qh is not None else None

    # T.S / T.qh-S already come multiplied by T; S is recovered by dividing by T.
    T_S    = parsed.get("T.S")
    T_qh_S = parsed.get("T.qh-S")
    S_total_harmonic = (T_S / T) if T_S is not None else None
    S_total_qh       = (T_qh_S / T) if T_qh_S is not None else None

    n_imag = 0
    m = re.search(r"(\d+)\s+imaginary frequenc", stdout, re.IGNORECASE)
    if m:
        n_imag = int(m.group(1))

    G_corr_harmonic = G_harm - scf_energy
    G_corr_qh       = G_qh - scf_energy

    return {
        "scf_energy":         scf_energy,
        "ZPE":                ZPE,
        "n_imag":             n_imag,
        "ok":                 True,
        "warning":            None,
        "G_corr_harmonic":    G_corr_harmonic,
        "H_corr_harmonic":    H_corr_harmonic,
        "S_total_harmonic":   S_total_harmonic,
        "G_total_harmonic":   G_harm,
        "G_corr_qh":          G_corr_qh,
        "H_corr_qh":          H_corr_qh,
        "S_total_qh":         S_total_qh,
        "G_total_qh":         G_qh,
        # backward-compatible aliases (= *_qh, previous "goodvibes" behaviour)
        "G_corr":               G_corr_qh,
        "H_corr":               H_corr_qh,
        "S_total":              S_total_qh,
        "qh_gibbs_free_energy": G_qh,
    }


def _parse_goodvibes_table(stdout: str, structure_stem: str) -> Optional[dict]:
    """
    Parses the results table that GoodVibes prints to stdout, in the
    style:

          Structure              E        ZPE              H        T.S     T.qh-S           G(T)        qh-G(T)
        ────────────────────────────────────────────────────────────────────────────────────────────────────────
             freq         -100.000000   0.100000    -99.890000   0.035000   0.034000    -99.925000    -99.924000
        ────────────────────────────────────────────────────────────────────────────────────────────────────────

    Returns a dict {column_name: float_value} for the row whose
    "Structure" column matches `structure_stem` (file name without
    extension; in the pipeline's convention it is always "freq", since
    the file is conf_NNN/freq.out), or None if the table does not appear or
    could not be parsed.

    NOTE: GoodVibes prepends a single-column status marker
    (appears as a bullet/checkmark, e.g. a lone "o") BEFORE the
    structure name in each data row:

        o     freq         -100.000000   0.100000   ...

    If it were assumed that the structure is always the first token, that
    "o" would shift the column count by one and the row would be discarded
    for "not matching" the header — silently, without failing with a
    clear error. That is why `structure_stem` is searched for at whatever
    position it is within the tokens, and the values immediately after it are taken.
    """
    lines = stdout.splitlines()
    header_tokens = None
    header_idx = None
    for i, line in enumerate(lines):
        if "Structure" in line and "G(T)" in line:
            header_tokens = re.split(r"\s{2,}", line.strip())
            header_idx = i
            break
    if header_tokens is None:
        return None

    n_values = len(header_tokens) - 1  # numeric columns after "Structure"

    for line in lines[header_idx + 1:]:
        stripped = line.strip()
        if not stripped or set(stripped) <= {"─", "-", "_"}:
            continue
        tokens = stripped.split()
        if structure_stem not in tokens:
            continue
        idx = tokens.index(structure_stem)
        value_tokens = tokens[idx + 1:]
        if len(value_tokens) != n_values:
            continue
        values: dict = {"Structure": structure_stem}
        for key, val in zip(header_tokens[1:], value_tokens):
            try:
                values[key] = float(val)
            except ValueError:
                values[key] = val
        return values

    return None


def get_thermochem(
    freq_out: Path,
    T: float = core.T_STD,
    source: str = "harmonic",
    gv_cutoff: float = config.GV_CUTOFF,
    gv_qs: str = config.GV_QS,
    gv_qh: bool = config.GV_QH,
) -> dict:
    """
    Single wrapper to obtain G_corr, with two interchangeable sources that
    now share the SAME GoodVibes run on the same freq.out
    (see run_goodvibes()) — they only differ in which columns of that table they use:

      source="harmonic"  → GoodVibes T.S / G(T) columns
                            (pure RRHO, NEVER damped by the cutoff)
      source="goodvibes" → GoodVibes T.qh-S / qh-G(T) columns
                            (Grimme's mRRHO, damped with gv_cutoff)

    Before, "harmonic" came from rc_parse_thermochem() (ORCA's
    THERMOCHEMISTRY block, which already comes with `Quasi RRHO = True` and
    its own internal cutoff ~1 cm⁻¹) while "goodvibes" came from a separate
    calculation — two different, not comparable data sources. This function no longer uses
    rc_parse_thermochem().

    Always returns the shape of rc_parse_thermochem() (E_elec_freq, ZPE,
    H_corr, TS_total, S_total, G_corr, G_total_freq, T_parsed, n_imag, ok),
    plus "source" and "warning" for traceability. This allows
    collect_mol_data(), _state_G_total_direct() and compute_pka() to use
    the same interface regardless of the source.
    """
    if source not in ("harmonic", "goodvibes"):
        raise ValueError(f"source must be 'harmonic' or 'goodvibes', not {source!r}")

    gv = run_goodvibes(freq_out, T=T, cutoff=gv_cutoff, qs=gv_qs, qh=gv_qh)

    if source == "harmonic":
        S_total  = gv.get("S_total_harmonic")
        TS_total = (T * S_total) if S_total is not None else None
        return {
            "E_elec_freq":  gv.get("scf_energy"),
            "ZPE":          gv.get("ZPE"),
            "H_corr":       gv.get("H_corr_harmonic"),
            "TS_total":     TS_total,
            "S_total":      S_total,
            "G_corr":       gv.get("G_corr_harmonic"),
            "G_total_freq": gv.get("G_total_harmonic"),
            "T_parsed":     T,
            "n_imag":       gv.get("n_imag", 0),
            "ok":           gv.get("ok", False),
            "source":       "harmonic",
            "warning":      gv.get("warning"),
        }

    # source == "goodvibes"
    S_total  = gv.get("S_total_qh")
    TS_total = (T * S_total) if S_total is not None else None
    return {
        "E_elec_freq":  gv.get("scf_energy"),
        "ZPE":          gv.get("ZPE"),
        "H_corr":       gv.get("H_corr_qh"),
        "TS_total":     TS_total,
        "S_total":      S_total,
        "G_corr":       gv.get("G_corr_qh"),
        "G_total_freq": gv.get("G_total_qh"),
        "T_parsed":     T,
        "n_imag":       gv.get("n_imag", 0),
        "ok":           gv.get("ok", False),
        "source":       "goodvibes",
        "warning":      gv.get("warning"),
    }
