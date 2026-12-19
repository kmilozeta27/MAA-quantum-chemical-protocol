"""maaqc.orca_out -- ORCA output parsing and job-outcome checks."""
from __future__ import annotations

import logging
import os
import re
import shutil
from pathlib import Path
from typing import Optional

from maaqc import core


# ─────────────────────────────────────────────
#  SUCCESS VERIFICATION
# ─────────────────────────────────────────────

_ORCA_OK_MARK = b"ORCA TERMINATED NORMALLY"
_ORCA_TAIL_BYTES = 16384


def _read_tail(path: Path, nbytes: int = _ORCA_TAIL_BYTES) -> bytes:
    """Last `nbytes` of a file (without loading hundreds-of-MB outputs)."""
    with open(path, "rb") as f:
        f.seek(0, os.SEEK_END)
        f.seek(max(0, f.tell() - nbytes))
        return f.read()


def check_success(out_file: Path) -> bool:
    """Returns True if ORCA terminated normally.

    The marker is always at the end of the .out, so reading the tail is enough
    (previously the whole file was read, several times per job).
    """
    try:
        return _ORCA_OK_MARK in _read_tail(out_file)
    except OSError:
        return False


def check_opt_converged(out_file: Path) -> bool:
    """True if the OPT terminated normally AND the geometry converged.

    ORCA also terminates "normally" when it exhausts MaxIter without converging
    ("The optimization did not converge but reached the maximum number of
    optimization cycles"), so TERMINATED NORMALLY is not enough.
    """
    if not check_success(out_file):
        return False
    try:
        data = out_file.read_bytes()
    except OSError:
        return False
    return (b"THE OPTIMIZATION HAS CONVERGED" in data
            and b"did not converge" not in data)


_FREQ_LINE_RE = re.compile(r"^\s*\d+:\s+(-?\d+\.\d+)\s+cm\*\*-1")

# METHODS §11: only a frequency more negative than
# -IMAG_TOL_CM1 counts as imaginary (small soft modes are treated as real, see GV_INVERT_IFREQ).
IMAG_TOL_CM1 = 20.0


def check_no_imaginary(out_file: Path) -> bool:
    """True if the LAST VIBRATIONAL FREQUENCIES block has no modes < -IMAG_TOL_CM1.

    A missing or unreadable .out returns False (previously it returned True, i.e.
    "no imaginaries" for a calculation that does not exist). Only the
    frequency block lines are looked at, not any "N: -x" line of the output.
    """
    try:
        text = out_file.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return False
    start = text.rfind("VIBRATIONAL FREQUENCIES")
    if start == -1:
        return False
    end = text.find("NORMAL MODES", start)
    block = text[start:end if end != -1 else None]
    for line in block.splitlines():
        m = _FREQ_LINE_RE.match(line)
        if m and float(m.group(1)) < -IMAG_TOL_CM1:
            return False
    return True


def extract_sp_energy(out_file: Path) -> Optional[float]:
    """Extracts the LAST 'FINAL SINGLE POINT ENERGY' from the .out (Hartree).
    In opt.out the first one is the initial geometry; the last one, the minimum."""
    if not out_file.exists():
        return None
    energy = None
    try:
        for line in out_file.read_text(encoding="utf-8", errors="replace").splitlines():
            if "FINAL SINGLE POINT ENERGY" in line:
                try:
                    energy = float(line.split()[-1])
                except ValueError:
                    pass
    except OSError:
        pass
    return energy


def extract_adc2_lambda(out_file: Path) -> Optional[tuple[float, float, float]]:
    """
    Extracts λmax (nm), E (eV) and fosc from an ADC(2)/ORCA output (nroots 1, S0→S1).

    Looks for the "ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS"
    block inside the "SPECTRUM FOR RIGHT TRANSITION MOMENTS" section — which is the
    standard reference for ADC(2) in ORCA — and reads the first data row
    (single computed root, transition 0-1A → 1-1A).

    Expected data line format:
        0-1A  ->  1-1A    <eV>   <cm-1>   <nm>   <fosc>   ...

    Returns:
        (lambda_nm, energy_eV, fosc)  if the data was found
        None                          if it could not be parsed

    Notes:
    - The ORCA ADC(2) output includes three tables (RIGHT, LEFT, LEFT-RIGHT).
      Only the RIGHT table is extracted (the first to appear), ignoring the others.
    - The first data line found is used: valid when nroots=1.
    - The header line pattern is robust to minor spacing changes.
    """
    if not out_file.exists():
        return None
    # An ADC(2) cut off by timeout leaves partial tables (e.g. the
    # wrong state) — without "TERMINATED NORMALLY" it is not trusted.
    if not check_success(out_file):
        return None

    # Data line pattern: at least 7 space-separated columns.
    # Columns: label_from -> label_to  eV  cm-1  nm  fosc  D2  DX  DY  DZ
    # Example:
    #   0-1A  ->  1-1A    3.500000   28229.4   354.2   0.400000000   4.60000  ...
    _data_re = re.compile(
        r"^\s*\S+\s+->\s+\S+"           # labels (e.g. "0-1A  ->  1-1A")
        r"\s+([\d.]+)"                   # group 1: energy in eV
        r"\s+[\d.]+\s+([\d.]+)"         # cm-1 (ignored), group 2: nm
        r"\s+([\d.]+)"                   # group 3: fosc
    )
    _right_header = "SPECTRUM FOR RIGHT TRANSITION MOMENTS"
    _abs_header   = "ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS"

    try:
        text = out_file.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None

    # Locate the RIGHT block (first occurrence) and look for the absorption table
    right_pos = text.find(_right_header)
    if right_pos == -1:
        return None

    # Inside the RIGHT block look for the table header line
    abs_pos = text.find(_abs_header, right_pos)
    if abs_pos == -1:
        return None

    # Advance line by line from the header to the first data row
    # (there is a sub-header line with "(eV) (cm-1) ..." and the "---" line)
    segment = text[abs_pos:]
    for line in segment.splitlines():
        m = _data_re.match(line)
        if m:
            try:
                energy_ev  = float(m.group(1))
                lambda_nm  = float(m.group(2))
                fosc       = float(m.group(3))
                return (lambda_nm, energy_ev, fosc)
            except ValueError:
                return None

    return None


def safe_copy(src: Path, dst: Path) -> bool:
    """
    Copies src → dst only if they are different files.
    Returns True if the copy was performed or was not necessary.
    Avoids SameFileError when CREST already writes the canonical name.
    """
    try:
        if src.resolve() == dst.resolve():
            return True
        shutil.copy(src, dst)
        return True
    except shutil.SameFileError:
        return True   # same file, nothing to do
    except OSError as e:
        logging.getLogger("maaqc").debug(f"safe_copy {src} → {dst}: {e}")
        return False


def _parse_charge_mult_from_sp_inp(sp_inp: Path) -> Optional[tuple[int, int]]:
    """
    Extracts (charge, mult) directly from the '* xyzfile {CHARGE} {MULT} ...' line
    already written in an existing sp.inp (04_sp/<conf_id>/sp.inp).

    Used by SP_GAS to guarantee it uses exactly the same charge/mult
    as the CPCM SP that originated it, regardless of the invocation mode
    (avoids misalignment with args.charge in batch mode, where each run
    — B, C, D, R — has its own charge).
    """
    m = re.search(r'^\*\s*xyzfile\s+(-?\d+)\s+(\d+)', sp_inp.read_text(encoding="utf-8"), re.MULTILINE)
    return (int(m.group(1)), int(m.group(2))) if m else None


def resolve_opt_xyz(opt_dir: Path) -> Optional[Path]:
    """
    ORCA 6 writes the optimized geometry as 'opt.xyz'.
    Previous versions used 'opt_opt.xyz'.
    This function looks for both names and returns whichever exists,
    always normalizing to 'opt_opt.xyz' via a copy if needed.
    Returns the path to opt_opt.xyz, or None if neither is found.
    """
    canonical  = opt_dir / "opt_opt.xyz"
    orca6_name = opt_dir / "opt.xyz"

    def _ok(p: Path) -> bool:
        try:
            return p.stat().st_size > 0
        except OSError:
            return False

    # If ORCA rewrote opt.xyz after the last normalization (OPT
    # redone or resumed), the canonical copy is stale: it gets refreshed.
    if _ok(orca6_name) and (not _ok(canonical)
                            or orca6_name.stat().st_mtime > canonical.stat().st_mtime):
        shutil.copy2(orca6_name, canonical)
        return canonical
    return canonical if _ok(canonical) else None


# ─────────────────────────────────────────────
#  PARSERS — individual and robust
# ─────────────────────────────────────────────

def parse_imaginary_freqs(freq_out: Path) -> list[float]:
    """Returns list of imaginary frequencies (cm⁻¹, negative values)."""
    imag = []
    if not freq_out.exists():
        return imag
    for line in freq_out.read_text(encoding="utf-8", errors="replace").splitlines():
        m = re.match(r"\s+\d+:\s+(-\d+\.\d+)\s+cm", line)
        if m:
            imag.append(float(m.group(1)))
    return imag


def parse_tddft_excitations(tddft_out: Path) -> list[dict]:
    """
    Parses excitations from the 'ABSORPTION SPECTRUM VIA TRANSITION
    ELECTRIC DIPOLE MOMENTS' block of the ORCA 6 TDDFT output.
    Format: state_label -> final_label   E_eV  E_cm-1  wl_nm  fosc ...
    """
    excitations = []
    if not tddft_out.exists():
        return excitations

    pattern = re.compile(
        r"^\s*\S+\s*->\s*(\d+)-\S+\s+"
        r"([\d.]+)\s+"        # E_eV
        r"[\d.]+\s+"          # E_cm-1 (ignored)
        r"([\d.]+)\s+"        # wavelength_nm
        r"([\d.]+)"           # fosc
    )
    in_block = False
    for line in tddft_out.read_text(encoding="utf-8", errors="replace").splitlines():
        if "ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS" in line:
            in_block = True
            continue
        if in_block:
            if "ABSORPTION SPECTRUM VIA TRANSITION VELOCITY DIPOLE MOMENTS" in line:
                break
            m = pattern.match(line)
            if m:
                excitations.append({
                    "state":         int(m.group(1)),
                    "E_eV":          float(m.group(2)),
                    "wavelength_nm": float(m.group(3)),
                    "fosc":          float(m.group(4)),
                })
    return excitations


def parse_crest_energies(conformers_xyz: Path) -> list[Optional[float]]:
    """
    Reads the GFN2-xTB energies embedded by CREST in the multi-XYZ.
    CREST writes the energy in Hartree in the comment line (line 2
    of each frame), typically as a lone negative float or
    preceded by 'Etot='.
    Returns a list with the energy of each frame (None if not parseable).
    """
    if not conformers_xyz.exists():
        return []

    energies: list[Optional[float]] = []

    # Try ASE first (more robust for multi-XYZ); ase is
    # imported lazily by read() -- ImportError (ase not installed) falls
    # through to the manual parser below, same as the old HAS_ASE flag.
    try:
        frames = core.read(str(conformers_xyz), index=":")
        if not isinstance(frames, list):
            frames = [frames]
        for atoms in frames:
            comment = atoms.info.get("comment", "")
            e = _parse_energy_from_comment(comment)
            energies.append(e)
        return energies
    except Exception:
        pass  # fall back to the manual parser

    # Fallback: manual line-by-line parser
    text = conformers_xyz.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if not line:
            i += 1
            continue
        try:
            natoms = int(line)
        except ValueError:
            i += 1
            continue
        if i + 1 < len(lines):
            comment = lines[i + 1]
            e = _parse_energy_from_comment(comment)
        else:
            e = None
        energies.append(e)
        i += natoms + 2  # skip the whole block
    return energies


def _parse_energy_from_comment(comment: str) -> Optional[float]:
    """Extracts energy from the comment line of a CREST XYZ frame."""
    comment = comment.strip()
    # Pattern "Etot= -123.456789"
    m = re.search(r"Etot[=\s]+([-\d.]+)", comment)
    if m:
        try:
            return float(m.group(1))
        except ValueError:
            pass
    # Lone negative float (classic CREST format)
    m = re.match(r"^\s*([-\d.]+)\s*$", comment)
    if m:
        try:
            return float(m.group(1))
        except ValueError:
            pass
    # xTB sometimes writes: "-123.456789 Eh"
    m = re.search(r"([-\d.]+)\s*Eh", comment)
    if m:
        try:
            return float(m.group(1))
        except ValueError:
            pass
    return None


# ─────────────────────────────────────────────
#  PARSERS  (extracted from results_collector.py,
#            without cross dependencies)
# ─────────────────────────────────────────────

def parse_theory_level(out_file: Path) -> Optional[str]:
    """
    Extracts the ORCA keywords line ('! functional basis CPCM ...') from the .out,
    as it appears echoed at the start of the calculation (line '|  1> ! ...').

    Used only for consistency diagnostics between states — NOT used
    for any numerical calculation. Returns None if not found.
    """
    if not out_file.exists():
        return None
    pat = re.compile(r"^\s*\|\s*1>\s*!\s*(.+)$")
    for line in out_file.read_text(encoding="utf-8", errors="replace").splitlines():
        m = pat.match(line)
        if m:
            return m.group(1).strip()
    return None


def parse_charge_mult_natoms(out_file: Path) -> dict:
    """
    Extracts total charge, multiplicity and number of atoms from an ORCA .out.

    Used to validate that the protonation states passed via
    --protonated/--neutral/--anion/--dianion/--zwitterion actually differ
    from each other in the expected way (Δq=-1/ΔN_atoms=-1 for a deprotonation,
    Δq=0/ΔN_atoms=0 for a tautomer pair) — see
    _validate_state_charges(). Without this check, a misaligned folder
    mapping (e.g. --anion pointing to the wrong state, or a
    best_conf that does not correspond to the geometry it is believed to be) is processed
    without complaint and produces a numerically valid but physically absurd pKa.

    Prioritizes the input echo line ('|  N> * xyz Q M'), which is
    exactly what was sent to ORCA. If it does not appear (e.g. geometry
    read from an external file instead of an inline xyz block), falls back to the
    SCF configuration section patterns ('Total Charge ... Charge
    ... N', 'Multiplicity ... Mult ... N').

    n_atoms is counted from the first
    'CARTESIAN COORDINATES (ANGSTROEM)' block of the file.

    Returns {"charge": int|None, "mult": int|None, "n_atoms": int|None}.
    """
    null = {"charge": None, "mult": None, "n_atoms": None}
    if not out_file.exists():
        return null
    try:
        lines = out_file.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return null

    charge: Optional[int] = None
    mult: Optional[int] = None
    n_atoms: Optional[int] = None

    # 1) Input echo: "|  N> * xyz Q M"
    pat_echo = re.compile(r"^\s*\|\s*\d+>\s*\*\s*xyz\s+(-?\d+)\s+(\d+)", re.IGNORECASE)
    for line in lines:
        m = pat_echo.match(line)
        if m:
            charge, mult = int(m.group(1)), int(m.group(2))
            break

    # 2) Fallback: SCF configuration block ("Total Charge ... N")
    if charge is None:
        pat_q = re.compile(r"Total Charge\s+Charge\s+\.+\s*(-?\d+)", re.IGNORECASE)
        for line in lines:
            m = pat_q.search(line)
            if m:
                charge = int(m.group(1))
                break
    if mult is None:
        pat_m = re.compile(r"Multiplicity\s+Mult\s+\.+\s*(\d+)", re.IGNORECASE)
        for line in lines:
            m = pat_m.search(line)
            if m:
                mult = int(m.group(1))
                break

    # 3) Number of atoms: first CARTESIAN COORDINATES (ANGSTROEM) block
    for idx, line in enumerate(lines):
        if "CARTESIAN COORDINATES (ANGSTROEM)" in line.upper():
            j = idx + 2  # skip header and '---...' separator line
            count = 0
            while j < len(lines) and lines[j].strip():
                count += 1
                j += 1
            n_atoms = count if count > 0 else None
            break

    return {"charge": charge, "mult": mult, "n_atoms": n_atoms}


def _validate_state_charges(
    data_a: dict,
    data_b: dict,
    dq_expected: int,
    dn_expected: int,
    label_a: str,
    label_b: str,
) -> list[str]:
    """
    Verifies that data_b differs from data_a by exactly dq_expected charge
    units and dn_expected atoms. Examples:
      - compute_pka(acid, base):              dq_expected=-1, dn_expected=-1
      - compute_tautomer_equilibrium(R, D):    dq_expected=0,  dn_expected=0

    Does not abort anything by itself: returns a list of messages. Messages
    that start with '❌' are fatal — the caller (compute_pka /
    compute_tautomer_equilibrium) treats them as an error and does NOT compute
    the pKa/equilibrium, instead of going ahead with a numerical result with no
    physical meaning. Messages without '❌' are informative (e.g. when the
    charge/number of atoms of one of the two states could not be parsed) and
    are only added to the warnings.
    """
    msgs: list[str] = []
    qa, qb = data_a.get("charge"), data_b.get("charge")
    na, nb = data_a.get("n_atoms"), data_b.get("n_atoms")

    if qa is None or qb is None:
        msgs.append(
            f"Could not verify charge between '{label_a}' and '{label_b}' "
            f"(charge not determined from the ORCA .out for at least one of "
            f"the two states). Manually verify that the expected charge "
            f"relation (Δq={dq_expected:+d}) is correct."
        )
    elif (qb - qa) != dq_expected:
        msgs.append(
            f"❌ INCONSISTENT CHARGE: '{label_a}' (q={qa:+d}) → '{label_b}' "
            f"(q={qb:+d}) implies Δq={qb - qa:+d}, but Δq={dq_expected:+d} "
            f"was expected. Check whether the folder mapping "
            f"(--protonated/--neutral/--anion/--dianion/--zwitterion) "
            f"corresponds to the state you think it is."
        )

    if na is None or nb is None:
        msgs.append(
            f"Could not verify atom count between '{label_a}' and '{label_b}' "
            f"(atom count not determined from the ORCA .out for at least one "
            f"of the two states). Manually verify that the expected relation "
            f"(ΔN={dn_expected:+d}) is correct."
        )
    elif (nb - na) != dn_expected:
        msgs.append(
            f"❌ INCONSISTENT ATOM COUNT: '{label_a}' (N={na}) → "
            f"'{label_b}' (N={nb}) implies ΔN={nb - na:+d}, but ΔN={dn_expected:+d} "
            f"was expected. Check whether the folder mapping "
            f"corresponds to the state you think it is, or whether the "
            f"representative conformer (best_conf) corresponds to the "
            f"expected geometry."
        )

    return msgs
