"""maaqc.config -- runtime-overridable configuration: external-binary
resolution, project paths, CENSO/GoodVibes defaults, and the protonation-
state charge-inference helpers."""
from __future__ import annotations

import importlib.resources
import logging
import os
import sys
from pathlib import Path
from typing import Optional

from maaqc import core


# ── GoodVibes ────────────────────────────────────────────────────────────────
GV_QS        = "grimme"    # quasi-harmonic entropy: 'grimme' or 'truhlar'

# Without CENSO the CREST ensemble would reach OPT UNFILTERED (hundreds
# of conformers, or a selection different from the protocol's) and the
# result changes silently. By default this is a fatal error; only
# --allow-no-censo restores the old behavior (fail-open with a warning).
ALLOW_NO_CENSO = False

# crest_best.xyz (a single structure, the minimum) is NO LONGER a
# normal stage_crest candidate -- it is only used with --allow-crest-best,
# and is never copied to the canonical name crest_conformers.xyz (see stage_crest).
ALLOW_CREST_BEST = False

# If CENSO DID filter the ensemble but no Boltzmann weight can be
# read from its .out, the conformer selection for OPT must not fall back
# silently to select_nconf_auto -- it is an error unless --allow-nconf-fallback.
ALLOW_NCONF_FALLBACK = False

# ORCA/CREST/CENSO are resolved lazily (at first use, not
# at import time) via _resolve_orca_bin()/
# _resolve_crest_bin()/_resolve_censo_bin(). These globals stay the
# override point for tests and callers (None = "resolve from env/PATH");
# setting one of them directly, same as before, skips resolution.
ORCA_BIN:  Optional[Path] = None
CREST_BIN: Optional[Path] = None
CENSO_BIN: Optional[Path] = None


def _resolve_orca_bin() -> Path:
    """ORCA executable: MAAQC_ORCA, else the legacy PIPELINE_ORCA_BIN
    (e.g. a wrapper script), else
    shutil.which("orca"). Bare "orca" if nothing finds it, same
    fail-later-with-a-clear-message fallback as the other programs."""
    if ORCA_BIN is not None:
        return ORCA_BIN
    return (core._resolve_external_bin("orca", "MAAQC_ORCA", "PIPELINE_ORCA_BIN")
            or Path("orca"))


def _resolve_crest_bin() -> Path:
    """CREST executable: MAAQC_CREST, else shutil.which("crest")."""
    if CREST_BIN is not None:
        return CREST_BIN
    return core._resolve_external_bin("crest", "MAAQC_CREST") or Path("crest")


def _resolve_censo_bin() -> Path:
    """CENSO executable: MAAQC_CENSO, else shutil.which("censo")."""
    if CENSO_BIN is not None:
        return CENSO_BIN
    return core._resolve_external_bin("censo", "MAAQC_CENSO") or Path("censo")


def _find_paper_root(start: Optional[Path] = None) -> Path:
    """
    Resolves the project root directory without assuming any
    fixed path. Resolution order:

      1. PIPELINE_ROOT environment variable, if set.
      2. Walk up from `start` (or from the cwd if nothing is passed) looking
         for a project-root marker: a directory containing
         any of README.md, LICENSE, tasks.json, or a scripts/ folder.
      3. If no marker is found, the cwd is used as-is
         (reasonable fallback: running the pipeline from the project root
         still works without any configuration).

    The project can live on any machine/path, and --status walks the
    actual detected root.
    """
    env_root = os.environ.get("PIPELINE_ROOT")
    if env_root:
        return Path(env_root).expanduser().resolve()

    here = (start or Path.cwd()).resolve()
    # 1st pass: repo root (.git) -- a stray README.md in a
    # subfolder (e.g. of a molecule) no longer cuts the search short.
    for candidate in [here, *here.parents]:
        if (candidate / ".git").exists():
            return candidate
    markers = {"README.md", "LICENSE", "tasks.json", "scripts"}
    for candidate in [here, *here.parents]:
        if any((candidate / m).exists() for m in markers):
            return candidate
    return here


def _resolve_paper_root() -> Path:
    """PAPER_ROOT, resolved on first use (not at import). See _find_paper_root(). Still settable directly for tests/
    callers, same override pattern as ORCA_BIN et al."""
    if PAPER_ROOT is not None:
        return PAPER_ROOT
    return _find_paper_root()


def _resolve_tmpl_dirs() -> list:
    """TMPL_DIRS, resolved on first use so it reflects the cwd when
    get_template() actually runs, not the cwd of whoever imported maaqc."""
    if TMPL_DIRS is not None:
        return TMPL_DIRS
    return [Path.cwd() / "templates", _resolve_paper_root() / "templates"]


# PAPER_ROOT and everything derived from it are
# `None` by default and resolved on first use, not from the cwd of a plain
# `import maaqc` (pytest, a notebook, an external script); same override pattern as
# ORCA_BIN et al: a test/caller can still assign a concrete Path directly.
PAPER_ROOT: Optional[Path] = None
PIPE_WORK_ROOT: Optional[Path] = None               # alias, used only by print_status()
# templates/ and molecules.yml are looked up in the cwd (compatibility) and, if not
# found there, in the project root -- previously only the cwd, so the
# result depended on where the script was launched from.
TMPL_DIRS: Optional[list] = None
MULT       = 1                      # multiplicity is always 1
CREST_TIMEOUT_HOURS = 24.0          # CREST timeout (hours)
CENSO_TIMEOUT_HOURS = 24.0          # CENSO pre-screening timeout (hours)

# --censo-refine: besides prescreening + screening, CENSO
# runs optimization (r2SCAN-3c/CPCM, ANCOPT macrocycles) and refinement
# (ωB97X-D3/def2-TZVP SMD, 95 % Boltzmann). The ensemble that passes to OPT then
# comes from 3_REFINEMENT (r2SCAN-3c geometries), not from 1_SCREENING
# (CREST GFN2 geometries). See find_censo_result().
CENSO_REFINE = False

# censo2rc_screen/censo2rc_refine are resolved as package data, so the default does not depend on where maaqc was
# installed/launched from. CENSO_RC is set by _apply_censo_args() (default
# CENSO_SCREEN_RC, or CENSO_REFINE_RC with --censo-refine; --censo-rc
# overrides it); None here is just the initial value before parsing args.
# shortcut: importlib.resources.files() returns a Traversable, not
# necessarily a real filesystem path (it could be inside a zip); maaqc
# only supports regular (non-zip) installs, so converting it to a Path
# here is fine.
_PACKAGE_DATA_DIR = Path(importlib.resources.files("maaqc")) / "data"
CENSO_SCREEN_RC = _PACKAGE_DATA_DIR / "censo2rc_screen"
CENSO_REFINE_RC = _PACKAGE_DATA_DIR / "censo2rc_refine"
CENSO_RC: Optional[Path] = None
CENSO_TIMEOUT_HOURS_REFINE = 120.0  # P+S+O+R over ~200 confs of ~46 atoms takes days

# ── Charge convention by protonation-state suffix ────────────
# In all projects of the MAA series, the .xyz filename
# (its stem, regardless of the molecule prefix: A, SA, PA, mol_A...)
# ends in a letter that encodes the protonation state:
#
#   ...A  → cation       (+1)
#   ...B  → simple anion  (-1)
#   ...C  → dianion       (-2)
#   ...D  → neutral       ( 0)
#   ...R  → neutral       ( 0)   (reference form)
#
# This allows --charge to be inferred automatically from the file
# name, without having to pass it by hand on every run. --charge can
# still be given as an explicit override if something else needs to be forced.
STATE_CHARGE_MAP: dict[str, int] = {
    "A": 1,
    "B": -1,
    "C": -2,
    "D": 0,
    "R": 0,
}


def infer_charge_from_name(mol_name: str) -> Optional[int]:
    """
    Infers the formal charge from the molecule name (the .xyz
    stem), using STATE_CHARGE_MAP on the last letter of the name.

    Rules:
      - Only the LAST alphabetic letter of the stem is looked at (e.g. "SB" → 'B',
        "mol_A" → 'A', "P334R" → 'R', "MR" → 'R'). The prefix does not matter.
      - Trailing digits are ignored ("AB2" → 'B', "GB2" → 'B').
      - If the name does not end in a letter recognized in
        STATE_CHARGE_MAP (e.g. something like
        "MGLYVAL" with no state suffix), returns None: it cannot be
        inferred with confidence and the caller must ask for an explicit --charge.
      - Not case-sensitive: "b" and "B" are equivalent.

    Returns the inferred charge (int), or None if it could not be inferred.
    """
    if not mol_name:
        return None
    # Tautomers / numbered variants (AB2, GB2, ...): trailing digits
    # are ignored and the last letter is looked at. Previously 'AB2' returned None and fell
    # back to the default 0 (the wrong charge for an anion!).
    stem = mol_name.rstrip("0123456789")
    if not stem:
        return None
    last_char = stem[-1].upper()
    if not last_char.isalpha():
        return None
    return STATE_CHARGE_MAP.get(last_char)


def resolve_charge(mol_name: str, explicit_charge: Optional[int],
                    log: Optional[logging.Logger] = None) -> int:
    """
    Resolves the charge to use for `mol_name`, combining what the user
    passed explicitly via --charge (if they did) with the automatic
    suffix-based inference (infer_charge_from_name).

    Priority:
      1. If the user passed --charge explicitly (explicit_charge is not
         None), that value is used as-is -- it is a manual override and
         always wins. If there is also an inferred charge that does NOT
         match, a warning is logged (likely a typo) but what the user
         asked for is respected anyway.
      2. If --charge was not passed, the suffix-inferred charge is used.
      3. If --charge was not passed and nothing could be inferred, abort with
         sys.exit (previously this fell silently to charge 0).
    """
    inferred = infer_charge_from_name(mol_name)

    if explicit_charge is not None:
        if inferred is not None and inferred != explicit_charge:
            msg = (f"--charge {explicit_charge} was given explicitly, but "
                   f"the name '{mol_name}' suggests charge {inferred:+d} from its "
                   f"protonation-state suffix. Respecting --charge "
                   f"{explicit_charge} (manual override) -- verify that this is "
                   f"intentional.")
            log.warning(msg) if log else print(f"WARNING: {msg}", file=sys.stderr)
        return explicit_charge

    if inferred is not None:
        suffix = mol_name.rstrip("0123456789")[-1].upper()
        msg = f"Charge automatically inferred for '{mol_name}': {inferred:+d} (suffix '{suffix}')"
        log.info(msg) if log else print(msg)
        return inferred

    msg = (f"ERROR: could not infer the charge of '{mol_name}' from its name "
           f"(does not end in A/B/C/D/R) -- pass --charge explicitly.")
    if log:
        log.error(msg)
    sys.exit(msg)

# OMP_NUM_THREADS must reflect the
# threads that go to EACH parallel CENSO sub-job, not the whole
# pool -- CENSO freezes ENVIRON once and inherits it as-is in
# every concurrent sub-job it launches.
CENSO_OMP_MIN = 4    # same value passed to --omp-min in CENSO's CLI

RERUN_STALE: bool = False   # --rerun-stale in `maaqc.py run`

# WORK_ROOT is recomputed in main() from --mol as
#   PROJECT_ROOT / <MOL> / "runs"
# and each "state" (previously called mol_name throughout the code) is a
# subdirectory of WORK_ROOT: WORK_ROOT / <state> / 04_sp / conf_xxx / ...
RC_WORK_ROOT       = Path("runs")

PC_WORK_ROOT        = Path.cwd() / "runs"  # default; overridable with --work-root

# These values get overridden by --gv-cutoff/--gv-qh/--gv-qs in main().
GV_CUTOFF = 100.0      # cm⁻¹, frequency cutoff (GoodVibes default)
GV_QH     = False      # also apply the quasi-harmonic Head-Gordon
                        # correction to enthalpy (otherwise H is left harmonic)
