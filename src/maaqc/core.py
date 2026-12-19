"""maaqc.core -- shared constants and lazy numpy/pandas/ase imports (leaf module)."""
from __future__ import annotations

import math
import os
import re
import shutil
from pathlib import Path
from typing import Optional


# ── Unit conversion ───────────────────────────────────────────────────
HARTREE_TO_KCAL = 627.5094740631
R_KCAL          = 1.9872041e-3     # kcal/(mol·K) — ideal gas constant
LN10            = 2.302585093

# ── Analysis temperatures ─────────────────────────────────────────────────
#   250.0 K  — Antarctic WAP ocean minimum (winter)
#   274.15 K — Antarctic ocean surface mean temperature (FAE target)
#   298.15 K — IUPAC standard condition
#   310.0 K  — human physiological temperature
TEMPS_K     = [250.0, 274.15, 298.15, 310.0]
TEMP_LABELS = ["250K", "274K", "298K", "310K"]
T_STD       = 298.15               # K — reference temperature for pKa

# ── pKa cycle constants (all at 298.15 K) ───────────────────────────
G_HPLUS_GAS   = -6.28      # kcal/mol  G(H⁺, gas)        Tissandier et al. 1998
DG_SOLV_HPLUS = -265.9     # kcal/mol  ΔG_solv(H⁺)       Kelly et al. 2006
DG_CONC_CORR  = 1.894      # kcal/mol  δG_conc 1 atm→1 M  RT·ln(24.5)

# ── T dependence of the proton constants ────────────────────────────
# The three constants above are values at 298.15 K. The pKa(T) scan
# (250–310 K) used them fixed, so only G_corr and RT·ln10 varied with T
# -- at 250 K that biased the pKa by ≈ −0.7 units. For H⁺ (ideal
# monoatomic gas, no internal degrees of freedom) both parts have a closed form:
#     H(T) = 5/2·RT,   S(T) = S°₂₉₈ + 5/2·R·ln(T/298.15)   (Sackur–Tetrode at constant P)
#     δG_conc(T) = RT·ln(R'T / 1 atm · 1 M) = RT·ln(0.082057·T)
# Both functions return EXACTLY the constants above at 298.15 K
# (they are anchored to them), so results at T_STD do not change.
# ΔG_solv(H⁺) has no comparable tabulated T dependence: it is kept
# at the Kelly 2006 value (298 K) and declared as an approximation.
R_LATM = 0.082057366       # L·atm/(mol·K)
S_HPLUS_GAS_298 = (2.5 * R_KCAL * T_STD - G_HPLUS_GAS) / T_STD   # kcal/(mol·K) ≈ 26.0 cal


def g_hplus_gas(T: float = T_STD) -> float:
    """G(H⁺, gas, 1 atm) at temperature T [kcal/mol]."""
    S = S_HPLUS_GAS_298 + 2.5 * R_KCAL * math.log(T / T_STD)
    return 2.5 * R_KCAL * T - T * S


def dg_conc_corr(T: float = T_STD) -> float:
    """δG_conc 1 atm → 1 M at temperature T [kcal/mol]."""
    return DG_CONC_CORR + (R_KCAL * T * math.log(R_LATM * T)
                           - R_KCAL * T_STD * math.log(R_LATM * T_STD))


def g_hplus_aq(T: float = T_STD) -> float:
    """G(H⁺, aq, 1 M) = G_gas(T) + δG_conc(T) + ΔG_solv(H⁺) [kcal/mol]."""
    return g_hplus_gas(T) + dg_conc_corr(T) + DG_SOLV_HPLUS


SUBDIR_FREQ    = "03_freq_anal"  # analytic Hessian, DEFGRID2
SUBDIR_FREQ_LEGACY = "03_numfreq"  # read-only fallback: numerical Hessian, Grid 4 (older runs)
FREQ_SUBDIRS_READ: set = set()     # freq stage dirs actually read in this process


_FREQ_LEGACY_WARNED: set = set()


def freq_out_file(mol_dir: Path, conf_id: str, locate=None) -> Path:
    """freq.out of conf_id under mol_dir/SUBDIR_FREQ. If it is absent there
    but present under the legacy SUBDIR_FREQ_LEGACY (older runs),
    return that one and warn naming the directory used. `locate(stage) -> Path`
    replaces the plain mol_dir/stage/conf_id/freq.out lookup (collect uses it
    for its conf_5 == conf_005 matching). If neither exists, the SUBDIR_FREQ
    path is returned, so callers fail exactly as before."""
    if locate is None:
        locate = lambda stage: mol_dir / stage / conf_id / "freq.out"  # noqa: E731
    f = locate(SUBDIR_FREQ)
    if f.exists():
        FREQ_SUBDIRS_READ.add(SUBDIR_FREQ)
        return f
    legacy = locate(SUBDIR_FREQ_LEGACY)
    if legacy.exists():
        # Warn once per molecule, not once per conformer and read site.
        if mol_dir not in _FREQ_LEGACY_WARNED:
            _FREQ_LEGACY_WARNED.add(mol_dir)
            import warnings
            warnings.warn(f"[freq] {mol_dir.name}: no {SUBDIR_FREQ}/ output for {conf_id} "
                          f"(and possibly others), reading legacy {SUBDIR_FREQ_LEGACY}/",
                          stacklevel=2)
        FREQ_SUBDIRS_READ.add(SUBDIR_FREQ_LEGACY)
        return legacy
    return f
SUBDIR_SP      = "04_sp"
SUBDIR_SP_GAS  = "04b_sp_gas"  # gas-phase SPs (no CPCM) for the pKa cycle
SUBDIR_SP_SMD  = "04c_sp_smd"  # SPs with SMD(water) instead of CPCM(water) [--spsmd]

# ── Stage subdirectories under runs/<mol>/ ────────────────────────────
# They live here, the one place every module can import without a cycle.
SUBDIR_CREST           = "01_crest"
SUBDIR_CENSO_PRESCREEN = "01b_censo_prescreen"
SUBDIR_OPT             = "02_opt"
SUBDIR_TDDFT           = "05_tddft"
SUBDIR_SP_NROOT        = "06_sp_nroot"
ADC2_SUBDIR    = "07_adc2"   # subfolder under runs/<mol>/

# Pipeline subfolder where each conformer's wavefunction lives
# (the .gbw used for the ESP analysis is the one from the TDDFT stage: runs/<mol>/05_tddft/conf_XXX/)
ESP_SOURCE_SUBDIR = SUBDIR_TDDFT

# Subfolder created inside each conf_xxx to avoid cluttering 05_tddft/
ESP_SUBDIR        = "esp_multiwfn"


class _LazyModule:
    """Proxy that imports the real module on first attribute access.

    Keeps `np`, `pd` and matplotlib out of startup: a `maaqc.py status`
    or a `--help` have no reason to load the whole scientific stack.
    Transparent to isinstance(), annotations (there is `from __future__
    import annotations`), and normal attribute access.
    """

    __slots__ = ("_name", "_mod")

    def __init__(self, name: str):
        object.__setattr__(self, "_name", name)
        object.__setattr__(self, "_mod", None)

    def _load(self):
        mod = object.__getattribute__(self, "_mod")
        if mod is None:
            import importlib
            mod = importlib.import_module(object.__getattribute__(self, "_name"))
            object.__setattr__(self, "_mod", mod)
        return mod

    def __getattr__(self, item):
        return getattr(self._load(), item)

    def __dir__(self):
        return dir(self._load())

    def __repr__(self):
        name = object.__getattribute__(self, "_name")
        state = "loaded" if object.__getattribute__(self, "_mod") else "lazy"
        return f"<_LazyModule {name!r} ({state})>"


np = _LazyModule("numpy")
pd = _LazyModule("pandas")


def read(*args, **kwargs):
    """Deferred ase.io.read (used by the CREST/OPT stage)."""
    from ase.io import read as _read
    return _read(*args, **kwargs)


def write(*args, **kwargs):
    """Deferred ase.io.write."""
    from ase.io import write as _write
    return _write(*args, **kwargs)


def _resolve_external_bin(name: str, env_var: str,
                           *legacy_env_vars: str) -> Optional[Path]:
    """Resolve an external program: `env_var` (or any of `legacy_env_vars`,
    checked in order, for backward compatibility), else PATH
    (`shutil.which`). None if neither finds anything -- the caller decides
    how to report that (no conda-env lookup, no
    hard-coded personal install paths).
    """
    for var in (env_var, *legacy_env_vars):
        raw = os.environ.get(var)
        if raw:
            return Path(raw)
    found = shutil.which(name)
    return Path(found) if found else None


# ─────────────────────────────────────────────
#  XYZ / ASE HELPERS
# ─────────────────────────────────────────────

def atoms_to_xyz_block(atoms) -> str:
    """Returns an ORCA-style coordinate block (* xyz ... *)."""
    lines = []
    for symbol, pos in zip(atoms.get_chemical_symbols(), atoms.get_positions()):
        lines.append(f"  {symbol:<4s}  {pos[0]:14.8f}  {pos[1]:14.8f}  {pos[2]:14.8f}")
    return "\n".join(lines)


def read_conformers(xyz_file: Path, nconf: int) -> list:
    """
    Reads up to `nconf` conformers from a CREST multi-XYZ.
    If the file has fewer than nconf structures, returns whatever is there
    without raising an exception.
    """
    try:
        all_conf = read(str(xyz_file), index=":")
        # ASE may return a single Atoms instead of a list if there is only one
        if not isinstance(all_conf, list):
            all_conf = [all_conf]
    except Exception as e:
        raise RuntimeError(f"Could not read {xyz_file}: {e}") from e

    if len(all_conf) < nconf:
        # Warn but continue with what's available
        import warnings
        warnings.warn(
            f"{nconf} conformers were requested but CREST only generated "
            f"{len(all_conf)}. All available ones will be used.",
            stacklevel=2,
        )
    return all_conf[:nconf]


def index_frames_by_conf_id(source_xyz: Path) -> dict[str, object]:
    """
    {CONF# → ase.Atoms} from a CREST/CENSO multi-XYZ. The single implementation
    of frame↔CONF# matching (there used to be three variants: the one in
    extract_conformers_by_id did not recognize extXYZ "CONF7=T" comments).
    Raises the ase.io.read exception if the file cannot be read.
    """
    frames = read(str(source_xyz), index=":")
    if not isinstance(frames, list):
        frames = [frames]
    ids = _extract_conf_ids_from_xyz(source_xyz)
    return {cid: frames[i] for i, cid in ids.items() if i < len(frames)}


def _extract_conf_ids_from_xyz(source_xyz: Path) -> dict[int, str]:
    """
    Reads the CREST/CENSO multi-XYZ and returns a dict {0-based index → CONF#}.

    Supports extXYZ ("CONF7=T ...") and plain ("CONF7  -100.000000") comments.
    If a frame has no CONF# token in the comment, it is omitted from the dict.

    Used by stage_opt to propagate the original CREST
    identification (CONF39, CONF29, etc.) to the ORCA working directories,
    avoiding the conf_001, conf_002, ... relabeling that erases traceability.
    """
    result: dict[int, str] = {}
    try:
        raw_lines = source_xyz.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return result

    frame_idx = 0
    line_idx  = 0
    n_atoms: Optional[int] = None

    while line_idx < len(raw_lines):
        stripped = raw_lines[line_idx].strip()
        if stripped.isdigit():
            nat = int(stripped)
            if n_atoms is None:
                n_atoms = nat
            if nat == n_atoms and line_idx + 1 < len(raw_lines):
                comment = raw_lines[line_idx + 1].strip()
                # extXYZ: "CONF7=T ..."
                m = re.search(r"(CONF\d+)=", comment)
                if m:
                    result[frame_idx] = m.group(1)
                else:
                    # plain: first token starting with CONF
                    for tok in comment.split():
                        if tok.startswith("CONF"):
                            result[frame_idx] = tok
                            break
                frame_idx += 1
                line_idx  += nat + 2
                continue
        line_idx += 1

    return result


# G(H⁺, aq) — TWO DIFFERENT CONVENTIONS, NOT INTERCHANGEABLE:
#
# 1) For the BORN CYCLE (gas + ΔG_solv separate):
#      G(H⁺,gas) = -6.28 kcal/mol      [Tissandier et al. 1998]
#      ΔG_solv(H⁺) = -265.9 kcal/mol   [Kelly, Cramer & Truhlar 2006]
#      δG_conc(1 atm→1 M) = +1.894 kcal/mol (ONCE, for Δn=+1)
#      implicit G(H⁺,aq) = -6.28 + 1.894 - 265.9 = -270.286 kcal/mol
#
# 2) For the DIRECT METHOD (only energies already in CPCM, no gas-phase SP):
#    The E_SP_CPCM(X) energies already include the molecule's solvation via
#    the continuum model, and the proton is treated with the SAME constant
#    G(H⁺,aq) = -270.286 kcal/mol as the Born cycle (see below). The
#    previous value (-264.61, Pliego & Riveros 2002) omitted G(H⁺,gas) and δG_conc and
#    shifted every pKa by ≈ +4.2 units (see G_HPLUS_AQ_PLIEGO_RIVEROS_LEGACY).

# G(H⁺, aq) CONSISTENT WITH THIS SCRIPT'S CYCLE (molar scale, 1 M, 298.15 K):
#
#   G(H⁺,aq) = G(H⁺,gas, 1 atm) + δG_conc(1 atm → 1 M) + ΔG_solv*(H⁺, 1 M → 1 M)
#            = -6.28 + 1.894 + (-265.9) = -270.286 kcal/mol
#
# The +δG_conc term is necessary because the reaction AH → A⁻ + H⁺ has
# Δn = +1: in ΔG_solv(A⁻) − ΔG_solv(AH) each species' δG_conc cancels,
# but H⁺ enters from the gas phase at 1 atm and must be converted to 1 M ONCE.
# Omitting it (old value −272.18) underestimates G(H⁺,aq) by 1.894 kcal/mol.
#
# SAME constant for 'born' and 'direct': in this script both methods
# reduce algebraically to  ΔG_aq = ΔG_total_aq(base − acid) + G(H⁺,aq)
# (the E_gas terms cancel, see the note on compute_pka_montecarlo()).
# If G(H⁺,aq) differed between methods, mixing them in the same pKa chain
# would add up two different proton reference scales.
G_HPLUS_AQ_BORN   = G_HPLUS_GAS + DG_CONC_CORR + DG_SOLV_HPLUS   # kcal/mol ≈ -270.286
G_HPLUS_AQ_DIRECT = G_HPLUS_AQ_BORN                              # kcal/mol ≈ -270.286

# Old value of the 'direct' method (Pliego & Riveros, JPCA 2002, 106, 7434).
# REFERENCE ONLY — NOT used in any calculation. Note: −264.61 appears to be a
# proton solvation energy (without the gas-phase term −6.28 nor the
# standard-state conversion +1.89), not a total G(H⁺,aq); verify against
# the original article before citing it as such. Using it as the total G(H⁺,aq) shifted
# every pKa by ≈ +4.2 units relative to the consistent constant.
G_HPLUS_AQ_PLIEGO_RIVEROS_LEGACY = -264.61

# Backward-compatible alias: do NOT use in new code, kept only in case something
# external imports G_HPLUS_AQ directly.
G_HPLUS_AQ = G_HPLUS_AQ_DIRECT
