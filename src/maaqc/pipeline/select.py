"""maaqc.pipeline.select -- conformer selection: ensembles, RMSD/energy
filters, CREST post-processing and the per-molecule selection logic."""
from __future__ import annotations

from typing import Optional
from pathlib import Path
import functools
import json
import logging
import math
import re
import sys
import time

from maaqc import config
from maaqc import core
from maaqc import jobio
from maaqc import orca_out
from maaqc.pipeline import censo as pipeline_censo
from maaqc.pipeline import orca as pipeline_orca
from maaqc import runtime


# ─────────────────────────────────────────────
#  POST-CENSO BOLTZMANN FILTER
# ─────────────────────────────────────────────

def parse_boltzmann_weights(screening_out: Path) -> dict[str, float]:
    """
    Parses the Boltzmann weights from CENSO's 1_SCREENING.out.

    Returns dict {conf_id → weight%} (ej. {"CONF7": 41.71, "CONF290": 34.76}).
    Returns an empty dict if the file does not exist or could not be parsed.
    """
    if not screening_out.exists():
        return {}
    result: dict[str, float] = {}
    try:
        for line in screening_out.read_text(encoding="utf-8", errors="replace").splitlines():
            line = line.strip()
            m = re.match(
                r'^(CONF\d+)\s+'
                r'[\-\d.]+\s+'   # E(DFT)
                r'[\-\d.]+\s+'   # ΔGsolv
                r'[\-\d.]+\s+'   # GmRRHO
                r'[\-\d.]+\s+'   # Gtot
                r'[\-\d.]+\s+'   # ΔGtot
                r'([\d.]+)',        # Boltzmann weight %
                line,
            )
            if m:
                result[m.group(1)] = float(m.group(2))
    # It used to be `except Exception`, which also swallowed errors
    # unrelated to the parsing itself. read_text() can fail due to
    # OSError (permission, etc.); float() of a malformed regex group due to
    # ValueError. Those are the only ones expected here.
    except (OSError, ValueError):
        return {}
    return result


# ─────────────────────────────────────────────
#  BOLTZMANN FROM PRE-EXISTING SP ENERGIES
#  (DFT level of the SP itself, not xTB/DFT from CENSO prescreening — used
#  as the main selection criterion for --spsmd, see stage_sp_smd)
# ─────────────────────────────────────────────

def compute_boltzmann_from_energies(
    energies:    dict[str, float],
    temperature: float = 298.15,
) -> dict[str, float]:
    """
    Computes Boltzmann weights (%) from already-calculated electronic
    energies (Hartree) — typically the FINAL SINGLE POINT ENERGY from
    04_sp/conf_*/sp.out — instead of reusing CENSO's Boltzmann weight
    (which comes from prescreening xTB/DFT, a different level of theory).

    w_i = exp(-ΔE_i / R·T) / Σ_j exp(-ΔE_j / R·T),  ΔE_i = (E_i − E_min) in kcal/mol

    Args:
        energies    : {conf_id → electronic energy in Hartree}.
        temperature : temperature in K (default 298.15; use the same one as
                      --temperature to stay consistent with the rest of the
                      pipeline, e.g. 274.15 K in Antarctic runs).

    Returns {conf_id → weight%}, sortable by descending value. Empty dict
    if `energies` is empty.
    """
    if not energies:
        return {}

    e_min = min(energies.values())
    boltz_factors = {
        cid: math.exp(-((e - e_min) * core.HARTREE_TO_KCAL) / (core.R_KCAL * temperature))
        for cid, e in energies.items()
    }
    total = sum(boltz_factors.values())
    if total <= 0:
        return {cid: 0.0 for cid in energies}
    return {cid: 100.0 * f / total for cid, f in boltz_factors.items()}


def extract_sp_boltzmann_weights(
    sp_dirs:     list[Path],
    log:         logging.Logger,
    temperature: float = 298.15,
    stage_tag:   str   = "SP_SMD",
) -> dict[str, float]:
    """
    Extracts the Boltzmann weights of a set of conformers (e.g. all
    those that reached 04_sp/ with a successful SP) using their
    PRE-EXISTING SP energies (FINAL SINGLE POINT ENERGY from <conf_dir>/sp.out)
    instead of CENSO's Boltzmann weight from 1_SCREENING.out.

    This gives the Boltzmann weight at the real DFT level of the SP (the
    same one later used to weight spectra/observables) and serves as a
    more reliable selection criterion than CENSO's, whose level of theory
    (prescreening xTB/DFT) can underestimate the energy gap between
    conformers and let too many through.

    Fail-open per conformer: if sp.out is missing, did not finish well, or
    has no parseable energy, that conformer is excluded from the
    calculation (with a warning) instead of aborting the whole stage.

    Returns {conf_id → weight%} (empty if no conformer has a valid
    SP energy).
    """
    energies: dict[str, float] = {}
    for d in sp_dirs:
        out_file = d / "sp.out"
        if not orca_out.check_success(out_file):
            log.warning(f"[{stage_tag}-BOLTZMANN] {d.name}: sp.out missing or "
                        f"incomplete — excluded from the Boltzmann calculation")
            continue
        e = orca_out.extract_sp_energy(out_file)
        if e is None:
            log.warning(f"[{stage_tag}-BOLTZMANN] {d.name}: sp.out with no "
                        f"parseable energy — excluded from the Boltzmann calculation")
            continue
        energies[d.name] = e

    if not energies:
        log.warning(f"[{stage_tag}-BOLTZMANN] no conformer with valid "
                    f"SP energy — could not calculate Boltzmann from SP")
        return {}

    weights = compute_boltzmann_from_energies(energies, temperature=temperature)

    ranked = sorted(weights.items(), key=lambda x: -x[1])
    ranked_str = ", ".join(f"{cid}({w:.1f}%)" for cid, w in ranked)
    log.info(f"[{stage_tag}-BOLTZMANN] Boltzmann weights from pre-existing SP "
              f"energies (T={temperature:.2f} K), "
              f"{len(weights)} conf(s): {ranked_str}")

    return weights


def select_nconf_boltzmann(
    conformers_xyz: Path,
    screening_out:  Path,
    log:            logging.Logger,
    threshold:      float = 5.0,
    nconf_min:      int   = 3,          # = NCONF_MIN (defined further below)
) -> tuple[int, list[str]]:
    """
    Selects conformers from the post-CENSO ensemble with Boltzmann weight ≥ threshold%.

    Reads the Boltzmann weights from 1_SCREENING.out (computed by CENSO on
    GFN2-xTB geometries), filters by threshold and returns (nconf, conf_ids).

    The censo_ensemble_sorted.xyz ensemble can have comments in extXYZ
    format ("CONF7=T") or plain ("CONF7"); the CONF# token is extracted in both cases.

    Args:
        conformers_xyz : path to the post-CENSO ensemble (censo_ensemble_sorted.xyz).
        screening_out  : path to 1_SCREENING.out with the Boltzmann weights.
        log            : pipeline logger.
        threshold      : minimum percentage (default 5.0 → ≥5%).
        nconf_min      : guaranteed minimum number of conformers (default NCONF_MIN=3).

    Returns:
        (nconf, conf_ids) where conf_ids is the list sorted by descending
        Boltzmann weight. If the filter cannot be applied, returns (0, []) so
        that the caller falls back to automatic mode.
    """
    # ── Read Boltzmann weights ───────────────────────────────────────────────
    weights = parse_boltzmann_weights(screening_out)
    if not weights:
        log.warning(
            f"[NCONF-BOLTZMANN] could not read {screening_out.name} "
            f"— falling back to select_nconf_auto"
        )
        return 0, []

    # ── Extract CONF# from the XYZ ensemble ─────────────────────────────────
    # Supports extXYZ comments ("Properties=... CONF7=T pbc=...") and
    # plain ("CONF7" or "CONF7  -100.00").
    xyz_conf_ids: list[str] = []
    try:
        _lines   = conformers_xyz.read_text(encoding="utf-8", errors="replace").splitlines()
        _n_atoms = None
        _li      = 0
        while _li < len(_lines):
            _l = _lines[_li].strip()
            if _l.isdigit():
                _nat = int(_l)
                if _n_atoms is None:
                    _n_atoms = _nat
                if _nat == _n_atoms and _li + 1 < len(_lines):
                    _comment = _lines[_li + 1].strip()
                    # extXYZ: CONF7=T
                    _m = re.search(r'(CONF\d+)=', _comment)
                    if _m:
                        xyz_conf_ids.append(_m.group(1))
                    else:
                        # plain: first token starting with CONF
                        for _tok in _comment.split():
                            if _tok.startswith("CONF"):
                                xyz_conf_ids.append(_tok)
                                break
                    _li += _nat + 2
                    continue
            _li += 1
    except Exception as e:
        log.warning(
            f"[NCONF-BOLTZMANN] could not read {conformers_xyz.name}: {e} "
            f"— falling back to select_nconf_auto"
        )
        return 0, []

    if not xyz_conf_ids:
        log.warning(
            f"[NCONF-BOLTZMANN] no CONF# tokens found in "
            f"{conformers_xyz.name} — falling back to select_nconf_auto"
        )
        return 0, []

    # ── Filter by Boltzmann threshold ────────────────────────────────────────
    above  = [(cid, weights[cid]) for cid in xyz_conf_ids if weights.get(cid, 0.0) >= threshold]
    below  = [(cid, weights[cid]) for cid in xyz_conf_ids if 0 < weights.get(cid, 0.0) < threshold]
    no_wt  = [cid for cid in xyz_conf_ids if cid not in weights]

    # Sort by descending weight
    above.sort(key=lambda x: -x[1])

    # Guarantee nconf_min: if the threshold leaves < nconf_min, complete with the
    # best ones below the threshold until reaching nconf_min.
    selected = [cid for cid, _ in above]
    if len(selected) < nconf_min:
        below.sort(key=lambda x: -x[1])
        extras = [cid for cid, _ in below[: nconf_min - len(selected)]]
        selected += extras
        log.warning(
            f"[NCONF-BOLTZMANN] only {len(above)} conf(s) ≥ {threshold}% — "
            f"adding {len(extras)} extra conf(s) to guarantee "
            f"nconf_min={nconf_min}: {extras}"
        )

    nconf = len(selected)

    # ── Log summary ──────────────────────────────────────────────────────────
    above_str = ", ".join(
        f"{cid}({weights[cid]:.1f}%)" for cid, _ in above
    )
    log.info(
        f"[NCONF-BOLTZMANN] threshold={threshold}% → "
        f"{len(above)} conf(s) selected: {above_str}"
    )
    if below:
        log.info(
            f"[NCONF-BOLTZMANN] {len(below)} conf(s) below the threshold "
            f"(highest: {below[0][0]} {below[0][1]:.2f}%) — discarded"
        )
    if no_wt:
        log.warning(
            f"[NCONF-BOLTZMANN] {len(no_wt)} conf(s) without a weight in "
            f"{screening_out.name}: {no_wt} — discarded"
        )
    log.info(f"[NCONF-BOLTZMANN] → nconf={nconf} (nconf_min={nconf_min})")
    return nconf, selected


# ─────────────────────────────────────────────
#  AUTO-SELECTION OF CONFORMERS FOR OPT
# ─────────────────────────────────────────────

# Absolute limits (never violated)
NCONF_MIN = 3


# --spsmd: conformers are kept until summing >= SPSMD_CUMULATIVE_PCT % of
# Boltzmann weight (SP), plus any with weight > --spsmd-boltzmann-threshold.
# A high individual threshold (e.g. 20%) left states with only 1 conformer
# with SMD and the rest with E_sp_aq=NaN, biasing G_boltz up to RT·ln(1/f).
SPSMD_CUMULATIVE_PCT = 95.0


NCONF_MAX = 20


# GFN2-xTB energies in kcal/mol to define conformational windows
_WINDOW_SMALL  = 2.0   # flat landscape → generous coverage


_WINDOW_MEDIUM = 3.0   # intermediate decision range


_WINDOW_LARGE  = 5.0   # wide landscape → conservative bound


def select_nconf_auto(conformers_xyz: Path, log: logging.Logger) -> int:
    """
    Automatically decides how many conformers go to OPT based on the
    conformational landscape of the post-CENSO ensemble (GFN2-xTB energies,
    or relative to the minimum if they cannot be extracted).

    Heuristic by number of available conformers and energy spread:

        n_avail ≤ NCONF_MIN            → use all (= NCONF_MIN)
        n_avail ≤ NCONF_MAX            → use all (the ensemble is already small)
        n_avail > NCONF_MAX:
            spread ≤ _WINDOW_SMALL     → 5  (very flat landscape, many equivalent conf.)
            spread ≤ _WINDOW_MEDIUM    → 10 (moderate landscape)
            spread ≤ _WINDOW_LARGE     → 15 (wide landscape)
            spread > _WINDOW_LARGE     → 20 (maximum, very rugged landscape)

    The spread is computed from the energies in the comment of each XYZ
    frame (typical CREST/CENSO field). If they cannot be read, n_avail is
    used as a proxy and the conservative middle bound is chosen.

    Always returns a value in [NCONF_MIN, NCONF_MAX].
    """
    # ── Read ensemble ────────────────────────────────────────────────────────
    try:
        all_conf = core.read(str(conformers_xyz), index=":")
        if not isinstance(all_conf, list):
            all_conf = [all_conf]
        n_avail = len(all_conf)
    except Exception as e:
        log.warning(f"[NCONF-AUTO] could not read {conformers_xyz}: {e} "
                    f"— using nconf={NCONF_MIN}")
        return NCONF_MIN

    if n_avail == 0:
        log.warning("[NCONF-AUTO] empty ensemble — using nconf={NCONF_MIN}")
        return NCONF_MIN

    # Trivial case: all the available ones fit within the limit
    if n_avail <= NCONF_MAX:
        nconf = max(NCONF_MIN, n_avail)
        log.info(f"[NCONF-AUTO] {n_avail} conformers available ≤ {NCONF_MAX} "
                 f"— all go to OPT → nconf={nconf}")
        return nconf

    # ── Extract energies from each frame's comment ───────────────────────────
    # CREST writes the energy in Hartree on the comment line (line 2
    # of each XYZ block). ASE only exposes it in atoms.info for
    # extXYZ format (key=value); for plain XYZ the text must be read directly.
    #
    # The post-CENSO ensemble (censo_ensemble_sorted.xyz) has comments
    # "CONF7", "CONF1", etc. (without a numeric value): in that case the
    # energies cannot be extracted and n_avail is used as a proxy (see else branch below).
    energies_hartree: list[float] = []
    try:
        _raw_lines = conformers_xyz.read_text(encoding="utf-8", errors="replace").splitlines()
        _n_at = len(all_conf[0]) if all_conf else 0
        _fi = 0
        _li = 0
        while _li < len(_raw_lines) and _fi < len(all_conf):
            _l = _raw_lines[_li].strip()
            if _l.isdigit() and int(_l) == _n_at:
                _comment = _raw_lines[_li + 1].strip() if _li + 1 < len(_raw_lines) else ""
                # Look for the first numeric token in the comment
                for _tok in _comment.split():
                    try:
                        energies_hartree.append(float(_tok))
                        break
                    except ValueError:
                        continue
                _fi += 1
                _li += _n_at + 2
            else:
                _li += 1
    except Exception:
        # Fallback: atoms.info (works for extXYZ)
        for atoms in all_conf:
            e = atoms.info.get("energy") or atoms.info.get("Energy")
            if e is None:
                comment = atoms.info.get("comment", "") or atoms.info.get("description", "")
                for token in str(comment).split():
                    try:
                        e = float(token)
                        break
                    except ValueError:
                        continue
            if e is not None:
                try:
                    energies_hartree.append(float(e))
                except (TypeError, ValueError):
                    pass

    # ── Compute spread and choose nconf ─────────────────────────────────────
    if len(energies_hartree) >= 2:
        e_min = min(energies_hartree)
        e_max = max(energies_hartree)
        spread_kcal = (e_max - e_min) * core.HARTREE_TO_KCAL

        if spread_kcal <= _WINDOW_SMALL:
            nconf = 5
            tier  = f"spread={spread_kcal:.2f} kcal/mol ≤ {_WINDOW_SMALL} (flat landscape)"
        elif spread_kcal <= _WINDOW_MEDIUM:
            nconf = 10
            tier  = f"spread={spread_kcal:.2f} kcal/mol ≤ {_WINDOW_MEDIUM} (moderate)"
        elif spread_kcal <= _WINDOW_LARGE:
            nconf = 15
            tier  = f"spread={spread_kcal:.2f} kcal/mol ≤ {_WINDOW_LARGE} (wide)"
        else:
            nconf = 20
            tier  = f"spread={spread_kcal:.2f} kcal/mol > {_WINDOW_LARGE} (rugged)"

        log.info(
            f"[NCONF-AUTO] {n_avail} conformers available — {tier} "
            f"→ nconf={nconf} (limits: [{NCONF_MIN}, {NCONF_MAX}])"
        )
    else:
        # Without readable energies: if the ensemble is already small enough
        # (comes from CENSO pre-screening), take the maximum allowed or all of them.
        # Logarithmic heuristic only for large ensembles without energies.
        if n_avail <= NCONF_MAX * 2:
            # Post-CENSO ensemble without numeric energies (comments = CONF#):
            # take min(n_avail, NCONF_MAX) — it makes no sense to restrict further.
            nconf = min(n_avail, NCONF_MAX)
            log.warning(
                f"[NCONF-AUTO] {n_avail} conformers available — energies not readable "
                f"(post-CENSO ensemble); taking nconf={nconf} (min(n_avail, NCONF_MAX))"
            )
        else:
            ratio = math.log(n_avail) / math.log(100)  # 100 conf ≈ nconf_max
            nconf = int(NCONF_MIN + (NCONF_MAX - NCONF_MIN) * min(ratio, 1.0))
            log.warning(
                f"[NCONF-AUTO] {n_avail} conformers available — energies not readable; "
                f"using size heuristic → nconf={nconf}"
            )

    return max(NCONF_MIN, min(NCONF_MAX, nconf))


def stage_opt(conformers_xyz: Path, mol_dir: Path,
              charge: int, nconf: int, log: logging.Logger,
              conf_ids: Optional[list[str]] = None,
              expected_natoms: Optional[int] = None) -> list[Path]:
    """
    Stage 02_opt: DFT optimization of each conformer.
    `nconf` comes from select_nconf_auto() or select_nconf_boltzmann().

    Args:
        conf_ids : explicit list of CONF# to optimize (--boltzmann-threshold mode).
                   If specified, nconf is ignored and the corresponding frames
                   are selected from the ensemble. If None, the first
                   nconf frames are taken (classic behavior).
        expected_natoms : number of atoms each conformer MUST have,
                   derived from the base molecule (mol_xyz) that gave rise to
                   this mol_dir/charge. If specified and it does not match
                   the ensemble read, it aborts with RuntimeError instead of
                   silently continuing.

                   This validation exists because conformers_xyz, mol_dir and
                   charge arrive here as three independent values: nothing
                   prevents, at the orchestration level (e.g. when iterating
                   over several protonation states A/B/C/D/R), passing the
                   ensemble of one state with the charge of another. Neither
                   read_conformers() nor the Boltzmann mode check that on
                   their own — both take what they are given and trust that
                   it is already aligned. expected_natoms is the missing
                   lock: if it does not match, it is direct evidence of a
                   state/charge mix-up, and ORCA would fail at the SCF (or,
                   worse, converge to a geometry with no chemical sense)
                   instead of warning here.

    Runs OPT_BATCH_SIZE conformers in parallel (ThreadPoolExecutor),
    each with NPROCS cores and MAXCORE MB. Parallelism between conformers
    is perfect (there is no communication between jobs).

    Returns a list of successful directories.
    """
    if conf_ids:
        # Boltzmann mode: extract frames by CONF# from the ensemble
        # Supports extXYZ comments ("CONF7=T") and plain ("CONF7")
        _selection_mode = f"Boltzmann ({len(conf_ids)} conf(s): {', '.join(conf_ids)})"
        log.info(f"[OPT] optimizing {len(conf_ids)} conformers ({_selection_mode})")
        try:
            _frame_idx = core.index_frames_by_conf_id(conformers_xyz)
        except Exception as e:
            log.error(f"[OPT] could not read {conformers_xyz}: {e}")
            return []
        conformers = [_frame_idx[cid] for cid in conf_ids if cid in _frame_idx]
        _missing = [cid for cid in conf_ids if cid not in _frame_idx]
        if _missing:
            log.warning(f"[OPT] CONF# not found in the ensemble: {_missing}")
        # In Boltzmann mode, conf_ids already has the CONF# in descending weight order;
        # they are used directly as directory names for full traceability.
        _crest_labels: list[str] = [cid for cid in conf_ids if cid in _frame_idx]
    else:
        # Classic mode: first nconf frames
        log.info(f"[OPT] optimizing {nconf} conformers (selected automatically)")
        try:
            conformers = core.read_conformers(conformers_xyz, nconf)
        except RuntimeError as e:
            log.error(f"[OPT] could not read {conformers_xyz}: {e}")
            return []
        # Extract the CONF# from the XYZ for the first nconf frames
        _xyz_id_map = core._extract_conf_ids_from_xyz(conformers_xyz)
        _crest_labels = [_xyz_id_map.get(i, f"CONF{i+1}") for i in range(len(conformers))]
        if any(lbl.startswith("CONF") and not lbl[4:].isdigit() for lbl in _crest_labels):
            log.warning("[OPT] some frames have no CONF# in the comment; "
                        "using CONF<n> as fallback")

    if not conformers:
        log.error("[OPT] the conformers file is empty")
        return []

    # ── State/charge validation: the missing lock ────────────────────────
    # conformers_xyz, mol_dir and charge arrive here as
    # independent arguments. If at the orchestration level the ensemble
    # of one protonation state was crossed with the charge of another (e.g. when iterating
    # over A/B/C/D/R), nothing inside this function would detect it on its own:
    # read_conformers() does pure positional slicing and the Boltzmann mode
    # it only matches by CONF#, neither of the two knows what charge
    # the ensemble passed to it "should" have. If the caller knows the
    # expected atom count (derived from mol_xyz for this state),
    # we check it here and abort with a clear message instead of letting
    # ORCA fail at the SCF — or, worse, converge with no chemical sense.
    _actual_natoms = len(conformers[0])
    if any(len(c) != _actual_natoms for c in conformers):
        log.error(
            f"[OPT] the conformers read from {conformers_xyz} do not all "
            f"have the same number of atoms (expected {_actual_natoms} "
            f"according to the first frame). Corrupt or mixed ensemble."
        )
        return []
    if expected_natoms is not None and _actual_natoms != expected_natoms:
        raise RuntimeError(
            f"[OPT] STATE/CHARGE MISALIGNMENT detected: "
            f"conformers_xyz={conformers_xyz} has {_actual_natoms} atoms "
            f"per frame, but {expected_natoms} atoms were expected for "
            f"mol_dir={mol_dir} with charge={charge}. "
            f"This is exactly the kind of mix-up that produces geometries "
            f"like 'opt.inp with 46 atoms and the charge of a state with 49 "
            f"atoms': the conformers_xyz of one protonation state was "
            f"passed together with the charge of another. Check at the "
            f"orchestration level (the loop that iterates over states A/B/C/D/R) "
            f"that conformers_xyz, mol_dir and charge all correspond to the "
            f"same state before calling stage_opt()."
        )

    log.info(f"[OPT] {len(conformers)} conformers available — "
             f"batch {runtime.OPT_BATCH_SIZE}x{runtime.NPROCS} cores")
    log.info("[OPT] IDs CREST → dirs: "
             + "  ".join(f"{lbl}→conf_{lbl[4:]}" for lbl in _crest_labels))
    template   = pipeline_orca.get_template("opt")
    successful = []

    tasks_all = [
        {
            "conf_id":  f"conf_{crest_lbl[4:]}",      # CONF39 → conf_39
            "conf_dir": mol_dir / core.SUBDIR_OPT / f"conf_{crest_lbl[4:]}",
            "atoms":    atoms,
            "charge":   charge,
            "template": template,
            "nprocs":   runtime.NPROCS,
            "maxcore":  runtime.MAXCORE,
            "log":      log,
        }
        for crest_lbl, atoms in zip(_crest_labels, conformers)
    ]

    successful = pipeline_orca._run_batched(tasks_all, pipeline_orca._opt_worker, runtime.OPT_BATCH_SIZE, runtime.NPROCS,
                              log, "OPT", result_key="conf_dir")

    log.info(f"[OPT] {len(successful)}/{len(conformers)} conformers optimized")
    return successful


def _numfreq_restart_text(fresh_text: str) -> str:
    """NumFreq input with '%freq Restart true end' (derived from the current
    template, so it also works with a custom templates/numfreq.inp.tmpl)."""
    return re.sub(r"^(\*\s*xyzfile)", "%freq\n  Restart true\nend\n\n\\1",
                  fresh_text, count=1, flags=re.MULTILINE)


def _numfreq_worker(task: dict) -> dict:
    """
    Worker for one NumFreq (same pattern as _sp_worker).

    Restart: the freq_D*.res.Gradients of an interrupted run are only
    reused if they were calculated on the SAME geometry as the current
    OPT (xyz_sha1 in job.json, or the opt_opt.xyz copied in 03_numfreq/
    for runs prior to the manifest). If the OPT was redone, mixing them
    would give a Hessian of two different geometries: they are archived.
    """
    conf_id  : str            = task["conf_id"]
    opt_dir  : Path           = task["opt_dir"]
    freq_dir : Path           = task["freq_dir"]
    charge   : int            = task["charge"]
    template : str            = task["template"]
    nprocs   : int            = task["nprocs"]
    maxcore  : int            = task["maxcore"]
    log      : logging.Logger = task["log"]
    cpu_list : Optional[list[int]] = task.get("cpu_list")
    fail = {"conf_id": conf_id, "freq_dir": None, "success": False, "elapsed": 0.0}

    opt_xyz = orca_out.resolve_opt_xyz(opt_dir)
    if opt_xyz is None:
        log.warning(f"[NUMFREQ] {conf_id}: opt_opt.xyz not found — skipping")
        return fail

    freq_dir.mkdir(parents=True, exist_ok=True)
    out_file = freq_dir / "freq.out"
    inp_text = template.format(
        CHARGE=charge, MULT=config.MULT,
        NPROCS_NUMFREQ=nprocs, MAXCORE_NUMFREQ=maxcore,
    )

    restart_text = None
    if not orca_out.check_success(out_file) and jobio.has_numfreq_restart(freq_dir):
        grads = sorted(freq_dir.glob("freq_D*.res.Gradients"))
        prev  = jobio.read_manifest(freq_dir).get("xyz_sha1") or jobio.xyz_sha1(freq_dir / "opt_opt.xyz")
        if prev is not None and prev == jobio.xyz_sha1(opt_xyz):
            log.info(f"[NUMFREQ] {conf_id}: restart detected ({len(grads)} "
                     f"gradients from the same geometry) — enabling Restart true")
            restart_text = _numfreq_restart_text(inp_text)
        else:
            dest = jobio.archive_files(freq_dir, grads + [freq_dir / "opt_opt.xyz"],
                                 "stale_restart")
            log.warning(f"[NUMFREQ] {conf_id}: the partial gradients are from ANOTHER "
                        f"geometry (the OPT changed) — archived in {dest}; "
                        f"NumFreq from scratch")

    inp_file = jobio.prepare_orca_job(freq_dir, "freq.inp", inp_text, log, "NUMFREQ",
                                xyz_src=opt_xyz, write_text=restart_text)
    if inp_file is None:
        return fail

    t0      = time.time()
    env     = runtime.build_omp_env(nprocs, cpu_list=cpu_list)
    ok      = pipeline_orca.run_orca(inp_file, out_file, log, env=env, cpu_list=cpu_list)
    elapsed = (time.time() - t0) / 60
    if not ok:
        return {**fail, "elapsed": elapsed}

    if orca_out.check_no_imaginary(out_file):
        log.info(f"[NUMFREQ] {conf_id}: no imaginary frequencies > {orca_out.IMAG_TOL_CM1:g} cm⁻¹ ✓")
    else:
        log.warning(f"[NUMFREQ] {conf_id}: imaginary frequencies > {orca_out.IMAG_TOL_CM1:g} cm⁻¹ "
                    f"detected — included anyway (check by hand)")
        jobio.update_manifest(freq_dir, imaginary_freqs=True)
    return {"conf_id": conf_id, "freq_dir": freq_dir, "success": True, "elapsed": elapsed}


def stage_numfreq(opt_dirs: list[Path], mol_dir: Path,
                  charge: int, log: logging.Logger) -> list[Path]:
    """
    Stage SUBDIR_FREQ (03_freq_anal): frequencies with analytical DEFGRID2 Hessian.
    Uses NPROCS_NUMFREQ cores and MAXCORE_NUMFREQ MB/core per job, in batches of
    NUMFREQ_BATCH_SIZE jobs (whatever cores and RAM allow; on the reference laptop it is 1).
    Configurable via --nprocs-numfreq / --maxcore-numfreq or --cores.

    Each job is confined to its CPUs just like OPT/SP.
    Automatic and safe restart: see _numfreq_worker().
    """
    log.info(f"[NUMFREQ] calculating frequencies for {len(opt_dirs)} conformers "
             f"(batch {runtime.NUMFREQ_BATCH_SIZE}×{runtime.NPROCS_NUMFREQ} cores)")
    template = pipeline_orca.get_template("numfreq")
    tasks = [
        {
            "conf_id":  d.name,
            "opt_dir":  d,
            "freq_dir": mol_dir / core.SUBDIR_FREQ / d.name,
            "charge":   charge,
            "template": template,
            "nprocs":   runtime.NPROCS_NUMFREQ,
            "maxcore":  runtime.MAXCORE_NUMFREQ,
            "log":      log,
        }
        for d in opt_dirs
    ]
    successful = pipeline_orca._run_batched(tasks, _numfreq_worker, runtime.NUMFREQ_BATCH_SIZE,
                              runtime.NPROCS_NUMFREQ, log, "NUMFREQ", result_key="freq_dir",
                              allow_unpinned=True)
    log.info(f"[NUMFREQ] {len(successful)}/{len(opt_dirs)} completed")
    return successful


def stage_sp(freq_dirs: list[Path], mol_dir: Path,
             charge: int, log: logging.Logger,
             batch_size: int = 0,
             nprocs_per_job: Optional[int] = None,
             maxcore_per_job: Optional[int] = None) -> list[Path]:
    """
    Stage 04_sp: high-precision single point.
    Returns successful sp directories.

    batch_size=0  → uses global SP_BATCH_SIZE (normal mode: 3 jobs × 4 cores).
    batch_size>0  → explicit value (used with --parallel N).
    nprocs_per_job / maxcore_per_job override the NPROCS / MAXCORE globals
    for each parallel worker; if None, the current globals are used.
    """
    _batch   = batch_size if batch_size > 0 else runtime.SP_BATCH_SIZE
    _nprocs  = nprocs_per_job  if nprocs_per_job  is not None else runtime.NPROCS
    _maxcore = maxcore_per_job if maxcore_per_job is not None else runtime.MAXCORE

    log.info(f"[SP] single point for {len(freq_dirs)} conformers "
             f"(batch={_batch}, {_nprocs} cores/job)")
    template   = pipeline_orca.get_template("sp")
    successful = []

    n_batches = -(-len(freq_dirs) // _batch)   # ceiling division
    log.info(f"[SP] {len(freq_dirs)} SPs in {n_batches} batch(es) of ≤{_batch} "
             f"(active CPUs/batch: {_batch * _nprocs})")

    tasks_all = [
        {
            "conf_id":  d.name,
            "freq_dir": d,
            "charge":   charge,
            "template": template,
            "nprocs":   _nprocs,
            "maxcore":  _maxcore,
            "mol_dir":  mol_dir,
            "log":      log,
        }
        for d in freq_dirs
    ]

    successful = pipeline_orca._run_batched(tasks_all, pipeline_orca._sp_worker, _batch, _nprocs,
                              log, "SP", result_key="sp_dir")

    log.info(f"[SP] {len(successful)}/{len(freq_dirs)} completed")
    return successful


def stage_sp_gas(sp_dirs: list[Path], mol_dir: Path, log: logging.Logger,
                  batch_size: int = 0,
                  nprocs_per_job: Optional[int] = None,
                  maxcore_per_job: Optional[int] = None) -> list[Path]:
    """
    Stage 04b_sp_gas (OPTIONAL — requires --spgas): gas-phase single point
    (identical to the SP with CPCM(water) but without the CPCM block), on the
    same conformers and with the same geometry/charge/mult as an already
    successful 04_sp/<conf_id>/.

    Returns successful 04b_sp_gas/<conf_id>/ directories.

    batch_size=0  → uses global SP_BATCH_SIZE (shares resources with normal SP).
    nprocs_per_job / maxcore_per_job override the NPROCS / MAXCORE globals
    for each parallel worker; if None, the current globals are used.
    """
    _batch   = batch_size if batch_size > 0 else runtime.SP_BATCH_SIZE
    _nprocs  = nprocs_per_job  if nprocs_per_job  is not None else runtime.NPROCS
    _maxcore = maxcore_per_job if maxcore_per_job is not None else runtime.MAXCORE

    log.info(f"[SP_GAS] gas-phase single point for {len(sp_dirs)} conformers "
             f"(batch={_batch}, {_nprocs} cores/job)")
    template   = pipeline_orca.get_template("sp_gas")
    successful = []

    n_batches = -(-len(sp_dirs) // _batch)   # ceiling division
    log.info(f"[SP_GAS] {len(sp_dirs)} gas-phase SPs in {n_batches} batch(es) of ≤{_batch} "
             f"(active CPUs/batch: {_batch * _nprocs})")

    tasks_all = [
        {
            "conf_id":  d.name,
            "sp_dir":   d,
            "template": template,
            "nprocs":   _nprocs,
            "maxcore":  _maxcore,
            "mol_dir":  mol_dir,
            "log":      log,
        }
        for d in sp_dirs
    ]

    successful = pipeline_orca._run_batched(tasks_all, functools.partial(pipeline_orca._sp_solv_worker, kind="gas"), _batch, _nprocs,
                              log, "SP_GAS", result_key="sp_gas_dir")

    log.info(f"[SP_GAS] {len(successful)}/{len(sp_dirs)} completed")
    return successful


def _find_screening_out(mol_dir: Path,
                        censo_dir: Optional[Path] = None) -> Optional[Path]:
    """
    Looks for CENSO's .out with Boltzmann weights for mol_dir: the most
    advanced among 3_REFINEMENT, 2_OPTIMIZATION and 1_SCREENING (see find_censo_result).
    Returns None if none is parseable.

    censo_dir overrides the default mol_dir/01b_censo_prescreen (with
    --multitemp, the per-temperature subdirectory T{T:.2f}K/).
    """
    if censo_dir is None:
        censo_dir = mol_dir / core.SUBDIR_CENSO_PRESCREEN
    res = pipeline_censo.find_censo_result(censo_dir)
    if res is not None and parse_boltzmann_weights(res[0]):
        return res[0]
    return None


def _filter_dirs_by_boltzmann(
    conf_dirs: list[Path],
    mol_dir:   Path,
    log:       logging.Logger,
    threshold: float,
    stage_tag: str,
) -> list[Path]:
    """
    Filters conf_dirs (e.g. 04_sp/conf_*) keeping only the CONF# whose
    Boltzmann weight (from CENSO's 1_SCREENING.out, see _find_screening_out)
    is STRICTLY GREATER than threshold%. This is an additional per-state
    filter: each mol_dir/run (each state of the ensemble, e.g. each
    protonation species) is filtered independently, since conf_dirs and
    mol_dir always correspond to a single run/state.

    Fail-open: if there is no parseable 1_SCREENING.out (e.g. a run without
    CENSO screening) or if the filter leaves no conformer, it falls back
    to unfiltered conf_dirs, with a warning — so as not to block old runs
    or runs done without this data.
    """
    screening_out = _find_screening_out(mol_dir)
    if screening_out is None:
        log.warning(
            f"[{stage_tag}] no parseable 1_SCREENING.out found in "
            f"{mol_dir.name}/01b_censo_prescreen/ — cannot filter by "
            f"Boltzmann (>{threshold}%), using the {len(conf_dirs)} "
            f"available conformer(s) unfiltered"
        )
        return conf_dirs

    weights = parse_boltzmann_weights(screening_out)
    kept, dropped, no_wt = [], [], []
    for d in conf_dirs:
        w = weights.get(d.name)
        if w is None:
            no_wt.append(d.name)
        elif w > threshold:
            kept.append(d)
        else:
            dropped.append((d.name, w))

    if not kept:
        log.warning(
            f"[{stage_tag}] no conformer of {mol_dir.name} exceeds "
            f">{threshold}% Boltzmann — falling back to the "
            f"{len(conf_dirs)} unfiltered conformer(s)"
        )
        return conf_dirs

    kept_str = ", ".join(f"{d.name}({weights[d.name]:.1f}%)" for d in kept)
    log.info(
        f"[{stage_tag}] Boltzmann filter >{threshold}% ({mol_dir.name}): "
        f"{len(kept)}/{len(conf_dirs)} selected: {kept_str}"
    )
    if dropped:
        log.info(
            f"[{stage_tag}] {len(dropped)} conf(s) discarded below "
            f"the threshold: {[f'{cid}({w:.1f}%)' for cid, w in dropped]}"
        )
    if no_wt:
        log.warning(
            f"[{stage_tag}] {len(no_wt)} conf(s) without a weight in "
            f"{screening_out.name}, discarded: {no_wt}"
        )
    return kept


def _filter_dirs_by_sp_weights(
    conf_dirs: list[Path],
    weights:   dict[str, float],
    threshold: float,
    log:       logging.Logger,
    stage_tag: str,
    cumulative_pct: Optional[float] = None,
) -> list[Path]:
    """
    Filters conf_dirs using the Boltzmann weight computed from PRE-EXISTING
    SP energies (see extract_sp_boltzmann_weights) — unlike
    _filter_dirs_by_boltzmann, which uses CENSO's 1_SCREENING.out weight
    (prescreening xTB/DFT level, different and potentially less reliable).

    Criterion (union of two conditions):
      1. individual weight > `threshold` %  (minimum per conformer), and
      2. if `cumulative_pct` is not None: the highest-weight conformers
         until the ACCUMULATED weight is >= `cumulative_pct` % (the
         conformer that crosses the limit is included).

    The cumulative criterion avoids truncating the ensemble: with only an
    individual threshold, a single dominant conformer (e.g. 25%) left out
    the rest, which then ended up with E_sp_aq=NaN and was omitted from
    G_boltz, biasing the state up to RT·ln(1/f).

    Fail-open: if `weights` is empty or no conformer qualifies, returns
    conf_dirs unfiltered with a warning.
    """
    if not weights:
        log.warning(f"[{stage_tag}] no SP Boltzmann weights available — "
                    f"cannot filter, using the {len(conf_dirs)} unfiltered")
        return conf_dirs

    # Cumulative set (in decreasing weight order, only conf_dirs with weight)
    cum_keep: set[str] = set()
    if cumulative_pct is not None:
        ranked = sorted(
            ((d.name, weights[d.name]) for d in conf_dirs if d.name in weights),
            key=lambda x: -x[1],
        )
        acc = 0.0
        for name, w in ranked:
            cum_keep.add(name)
            acc += w
            if acc >= cumulative_pct:
                break

    kept, dropped, no_wt = [], [], []
    for d in conf_dirs:
        w = weights.get(d.name)
        if w is None:
            no_wt.append(d.name)
        elif w > threshold or d.name in cum_keep:
            kept.append(d)
        else:
            dropped.append((d.name, w))

    if not kept:
        log.warning(f"[{stage_tag}] no conformer exceeds >{threshold}% "
                    f"Boltzmann (SP) — falling back to the {len(conf_dirs)} unfiltered")
        return conf_dirs

    kept_w = sum(weights[d.name] for d in kept)
    crit = (f">{threshold}% individual ∪ cumulative ≥{cumulative_pct:g}%"
            if cumulative_pct is not None else f">{threshold}% individual")
    kept_str = ", ".join(f"{d.name}({weights[d.name]:.1f}%)" for d in kept)
    log.info(f"[{stage_tag}] Boltzmann filter (SP, pre-existing energies) "
              f"{crit}: {len(kept)}/{len(conf_dirs)} selected "
              f"(covering {kept_w:.1f}% of the weight): {kept_str}")
    if dropped:
        log.info(f"[{stage_tag}] {len(dropped)} conf(s) discarded below "
                  f"the criterion: {[f'{cid}({w:.1f}%)' for cid, w in dropped]}")
    if no_wt:
        log.warning(f"[{stage_tag}] {len(no_wt)} conf(s) without a computed SP weight, "
                    f"discarded: {no_wt}")
    return kept


def _collect_spsmd_selection(
    sp_dirs:           list[Path],
    mol_dir:           Path,
    log:               logging.Logger,
    boltzmann_min_pct: float = 5.0,
    temperature:       float = 298.15,
    cumulative_pct:    Optional[float] = SPSMD_CUMULATIVE_PCT,
) -> list[Path]:
    """
    Selects, for a given mol_dir/state, which conformers from sp_dirs
    (already successful 04_sp/conf_*/) should go to SP_SMD, and persists
    the result in 04c_sp_smd/sp_boltzmann_weights.json. It does NOT execute
    anything — it only decides (see _run_spsmd_execution for execution).

    The weight is computed FIRST from PRE-EXISTING SP energies
    (FINAL SINGLE POINT ENERGY from 04_sp/<conf_id>/sp.out, see
    extract_sp_boltzmann_weights and _filter_dirs_by_sp_weights) — at the
    real DFT level of the SP itself, not at CENSO's prescreening xTB/DFT
    level, which can underestimate the energy gap between conformers and
    let too many through (fail-open) when none exceeds the threshold at that level.

    Only if NO conformer has a parseable SP energy (edge case,
    should not happen with already successful sp_dirs) does it fall back to CENSO's
    Boltzmann filter (1_SCREENING.out, see _filter_dirs_by_boltzmann) as a
    fallback; and if there is no data there either, it runs on sp_dirs unfiltered.

    Returns the list of selected 04_sp/<conf_id>/ directories.
    """
    sp_boltzmann_weights = extract_sp_boltzmann_weights(
        sp_dirs, log, temperature=temperature, stage_tag="SP_SMD"
    )

    if sp_boltzmann_weights:
        selected_dirs = _filter_dirs_by_sp_weights(
            sp_dirs, sp_boltzmann_weights, threshold=boltzmann_min_pct,
            log=log, stage_tag="SP_SMD", cumulative_pct=cumulative_pct,
        )
    else:
        log.warning("[SP_SMD] no valid SP energies for Boltzmann — "
                    "falling back to CENSO's Boltzmann filter (1_SCREENING.out)")
        selected_dirs = _filter_dirs_by_boltzmann(
            sp_dirs, mol_dir, log, threshold=boltzmann_min_pct, stage_tag="SP_SMD"
        )

    if sp_boltzmann_weights:
        smd_root = mol_dir / core.SUBDIR_SP_SMD
        smd_root.mkdir(parents=True, exist_ok=True)
        weights_path = smd_root / "sp_boltzmann_weights.json"
        try:
            jobio.atomic_write(weights_path, json.dumps(
                {
                    "temperature_K":     temperature,
                    "source":            "04_sp/<conf_id>/sp.out (FINAL SINGLE POINT ENERGY)",
                    "threshold_pct":     boltzmann_min_pct,
                    "cumulative_pct":    cumulative_pct,
                    "weights_pct":       sp_boltzmann_weights,
                    "selected_conf_ids": [d.name for d in selected_dirs],
                },
                indent=2,
            ))
        except OSError as e:
            log.warning(f"[SP_SMD-BOLTZMANN] could not save {weights_path.name}: {e}")

    return selected_dirs


def _run_spsmd_execution(
    tasks_all:       list[dict],
    log:             logging.Logger,
    batch_size:      int = 0,
    nprocs_per_job:  Optional[int] = None,
    maxcore_per_job: Optional[int] = None,
) -> list[Path]:
    """
    Runs a queue of already SELECTED SP_SMD tasks (see
    _collect_spsmd_selection), potentially from several mol_dir /
    different protonation states at once, in batches of ≤batch_size
    parallel jobs (batch_size=0 → global SP_BATCH_SIZE, typically
    3 jobs × 4 cores = 12 cores).

    Building the complete queue BEFORE calling this function (see
    stage_spsmd_batch) is what prevents a state with a single selected
    conformer from triggering a solo batch of 1 job
    (wasting 8 of 12 cores): it is joined with the selection from the
    other states and everything is launched in the same batch of 3.

    Each dict in tasks_all must have: conf_id, sp_dir, template, nprocs,
    maxcore, mol_dir, log. cpu_list is added to it per batch.

    Returns the list of successful 04c_sp_smd/<conf_id>/ directories.
    """
    if not tasks_all:
        log.info("[SP_SMD] empty queue — nothing to run")
        return []

    _batch = batch_size if batch_size > 0 else runtime.SP_BATCH_SIZE

    n_batches = -(-len(tasks_all) // _batch)   # ceiling division
    _nprocs_first = tasks_all[0]["nprocs"]
    log.info(f"[SP_SMD] {len(tasks_all)} SMD SPs queued, {n_batches} batch(es) of "
             f"≤{_batch} (active CPUs/batch: {_batch * _nprocs_first})")

    successful = pipeline_orca._run_batched(
        tasks_all, functools.partial(pipeline_orca._sp_solv_worker, kind="smd"), _batch, _nprocs_first, log, "SP_SMD",
        result_key="sp_smd_dir",
        label=lambda t: f"{t['mol_dir'].name}/{t['conf_id']}",
    )

    log.info(f"[SP_SMD] {len(successful)}/{len(tasks_all)} completed")
    return successful


def stage_sp_smd(sp_dirs: list[Path], mol_dir: Path, log: logging.Logger,
                  batch_size: int = 0,
                  nprocs_per_job: Optional[int] = None,
                  maxcore_per_job: Optional[int] = None,
                  boltzmann_min_pct: float = 5.0,
                  temperature: float = 298.15,
                  cumulative_pct: Optional[float] = SPSMD_CUMULATIVE_PCT) -> list[Path]:
    """
    Stage 04c_sp_smd (OPTIONAL — requires --spsmd): single point with
    SMD(water) (identical to the SP with CPCM(water) but using SMD instead
    of CPCM), on the same conformers and with the same geometry/charge/mult
    as an already successful 04_sp/<conf_id>/, for a SINGLE mol_dir/state.

    First selects which conformers run (see
    _collect_spsmd_selection: PRE-EXISTING SP Boltzmann filter,
    fallback to CENSO) and then runs them in batches (see
    _run_spsmd_execution). For the multi-state batch mode that builds ONE
    single queue with the selection of ALL states before running
    (avoiding batches of 1 job), see stage_spsmd_batch.

    Returns successful 04c_sp_smd/<conf_id>/ directories.

    batch_size=0  → uses global SP_BATCH_SIZE (shares resources with normal SP).
    nprocs_per_job / maxcore_per_job override the NPROCS / MAXCORE globals
    for each parallel worker; if None, the current globals are used.
    temperature   : T (K) for the SP Boltzmann calculation (default 298.15;
                    pass --temperature for Antarctic runs at 274.15 K).
    """
    selected_dirs = _collect_spsmd_selection(
        sp_dirs, mol_dir, log,
        boltzmann_min_pct=boltzmann_min_pct, temperature=temperature,
        cumulative_pct=cumulative_pct,
    )

    _nprocs  = nprocs_per_job  if nprocs_per_job  is not None else runtime.NPROCS
    _maxcore = maxcore_per_job if maxcore_per_job is not None else runtime.MAXCORE
    template = pipeline_orca.get_template("sp_smd")

    log.info(f"[SP_SMD] single point SMD(water) for {len(selected_dirs)} "
             f"conformer(s) of {mol_dir.name}")

    tasks_all = [
        {
            "conf_id":  d.name,
            "sp_dir":   d,
            "template": template,
            "nprocs":   _nprocs,
            "maxcore":  _maxcore,
            "mol_dir":  mol_dir,
            "log":      log,
        }
        for d in selected_dirs
    ]

    return _run_spsmd_execution(tasks_all, log, batch_size=batch_size,
                                 nprocs_per_job=_nprocs, maxcore_per_job=_maxcore)


def stage_spsmd_batch(group_dir: Path, log: logging.Logger,
                       boltzmann_min_pct: float = 5.0,
                       temperature: float = 298.15,
                       batch_size: int = 0,
                       nprocs_per_job: Optional[int] = None,
                       maxcore_per_job: Optional[int] = None,
                       cumulative_pct: Optional[float] = SPSMD_CUMULATIVE_PCT) -> None:
    """
    Batch mode for --spsmd: goes through ALL the runs (protonation states)
    inside a group folder (<group>/runs/*/04_sp/conf_*).

    Works in TWO PHASES so as not to waste compute capacity:

    1) SELECTION: for each mol_dir/state, decides which conformers go to
       SP_SMD (see _collect_spsmd_selection — PRE-EXISTING SP Boltzmann
       filter, fallback to CENSO) and joins them ALL into a single
       queue, regardless of which state they come from.
    2) EXECUTION: only once the full queue is ready does it build batches
       of ≤batch_size parallel jobs (default SP_BATCH_SIZE, typically 3 jobs × 4
       cores = 12 cores) and launches them (see _run_spsmd_execution).

    This way, a state with a single selected conformer (e.g. because only
    one exceeds the Boltzmann threshold) does NOT trigger a solo batch of
    1 job: it continues with the next state, adds its selection to the
    queue, and all of them are launched together in the same batch of 3.

    Since stage_sp_smd/_run_spsmd_execution use check_success() to
    skip the ones already done, running the same command twice is safe
    (only processes what is missing).

    It is invoked when --spsmd is passed with --mol pointing to a group
    folder (e.g. MGLYVAL) instead of a specific .xyz.
    """
    runs_dir = group_dir / "runs"
    if not runs_dir.is_dir():
        sys.exit(f"ERROR: not found {runs_dir} — "
                  f"is '{group_dir.name}' a valid group folder?")

    _nprocs  = nprocs_per_job  if nprocs_per_job  is not None else runtime.NPROCS
    _maxcore = maxcore_per_job if maxcore_per_job is not None else runtime.MAXCORE
    template = pipeline_orca.get_template("sp_smd")

    # ── Phase 1: per-state selection — build the full queue ──────────────
    tasks_all: list[dict] = []
    n_states = 0
    for mol_dir in sorted(runs_dir.iterdir()):
        if not mol_dir.is_dir():
            continue
        sp_root = mol_dir / core.SUBDIR_SP
        if not sp_root.exists():
            continue
        sp_dirs = [d for d in sorted(sp_root.glob("conf_*"))
                   if orca_out.check_success(d / "sp.out")]
        if not sp_dirs:
            continue

        n_states += 1
        log.info(f"[SP_SMD] {mol_dir.name}: {len(sp_dirs)} conformers with complete SP CPCM")
        selected_dirs = _collect_spsmd_selection(
            sp_dirs, mol_dir, log,
            boltzmann_min_pct=boltzmann_min_pct, temperature=temperature,
            cumulative_pct=cumulative_pct,
        )
        tasks_all.extend({
            "conf_id":  d.name,
            "sp_dir":   d,
            "template": template,
            "nprocs":   _nprocs,
            "maxcore":  _maxcore,
            "mol_dir":  mol_dir,
            "log":      log,
        } for d in selected_dirs)

    log.info(f"[SP_SMD] selection complete: {len(tasks_all)} conformer(s) "
             f"queued from {n_states} state(s) — launching in batch")

    # ── Phase 2: run the whole queue in batches ───────────────────────────
    successful = _run_spsmd_execution(
        tasks_all, log, batch_size=batch_size,
        nprocs_per_job=_nprocs, maxcore_per_job=_maxcore,
    )

    total_ok   = len(successful)
    total_pend = len(tasks_all) - total_ok
    log.info(f"[SP_SMD] batch finished: {total_ok} completed, {total_pend} pending/failed")


def stage_spgas_batch(group_dir: Path, log: logging.Logger) -> None:
    """
    Batch mode for --spgas: goes through ALL the runs inside a group
    folder (<group>/runs/*/04_sp/conf_*) and computes the missing SP_GAS
    for each conformer with an already successful SP CPCM, without touching
    any CREST/OPT/NUMFREQ/TDDFT. Since stage_sp_gas uses check_success() to
    skip the ones already done, running the same command twice is safe
    (only processes what is missing).

    It is invoked when --spgas is passed with --mol pointing to a group
    folder (e.g. MGLYVAL) instead of a specific .xyz.
    """
    runs_dir = group_dir / "runs"
    if not runs_dir.is_dir():
        sys.exit(f"ERROR: not found {runs_dir} — "
                  f"is '{group_dir.name}' a valid group folder?")

    total_ok, total_pend = 0, 0
    for mol_dir in sorted(runs_dir.iterdir()):
        if not mol_dir.is_dir():
            continue
        sp_root = mol_dir / core.SUBDIR_SP
        if not sp_root.exists():
            continue
        sp_dirs = [d for d in sorted(sp_root.glob("conf_*"))
                   if orca_out.check_success(d / "sp.out")]
        if not sp_dirs:
            continue

        log.info(f"[SP_GAS] {mol_dir.name}: {len(sp_dirs)} conformers with complete SP CPCM")
        done = stage_sp_gas(sp_dirs, mol_dir, log)
        total_ok += len(done)
        total_pend += len(sp_dirs) - len(done)

    log.info(f"[SP_GAS] batch finished: {total_ok} completed, {total_pend} pending/failed")


def _tddft_worker(task: dict) -> dict:
    """
    Worker for a single TDDFT, designed to run in a ThreadPoolExecutor
    thread. ORCA runs as an external subprocess (releases the GIL).

    task must contain:
        conf_id, sp_dir, charge, template, nprocs, maxcore, mol_dir, log
    Optional:
        cpu_list: list[int] of logical CPUs exclusive to this worker.

    Returns:
        dict with conf_id, tddft_dir (Path or None), success, elapsed (min)
    """
    conf_id  : str            = task["conf_id"]
    sp_dir   : Path           = task["sp_dir"]
    charge   : int            = task["charge"]
    template : str            = task["template"]
    nprocs   : int            = task["nprocs"]
    maxcore  : int            = task["maxcore"]
    mol_dir  : Path           = task["mol_dir"]
    log      : logging.Logger = task["log"]
    cpu_list : Optional[list[int]] = task.get("cpu_list")

    gbw_file = sp_dir / "sp.gbw"
    opt_xyz  = orca_out.resolve_opt_xyz(sp_dir)

    # The sp.gbw is only needed to LAUNCH a TDDFT: one already finished should
    # not be marked as failed because the .gbw files were archived to the external disk.
    if not gbw_file.exists() and not orca_out.check_success(mol_dir / core.SUBDIR_TDDFT / conf_id / "tddft.out"):
        log.warning(f"[TDDFT] {conf_id}: sp.gbw not found — skipping")
        return {"conf_id": conf_id, "tddft_dir": None, "success": False, "elapsed": 0.0}
    if opt_xyz is None:
        log.warning(f"[TDDFT] {conf_id}: neither opt_opt.xyz nor opt.xyz found — skipping")
        return {"conf_id": conf_id, "tddft_dir": None, "success": False, "elapsed": 0.0}

    tddft_dir = mol_dir / core.SUBDIR_TDDFT / conf_id
    out_file  = tddft_dir / "tddft.out"
    inp_text  = template.format(
        CHARGE=charge, MULT=config.MULT,
        NPROCS=nprocs, MAXCORE=maxcore,
        GBW_PATH="sp.gbw",
    )
    inp_file = jobio.prepare_orca_job(tddft_dir, "tddft.inp", inp_text, log, "TDDFT",
                                xyz_src=opt_xyz,
                                extra_copies=((gbw_file, "sp.gbw"),) if gbw_file.exists() else ())
    if inp_file is None:
        return {"conf_id": conf_id, "tddft_dir": None, "success": False, "elapsed": 0.0}

    t0         = time.time()
    worker_env = runtime.build_omp_env(nprocs, cpu_list=cpu_list)
    success    = pipeline_orca.run_orca(inp_file, out_file, log, env=worker_env, cpu_list=cpu_list)
    elapsed    = (time.time() - t0) / 60

    return {
        "conf_id":   conf_id,
        "tddft_dir": tddft_dir if success else None,
        "success":   success,
        "elapsed":   elapsed,
    }


def stage_tddft(sp_dirs: list[Path], mol_dir: Path,
                charge: int, log: logging.Logger) -> list[Path]:
    """
    Stage 05_tddft: TD-DFT (NRoots 15) with orbital guess from the SP.

    Runs TDDFT_BATCH_SIZE conformers in parallel (2 jobs × 6 cores = 12 cores).
    MAXCORE_TDDFT already includes the RAM_PENALTY_TDDFT factor applied in ResourceProfile.
    """
    log.info(f"[TDDFT] calculating spectra for {len(sp_dirs)} conformers — "
             f"batch {runtime.TDDFT_BATCH_SIZE}×{runtime.NPROCS_TDDFT} cores (NRoots 15)")
    template   = pipeline_orca.get_template("tddft")
    successful = []

    tasks_all = [
        {
            "conf_id":  d.name,
            "sp_dir":   d,
            "charge":   charge,
            "template": template,
            "nprocs":   runtime.NPROCS_TDDFT,
            "maxcore":  runtime.MAXCORE_TDDFT,
            "mol_dir":  mol_dir,
            "log":      log,
        }
        for d in sp_dirs
    ]

    successful = pipeline_orca._run_batched(tasks_all, _tddft_worker, runtime.TDDFT_BATCH_SIZE,
                              runtime.NPROCS_TDDFT, log, "TDDFT", result_key="tddft_dir",
                              fail_msg="failed")

    log.info(f"[TDDFT] {len(successful)}/{len(sp_dirs)} completed")
    return successful
