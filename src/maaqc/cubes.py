"""maaqc.cubes -- extracts HOMO/LUMO and NTO hole/particle cubes from a
TDDFT run via orca_plot (the `cubes` subcommand)."""
from __future__ import annotations

import argparse
import csv
import logging
import os
import re
import shutil
import subprocess
from dataclasses import dataclass, field as _dc_field
from pathlib import Path
from typing import Optional

from maaqc import config


def _resolve_orca_plot_bin() -> str:
    """orca_plot (the `cubes --orca-plot` default): MAAQC_ORCA_PLOT, else
    alongside the resolved ORCA binary (same install), else
    shutil.which("orca_plot")."""
    raw = os.environ.get("MAAQC_ORCA_PLOT")
    if raw:
        return raw
    sibling = config._resolve_orca_bin().with_name("orca_plot")
    if sibling.exists():
        return str(sibling)
    return shutil.which("orca_plot") or str(sibling)


# ══════════════════════════════════════════════════════════════════════════════
#  §  CUBES
#     HOMO/LUMO and NTO hole/particle cube extraction via orca_plot
# ══════════════════════════════════════════════════════════════════════════════

_cubes_logger = logging.getLogger("extract_tddft_cubes")

# --------------------------------------------------------------------------- #
# Data structures
# --------------------------------------------------------------------------- #


@dataclass
class NTOPair:
    hole: int
    particle: int
    coef: float


@dataclass
class ExcitedState:
    state_idx: int
    ntos: list[NTOPair] = _dc_field(default_factory=list)

    @property
    def participation_ratio(self) -> Optional[float]:
        """PR = 1 / sum(lambda_i^2). lambda_i normalized from coef."""
        if not self.ntos:
            return None
        total = sum(p.coef for p in self.ntos)
        if total <= 0:
            return None
        lambdas = [p.coef / total for p in self.ntos]
        denom = sum(l ** 2 for l in lambdas)
        if denom <= 0:
            return None
        return 1.0 / denom


@dataclass
class ReportRow:
    molecule: str
    run_label: str
    conf_id: str
    kind: str  # "ground_state" | "state1", "state2", ...
    homo_or_hole: Optional[int]
    lumo_or_particle: Optional[int]
    coef: Optional[float]
    participation_ratio: Optional[float]
    fosc: Optional[float]
    cube_files: str
    status: str
    error: str = ""


# --------------------------------------------------------------------------- #
# Folder discovery
# --------------------------------------------------------------------------- #


def discover_conformers(root: Path) -> list[Path]:
    """Finds conf_* folders under */runs/*/05_tddft/ with tddft.out + tddft.gbw."""
    pattern = "*/runs/*/05_tddft/conf_*"
    candidates = sorted(root.glob(pattern))
    valid = []
    for conf_dir in candidates:
        if not conf_dir.is_dir():
            continue
        out_file = conf_dir / "tddft.out"
        gbw_file = conf_dir / "tddft.gbw"
        if out_file.exists() and gbw_file.exists():
            valid.append(conf_dir)
        else:
            missing = [
                name
                for name, f in (("tddft.out", out_file), ("tddft.gbw", gbw_file))
                if not f.exists()
            ]
            _cubes_logger.warning(
                "Skipping %s: missing %s", conf_dir, ", ".join(missing)
            )
    return valid


def parse_conformer_path(conf_dir: Path, root: Path) -> tuple[str, str, str]:
    """Extracts (molecule, run_label, conf_id) from <root>/MOL/runs/B/05_tddft/conf_6."""
    rel = conf_dir.relative_to(root)
    parts = rel.parts
    # parts: (MOL, "runs", RUN_LABEL, "05_tddft", "conf_X")
    molecule = parts[0]
    run_label = parts[2] if len(parts) > 2 else "unknown"
    conf_id = conf_dir.name
    return molecule, run_label, conf_id


# --------------------------------------------------------------------------- #
# tddft.out parsing
# --------------------------------------------------------------------------- #

ORBITAL_ENERGIES_HEADER = re.compile(r"ORBITAL ENERGIES")
# Typical rows:   6   2.0000    -0.522130      -14.2079
ORBITAL_ROW = re.compile(
    r"^\s*(\d+)\s+([\-\d.]+)\s+([\-\d.]+)\s+([\-\d.]+)\s*$"
)
NTO_STATE_HEADER = re.compile(r"NATURAL TRANSITION ORBITALS FOR STATE\s+(\d+)")
# Typical rows:   54a -> 55a  :  n= 0.523456
NTO_ROW = re.compile(
    r"^\s*(\d+)([ab])\s*->\s*(\d+)([ab])\s*:\s*n\s*=\s*([\-\d.]+)"
)

ABSORPTION_HEADER = re.compile(
    r"ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS"
)
# Typical row:  0-1A  ->  1-1A    4.203068   33900.0   295.0   0.752016216 ...
ABSORPTION_ROW = re.compile(
    r"^\s*\d+-\S+\s*->\s*(\d+)-\S+\s+([\-\d.]+)\s+([\-\d.]+)\s+([\-\d.]+)\s+([\-\d.]+)"
)


def parse_oscillator_strengths(out_text: str) -> dict[int, float]:
    """Extracts fosc per state from the first 'ABSORPTION SPECTRUM VIA
    TRANSITION ELECTRIC DIPOLE MOMENTS' table (electric dipole, not velocity or CD).
    Returns {state: fosc}."""
    lines = out_text.splitlines()
    header_positions = [i for i, l in enumerate(lines) if ABSORPTION_HEADER.search(l)]
    if not header_positions:
        return {}

    start = header_positions[0]
    fosc_by_state: dict[int, float] = {}
    dash_count = 0
    for line in lines[start:]:
        if "-----" in line:
            dash_count += 1
            if dash_count >= 3:
                break  # third dash line = end of the data table
            continue
        if dash_count < 2:
            continue  # still in header (name, units)
        m = ABSORPTION_ROW.match(line)
        if m:
            state_idx = int(m.group(1))
            fosc = float(m.group(5))
            fosc_by_state[state_idx] = fosc
    return fosc_by_state


def select_dominant_state(
    fosc_by_state: dict[int, float],
    fosc_min: float,
) -> Optional[int]:
    """Selects the single 'dominant' state (the deltamax one): the one with the highest
    fosc, only if that maximum exceeds fosc_min. If there is no fosc table,
    returns None with the special meaning of 'unfiltered' (unsafe fallback
    no longer applies here: without a table there is no way to know which is the dominant one,
    so no NTO is extracted and a warning is issued)."""
    if not fosc_by_state:
        return None
    brightest = max(fosc_by_state, key=fosc_by_state.get)
    if fosc_by_state[brightest] <= fosc_min:
        return None
    return brightest


def parse_ground_state_frontier_orbitals(
    out_text: str,
) -> tuple[Optional[int], Optional[int], bool]:
    """Returns (homo_idx, lumo_idx, is_open_shell) from the last
    ORBITAL ENERGIES block in tddft.out."""
    lines = out_text.splitlines()
    header_positions = [
        i for i, l in enumerate(lines) if ORBITAL_ENERGIES_HEADER.search(l)
    ]
    if not header_positions:
        return None, None, False

    # Take the block starting from the last occurrence
    start = header_positions[-1]
    block = lines[start:]

    # Open-shell heuristic: ORCA prints "SPIN UP ORBITALS" / "SPIN DOWN ORBITALS"
    is_open_shell = any(
        "SPIN UP ORBITALS" in l or "SPIN DOWN ORBITALS" in l for l in block
    )

    homo_idx: Optional[int] = None
    lumo_idx: Optional[int] = None
    prev_occ_idx: Optional[int] = None

    for line in block:
        m = ORBITAL_ROW.match(line)
        if not m:
            # If we already found HOMO/LUMO and reach a new section, stop
            if homo_idx is not None and lumo_idx is not None:
                break
            continue
        idx = int(m.group(1))
        occ = float(m.group(2))
        if occ > 0:
            prev_occ_idx = idx
        elif occ == 0 and prev_occ_idx is not None and lumo_idx is None:
            homo_idx = prev_occ_idx
            lumo_idx = idx
            if not is_open_shell:
                break

    return homo_idx, lumo_idx, is_open_shell


def parse_nto_states(out_text: str) -> dict[int, ExcitedState]:
    """Extracts, for each excited state, ALL reported NTO pairs
    (with their coefficient), sorted by descending coefficient."""
    lines = out_text.splitlines()
    states: dict[int, ExcitedState] = {}

    current_state: Optional[int] = None
    for line in lines:
        header_m = NTO_STATE_HEADER.search(line)
        if header_m:
            current_state = int(header_m.group(1))
            states[current_state] = ExcitedState(state_idx=current_state)
            continue
        if current_state is None:
            continue
        row_m = NTO_ROW.match(line)
        if row_m:
            hole = int(row_m.group(1))
            particle = int(row_m.group(3))
            coef = float(row_m.group(5))
            states[current_state].ntos.append(
                NTOPair(hole=hole, particle=particle, coef=coef)
            )

    # Sort each list by descending coefficient (in case the output does not
    # came already sorted)
    for state in states.values():
        state.ntos.sort(key=lambda p: p.coef, reverse=True)

    return states


def select_ntos_for_state(
    state: ExcitedState,
    threshold: float,
    min_coef: float,
    max_pairs: Optional[int],
) -> list[NTOPair]:
    """Selects the NTO pairs to extract: the dominant one always, plus those that
    satisfy coef >= threshold * dominant coef AND coef >= min_coef."""
    if not state.ntos:
        return []
    dominant = state.ntos[0]
    selected = [dominant]
    for pair in state.ntos[1:]:
        if pair.coef >= min_coef and pair.coef >= threshold * dominant.coef:
            selected.append(pair)
    if max_pairs is not None:
        selected = selected[:max_pairs]
    return selected


def match_ntos_to_existing_files(
    conf_dir: Path, states: dict[int, ExcitedState]
) -> dict[int, ExcitedState]:
    """Cross-references the parsed states with the tddft.sN.nto files that
    actually exist, so as not to invent uncalculated states."""
    existing_state_ids = set()
    for f in conf_dir.glob("tddft.s*.nto"):
        m = re.match(r"tddft\.s(\d+)\.nto", f.name)
        if m:
            existing_state_ids.add(int(m.group(1)))

    filtered = {
        idx: state for idx, state in states.items() if idx in existing_state_ids
    }
    missing = set(states.keys()) - existing_state_ids
    if missing:
        _cubes_logger.warning(
            "%s: states in tddft.out without a matching .nto file: %s",
            conf_dir,
            sorted(missing),
        )
    return filtered


# --------------------------------------------------------------------------- #
# Building and running orca_plot
# --------------------------------------------------------------------------- #


def build_orca_plot_stdin(orbital_indices: list[int], grid: int) -> str:
    """Builds the orca_plot interactive command block for a list of
    orbital indices, reusing the session."""
    commands = ["5", "7", "4", str(grid)]
    for idx in orbital_indices:
        commands += ["1", "1", "2", str(idx), "3", "0", "11"]
    commands.append("12")
    return "\n".join(commands) + "\n"


def run_orca_plot(
    orca_plot_bin: str,
    target_file: Path,
    orbital_indices: list[int],
    grid: int,
    timeout: int,
) -> tuple[bool, str]:
    """Runs orca_plot in interactive mode via stdin on target_file.
    Returns (success, message)."""
    stdin_text = build_orca_plot_stdin(orbital_indices, grid)
    try:
        result = subprocess.run(
            [orca_plot_bin, target_file.name, "-i"],
            input=stdin_text,
            cwd=target_file.parent,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=timeout,
        )
    except subprocess.TimeoutExpired:
        return False, f"timeout after {timeout}s"
    except FileNotFoundError:
        return False, f"orca_plot binary not found: {orca_plot_bin}"

    if result.returncode != 0:
        return False, f"returncode={result.returncode}: {result.stderr[-500:]}"
    if "PLOTTING FINISHED" not in result.stdout:
        return False, "'PLOTTING FINISHED' not found in stdout"
    return True, "ok"


def find_generated_cubes(target_file: Path, orbital_indices: list[int]) -> list[Path]:
    """orca_plot names the cubes as basename.mo{N}a.cube (or .b. if beta).
    It looks for them in the target_file folder."""
    found = []
    basename = target_file.stem  # e.g. "tddft" or "tddft.s6"
    for idx in orbital_indices:
        for spin in ("a", "b"):
            candidate = target_file.parent / f"{basename}.mo{idx}{spin}.cube"
            if candidate.exists():
                found.append(candidate)
    return found


# --------------------------------------------------------------------------- #
# Processing a conformer
# --------------------------------------------------------------------------- #


def process_conformer(
    conf_dir: Path,
    root: Path,
    args: argparse.Namespace,
) -> list[ReportRow]:
    rows: list[ReportRow] = []
    molecule, run_label, conf_id = parse_conformer_path(conf_dir, root)

    out_text = (conf_dir / "tddft.out").read_text(encoding="utf-8", errors="replace")

    homo_idx, lumo_idx, is_open_shell = parse_ground_state_frontier_orbitals(out_text)
    if is_open_shell:
        _cubes_logger.warning(
            "%s: open-shell system detected, assuming alpha by default "
            "(check by hand if this is not correct)",
            conf_dir,
        )

    cubes_dir = conf_dir / "cubes"
    if not args.dry_run:
        cubes_dir.mkdir(exist_ok=True)

    # --- Ground state: HOMO/LUMO ------------------------------------
    if homo_idx is None or lumo_idx is None:
        rows.append(
            ReportRow(
                molecule=molecule,
                run_label=run_label,
                conf_id=conf_id,
                kind="ground_state",
                homo_or_hole=homo_idx,
                lumo_or_particle=lumo_idx,
                coef=None,
                participation_ratio=None,
                fosc=None,
                cube_files="",
                status="error",
                error="could not identify HOMO/LUMO in ORBITAL ENERGIES",
            )
        )
    else:
        gbw_target = conf_dir / "tddft.gbw"
        final_names = [cubes_dir / "HOMO_mo{}a.cube".format(homo_idx),
                        cubes_dir / "LUMO_mo{}a.cube".format(lumo_idx)]
        final_exist = all(c.exists() for c in final_names)

        if final_exist and not args.force:
            status, error = "skipped_exists", ""
            cube_list = final_names
        elif args.dry_run:
            status, error = "dry_run", ""
            cube_list = final_names
        else:
            ok, msg = run_orca_plot(
                args.orca_plot, gbw_target, [homo_idx, lumo_idx], args.grid, args.timeout
            )
            if not ok:
                status, error = "error", msg
                cube_list = []
            else:
                generated = find_generated_cubes(gbw_target, [homo_idx, lumo_idx])
                cube_list = []
                labels = {homo_idx: "HOMO", lumo_idx: "LUMO"}
                for g in generated:
                    m = re.search(r"\.mo(\d+)([ab])\.cube$", g.name)
                    if not m:
                        continue
                    idx = int(m.group(1))
                    label = labels.get(idx, f"mo{idx}")
                    dest = cubes_dir / f"{label}_mo{idx}{m.group(2)}.cube"
                    shutil.move(str(g), str(dest))
                    cube_list.append(dest)
                status, error = ("ok", "") if cube_list else ("error", "cubes not found after orca_plot")

        rows.append(
            ReportRow(
                molecule=molecule,
                run_label=run_label,
                conf_id=conf_id,
                kind="ground_state",
                homo_or_hole=homo_idx,
                lumo_or_particle=lumo_idx,
                coef=None,
                participation_ratio=None,
                fosc=None,
                cube_files=";".join(str(c.name) for c in cube_list),
                status=status,
                error=error,
            )
        )

    # --- Excited states: NTO pairs --------------------------------------
    all_states = parse_nto_states(out_text)
    states = match_ntos_to_existing_files(conf_dir, all_states)

    fosc_by_state = parse_oscillator_strengths(out_text)
    dominant_state = select_dominant_state(fosc_by_state, args.fosc_min)

    if not fosc_by_state:
        _cubes_logger.warning(
            "%s: no fosc table found, cannot identify the "
            "dominant state (deltamax) — NTO extraction is skipped "
            "for this conformer", conf_dir,
        )
    elif dominant_state is None:
        brightest = max(fosc_by_state, key=fosc_by_state.get)
        _cubes_logger.warning(
            "%s: no state exceeds fosc_min=%.3f (maximum: state %d, "
            "fosc=%.4f) — NTO extraction is skipped for this conformer",
            conf_dir, args.fosc_min, brightest, fosc_by_state[brightest],
        )

    for state_idx in sorted(states):
        fosc = fosc_by_state.get(state_idx)

        if state_idx != dominant_state:
            rows.append(
                ReportRow(
                    molecule=molecule,
                    run_label=run_label,
                    conf_id=conf_id,
                    kind=f"state{state_idx}",
                    homo_or_hole=None,
                    lumo_or_particle=None,
                    coef=None,
                    participation_ratio=states[state_idx].participation_ratio,
                    fosc=fosc,
                    cube_files="",
                    status="skipped_not_dominant",
                    error="",
                )
            )
            continue

        state = states[state_idx]
        selected = select_ntos_for_state(
            state, args.nto_threshold, args.nto_min_coef, args.nto_max_pairs
        )
        pr = state.participation_ratio

        if not selected:
            rows.append(
                ReportRow(
                    molecule=molecule,
                    run_label=run_label,
                    conf_id=conf_id,
                    kind=f"state{state_idx}",
                    homo_or_hole=None,
                    lumo_or_particle=None,
                    coef=None,
                    participation_ratio=pr,
                    fosc=fosc,
                    cube_files="",
                    status="error",
                    error="no NTO pairs parsed",
                )
            )
            continue

        nto_target = conf_dir / f"tddft.s{state_idx}.nto"
        orbital_indices = []
        for pair in selected:
            orbital_indices += [pair.hole, pair.particle]

        final_names = []
        for i, pair in enumerate(selected, start=1):
            suffix = "" if i == 1 else f"_alt{i}"
            final_names.append(
                cubes_dir / f"state{state_idx}_hole{suffix}_mo{pair.hole}a.cube"
            )
            final_names.append(
                cubes_dir / f"state{state_idx}_particle{suffix}_mo{pair.particle}a.cube"
            )
        final_exist = all(c.exists() for c in final_names)

        if final_exist and not args.force:
            status, error = "skipped_exists", ""
            cube_list = final_names
        elif args.dry_run:
            status, error = "dry_run", ""
            cube_list = final_names
        else:
            ok, msg = run_orca_plot(
                args.orca_plot, nto_target, orbital_indices, args.grid, args.timeout
            )
            if not ok:
                status, error = "error", msg
                cube_list = []
            else:
                generated = find_generated_cubes(nto_target, orbital_indices)
                cube_list = []
                idx_to_role = {}
                for i, pair in enumerate(selected, start=1):
                    suffix = "" if i == 1 else f"_alt{i}"
                    idx_to_role[pair.hole] = f"hole{suffix}"
                    idx_to_role[pair.particle] = f"particle{suffix}"
                for g in generated:
                    m = re.search(r"\.mo(\d+)([ab])\.cube$", g.name)
                    if not m:
                        continue
                    idx = int(m.group(1))
                    role = idx_to_role.get(idx, f"mo{idx}")
                    dest = cubes_dir / f"state{state_idx}_{role}_mo{idx}{m.group(2)}.cube"
                    shutil.move(str(g), str(dest))
                    cube_list.append(dest)
                status, error = ("ok", "") if cube_list else ("error", "cubes not found after orca_plot")

        rows.append(
            ReportRow(
                molecule=molecule,
                run_label=run_label,
                conf_id=conf_id,
                kind=f"state{state_idx}",
                homo_or_hole=selected[0].hole,
                lumo_or_particle=selected[0].particle,
                coef=selected[0].coef,
                participation_ratio=pr,
                fosc=fosc,
                cube_files=";".join(str(c.name) for c in cube_list),
                status=status,
                error=error,
            )
        )

        character = "mixed" if len(selected) > 1 else "pure"
        _cubes_logger.info(
            "%s state %d (dominant, fosc=%.4f): character %s (PR=%.2f), "
            "%d NTO pair(s) extracted",
            conf_dir, state_idx, fosc or -1, character, pr or -1, len(selected),
        )

    return rows


# --------------------------------------------------------------------------- #
# Final report
# --------------------------------------------------------------------------- #


def write_report(rows: list[ReportRow], out_path: Path) -> None:
    fieldnames = [
        "molecule", "run_label", "conf_id", "kind",
        "homo_or_hole", "lumo_or_particle", "coef", "participation_ratio",
        "fosc", "cube_files", "status", "error",
    ]
    with out_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    "molecule": row.molecule,
                    "run_label": row.run_label,
                    "conf_id": row.conf_id,
                    "kind": row.kind,
                    "homo_or_hole": row.homo_or_hole,
                    "lumo_or_particle": row.lumo_or_particle,
                    "coef": row.coef,
                    "participation_ratio": (
                        f"{row.participation_ratio:.3f}"
                        if row.participation_ratio is not None
                        else ""
                    ),
                    "fosc": f"{row.fosc:.6f}" if row.fosc is not None else "",
                    "cube_files": row.cube_files,
                    "status": row.status,
                    "error": row.error,
                }
            )


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #


def _cubes_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="maaqc.py cubes",
        description="Extracts HOMO/LUMO and NTO hole/particle cubes from TDDFT runs."
    )
    parser.add_argument("--root", type=Path, default=Path("PAPER1"),
                         help="search root (default: PAPER1)")
    parser.add_argument("--grid", type=int, default=80,
                         help="grid resolution for orca_plot (default: 80)")
    parser.add_argument(
        "--orca-plot",
        default=_resolve_orca_plot_bin(),
        help="path to the orca_plot binary (default: MAAQC_ORCA_PLOT, or "
             "next to the resolved ORCA binary, or PATH)",
    )
    parser.add_argument(
        "--nto-threshold", type=float, default=0.15,
        help="fraction relative to the dominant coefficient to include an "
             "additional NTO pair (default: 0.15, calibrated against conf_5/B: cleanly "
             "separates PR<=1.37 (pure) from PR>=1.39 (mixed) in that conformer; "
             "e.g. dominant=0.64 -> pairs with coef >= 0.096 are included)",
    )
    parser.add_argument(
        "--nto-min-coef", type=float, default=0.05,
        help="absolute coefficient floor to consider a real NTO pair, "
             "avoids numerical noise (default: 0.05)",
    )
    parser.add_argument(
        "--nto-max-pairs", type=int, default=2,
        help="hard cap on NTO pairs per state, even if the threshold suggests "
             "more (default: 2, avoids complex folder naming)",
    )
    parser.add_argument(
        "--fosc-min", type=float, default=0.1,
        help="minimum oscillator strength to consider a state as the "
             "'dominant' (deltamax) one of a conformer (default: 0.1). Only NTO "
             "from the single state with the highest fosc are extracted, and only if that "
             "maximum exceeds this threshold; the rest is left as "
             "status=skipped_not_dominant in the report. If the maximum does not "
             "exceed the threshold, or if the ABSORPTION "
             "SPECTRUM table is not found in the .out, no NTO is extracted for that conformer.",
    )
    parser.add_argument("--force", action="store_true",
                         help="regenerate even if the cubes already exist")
    parser.add_argument("--dry-run", action="store_true",
                         help="only lists what it would do, without running orca_plot")
    parser.add_argument("--timeout", type=int, default=600,
                         help="timeout per orca_plot call in seconds (default: 600)")
    parser.add_argument(
        "--report", type=Path, default=None,
        help="path of the output CSV (default: <root>/tddft_cubes_report.csv)",
    )
    parser.add_argument("-v", "--verbose", action="store_true",
                         help="logging DEBUG")
    return parser


def _main_cubes(argv: Optional[list[str]] = None) -> int:
    parser = _cubes_arg_parser()
    args = parser.parse_args(argv)

    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(levelname)s: %(message)s",
    )

    root = args.root.resolve()
    if not root.exists():
        _cubes_logger.error("The search root does not exist: %s", root)
        return 1

    report_path = args.report or (root / "tddft_cubes_report.csv")

    conformers = discover_conformers(root)
    if not conformers:
        _cubes_logger.warning("No TDDFT conformers found under %s", root)
        return 0

    _cubes_logger.info("Found %d valid TDDFT conformers", len(conformers))

    all_rows: list[ReportRow] = []
    n_errors = 0
    for conf_dir in conformers:
        try:
            rows = process_conformer(conf_dir, root, args)
            all_rows.extend(rows)
            n_errors += sum(1 for r in rows if r.status == "error")
        except Exception as exc:  # noqa: BLE001 - do not kill the batch
            _cubes_logger.exception("Failed to process %s", conf_dir)
            all_rows.append(
                ReportRow(
                    molecule="", run_label="", conf_id=conf_dir.name,
                    kind="conformer", homo_or_hole=None, lumo_or_particle=None,
                    coef=None, participation_ratio=None, fosc=None, cube_files="",
                    status="error", error=str(exc),
                )
            )
            n_errors += 1

    if not args.dry_run:
        write_report(all_rows, report_path)
        _cubes_logger.info("Report written to %s", report_path)
    else:
        _cubes_logger.info("[dry-run] no report written; %d rows planned", len(all_rows))

    _cubes_logger.info(
        "Finished: %d conformers, %d rows, %d errors",
        len(conformers), len(all_rows), n_errors,
    )
    return 1 if n_errors else 0
