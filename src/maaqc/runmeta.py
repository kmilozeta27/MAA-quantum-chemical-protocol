"""maaqc.runmeta -- run_meta JSON written next to the outputs of `pka`,
`collect` and `calibrate`: code, library versions, options and inputs."""
from __future__ import annotations

import importlib.metadata
import json
import platform
import re
import sys
from pathlib import Path
from typing import Iterable, Optional

from maaqc import config
from maaqc import core
from maaqc import jobio
from maaqc import orca_out
from maaqc import thermo

_ORCA_VERSION_RE = re.compile(rb"Program Version\s+(\d+(?:\.\d+)+)")


def _version(dist: str) -> Optional[str]:
    try:
        return importlib.metadata.version(dist)
    except importlib.metadata.PackageNotFoundError:
        return None


def orca_versions(state_dirs: Iterable[Path]) -> list[str]:
    """ORCA versions printed in the banner of the job outputs under each
    state folder (<state>/<stage>/conf_*/*.out)."""
    found = set()
    for d in state_dirs:
        for out in Path(d).glob("0*/conf_*/*.out"):
            try:
                with open(out, "rb") as fh:
                    hit = _ORCA_VERSION_RE.search(fh.read(16384))
            except OSError:
                continue
            if hit:
                found.add(hit.group(1).decode())
    return sorted(found)


def pka_constants() -> dict:
    """Constants a pKa calibration depends on."""
    return {"G_HPLUS_GAS": core.G_HPLUS_GAS, "DG_SOLV_HPLUS": core.DG_SOLV_HPLUS,
            "DG_CONC_CORR": core.DG_CONC_CORR, "IMAG_TOL_CM1": orca_out.IMAG_TOL_CM1,
            "GV_QS": config.GV_QS, "GV_CUTOFF": config.GV_CUTOFF, "GV_QH": config.GV_QH}


def write_run_meta(path: Path, command: str, argv: "list[str] | None", options: dict,
                   state_dirs: Iterable[Path], calibration: Optional[Path] = None) -> None:
    """`argv` as given to the subcommand (None = taken from sys.argv);
    `options` are the effective ones, with defaults and the MC seed drawn."""
    meta = {
        "created": jobio._now_iso(), "command": command,
        "argv": list(sys.argv[2:] if argv is None else argv), "options": options,
        **jobio._provenance(),
        "python": platform.python_version(), "platform": platform.platform(),
        "versions": {**{d: _version(d) for d in ("numpy", "pandas", "ase")},
                     "goodvibes": thermo._gv_version_str(thermo._resolve_gv_python())},
        "orca_versions": orca_versions(state_dirs),
        "constants": pka_constants(),
        "calibration": None if calibration is None else {
            "path": str(Path(calibration).resolve()),
            "sha1": jobio._sha1_bytes(Path(calibration).read_bytes())},
    }
    host = jobio._host()
    if host:
        meta["host"] = host
    text = json.dumps(meta, indent=2, ensure_ascii=False, default=str) + "\n"
    jobio.atomic_write(path, jobio._tilde(text))
