#!/usr/bin/env python
"""
(Re)generates the golden JSON files in tests/golden/ from the current
maaqc.py.

Run ONLY with the reference interpreter (the same one the queue uses):

    <reference-python> tests/golden/capture.py

Don't use pytest here: the reference env doesn't have it installed, and this
script must be able to run exactly in the environment that runs the real
queue. The tests (tests/test_golden.py) recompute the same values with
_render.py under pytest (Python 3.13/3.14) and compare them against these
JSON files.

Never touches other folders, the CPU lock /tmp/maaqc_cpu_lock.json, nor launches
real ORCA or CENSO (see tests/golden/_render.py).
"""
from __future__ import annotations

import json
import platform
import sys
import tempfile
from pathlib import Path
from typing import Optional

REPO_ROOT  = Path(__file__).resolve().parent.parent.parent
GOLDEN_DIR = Path(__file__).resolve().parent
HELP_DIR   = Path(tempfile.gettempdir()) / "maaqc_help"

sys.path.insert(0, str(REPO_ROOT / "src"))
sys.path.insert(0, str(GOLDEN_DIR))

import maaqc.cli as m  # noqa: E402
from maaqc.pipeline import orca as pipeline_orca  # noqa: E402
from maaqc import config      # noqa: E402
from maaqc.pka import calib as pka_calib  # noqa: E402
import _render                # noqa: E402

# Determinism: ignore local templates/ overrides (see TMPL_DIRS).
config.TMPL_DIRS = []


def _env_block() -> dict:
    def _ver(mod_name):
        try:
            mod = __import__(mod_name)
            return getattr(mod, "__version__", "?")
        except ImportError:
            return None
    return {
        "python":     platform.python_version(),
        "numpy":      _ver("numpy"),
        "pandas":     _ver("pandas"),
        "goodvibes":  _ver("goodvibes"),
    }


def _write_json(name: str, data: dict, extra_env: Optional[dict] = None) -> None:
    env = _env_block()
    if extra_env:
        env.update(extra_env)
    payload = {"_env": env, **data}
    path = GOLDEN_DIR / name
    path.write_text(json.dumps(payload, sort_keys=True, indent=2) + "\n")
    print(f"  wrote {path.relative_to(REPO_ROOT)}")


def main() -> int:
    print("A1: sha1 of TEMPLATE_* + job_spec_sha1 per job kind")
    templates = _render.template_shas(pipeline_orca)
    with tempfile.TemporaryDirectory() as td:
        job_specs = _render.job_spec_shas(m, Path(td))
    _write_json("a1_templates.json", templates)
    _write_json("a1_job_specs.json", job_specs)

    print("A4: CLI structure (6 subcommands)")
    cli = _render.capture_cli_structure(m)
    HELP_DIR.mkdir(parents=True, exist_ok=True)
    for cmd, d in cli.items():
        (HELP_DIR / f"{cmd}.txt").write_text(d["help"])
    print(f"  --help of each subcommand in {HELP_DIR} (review aid only)")
    # The golden only compares the structure (_actions); the --help text
    # itself isn't frozen (it changes with every new wording in the parsers).
    cli_actions = {cmd: {"actions": d["actions"]} for cmd, d in cli.items()}
    _write_json("a4_cli.json", cli_actions)

    # Version actually used by run_goodvibes() (via maaqc's own
    # _resolve_gv_python(), which may point at GV_CONDA_ENV instead of this
    # interpreter) — what B1/B2/B3 numbers below depend on. Only B's own
    # JSONs get this extra _env field, so A1/A4 (unrelated to GoodVibes)
    # stay byte-identical across reruns of this script.
    gv_env = {"goodvibes_resolved": _render.resolved_goodvibes_version(m)}

    print("B1: harmonic vs quasi-harmonic (GoodVibes) thermochemistry, AP fixtures")
    with tempfile.TemporaryDirectory() as td:
        ap_dir = _render.copy_ap_fixtures(REPO_ROOT, Path(td))
        b1 = {}
        for mol in ("APA", "APR"):
            b1[mol] = {}
            for stage in ("03_freq_anal", "03_numfreq"):
                freq_out = ap_dir / "runs" / mol / stage / "conf_1" / "freq.out"
                b1[mol][stage] = _render.b1_thermochem(m, freq_out)
    _write_json("b1_thermochem.json", b1, extra_env=gv_env)

    print("B2: `pka --pair APA APR` through the real CLI (defaults: SMD + GoodVibes)")
    # Each call gets its OWN fresh copy of the fixtures (same isolation as
    # the pytest tests, one tmp_path per test): otherwise the 2nd/3rd calls
    # would reuse the 1st call's logs/ dir and <freq.out>.gv_cache.json
    # (already created by it), changing what counts as a "new file".
    b2 = {}
    with tempfile.TemporaryDirectory() as td:
        ap_dir = _render.copy_ap_fixtures(REPO_ROOT, Path(td))
        b2["no_correction"] = _render.b2_pka_pair(m, ap_dir / "runs")
    with tempfile.TemporaryDirectory() as td:
        ap_dir = _render.copy_ap_fixtures(REPO_ROOT, Path(td))
        # Exactly the correction the --help text suggests for this pair.
        # With only n=1 calibration point for 'pyridinium', this is
        # expected to be REJECTED (ok=False) — frozen as-is.
        b2["pyridinium_default"] = _render.b2_pka_pair(
            m, ap_dir / "runs", empirical_correction="pair=pyridinium")
    with tempfile.TemporaryDirectory() as td:
        ap_dir = _render.copy_ap_fixtures(REPO_ROOT, Path(td))
        # Same, forced past the n=1 guard: the only way to get a
        # non-trivial numeric correction out of this fixture pair.
        b2["pyridinium_allow_n1"] = _render.b2_pka_pair(
            m, ap_dir / "runs", empirical_correction="pair=pyridinium",
            extra_args=["--allow-n1"])
    pka_calib.EMPIRICAL_OPTS["allow_n1"] = False  # --allow-n1 above leaks into this process
    _write_json("b2_pka_pair.json", b2, extra_env=gv_env)

    print("B3: `collect --mol AP --project-root <tmp> --state <APA|APR>`")
    with tempfile.TemporaryDirectory() as td:
        ap_dir = _render.copy_ap_fixtures(REPO_ROOT, Path(td))
        project_root = ap_dir.parent
        b3 = {state: _render.b3_collect(m, project_root, "AP", state)
              for state in ("APA", "APR")}
    _write_json("b3_collect.json", b3, extra_env=gv_env)

    print("\nOK — review the diff of tests/golden/*.json before trusting it.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
