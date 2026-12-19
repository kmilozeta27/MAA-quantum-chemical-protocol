"""
Golden tests: freeze the CURRENT behavior of maaqc.py (template/job-spec
hashes, CLI structure, global state propagation) so that once it's split
into a package, we can verify the split was purely mechanical (move-only).

The JSON files in tests/golden/ are generated with tests/golden/capture.py,
which must run with the reference python (Python 3.12, goodvibes 4.3.0); these tests
recompute the same values under pytest (Python 3.13/3.14) with
tests/golden/_render.py and compare against what was frozen. They never
write outside tmp_path, never touch other folders or the shared CPU lock, and
never launch real ORCA/CENSO.
"""
from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent / "golden"))

import maaqc.cli as m  # noqa: E402
from maaqc.pipeline import censo as pipeline_censo
from maaqc.pipeline import orca as pipeline_orca
from maaqc import orca_out    # noqa: E402
from maaqc import config      # noqa: E402
from maaqc import runtime     # noqa: E402
from maaqc import jobio       # noqa: E402
from maaqc import thermo      # noqa: E402
import _render                # noqa: E402

GOLDEN_DIR = Path(__file__).resolve().parent / "golden"
REPO_ROOT  = Path(__file__).resolve().parent.parent


def _load_golden(name: str) -> dict:
    data = json.loads((GOLDEN_DIR / name).read_text(encoding="utf-8"))
    data.pop("_env", None)
    return data


@pytest.fixture(autouse=True)
def _no_template_overrides(monkeypatch):
    """Determinism: ignore local templates/ (see TMPL_DIRS), same as
    capture.py, so no override on the CI/dev filesystem changes the
    A1/A4 hashes."""
    monkeypatch.setattr(config, "TMPL_DIRS", [])


# ── A1: template fingerprints + one job per kind ──────────────────────────

def test_a1_template_sha1s():
    golden = _load_golden("a1_templates.json")
    assert _render.template_shas(pipeline_orca) == golden


def test_a1_job_spec_sha1s(tmp_path):
    golden = _load_golden("a1_job_specs.json")
    assert _render.job_spec_shas(m, tmp_path) == golden


# ── A2: reuse against real history (sparse-checkout data) ─────────────────

_STEP_BY_INP = {
    "opt.inp": "opt", "freq.inp": "numfreq", "sp.inp": "sp",
    "sp_gas.inp": "sp_gas", "sp_smd.inp": "sp_smd", "tddft.inp": "tddft",
}


def test_a2_reuse_against_real_history():
    job_jsons = [p for p in REPO_ROOT.rglob("job.json")
                 if "runs" in p.parts and ".git" not in p.parts]
    if not job_jsons:
        pytest.skip("no real runs/ data in this checkout (e.g. public CI)")

    n_checked = 0
    rerender_mismatches: list[tuple[str, str]] = []

    for jp in sorted(job_jsons):
        job_dir = jp.parent
        man = json.loads(jp.read_text())
        spec, inp_name = man.get("spec_sha1"), man.get("inp")
        if not spec or not inp_name:
            continue
        inp_path = job_dir / inp_name
        if not inp_path.exists():
            continue

        disk_text = inp_path.read_text(errors="replace")
        xyz_match = jobio._XYZFILE_RE.search(disk_text)
        xyz_bytes = None
        if xyz_match:
            xyz_path = job_dir / xyz_match.group(1)
            if xyz_path.exists():
                xyz_bytes = xyz_path.read_bytes()

        # 1) The .inp/.xyz as they sit in job_dir (NEVER the manifest's
        # xyz_src: it points to the original folder) must reproduce spec_sha1 — this
        # is exactly prepare_orca_job's "legacy" reconstruction.
        stored_hash = jobio.job_spec_sha1(disk_text, xyz_bytes)
        assert stored_hash == spec, (
            f"{jp}: job_spec_sha1(.inp on disk) != manifest's spec_sha1")
        n_checked += 1

        # 2) Re-render with the CURRENT template and render function.
        # "opt" can't be re-rendered (COORDS comes from the CREST ensemble,
        # which doesn't persist; xyz_sha1 is null in these manifests).
        step = _STEP_BY_INP.get(inp_name)
        if step is None or step == "opt":
            continue
        charge_mult = orca_out._parse_charge_mult_from_sp_inp(inp_path)
        if charge_mult is None:
            continue
        charge, mult = charge_mult
        kw = dict(CHARGE=charge, MULT=mult, NPROCS=_render.NPROCS,
                  MAXCORE=_render.MAXCORE)
        if step == "numfreq":
            kw = dict(CHARGE=charge, MULT=mult,
                      NPROCS_NUMFREQ=_render.NPROCS, MAXCORE_NUMFREQ=_render.MAXCORE)
        if step == "tddft":
            kw["GBW_PATH"] = "sp.gbw"
        rerendered_text = pipeline_orca.get_template(step).format(**kw)
        rerendered_hash = jobio.job_spec_sha1(rerendered_text, xyz_bytes)
        if rerendered_hash != spec:
            rerender_mismatches.append((str(jp.relative_to(REPO_ROOT)), step))

    # numfreq changed templates (analytic DEFGRID2 Hessian
    # instead of NumFreq Grid 4): the old numfreq runs must NOT re-render
    # the same with the current template (the pipeline would correctly
    # treat them as stale). sp/sp_gas/sp_smd/tddft must still match.
    mismatched_steps = {step for _, step in rerender_mismatches}
    assert mismatched_steps <= {"numfreq"}, (
        f"re-render mismatch other than expected (only 'numfreq' should "
        f"fail): {rerender_mismatches}")


# ── A4: CLI structure (6 subcommands) ──────────────────────────────────────

@pytest.mark.skipif(sys.platform == "win32",
                    reason="run is not supported on native Windows (use WSL)")
def test_a4_cli_structure():
    with _render.snapshot_globals(m):
        result = _render.capture_cli_structure(m)
    result_actions = {cmd: {"actions": d["actions"]} for cmd, d in result.items()}
    golden = _load_golden("a4_cli.json")
    assert result_actions == golden


# ── A5a: --cores / --gv-cutoff / --rerun-stale reach their readers ───────

@pytest.mark.skipif(sys.platform == "win32",
                    reason="run is not supported on native Windows (use WSL)")
def test_a5_cores_propagates_to_stage_readers(tmp_path):
    missing_xyz = tmp_path / "missing_mol" / "fake.xyz"
    with _render.snapshot_globals(m):
        rc = m.main(["run", "--mol", str(missing_xyz), "--cores", "6"])
        assert rc == 1   # sys.exit(f"ERROR: {missing_xyz} not found")

        rp = runtime.ResourceProfile.detect_with_batch(total_cores=6, batch_size=1)
        assert runtime.NPROCS           == rp.nprocs_opt
        assert runtime.MAXCORE          == rp.maxcore_opt
        assert runtime.NPROCS           == rp.nprocs_opt
        assert runtime.MAXCORE          == rp.maxcore_opt
        assert runtime.NPROCS_NUMFREQ   == rp.nprocs_numfreq
        assert runtime.MAXCORE_NUMFREQ  == rp.maxcore_numfreq
        assert runtime.NPROCS_TDDFT     == rp.nprocs_tddft
        assert runtime.MAXCORE_TDDFT    == rp.maxcore_tddft
        assert runtime.NPROCS_CREST     == rp.nprocs_crest


@pytest.mark.skipif(sys.platform == "win32",
                    reason="run is not supported on native Windows (use WSL)")
def test_a5_rerun_stale_propagates_to_prepare_orca_job(tmp_path):
    missing_xyz = tmp_path / "missing_mol" / "fake.xyz"
    with _render.snapshot_globals(m):
        assert config.RERUN_STALE is False
        rc = m.main(["run", "--mol", str(missing_xyz), "--rerun-stale"])
        assert rc == 1
        assert config.RERUN_STALE is True


def test_a5_gv_cutoff_propagates_to_pka_readers(tmp_path):
    missing_root = tmp_path / "nope"
    with _render.snapshot_globals(m):
        rc = m.main(["pka", "--work-root", str(missing_root), "--gv-cutoff", "42.5"])
        assert rc == 2   # parser.error: runs/ folder doesn't exist
        # Live readers (read GV_CUTOFF at call time, not just as a
        # parameter default — see run_goodvibes()/get_thermochem(), which
        # DO bind the default at module-load time and never see this
        # change; reported, not fixed).
        assert config.GV_CUTOFF == 42.5
        assert config.GV_CUTOFF == 42.5


# ── A5b: "external importer" pattern ────────────

def test_a5b_external_importer_overrides_nprocs_crest(tmp_path, monkeypatch):
    """An external script that imports the package and sets:
    maaqc._apply_censo_args(Namespace(censo_refine=True, censo_rc=None))
    runtime.NPROCS_CREST = cores
    and checks that the CENSO/CREST launch code (see _censo_resume_refine)
    reads the value that was set, without going through argparse."""
    refine_rc = tmp_path / "censo2rc_refine"
    refine_rc.write_text("# fake rc, only for the is_file() check\n")
    monkeypatch.setattr(config, "CENSO_REFINE_RC", refine_rc)

    class _Sentinel(Exception):
        """Cuts execution right after NPROCS_CREST is read, before
        touching the shared CPU lock (the real _acquire_cpu_pool) or
        launching CENSO."""

    captured: dict = {}

    def _spy_acquire_cpu_pool(n_cores, log, tag):
        captured["n_cores"] = n_cores
        raise _Sentinel

    with _render.snapshot_globals(m):
        pipeline_censo._apply_censo_args(argparse.Namespace(censo_refine=True, censo_rc=None))
        runtime.NPROCS_CREST = 7   # same order as resume_censo_refine.py

        monkeypatch.setattr(runtime, "_acquire_cpu_pool", _spy_acquire_cpu_pool)

        done_out = tmp_path / "1_SCREENING.out"
        done_out.write_text("fake censo output\n")
        (tmp_path / "1_SCREENING.xyz").write_text(
            "2\ncomment\nH   0.0 0.0 0.0\nH   0.0 0.0 1.0\n")

        with pytest.raises(_Sentinel):
            pipeline_censo._censo_resume_refine(done_out, charge=0, temperature=298.15,
                                   log=logging.getLogger("test_a5b"))

    assert captured["n_cores"] == 7


# ── B: numeric freezing of pka --pair / collect / thermochem (AP fixtures) ─
#
# Unlike A1-A5 above, these depend on an external tool (GoodVibes) and on
# real ORCA output text (tests/fixtures/AP/), not just on maaqc.py's own
# code — see B0 in the task report: fixture vs. unsanitized-original parity
# was checked once by hand, not as a test.

@pytest.fixture(scope="session")
def _gv_resolved_version():
    """The goodvibes version maaqc's OWN resolver (_resolve_gv_python) would
    actually use — may differ from `import goodvibes` in THIS interpreter
    (e.g. via MAAQC_GV_PYTHON)."""
    return _render.resolved_goodvibes_version(m)


def _require_goodvibes_430(version):
    if version is None:
        pytest.skip("maaqc's GoodVibes resolver (_resolve_gv_python) found "
                    "no usable goodvibes interpreter")
    if version != "4.3.0":
        pytest.skip(f"golden B1/B2/B3 values were frozen with goodvibes "
                    f"4.3.0; resolved {version!r} here")


def test_b1_thermochem_harmonic_vs_goodvibes(tmp_path, _gv_resolved_version):
    _require_goodvibes_430(_gv_resolved_version)
    golden = _load_golden("b1_thermochem.json")
    ap_dir = _render.copy_ap_fixtures(REPO_ROOT, tmp_path)
    with _render.snapshot_globals(m):
        result = {}
        for mol in ("APA", "APR"):
            result[mol] = {}
            for stage in ("03_freq_anal", "03_numfreq"):
                freq_out = ap_dir / "runs" / mol / stage / "conf_1" / "freq.out"
                result[mol][stage] = _render.b1_thermochem(m, freq_out)
    _render.assert_numeric_close(result, golden)


def test_b2_pka_pair_no_correction(tmp_path, _gv_resolved_version):
    _require_goodvibes_430(_gv_resolved_version)
    golden = _load_golden("b2_pka_pair.json")
    ap_dir = _render.copy_ap_fixtures(REPO_ROOT, tmp_path)
    with _render.snapshot_globals(m):
        result = _render.b2_pka_pair(m, ap_dir / "runs")
    _render.assert_numeric_close(result, golden["no_correction"])


def test_b2_pka_pair_pyridinium_default_rejected(tmp_path, _gv_resolved_version):
    """--empirical-correction pair=pyridinium, exactly as the --help text
    suggests for this pair — CURRENTLY rejected (ok=False): the pyridinium
    calibrator has only n=1 point. Frozen as-is; see test below for the
    --allow-n1 override."""
    _require_goodvibes_430(_gv_resolved_version)
    golden = _load_golden("b2_pka_pair.json")
    ap_dir = _render.copy_ap_fixtures(REPO_ROOT, tmp_path)
    with _render.snapshot_globals(m):
        result = _render.b2_pka_pair(m, ap_dir / "runs",
                                     empirical_correction="pair=pyridinium")
    _render.assert_numeric_close(result, golden["pyridinium_default"])


def test_b2_pka_pair_pyridinium_allow_n1(tmp_path, _gv_resolved_version):
    _require_goodvibes_430(_gv_resolved_version)
    golden = _load_golden("b2_pka_pair.json")
    ap_dir = _render.copy_ap_fixtures(REPO_ROOT, tmp_path)
    with _render.snapshot_globals(m):
        result = _render.b2_pka_pair(m, ap_dir / "runs",
                                     empirical_correction="pair=pyridinium",
                                     extra_args=["--allow-n1"])
    _render.assert_numeric_close(result, golden["pyridinium_allow_n1"])


def test_b3_collect_apa_apr(tmp_path, _gv_resolved_version):
    # collect also runs G_corr through GoodVibes (rc_thermochem_multiT), at
    # the per-T values passed to GoodVibes with `--temp`.
    _require_goodvibes_430(_gv_resolved_version)
    golden = _load_golden("b3_collect.json")
    ap_dir = _render.copy_ap_fixtures(REPO_ROOT, tmp_path)
    project_root = ap_dir.parent
    with _render.snapshot_globals(m):
        result = {state: _render.b3_collect(m, project_root, "AP", state)
                  for state in ("APA", "APR")}
    _render.assert_numeric_close(result, golden)


def test_gv_temp_flag_actually_changes_g_corr(tmp_path, _gv_resolved_version):
    """Regression: `_run_goodvibes_uncached` must pass `--temp`, not
    `-t` (GoodVibes 4.x's parse_known_args silently drops `-t` and always
    computes at 298.15 K)."""
    _require_goodvibes_430(_gv_resolved_version)
    ap_dir = _render.copy_ap_fixtures(REPO_ROOT, tmp_path)
    freq_out = ap_dir / "runs" / "APA" / "03_freq_anal" / "conf_1" / "freq.out"
    thermo._GV_MEM_CACHE.clear()
    g_250 = thermo.run_goodvibes(freq_out, T=250.0)
    thermo._GV_MEM_CACHE.clear()
    g_298 = thermo.run_goodvibes(freq_out, T=298.15)
    assert g_250["ok"] and g_298["ok"]
    assert g_250["G_corr"] != g_298["G_corr"]
