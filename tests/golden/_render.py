"""
Render helpers shared by capture.py and test_golden.py.

Both call the SAME functions so the test (under pytest, Python 3.13/3.14)
checks exactly what capture.py froze (under the reference env). Never runs real
ORCA (run_orca is stubbed) nor touches other folders or the shared CPU lock
/tmp/maaqc_cpu_lock.json (that's why A1 calls the workers
_opt_worker/_numfreq_worker/..., NEVER stage_*/_run_batched, which do go
through that lock).
"""
from __future__ import annotations

import contextlib
import logging
import math
import shutil
import subprocess
from pathlib import Path
from typing import Optional

from maaqc import core
from maaqc.pipeline import select as pipeline_select
from maaqc.pipeline import stages as pipeline_stages
from maaqc.pipeline import orca as pipeline_orca
from maaqc.pka import calib as pka_calib
from maaqc.pka import cli as pka_cli
from maaqc.collect import core as collect_core
from maaqc import config
from maaqc import runtime
from maaqc import jobio
from maaqc import thermo

LOG = logging.getLogger("golden_render")
LOG.addHandler(logging.NullHandler())

_MISSING = object()

# Fixed, arbitrary render parameters: job_spec_sha1 ignores resources
# (%pal/%maxcore), so these values must not affect any hash (see
# test_spec_ignores_resources_but_not_chemistry in test_maaqc.py).
CHARGE  = 0
NPROCS  = 4
MAXCORE = 3000


@contextlib.contextmanager
def _patched(d: dict, **kwargs):
    """Patch entries of a dict (e.g. fn.__globals__) and restore them."""
    missing = kwargs.keys() - d.keys()
    assert not missing, f"stale patch target(s): {sorted(missing)}"
    old = {k: d[k] for k in kwargs}
    d.update(kwargs)
    try:
        yield
    finally:
        for k, v in old.items():
            d[k] = v


def _fail_run_orca(*_a, **_kw) -> bool:
    """Stub for run_orca: never launches ORCA, always reports failure."""
    return False


def fixed_atoms():
    """Fixed diatomic placeholder geometry (same pattern as test_maaqc.py's
    _xyz())."""
    from ase import Atoms
    return Atoms("HH", positions=[(0.0, 0.0, 0.0), (0.0, 0.0, 0.74)])


def write_fixed_xyz(path: Path) -> None:
    path.write_text("2\nE -1.0\nH 0.0 0.0 0.0\nH 0.0 0.0 0.7400\n")


def template_shas(m) -> dict:
    """A1a: sha1 of every TEMPLATE_* module attribute + the set of names
    (the test also fails if a TEMPLATE_* is added or removed)."""
    names = sorted(n for n in vars(m) if n.startswith("TEMPLATE_"))
    return {
        "names": names,
        "sha1": {n: jobio._sha1_bytes(getattr(m, n).encode()) for n in names},
    }


def job_spec_shas(m, tmp_path: Path) -> dict:
    """A1b: job_spec_sha1 of one representative job of each kind, driven
    through the real worker functions (never stage_*/_run_batched)."""
    out = {}
    atoms = fixed_atoms()
    log = LOG

    # ── opt: COORDS inline (atoms_to_xyz_block), no xyz_src ───────────────
    conf_dir = tmp_path / "02_opt" / "conf_1"
    task = {"conf_id": "conf_1", "conf_dir": conf_dir, "atoms": atoms,
            "charge": CHARGE, "template": pipeline_orca.get_template("opt"),
            "nprocs": NPROCS, "maxcore": MAXCORE, "log": log}
    with _patched(pipeline_orca.__dict__, run_orca=_fail_run_orca):
        pipeline_orca._opt_worker(task)
    out["opt"] = jobio.read_manifest(conf_dir)["spec_sha1"]

    # ── numfreq: xyz_src = opt_opt.xyz from 02_opt/conf_1 ─────────────────
    opt_xyz = conf_dir / "opt_opt.xyz"
    write_fixed_xyz(opt_xyz)
    freq_dir = tmp_path / "03_numfreq" / "conf_1"
    task = {"conf_id": "conf_1", "opt_dir": conf_dir, "freq_dir": freq_dir,
            "charge": CHARGE, "template": pipeline_orca.get_template("numfreq"),
            "nprocs": NPROCS, "maxcore": MAXCORE, "log": log}
    with _patched(pipeline_orca.__dict__, run_orca=_fail_run_orca):
        pipeline_select._numfreq_worker(task)
    out["numfreq"] = jobio.read_manifest(freq_dir)["spec_sha1"]

    # ── numfreq_restart: same geometry, but with a partial
    # freq_D*.res.Gradients to force the Restart true branch (write_text !=
    # inp_text). The manifest's spec_sha1 is still that of the FRESH text
    # (see prepare_orca_job: the fingerprint is inp_text's, not
    # write_text's); what we additionally freeze here is the LITERAL .inp
    # written to disk.
    restart_dir = tmp_path / "03_numfreq_restart" / "conf_1"
    restart_dir.mkdir(parents=True)
    (restart_dir / "freq_D00001.res.Gradients").write_text("fake gradient\n")
    write_fixed_xyz(restart_dir / "opt_opt.xyz")
    task = {"conf_id": "conf_1", "opt_dir": conf_dir, "freq_dir": restart_dir,
            "charge": CHARGE, "template": pipeline_orca.get_template("numfreq"),
            "nprocs": NPROCS, "maxcore": MAXCORE, "log": log}
    with _patched(pipeline_orca.__dict__, run_orca=_fail_run_orca):
        pipeline_select._numfreq_worker(task)
    restart_inp = restart_dir / "freq.inp"
    assert "Restart true" in restart_inp.read_text(), (
        "the fixture did not trigger _numfreq_worker's restart branch — check it")
    out["numfreq_restart"] = jobio.read_manifest(restart_dir)["spec_sha1"]
    out["numfreq_restart_disk_inp_sha1"] = jobio._sha1_bytes(restart_inp.read_bytes())

    # ── sp: xyz_src resolved from freq_dir (resolve_opt_xyz) ──────────────
    write_fixed_xyz(freq_dir / "opt_opt.xyz")
    mol_dir = tmp_path / "mol"
    task = {"conf_id": "conf_1", "freq_dir": freq_dir, "charge": CHARGE,
            "template": pipeline_orca.get_template("sp"), "nprocs": NPROCS,
            "maxcore": MAXCORE, "mol_dir": mol_dir, "log": log}
    with _patched(pipeline_orca.__dict__, run_orca=_fail_run_orca):
        pipeline_orca._sp_worker(task)
    sp_dir = mol_dir / "04_sp" / "conf_1"
    out["sp"] = jobio.read_manifest(sp_dir)["spec_sha1"]

    # ── sp_gas / sp_smd: charge/mult are read back from the sp.inp already
    # written ────────────────────────────────────────────────────────────
    for kind in ("gas", "smd"):
        task = {"conf_id": "conf_1", "sp_dir": sp_dir,
                "template": pipeline_orca.get_template(f"sp_{kind}"), "nprocs": NPROCS,
                "maxcore": MAXCORE, "mol_dir": mol_dir, "log": log}
        with _patched(pipeline_orca.__dict__, run_orca=_fail_run_orca):
            pipeline_orca._sp_solv_worker(task, kind=kind)
        subdir = {"gas": core.SUBDIR_SP_GAS, "smd": core.SUBDIR_SP_SMD}[kind]
        out_dir = mol_dir / subdir / "conf_1"
        out[f"sp_{kind}"] = jobio.read_manifest(out_dir)["spec_sha1"]

    # ── tddft: xyz_src resolved from sp_dir; needs sp.gbw so it isn't skipped
    (sp_dir / "sp.gbw").write_bytes(b"\x00")
    task = {"conf_id": "conf_1", "sp_dir": sp_dir, "charge": CHARGE,
            "template": pipeline_orca.get_template("tddft"), "nprocs": NPROCS,
            "maxcore": MAXCORE, "mol_dir": mol_dir, "log": log}
    with _patched(pipeline_orca.__dict__, run_orca=_fail_run_orca):
        pipeline_select._tddft_worker(task)
    tddft_dir = mol_dir / "05_tddft" / "conf_1"
    out["tddft"] = jobio.read_manifest(tddft_dir)["spec_sha1"]

    # ── sp_nroot: the .format() lives inside stage_sp_nroot(), which calls
    # _run_batched (touches the shared CPU lock) — it's stubbed to capture
    # the already-built task, and the render is driven with
    # _orca_job_worker directly (same as _run_batched normally does,
    # minus the lock).
    nroot_mol_dir = tmp_path / "nroot_mol"
    nroot_conf_dir = nroot_mol_dir / "02_opt" / "conf_1"
    nroot_conf_dir.mkdir(parents=True)
    write_fixed_xyz(nroot_conf_dir / "opt_opt.xyz")
    (nroot_conf_dir / "opt.out").write_text(
        "...\nFINAL SINGLE POINT ENERGY   -1.00000000\n"
        "THE OPTIMIZATION HAS CONVERGED\n****ORCA TERMINATED NORMALLY****\n")
    captured_tasks: list = []

    def _fake_run_batched(tasks, worker, batch_size, nprocs, log, tag,
                          result_key, **_kw):
        captured_tasks.extend(tasks)
        return []

    with _patched(pipeline_orca.__dict__, _run_batched=_fake_run_batched):
        pipeline_stages.stage_sp_nroot(nroot_mol_dir, CHARGE, log, n_top=5)
    assert len(captured_tasks) == 1, "expected exactly 1 selected conformer"
    with _patched(pipeline_orca.__dict__, run_orca=_fail_run_orca):
        pipeline_orca._orca_job_worker(captured_tasks[0])
    nroot_dir = nroot_mol_dir / "06_sp_nroot" / "conf_1"
    out["sp_nroot"] = jobio.read_manifest(nroot_dir)["spec_sha1"]

    return out


# ─────────────────────────────────────────────
#  A4: CLI structure (6 subcommands)
# ─────────────────────────────────────────────

def _mask_default(dest: str, default):
    """Replaces machine-dependent defaults (home, topology, resolved
    external binaries) with a stable marker so the golden doesn't depend
    on who generated it. `orca_plot`'s default is resolved lazily
    (MAAQC_ORCA_PLOT/MAAQC_ORCA/PATH) -- its exact value
    depends on what's installed/set on the capturing machine, which the
    CLI-structure golden doesn't care about, so it's masked
    unconditionally instead of only when it starts with $HOME."""
    if dest == "orca_plot":
        return "<RESOLVED_ORCA_PLOT>"
    return default


def _serialize_default(v):
    if isinstance(v, Path):
        return str(v)
    if isinstance(v, tuple):
        return list(v)
    return v


def _type_name(a) -> str:
    t = a.type
    if t is None:
        return "str"
    return getattr(t, "__name__", str(t))


def _action_info(a) -> dict:
    return {
        "option_strings": list(a.option_strings),
        "dest":           a.dest,
        "default":        _serialize_default(_mask_default(a.dest, a.default)),
        "type":           _type_name(a),
        "choices":        list(a.choices) if a.choices is not None else None,
        "nargs":          a.nargs,
        "required":       bool(a.required),
    }


CLI_SUBCOMMANDS = ("run", "status", "collect", "pka", "cubes", "calibrate")


def capture_cli_structure(m) -> dict:
    """A4: parser._actions of the 6 subcommands, via `maaqc.py <cmd>
    --help` (SystemExit is caught by main() itself). Runs nothing from the
    pipeline: the HelpAction cuts parse_args() short before any
    _run_one/_main_*."""
    import argparse
    import contextlib
    import io

    results = {}
    for cmd in CLI_SUBCOMMANDS:
        orig_parse_args = argparse.ArgumentParser.parse_args
        holder: dict = {}

        def spy(self, *a, _orig=orig_parse_args, **kw):
            holder.setdefault("parser", self)
            return _orig(self, *a, **kw)

        argparse.ArgumentParser.parse_args = spy
        buf = io.StringIO()
        try:
            with contextlib.redirect_stdout(buf):
                m.main([cmd, "--help"])
        finally:
            argparse.ArgumentParser.parse_args = orig_parse_args

        parser = holder["parser"]
        actions = [_action_info(a) for a in parser._actions
                   if not isinstance(a, argparse._HelpAction)]
        results[cmd] = {"actions": actions, "help": buf.getvalue()}
    return results


# ─────────────────────────────────────────────
#  A5: global state propagation
# ─────────────────────────────────────────────

# These live in maaqc.runtime -- snapshot
# them on runtime instead of m (see snapshot_globals()).
RUNTIME_GLOBALS_TO_SNAPSHOT = (
    "NPROCS_CREST", "NPROCS", "MAXCORE", "NPROCS_NUMFREQ", "MAXCORE_NUMFREQ",
    "NPROCS_TDDFT", "MAXCORE_TDDFT", "NPROCS_ADC2", "MAXCORE_ADC2",
    "OPT_BATCH_SIZE", "SP_BATCH_SIZE", "TDDFT_BATCH_SIZE", "NUMFREQ_BATCH_SIZE",
)

# These live in maaqc.config -- snapshot
# them on config instead of m (see snapshot_globals()).
CONFIG_GLOBALS_TO_SNAPSHOT = (
    "RERUN_STALE", "ALLOW_NO_CENSO", "CENSO_REFINE", "CENSO_RC",
    "GV_CUTOFF", "GV_QS", "GV_QH", "PC_WORK_ROOT",
    "RC_WORK_ROOT",   # set by _main_collect() as a side effect (B3)
)


# ─────────────────────────────────────────────
#  B: numeric freezing (pka --pair / collect / thermochem) — AP fixtures
# ─────────────────────────────────────────────

def copy_ap_fixtures(repo_root: Path, dest: Path) -> Path:
    """Copies tests/fixtures/AP into dest/AP (NEVER operates on the
    checked-in fixtures directly: `pka`/`collect` write a run log and a
    per-freq.out GoodVibes cache next to the files they read). Returns
    dest/"AP"."""
    src = repo_root / "tests" / "fixtures" / "AP"
    ap_dest = dest / "AP"
    shutil.copytree(src, ap_dest)
    return ap_dest


def resolved_goodvibes_version(m) -> Optional[str]:
    """Version of goodvibes as resolved by maaqc's OWN _resolve_gv_python()
    (which may point at a different interpreter than the one running this
    code, e.g. via MAAQC_GV_PYTHON) — this is the version that actually
    backs run_goodvibes(), so it's what B1/B2 golden values depend on."""
    py = thermo._resolve_gv_python(force=True)
    try:
        out = subprocess.run(
            [py, "-c", "import goodvibes; print(goodvibes.__version__)"],
            capture_output=True, text=True, timeout=20)
        version = out.stdout.strip()
        return version or None
    except (OSError, subprocess.TimeoutExpired):
        return None


def b1_thermochem(m, freq_out: Path) -> dict:
    """B1: harmonic (pure RRHO, never damped by the cutoff) vs quasi-harmonic
    (GoodVibes mRRHO) thermochemistry at T_STD, using maaqc's own default
    cutoff/qs/qh (module globals GV_CUTOFF/GV_QS/GV_QH, read live by
    get_thermochem — never passed explicitly here)."""
    out = {}
    for source in ("harmonic", "goodvibes"):
        tc = thermo.get_thermochem(freq_out, T=core.T_STD, source=source)
        out[source] = {k: tc.get(k) for k in
                       ("G_corr", "H_corr", "S_total", "G_total_freq",
                        "ZPE", "n_imag", "ok", "warning")}
    return out


def b2_pka_pair(m, work_root: Path, *, empirical_correction: Optional[str] = None,
                extra_args: Optional[list] = None) -> dict:
    """B2: runs `pka --pair APA APR` through the real CLI (m.main), with the
    defaults a user gets (--spsmd/--goodvibes both default True, see
    test_pka_defaults_smd_y_goodvibes in test_maaqc.py): two passes,
    gcorr_source="harmonic" then "goodvibes".

    main() doesn't surface _run_pair's return value, so it's captured by
    spying on _run_pair and apply_empirical_correction (both module
    globals, looked up by name at call time inside main()/_run_pair — same
    mechanism the A5 tests rely on). _acquire_cpu_pool is stubbed to raise
    if ever called: `pka --pair` has no CENSO/CREST step and must never
    reach the shared CPU lock; this is a tripwire, not expected to fire.
    """
    argv = ["pka", "--work-root", str(work_root), "--pair", "APA", "APR"]
    if empirical_correction:
        argv += ["--empirical-correction", empirical_correction]
    if extra_args:
        argv += extra_args

    runs: list[tuple[str, dict]] = []
    corrections: list[dict] = []
    orig_run_pair = pka_cli._run_pair
    orig_apply = pka_calib.apply_empirical_correction

    def _spy_run_pair(args, gcorr_source="harmonic"):
        res = orig_run_pair(args, gcorr_source)
        runs.append((gcorr_source, res))
        return res

    def _spy_apply(*a, **kw):
        corr = orig_apply(*a, **kw)
        corrections.append(corr)
        return corr

    def _no_cpu_pool(*_a, **_kw):
        raise AssertionError("pka --pair must never reach the shared CPU lock")

    # Scan work_root.parent (the mol group dir, e.g. AP), not just
    # work_root: _setup_run_logger writes the run .log under
    # <group_dir>/logs/, one level ABOVE --work-root, so it would be missed
    # if we only scanned work_root itself.
    scan_root = work_root.parent
    files_before = set(scan_root.rglob("*"))
    with _patched(pka_cli.__dict__, _run_pair=_spy_run_pair), \
         _patched(pka_calib.__dict__, apply_empirical_correction=_spy_apply), \
         _patched(runtime.__dict__, _acquire_cpu_pool=_no_cpu_pool):
        rc = m.main(argv)
    new_files = sorted(
        p.relative_to(scan_root).as_posix() for p in (set(scan_root.rglob("*")) - files_before)
    )

    return {
        "rc": rc,
        "runs": {src: res["pka"] for src, res in runs},
        "corrections": corrections,
        # Expected: the GoodVibes disk cache next to each freq.out
        # (<freq.out>.gv_cache.json, see run_goodvibes()) and the run .log
        # and .meta.json (names carry a timestamp+pid, reported as patterns,
        # not frozen verbatim). No other CSV/JSON: `pka --pair` has no --export branch.
        "new_file_patterns": sorted({
            "<logs>/run_*.log" if p.startswith("logs/run_") and p.endswith(".log")
            else "<logs>/run_*.meta.json" if p.startswith("logs/run_") and p.endswith(".meta.json")
            else p
            for p in new_files
        }),
    }


def b3_collect(m, project_root: Path, mol: str, state: str) -> dict:
    """B3: runs `collect --mol <mol> --project-root <project_root> --state
    <state>` through the real CLI. collect_results() is spied on (same
    technique as B2) because _main_collect() only prints; it returns
    nothing and main() doesn't surface it either."""
    captured: list = []
    orig = collect_core.collect_results

    def _spy(mol_name):
        df_conf, df_tddft = orig(mol_name)
        captured.append((df_conf, df_tddft))
        return df_conf, df_tddft

    with _patched(collect_core.__dict__, collect_results=_spy):
        rc = m.main(["collect", "--mol", mol, "--project-root", str(project_root),
                    "--state", state])
    assert captured, "collect_results was never called"
    df_conf, df_tddft = captured[0]
    return {
        "rc": rc,
        "df_conf_columns": list(df_conf.columns),
        "df_conf_records": df_conf.to_dict(orient="records"),
        "df_tddft_empty": df_tddft.empty,
        "df_tddft_columns": list(df_tddft.columns),
    }


def assert_numeric_close(actual, golden, rtol=1e-10, path="$") -> None:
    """Recursive comparison for the B golden values: `==` is too strict for
    floats across numpy/goodvibes versions, and the n=1 empirical-correction
    fit legitimately produces NaN (r2/rmse/loo_rmse — undefined by
    construction), which `==` would never treat as matching golden NaN."""
    if isinstance(golden, dict):
        assert isinstance(actual, dict), f"{path}: expected dict, got {type(actual)}"
        assert actual.keys() == golden.keys(), (
            f"{path}: key mismatch, actual={sorted(actual.keys())} "
            f"golden={sorted(golden.keys())}")
        for k in golden:
            assert_numeric_close(actual[k], golden[k], rtol, f"{path}.{k}")
    elif isinstance(golden, list):
        assert isinstance(actual, list) and len(actual) == len(golden), (
            f"{path}: list length mismatch")
        for i, (a, g) in enumerate(zip(actual, golden)):
            assert_numeric_close(a, g, rtol, f"{path}[{i}]")
    elif isinstance(golden, float):
        if math.isnan(golden):
            assert isinstance(actual, float) and math.isnan(actual), (
                f"{path}: expected NaN, got {actual!r}")
        else:
            assert (isinstance(actual, (int, float))
                   and math.isclose(actual, golden, rel_tol=rtol, abs_tol=1e-12)), (
                f"{path}: {actual!r} != {golden!r} (rtol={rtol})")
    else:
        assert actual == golden, f"{path}: {actual!r} != {golden!r}"


@contextlib.contextmanager
def snapshot_globals(m):
    """Saves and restores the globals that main()/_main_*/_setup_run_resources
    mutate, so A5 tests don't leak into each other (e.g. a --gv-cutoff from
    one test must not survive into the next, see A4)."""
    saved = {name: getattr(runtime, name, _MISSING) for name in RUNTIME_GLOBALS_TO_SNAPSHOT}
    saved_config = {name: getattr(config, name, _MISSING)
                     for name in CONFIG_GLOBALS_TO_SNAPSHOT}
    saved_empirical = dict(pka_calib.EMPIRICAL_OPTS)
    saved_calib = (dict(pka_calib.EMPIRICAL_CALIBRATION), dict(pka_calib.CALIBRATION_META),
                   set(pka_calib._WARNED_ONCE), pka_calib._CALIBRATION_SOURCE_LOGGED)
    try:
        yield
    finally:
        for name, val in saved.items():
            if val is not _MISSING:
                setattr(runtime, name, val)
        for name, val in saved_config.items():
            if val is not _MISSING:
                setattr(config, name, val)
        pka_calib.EMPIRICAL_OPTS.clear()
        pka_calib.EMPIRICAL_OPTS.update(saved_empirical)
        for live, old in zip((pka_calib.EMPIRICAL_CALIBRATION, pka_calib.CALIBRATION_META,
                              pka_calib._WARNED_ONCE), saved_calib):
            live.clear()
            live.update(old)
        pka_calib._CALIBRATION_SOURCE_LOGGED = saved_calib[3]
