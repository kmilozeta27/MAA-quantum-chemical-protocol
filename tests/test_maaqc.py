"""
Tests for the maaqc package — `pytest tests/test_maaqc.py`

Cover the pieces where a mistake costs hours of computation or a wrong
pKa: detection of ORCA success/convergence, job manifest and resumption,
CPU reservation, proton constants and caches.
They never write to the real runs/: ORCA outputs are copied to
temporary directories.
"""
from __future__ import annotations

import argparse
import ast
import configparser
import io
import json
import logging
import math
import os
import shutil
import subprocess
import tempfile
import getpass
import sys
from pathlib import Path

import pytest

import maaqc
import maaqc.cli as m
from maaqc.pipeline import cli as pipeline_cli
from maaqc.pipeline import select as pipeline_select
from maaqc.pipeline import stages as pipeline_stages
from maaqc.pipeline import censo as pipeline_censo
from maaqc.pipeline import orca as pipeline_orca
from maaqc import core
from maaqc.pka import calib as pka_calib
from maaqc.pka import cycle as pka_cycle
from maaqc.pka import montecarlo as pka_mc
from maaqc.pka import report as pka_report
from maaqc.pka import cli as pka_cli
from maaqc import calibrate
from maaqc import runmeta
from maaqc.collect import cli as collect_cli
from maaqc.collect import core as collect_core
from maaqc.collect import spectra as collect_spectra
from maaqc import orca_out
from maaqc import config
from maaqc import cubes
from maaqc import runtime
from maaqc import jobio
from maaqc import thermo

ROOT = Path(__file__).resolve().parent.parent
REAL_OPT   = ROOT / "tests/fixtures/AP/runs/APR/02_opt/conf_1/opt.out"
REAL_FREQ  = ROOT / "tests/fixtures/AP/runs/APR/03_numfreq/conf_1/freq.out"

needs = lambda p: pytest.mark.skipif(not p.exists(), reason=f"missing {p} (sparse checkout)")
LOG = logging.getLogger("test_maaqc")


# ── loading by suffix ──────────────────────────────────────────────────────

@pytest.mark.parametrize("name,charge", [
    ("SA", 1), ("SB", -1), ("SC", -2), ("SD", 0), ("MR", 0),
    ("AB2", -1), ("mol_a", 1), ("MGLYVAL", None), ("", None), ("123", None),
])
def test_infer_charge_from_name(name, charge):
    assert config.infer_charge_from_name(name) == charge


# ── success / convergence / imaginaries ─────────────────────────────────────

@needs(REAL_OPT)
def test_check_success_and_convergence_real(tmp_path):
    assert orca_out.check_success(REAL_OPT)
    assert orca_out.check_opt_converged(REAL_OPT)
    trunc = tmp_path / "opt.out"
    trunc.write_bytes(REAL_OPT.read_bytes()[:-5000])
    assert not orca_out.check_success(trunc)
    assert not orca_out.check_opt_converged(trunc)


def test_opt_maxiter_is_not_converged(tmp_path):
    out = tmp_path / "opt.out"
    out.write_text("...\nThe optimization did not converge but reached the maximum "
                   "number of optimization cycles.\n****ORCA TERMINATED NORMALLY****\n")
    assert orca_out.check_success(out)
    assert not orca_out.check_opt_converged(out)


def test_check_success_missing(tmp_path):
    assert not orca_out.check_success(tmp_path / "nope.out")


@needs(REAL_FREQ)
def test_check_no_imaginary_real():
    assert orca_out.check_no_imaginary(REAL_FREQ) in (True, False)


def test_check_no_imaginary_synthetic(tmp_path):
    block = ("VIBRATIONAL FREQUENCIES\n-----\n"
             "   0:         0.00 cm**-1\n"
             "   6:      -123.45 cm**-1 ***imaginary mode***\n"
             "   7:       250.00 cm**-1\nNORMAL MODES\n")
    bad = tmp_path / "bad.out"
    bad.write_text(block)
    good = tmp_path / "good.out"
    good.write_text(block.replace("-123.45", "123.45"))
    assert not orca_out.check_no_imaginary(bad)
    assert orca_out.check_no_imaginary(good)
    assert not orca_out.check_no_imaginary(tmp_path / "missing.out")   # before: True





# ── T-dependent proton constants ─────────────────────────────────────────────

def test_proton_constants_exact_at_Tstd():
    assert core.g_hplus_gas(core.T_STD) == pytest.approx(core.G_HPLUS_GAS, abs=1e-12)
    assert core.dg_conc_corr(core.T_STD) == pytest.approx(core.DG_CONC_CORR, abs=1e-12)
    assert core.g_hplus_aq(core.T_STD) == pytest.approx(core.G_HPLUS_AQ_BORN, abs=1e-12)


def test_proton_constants_temperature_dependence():
    # δG_conc(T) = RT ln(R'T): analytical value independent of the anchor
    T = 250.0
    analytic = core.R_KCAL * T * math.log(core.R_LATM * T)
    anchored_offset = core.DG_CONC_CORR - core.R_KCAL * core.T_STD * math.log(core.R_LATM * core.T_STD)
    assert core.dg_conc_corr(T) == pytest.approx(analytic + anchored_offset, abs=1e-12)
    # H⁺ gas: dG/dT = −S(T) < 0, so G rises as T drops
    assert core.g_hplus_gas(250.0) > core.g_hplus_gas(274.15) > core.g_hplus_gas(298.15) > core.g_hplus_gas(310.0)
    assert core.g_hplus_gas(250.0) == pytest.approx(-5.05, abs=0.01)


def test_born_equals_direct_algebraically():
    """The Born cycle reduces to the aqueous subtraction + G(H⁺,aq) at any T."""
    H2K = core.HARTREE_TO_KCAL
    Eaq_a, Eaq_b, Egas_a, Egas_b, Gc_a, Gc_b = -500.1, -499.6, -500.0, -499.4, 0.21, 0.20
    for T in core.TEMPS_K:
        conc = core.dg_conc_corr(T)
        dG_gas = ((Egas_b + Gc_b) - (Egas_a + Gc_a)) * H2K + core.g_hplus_gas(T)
        born = (dG_gas + (Eaq_b - Egas_b) * H2K + conc + core.DG_SOLV_HPLUS + conc
                - ((Eaq_a - Egas_a) * H2K + conc))
        direct = ((Eaq_b + Gc_b) - (Eaq_a + Gc_a)) * H2K + core.g_hplus_aq(T)
        assert born == pytest.approx(direct, abs=1e-9)


# ── job fingerprint / manifest / file ────────────────────────────────────────

SP_TMPL = pipeline_orca.TEMPLATE_SP


def _sp(charge=0, nprocs=4, maxcore=3000):
    return SP_TMPL.format(CHARGE=charge, MULT=1, NPROCS=nprocs, MAXCORE=maxcore)


def test_spec_ignores_resources_but_not_chemistry():
    assert jobio.job_spec_sha1(_sp(nprocs=4, maxcore=3000)) == jobio.job_spec_sha1(_sp(nprocs=8, maxcore=1000))
    # %maxcore alone (same nprocs): must also be ignored (RAM/core, not chemistry).
    assert jobio.job_spec_sha1(_sp(nprocs=4, maxcore=3000)) == jobio.job_spec_sha1(_sp(nprocs=4, maxcore=1000))
    assert jobio.job_spec_sha1(_sp(charge=0)) != jobio.job_spec_sha1(_sp(charge=-1))
    # TEMPLATE_ADC2 repeats MAXCORE_ADC2 twice (%maxcore and %mdci MaxCore,
    # two different _SPEC_STRIP_RES regexes): both must be ignored.
    adc2 = lambda maxcore: pipeline_orca.TEMPLATE_ADC2.format(CHARGE=0, MULT=1, NPROCS_ADC2=4,
                                                  MAXCORE_ADC2=maxcore)
    assert jobio.job_spec_sha1(adc2(5000)) == jobio.job_spec_sha1(adc2(8000))


def test_numfreq_restart_text_same_spec():
    fresh = pipeline_orca.TEMPLATE_NUMFREQ.format(CHARGE=-1, MULT=1, NPROCS_NUMFREQ=8, MAXCORE_NUMFREQ=2000)
    rst = pipeline_select._numfreq_restart_text(fresh)
    assert "Restart true" in rst and rst.index("%freq") < rst.index("* xyzfile")
    assert jobio.job_spec_sha1(rst) == jobio.job_spec_sha1(fresh)


def test_tddft_guess_moread_does_not_change_spec():
    new = pipeline_orca.TEMPLATE_TDDFT.format(CHARGE=0, MULT=1, NPROCS=6, MAXCORE=2000, GBW_PATH="sp.gbw")
    assert "Guess   MORead" in new
    old = new.replace("  Guess   MORead\n", "")
    assert jobio.job_spec_sha1(new) == jobio.job_spec_sha1(old)


def _xyz(tmp, name="opt_opt.xyz", dx=0.0):
    p = tmp / name
    p.write_text(f"2\nE -1.0\nH 0.0 0.0 0.0\nH 0.0 0.0 {0.74 + dx:.4f}\n")
    return p


def _finish(job_dir, stem):
    (job_dir / f"{stem}.out").write_text("...\n****ORCA TERMINATED NORMALLY****\n")


def test_prepare_orca_job_lifecycle(tmp_path, monkeypatch, caplog):
    src = _xyz(tmp_path)
    job = tmp_path / "job"
    inp = jobio.prepare_orca_job(job, "sp.inp", _sp(0), LOG, "SP", xyz_src=src)
    assert inp.exists() and (job / "opt_opt.xyz").exists()
    man = jobio.read_manifest(job)
    assert man["status"] == "prepared" and man["spec_sha1"]
    _finish(job, "sp")

    # same fingerprint (only resources change) → reused, no warning
    caplog.clear()
    jobio.prepare_orca_job(job, "sp.inp", _sp(0, nprocs=8), LOG, "SP", xyz_src=src)
    assert "different parameters" not in caplog.text

    # charge changes → warning, result is kept
    monkeypatch.setattr(config, "RERUN_STALE", False)
    jobio.prepare_orca_job(job, "sp.inp", _sp(-1), LOG, "SP", xyz_src=src)
    assert "different parameters" in caplog.text
    assert (job / "sp.out").exists()
    assert "stale_detected" in jobio.read_manifest(job)

    # with --rerun-stale → archived and the input is rewritten
    monkeypatch.setattr(config, "RERUN_STALE", True)
    jobio.prepare_orca_job(job, "sp.inp", _sp(-1), LOG, "SP", xyz_src=src)
    assert not (job / "sp.out").exists()
    archived = list((job / "_archive").glob("*_stale/sp.out"))
    assert archived, "the stale .out must be archived, not deleted"
    assert "* xyzfile -1 1" in (job / "sp.inp").read_text()


def test_prepare_detects_changed_source_geometry(tmp_path, caplog, monkeypatch):
    monkeypatch.setattr(config, "RERUN_STALE", False)
    job = tmp_path / "job"
    jobio.prepare_orca_job(job, "sp.inp", _sp(0), LOG, "SP", xyz_src=_xyz(tmp_path))
    _finish(job, "sp")
    caplog.clear()
    other = _xyz(tmp_path, "other.xyz", dx=0.05)
    jobio.prepare_orca_job(job, "sp.inp", _sp(0), LOG, "SP", xyz_src=other)
    assert "different parameters" in caplog.text


def test_prepare_backfills_legacy_job(tmp_path):
    """A job older than the manifest with the same input is accepted and recorded."""
    src = _xyz(tmp_path)
    job = tmp_path / "legacy"
    job.mkdir()
    shutil.copy(src, job / "opt_opt.xyz")
    (job / "sp.inp").write_text(_sp(0, nprocs=12))
    _finish(job, "sp")
    jobio.prepare_orca_job(job, "sp.inp", _sp(0), LOG, "SP", xyz_src=src)
    man = jobio.read_manifest(job)
    assert man.get("backfilled") and man["status"] == "ok"
    assert (job / "sp.inp").read_text() == _sp(0, nprocs=12)   # untouched


def test_archive_files_never_overwrites(tmp_path):
    f = tmp_path / "a.out"
    f.write_text("1")
    d1 = jobio.archive_files(tmp_path, [f], "failed")
    f.write_text("2")
    d2 = jobio.archive_files(tmp_path, [f], "failed")
    assert d1 != d2 and (d1 / "a.out").read_text() == "1" and (d2 / "a.out").read_text() == "2"


def test_atomic_write(tmp_path):
    p = tmp_path / "x.json"
    jobio.atomic_write(p, '{"a": 1}')
    assert json.loads(p.read_text()) == {"a": 1}
    assert not [q for q in tmp_path.iterdir() if q.name.endswith(".tmp")]


# ── OPT resumption ──────────────────────────────────────────────────────────

def _opt_inp(coords="H 0 0 0\nH 0 0 0.9"):
    return pipeline_orca.TEMPLATE_OPT.format(CHARGE=0, MULT=1, NPROCS=4, MAXCORE=3000, COORDS=coords)


def test_opt_restart_uses_partial_geometry(tmp_path):
    canonical = _opt_inp()
    jobio.update_manifest(tmp_path, spec_sha1=jobio.job_spec_sha1(canonical))
    (tmp_path / "opt.xyz").write_text("2\ncycle 7\nH 0.0 0.0 0.0\nH 0.0 0.0 0.7412\n")
    (tmp_path / "opt.gbw").write_bytes(b"\0" * 16)
    txt = pipeline_orca._opt_restart_input(tmp_path, canonical, 2, LOG, "conf_1")
    assert "H 0.0 0.0 0.7412" in txt and "H 0 0 0.9" not in txt
    assert "! MORead" in txt and (tmp_path / "opt_restart.gbw").exists()
    assert txt.rstrip().endswith("*")


def test_opt_restart_refuses_other_job_or_wrong_natoms(tmp_path):
    (tmp_path / "opt.xyz").write_text("2\nc\nH 0 0 0\nH 0 0 0.74\n")
    jobio.update_manifest(tmp_path, spec_sha1="other-job")
    assert pipeline_orca._opt_restart_input(tmp_path, _opt_inp(), 2, LOG, "c") is None
    jobio.update_manifest(tmp_path, spec_sha1=jobio.job_spec_sha1(_opt_inp()))
    assert pipeline_orca._opt_restart_input(tmp_path, _opt_inp(), 3, LOG, "c") is None


def test_resolve_opt_xyz_refreshes_stale_copy(tmp_path):
    canon = tmp_path / "opt_opt.xyz"
    canon.write_text("old")
    os.utime(canon, (1, 1))
    (tmp_path / "opt.xyz").write_text("new")
    assert orca_out.resolve_opt_xyz(tmp_path) == canon
    assert canon.read_text() == "new"


# ── ensemble CONF# ──────────────────────────────────────────────────────────

def test_index_frames_by_conf_id_plain_and_extxyz(tmp_path):
    plain = tmp_path / "plain.xyz"
    plain.write_text("2\nCONF7 -1.0\nH 0 0 0\nH 0 0 0.74\n2\nCONF3 -0.9\nH 0 0 0\nH 0 0 0.75\n")
    idx = core.index_frames_by_conf_id(plain)
    assert set(idx) == {"CONF7", "CONF3"}
    assert idx["CONF3"].positions[1][2] == pytest.approx(0.75)
    ext = tmp_path / "ext.xyz"
    ext.write_text('2\nCONF5=T energy=-1.0\nH 0 0 0\nH 0 0 0.74\n')
    assert set(core.index_frames_by_conf_id(ext)) == {"CONF5"}


# ── CPUs: topology and inter-process lock ───────────────────────────────────

@pytest.mark.skipif(not hasattr(os, "sched_getaffinity"),
                    reason="os.sched_getaffinity is Linux-only")
def test_topology_covers_affinity():
    pus = set(os.sched_getaffinity(0))
    assert set(runtime.PU_TO_CORE) >= pus
    assert set(runtime.usable_pus()).isdisjoint(runtime.LP_CORE_SINGLES)


def test_pinning_available_false_without_taskset(monkeypatch):
    """No taskset binary -> no pinning, even on Linux."""
    monkeypatch.setattr(shutil, "which", lambda name: None)
    assert runtime._pinning_available() is False


def test_pinning_available_false_off_linux(monkeypatch):
    """macOS/Windows never pin, regardless of PATH."""
    monkeypatch.setattr(sys, "platform", "darwin")
    assert runtime._pinning_available() is False


def test_run_orca_skips_taskset_without_pinning(tmp_path, monkeypatch):
    """Without taskset (PINNING_AVAILABLE False), run_orca never
    prepends `taskset` even with an explicit cpu_list -- avoids
    FileNotFoundError('taskset') on macOS/Windows."""
    inp = tmp_path / "opt.inp"
    inp.write_text("! fake")
    out = tmp_path / "opt.out"
    monkeypatch.setattr(runtime, "PINNING_AVAILABLE", False)
    monkeypatch.setattr(config, "ORCA_BIN", inp)  # only .exists() is checked
    captured = {}

    class _FakeProc:
        pid = 4242
        returncode = 0
        def wait(self, timeout=None):
            return 0

    def _fake_popen(cmd, **kw):
        captured["cmd"] = cmd
        return _FakeProc()

    monkeypatch.setattr(subprocess, "Popen", _fake_popen)
    pipeline_orca.run_orca(inp, out, LOG, cpu_list=[0, 1])
    assert "taskset" not in captured["cmd"]


def _orca_lock_setup(tmp_path, monkeypatch):
    """Fake ORCA job: stubbed Popen that records calls and the lock content
    seen while 'ORCA' runs."""
    inp = tmp_path / "sp.inp"
    inp.write_text("! fake")
    out = tmp_path / "sp.out"
    monkeypatch.setattr(runtime, "PINNING_AVAILABLE", False)
    monkeypatch.setattr(config, "ORCA_BIN", inp)  # only .exists() is checked
    calls = []

    class _FakeProc:
        pid = 4242
        returncode = 0
        def wait(self, timeout=None):
            calls.append(json.loads((tmp_path / pipeline_orca.ORCA_LOCK_NAME).read_text()))
            return 0

    monkeypatch.setattr(subprocess, "Popen", lambda cmd, **kw: _FakeProc())
    return inp, out, calls


def test_run_orca_skips_job_dir_locked_by_live_process(tmp_path, monkeypatch, caplog):
    """A live lock in job_dir (another maaqc, or an orphaned ORCA)
    makes run_orca skip: no second ORCA, the running .out is not archived."""
    inp, out, calls = _orca_lock_setup(tmp_path, monkeypatch)
    out.write_text("ORCA still writing...")
    lock = tmp_path / pipeline_orca.ORCA_LOCK_NAME
    lock.write_text(json.dumps({"pid": 999999, "orca_pid": os.getpid(),
                                "host": pipeline_orca.platform.node()}))
    with caplog.at_level(logging.ERROR, logger=LOG.name):
        assert pipeline_orca.run_orca(inp, out, LOG) is False
    assert calls == []
    assert out.read_text() == "ORCA still writing..."
    assert lock.exists()
    assert "already running" in caplog.text


def test_run_orca_skips_lock_from_other_host(tmp_path, monkeypatch):
    """Liveness cannot be checked across hosts -> lock treated as live."""
    inp, out, calls = _orca_lock_setup(tmp_path, monkeypatch)
    (tmp_path / pipeline_orca.ORCA_LOCK_NAME).write_text(
        json.dumps({"pid": 1, "host": "some-other-node"}))
    monkeypatch.setattr(pipeline_orca, "_pid_alive", lambda pid: False)
    assert pipeline_orca.run_orca(inp, out, LOG) is False
    assert calls == []


def test_run_orca_takes_over_stale_lock(tmp_path, monkeypatch, caplog):
    """A lock whose pids are dead on this host is taken over with a
    warning; while ORCA runs the lock holds our pid + ORCA's pid, and it is
    released afterwards."""
    inp, out, calls = _orca_lock_setup(tmp_path, monkeypatch)
    lock = tmp_path / pipeline_orca.ORCA_LOCK_NAME
    lock.write_text(json.dumps({"pid": 999999, "orca_pid": 999998,
                                "host": pipeline_orca.platform.node()}))
    monkeypatch.setattr(pipeline_orca, "_pid_alive", lambda pid: pid == os.getpid())
    with caplog.at_level(logging.WARNING, logger=LOG.name):
        pipeline_orca.run_orca(inp, out, LOG)
    assert "stale ORCA lock" in caplog.text
    assert len(calls) == 1
    assert calls[0]["pid"] == os.getpid() and calls[0]["orca_pid"] == 4242
    assert not lock.exists()


def test_run_orca_unreadable_lock_fresh_is_live_old_is_stale(tmp_path, monkeypatch):
    """An empty lock may be one another process has just created and
    not yet written -> live while fresh, stale once old."""
    inp, out, calls = _orca_lock_setup(tmp_path, monkeypatch)
    lock = tmp_path / pipeline_orca.ORCA_LOCK_NAME
    lock.write_text("")
    assert pipeline_orca.run_orca(inp, out, LOG) is False
    assert calls == []
    old = pipeline_orca.time.time() - 3600
    os.utime(lock, (old, old))
    pipeline_orca.run_orca(inp, out, LOG)
    assert len(calls) == 1
    assert not lock.exists()


def test_run_orca_releases_lock_on_launch_error(tmp_path, monkeypatch):
    """The lock is released in finally, also when Popen fails."""
    inp, out, _ = _orca_lock_setup(tmp_path, monkeypatch)
    def _boom(cmd, **kw):
        raise FileNotFoundError("orca")
    monkeypatch.setattr(subprocess, "Popen", _boom)
    monkeypatch.delenv("MAAQC_RECORD_HOST", raising=False)
    assert pipeline_orca.run_orca(inp, out, LOG) is False
    assert not (tmp_path / pipeline_orca.ORCA_LOCK_NAME).exists()
    job = jobio.read_manifest(tmp_path)   # not left as "running"; no host
    assert job["status"] == "failed" and job["finished"] and job["host"] is None


def test_pid_alive_posix_and_windows(monkeypatch):
    """POSIX uses os.kill(pid, 0); Windows must NOT call os.kill
    (it terminates the process) and uses OpenProcess instead."""
    assert pipeline_orca._pid_alive(os.getpid()) is True
    assert pipeline_orca._pid_alive(0) is False
    import ctypes

    class _K32:
        def OpenProcess(self, access, inherit, pid):
            return 7 if pid == 100 else 0
        def GetLastError(self):
            return 87                       # ERROR_INVALID_PARAMETER: no such pid
        def GetExitCodeProcess(self, h, ref):
            ref._obj.value = 259            # STILL_ACTIVE
            return 1
        def CloseHandle(self, h):
            return 1

    class _WinDLL:
        kernel32 = _K32()

    def _no_kill(*a):
        raise AssertionError("os.kill must not be used on Windows")
    monkeypatch.setattr(ctypes, "windll", _WinDLL(), raising=False)
    monkeypatch.setattr(pipeline_orca.os, "kill", _no_kill)
    monkeypatch.setattr(pipeline_orca.os, "name", "nt")
    alive, dead = pipeline_orca._pid_alive(100), pipeline_orca._pid_alive(200)
    monkeypatch.undo()
    assert alive is True and dead is False


def test_run_censo_locked_skips_taskset_without_pinning(tmp_path, monkeypatch):
    """Same as above, for the CENSO launch site."""
    monkeypatch.setattr(runtime, "PINNING_AVAILABLE", False)
    monkeypatch.setattr(runtime, "USE_NOHUP", False)
    captured = {}

    class _FakeProc:
        pid = 4343
        returncode = 0
        def wait(self, timeout=None):
            return 0

    def _fake_popen(cmd, **kw):
        captured["cmd"] = cmd
        return _FakeProc()

    monkeypatch.setattr(subprocess, "Popen", _fake_popen)
    pipeline_censo._run_censo_locked(["censo", "--screening"], tmp_path, tmp_path / "censo.log",
                        {}, 1.0, cpu_list=[0, 1])
    assert "taskset" not in captured["cmd"]


def test_run_censo_locked_sets_sm_backing_directory(tmp_path, monkeypatch):
    """The CENSO env carries the btl/osc sm backing dirs;
    a value already in the caller's env wins."""
    monkeypatch.setattr(runtime, "PINNING_AVAILABLE", False)
    monkeypatch.setattr(runtime, "USE_NOHUP", False)
    envs = []

    class _FakeProc:
        pid = 4343
        returncode = 0
        def wait(self, timeout=None):
            return 0

    def _fake_popen(cmd, **kw):
        envs.append(kw["env"])
        return _FakeProc()

    monkeypatch.setattr(subprocess, "Popen", _fake_popen)
    pipeline_censo._run_censo_locked(["censo"], tmp_path, tmp_path / "censo.log", {}, 1.0)
    assert envs[0]["OMPI_MCA_btl_sm_backing_directory"] == "."
    assert envs[0]["OMPI_MCA_osc_sm_backing_directory"] == "."

    user_env = {"OMPI_MCA_btl_sm_backing_directory": "/scratch/x"}
    pipeline_censo._run_censo_locked(["censo"], tmp_path, tmp_path / "censo.log", user_env, 1.0)
    assert envs[1]["OMPI_MCA_btl_sm_backing_directory"] == "/scratch/x"
    assert envs[1]["OMPI_MCA_osc_sm_backing_directory"] == "."


@pytest.mark.skipif(
    not hasattr(os, "sched_getaffinity") or len(os.sched_getaffinity(0)) < 8,
    reason="needs os.sched_getaffinity (Linux-only) and >= 8 logical CPUs "
           "(e.g. a 4-core CI runner)")
def test_cpu_lock_is_transactional(tmp_path, monkeypatch):
    lock = tmp_path / "lock.json"
    monkeypatch.setattr(runtime, "CPU_LOCK_FILE", lock)
    # PID 1 alive (init), absurd PID dead → pruned
    lock.write_text(json.dumps({"1": [4, 5], "999999999": [6, 7]}))
    lists = runtime._acquire_cpu_lists(1, 2, LOG, "T")
    data = json.loads(lock.read_text())
    assert "999999999" not in data
    assert lists and not (set(lists[0]) & {4, 5})
    assert data[str(os.getpid())] == sorted(lists[0])
    runtime._cpu_lock_release()
    assert str(os.getpid()) not in json.loads(lock.read_text())


@pytest.mark.skipif(not hasattr(os, "getuid"),
                    reason="POSIX permission bits (st_mode); Path.mkdir(mode=...) "
                           "is ignored on Windows")
def test_resolve_cpu_lock_file_default_is_per_user_and_0700(monkeypatch, tmp_path):
    """No fixed /tmp/maaqc_cpu_lock.json shared between users."""
    monkeypatch.setattr(runtime, "CPU_LOCK_FILE", None)
    monkeypatch.setattr(tempfile, "gettempdir", lambda: str(tmp_path))
    monkeypatch.setattr(getpass, "getuser", lambda: "alice")
    path = runtime._resolve_cpu_lock_file()
    assert path == tmp_path / "maaqc-alice" / "cpu_lock.json"
    assert path.parent.is_dir()
    assert (path.parent.stat().st_mode & 0o777) == 0o700


@pytest.mark.skipif(not hasattr(os, "getuid"), reason="POSIX ownership check")
def test_cpu_lock_refuses_symlinked_dir_and_fails_open(monkeypatch, tmp_path):
    """A pre-planted symlink in the shared temp dir is refused."""
    monkeypatch.setattr(runtime, "CPU_LOCK_FILE", None)
    monkeypatch.setattr(tempfile, "gettempdir", lambda: str(tmp_path))
    monkeypatch.setattr(getpass, "getuser", lambda: "bob")
    (tmp_path / "elsewhere").mkdir()
    (tmp_path / "maaqc-bob").symlink_to(tmp_path / "elsewhere")
    with pytest.raises(PermissionError):
        runtime._resolve_cpu_lock_file()
    with runtime._cpu_lock_txn() as data:
        assert data == {}
    runtime._cpu_lock_release()
    assert not (tmp_path / "elsewhere" / "cpu_lock.json").exists()


def test_cpu_lock_txn_fails_open_without_fcntl(monkeypatch):
    """No `import fcntl` at module level -- Windows (and anywhere
    else without it) falls back to the existing no-op/fail-open path,
    the same one used for OSError."""
    real_import = __import__

    def _no_fcntl(name, *a, **kw):
        if name == "fcntl":
            raise ImportError("no fcntl on this platform")
        return real_import(name, *a, **kw)

    monkeypatch.setattr("builtins.__import__", _no_fcntl)
    with runtime._cpu_lock_txn() as data:
        assert data == {}


def test_main_run_guards_against_windows(monkeypatch):
    """`run`/`status` refuse to start on Windows with a clear
    message instead of failing deep inside a stage (os.uname, taskset,
    process groups -- none of which exist there)."""
    monkeypatch.setattr(sys, "platform", "win32")
    with pytest.raises(SystemExit) as exc:
        pipeline_cli._main_run()
    assert "WSL2" in str(exc.value)


# ── GoodVibes: cache ────────────────────────────────────────────────────────

def test_goodvibes_cache(tmp_path, monkeypatch):
    freq = tmp_path / "freq.out"
    freq.write_text("fake freq")
    calls = []

    def fake(freq_out, T, cutoff, qs, qh, python_exe, null):
        calls.append(T)
        return {**null, "ok": True, "G_corr": 0.2 + T * 1e-6, "scf_energy": -1.0}

    monkeypatch.setattr(thermo, "_run_goodvibes_uncached", fake)
    monkeypatch.setattr(thermo, "_gv_importable", lambda exe: True)
    monkeypatch.setattr(thermo, "_gv_version_str", lambda exe: "test")
    monkeypatch.setattr(thermo, "_gv_invert_args", lambda exe: [])
    thermo._GV_MEM_CACHE.clear()
    a = thermo.run_goodvibes(freq, T=298.15)
    b = thermo.run_goodvibes(freq, T=298.15)
    assert a == b and calls == [298.15]
    thermo._GV_MEM_CACHE.clear()                     # "another process": reads from disk
    thermo.run_goodvibes(freq, T=298.15)
    assert calls == [298.15]
    assert (tmp_path / "freq.out.gv_cache.json").exists()
    freq.write_text("freq recomputed")         # the .out changes → invalidates
    thermo.run_goodvibes(freq, T=298.15)
    assert len(calls) == 2


def test_goodvibes_cache_invalidated_by_version_and_invert_flag(tmp_path, monkeypatch):
    """The on-disk cache must not reuse a result
    computed with a different GoodVibes version or a different imaginary-mode
    inversion flag — the key must pin both (resolved, not requested)."""
    freq = tmp_path / "freq.out"
    freq.write_text("fake freq")
    calls = []

    def fake(freq_out, T, cutoff, qs, qh, python_exe, null):
        calls.append(python_exe)
        return {**null, "ok": True, "G_corr": 0.2, "scf_energy": -1.0}

    monkeypatch.setattr(thermo, "_run_goodvibes_uncached", fake)
    monkeypatch.setattr(thermo, "_gv_importable", lambda exe: True)
    monkeypatch.setattr(thermo, "_resolve_gv_python", lambda: "exeA")
    monkeypatch.setattr(thermo, "_gv_version_str", lambda exe: "4.3.0")
    monkeypatch.setattr(thermo, "_gv_invert_args", lambda exe: ["--invert", "20"])
    thermo._GV_MEM_CACHE.clear()
    thermo.run_goodvibes(freq, T=298.15)
    assert calls == ["exeA"]

    # Different GoodVibes version with the same .out and the same flag: must not
    # serve the previous entry.
    thermo._GV_MEM_CACHE.clear()
    monkeypatch.setattr(thermo, "_gv_version_str", lambda exe: "4.4.0")
    thermo.run_goodvibes(freq, T=298.15)
    assert len(calls) == 2

    # Same version, but GoodVibes stopped offering the inversion flag
    # (e.g. --help failed): the previous entry must not be served either.
    thermo._GV_MEM_CACHE.clear()
    monkeypatch.setattr(thermo, "_gv_invert_args", lambda exe: [])
    thermo.run_goodvibes(freq, T=298.15)
    assert len(calls) == 3

    # A .gv_cache.json from an earlier format (without the new entries):
    # must be a silent miss, never a crash.
    cache_path = tmp_path / "freq.out.gv_cache.json"
    cache_path.write_text(json.dumps({
        "freq_mtime_ns": freq.stat().st_mtime_ns,
        "freq_size": freq.stat().st_size,
        "goodvibes": "4.4.0",
        "entries": {"T=298.1500|qs=grimme|cutoff=100.00|qh=False": {"ok": True}},
    }))
    thermo._GV_MEM_CACHE.clear()
    thermo.run_goodvibes(freq, T=298.15)
    assert len(calls) == 4


# ── f-strings compatible with Python 3.10/3.11 ──────────────────────

def test_print_ph_scale_diagnostic_labels(capsys):
    """_print_ph_scale_diagnostic() had literals with escaped quotes
    inside an f-string ('{'method=\"born\"...':<40}'), which in Python
    3.10/3.11 is a SyntaxError ('f-string expression part cannot include a
    backslash'). Regression: only verifies that it prints without raising and that the
    two labels appear complete."""
    diag = {
        "applicable": True, "ok": True,
        "pKa_born": 9.5, "pKa_direct": 9.3,
        "delta_pKa": 0.2, "delta_dG_kcal": 0.27,
    }
    pka_report._print_ph_scale_diagnostic(diag)
    out = capsys.readouterr().out
    assert 'method="born"  -> pKa' in out
    assert 'method="direct" (forced) -> pKa' in out


# ── logging ──────────────────────────────────────────────────────────────────

def test_setup_logging_distinct_per_path(tmp_path):
    a = jobio.setup_logging(tmp_path / "G1" / "runs" / "A")
    b = jobio.setup_logging(tmp_path / "G2" / "runs" / "A")
    assert a is not b
    b.info("only-in-G2")
    for h in a.handlers + b.handlers:
        h.flush()
    assert "only-in-G2" in (tmp_path / "G2/runs/A/pipeline.log").read_text()
    assert "only-in-G2" not in (tmp_path / "G1/runs/A/pipeline.log").read_text()
    for lg in (a, b):
        for h in list(lg.handlers):
            h.close()
            lg.removeHandler(h)


# ═════════════════════════════════════════════════════════════════════════════
#  Collection, calibration and numerics  (synthetic fixtures in tmp_path)
# ═════════════════════════════════════════════════════════════════════════════

import numpy as np

_ABS_BLOCK = (
    "-----\n ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS\n-----\n"
    "     Transition      Energy     Energy  Wavelength fosc(D2)\n-----\n"
    "  0-1A  ->  1-1A    {ev:.6f}   28000.0   {nm:.1f}   0.400000000   4.0  0.1  0.1  0.1\n"
    "-----\n ABSORPTION SPECTRUM VIA TRANSITION VELOCITY DIPOLE MOMENTS\n"
)


def _mk_sp(path: Path, e: float):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"FINAL SINGLE POINT ENERGY      {e:.8f}\n****ORCA TERMINATED NORMALLY****\n")


# ── Numeric conformer ids ──────────────────────────────────────────────

def test_conf_num_numeric_ids():
    assert collect_core._conf_num("conf_5") == collect_core._conf_num("conf_005") == 5
    assert collect_core._conf_num("conf_6_PBE0") is None
    assert collect_core._conf_num("conf6") is None and collect_core._conf_num("sel") is None


def test_collect_tddft_includes_all_conformer_dir_names(tmp_path, monkeypatch):
    """conf_5/conf_6 (made by hand) must cross-reference with conf_005/conf_006 from
    04_sp and with their Boltzmann weights; conf_6_PBE0 is not part of the ensemble."""
    mol = tmp_path / "X"
    energies = {"conf_001": -100.000, "conf_004": -99.999,
                "conf_005": -99.998, "conf_006": -100.002}   # 006 = dominant
    for cid, e in energies.items():
        _mk_sp(mol / "04_sp" / cid / "sp.out", e)
    _mk_sp(mol / "04_sp" / "conf_6_PBE0" / "sp.out", -100.5)   # must not be included
    for cid, tdir, ev in (("conf_001", "conf_001", 3.5), ("conf_004", "conf_004", 3.6),
                          ("conf_005", "conf_5", 3.7), ("conf_006", "conf_6", 3.4),
                          (None, "conf_6_PBE0", 4.2)):
        d = mol / "05_tddft" / tdir
        d.mkdir(parents=True)
        (d / "tddft.out").write_text(_ABS_BLOCK.format(ev=ev, nm=1239.84198 / ev))
    monkeypatch.setattr(config, "RC_WORK_ROOT", tmp_path)
    with pytest.warns(UserWarning):          # without NumFreq: electronic-only Boltzmann
        df_conf, df_tddft = collect_core.collect_results("X")
    assert sorted(df_conf["conformer"]) == sorted(energies)
    assert "conf_6_PBE0" not in set(df_conf["conformer"])
    s1 = df_tddft[df_tddft["state"] == 1]
    assert sorted(s1["conformer"]) == sorted(energies)          # 4/4, no 2/4
    assert not s1["E_eV"].eq(4.2).any()
    w = df_conf.set_index("conformer")["boltz_298K"]
    assert w.sum() == pytest.approx(1.0)
    assert w.idxmax() == "conf_006"
    assert df_conf.attrs["lambda_max_boltz_298K"] > 0   # the join with weights does not lose conf_5/6


def test_ensemble_conf_dirs_duplicates_prefer_file(tmp_path):
    (tmp_path / "conf_6").mkdir()
    d = tmp_path / "conf_006"
    d.mkdir()
    (d / "tddft.out").write_text("x")
    with pytest.warns(UserWarning):
        got = collect_core._ensemble_conf_dirs(tmp_path, "tddft.out")
    assert [g.name for g in got] == ["conf_006"]


# ── Missing CENSO aborts ───────────────────────────────────────────────

def _patch_censo_missing(monkeypatch):
    def boom(*a, **k):
        raise FileNotFoundError("censo")
    monkeypatch.setattr(runtime, "_acquire_cpu_pool", lambda *a, **k: [0, 1])
    monkeypatch.setattr(pipeline_censo, "_reconcile_censo_budget", lambda *a, **k: (2, 1))
    monkeypatch.setattr(runtime, "_cpu_lock_release", lambda: None)
    monkeypatch.setattr(pipeline_censo, "_run_censo_locked", boom)


def test_censo_missing_aborts(tmp_path, monkeypatch):
    xyz = tmp_path / "crest_conformers.xyz"
    xyz.write_text("1\nE=-1.0\nH 0 0 0\n")
    _patch_censo_missing(monkeypatch)
    monkeypatch.setattr(config, "ALLOW_NO_CENSO", False)
    with pytest.raises(pipeline_censo.CensoUnavailableError):
        pipeline_censo.stage_censo_prescreen(xyz, tmp_path / "run", 0, LOG)
    # with the explicit flag the old behavior is recovered (with a warning)
    monkeypatch.setattr(config, "ALLOW_NO_CENSO", True)
    assert pipeline_censo.stage_censo_prescreen(xyz, tmp_path / "run", 0, LOG) == xyz


# ── Obsolete calibration outside the default path ──────────────────────

def _fake_calib(**kw):
    return {"amino": [
        {"mol": "A", "calc_harmonic": 10.0, "calc_goodvibes": 10.0, "exp": 9.0, "exp_ref": "t"},
        {"mol": "B", "calc_harmonic": 12.0, "calc_goodvibes": 12.0, "exp": 9.5, "exp_ref": "t"},
    ]}


def test_calibration_file_overrides_builtin(tmp_path, monkeypatch):
    # tests the fit mechanics with n=2 (below CALIB_MIN_N): explicit override
    monkeypatch.setitem(pka_calib.EMPIRICAL_OPTS, "allow_below_min", True)
    import copy
    monkeypatch.setattr(pka_calib, "EMPIRICAL_CALIBRATION", copy.deepcopy(pka_calib.EMPIRICAL_CALIBRATION))
    before = pka_calib.fit_empirical_correction("amino", mode="offset")["intercept"]
    f = tmp_path / "cal.json"
    f.write_text(json.dumps({"meta": {"T": 298.15}, "EMPIRICAL_CALIBRATION": {
        "amino": [{"mol": "Z1", "calc_goodvibes": 20.0, "calc_harmonic": 20.0, "exp": 10.0},
                  {"mol": "Z2", "calc_goodvibes": 22.0, "calc_harmonic": 22.0, "exp": 12.0}]}}))
    meta = pka_calib.load_calibration_file(f)
    assert meta["T"] == 298.15
    fit = pka_calib.fit_empirical_correction("amino", mode="offset")
    assert fit["molecules"] == ["Z1", "Z2"] and fit["intercept"] == pytest.approx(-10.0)
    assert fit["intercept"] != pytest.approx(before)
    # types the file does not provide are kept
    assert "carboxyl" in pka_calib.EMPIRICAL_CALIBRATION


def test_empirical_correction_requires_calibration_file(tmp_path):
    with pytest.raises(SystemExit, match="calibration"):
        pka_calib.resolve_calibration_source(None, "pKa0=carboxyl", search_roots=[tmp_path])
    # explicit file wins; without --empirical-correction nothing is needed
    assert pka_calib.resolve_calibration_source("x.json", "pKa0=carboxyl") == Path("x.json")
    assert pka_calib.resolve_calibration_source(None, None, search_roots=[tmp_path]) is None
    # explicit escape
    assert pka_calib.resolve_calibration_source(None, "pKa0=carboxyl", allow_builtin=True,
                                        search_roots=[tmp_path]) is None
    # calibration_v4.json by default, if it exists
    (tmp_path / "calibration").mkdir()
    (tmp_path / "calibration" / "calibration_v4.json").write_text("{}")
    got = pka_calib.resolve_calibration_source(None, "pKa0=carboxyl", search_roots=[tmp_path])
    assert got == tmp_path / "calibration" / "calibration_v4.json"


# ── calibration_v4.json falls back to the packaged copy ─────────────

def test_resolve_calibration_source_falls_back_to_packaged_file(monkeypatch, tmp_path):
    """With the real (search_roots=None) default and no calibration/
    calibration_v4.json in cwd, resolve_calibration_source() must fall
    back to the copy bundled with the maaqc package, not raise."""
    monkeypatch.chdir(tmp_path)  # cwd/calibration/calibration_v4.json absent
    got = pka_calib.resolve_calibration_source(None, "pKa0=carboxyl")
    assert got == config._PACKAGE_DATA_DIR / "calibration_v4.json"
    assert got.is_file()


def test_resolve_calibration_source_cwd_wins_over_packaged_file(monkeypatch, tmp_path):
    """A user's own calibration/calibration_v4.json in cwd still wins over
    the packaged copy."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / "calibration").mkdir()
    own = tmp_path / "calibration" / "calibration_v4.json"
    own.write_text("{}")
    got = pka_calib.resolve_calibration_source(None, "pKa0=carboxyl")
    assert got == own


def test_censo_rc_and_calibration_resolve_into_package_data():
    """CENSO_SCREEN_RC/CENSO_REFINE_RC/the packaged calibration_v4.json
    all live under src/maaqc/data/, in the package, and exist on disk."""
    for p in (config.CENSO_SCREEN_RC, config.CENSO_REFINE_RC,
              config._PACKAGE_DATA_DIR / "calibration_v4.json"):
        assert p.parent == config._PACKAGE_DATA_DIR
        assert p.is_file()


def test_log_calibration_source_once_logs_path_and_sha1(monkeypatch, tmp_path, caplog):
    monkeypatch.setattr(pka_calib, "_CALIBRATION_SOURCE_LOGGED", False)
    cal = tmp_path / "calibration_v4.json"
    cal.write_text("{}")
    with caplog.at_level(logging.INFO, logger="maaqc"):
        pka_calib._log_calibration_source_once(cal)
        pka_calib._log_calibration_source_once(cal)  # second call: no duplicate record
    records = [r for r in caplog.records if str(cal) in r.message]
    assert len(records) == 1
    assert jobio._sha1_bytes(cal.read_bytes())[:12] in records[0].message


# ── provenance covers the whole package ────

def test_package_sha1_covers_more_than_one_file():
    """_package_sha1() must change if __init__.py (or any other .py file
    of the package) changes: it's a sha1 of the
    whole src/maaqc/ package."""
    pkg_dir = Path(m.__file__).resolve().parent
    only_cli = jobio._sha1_bytes(
        b"cli.py\0" + (pkg_dir / "cli.py").read_bytes())[:12]
    assert jobio._package_sha1() != only_cli

    # reproduce the documented algorithm by hand and compare
    import hashlib
    h = hashlib.sha1()
    for p in sorted(pkg_dir.rglob("*.py")):
        relpath = p.relative_to(pkg_dir).as_posix()
        h.update(relpath.encode() + b"\0" + p.read_bytes())
    assert jobio._package_sha1() == h.hexdigest()[:12]


def test_provenance_has_package_scope_and_version(monkeypatch):
    monkeypatch.setattr(jobio, "_PROVENANCE_CACHE", None)
    prov = jobio._provenance()
    assert prov["maaqc_sha1_scope"] == "package"
    assert prov["maaqc_version"] == maaqc.__version__
    assert prov["maaqc_sha1"] == jobio._package_sha1()
    assert isinstance(prov["maaqc_dirty"], (bool, type(None)))


def test_refuses_cross_class_without_force(monkeypatch):
    # tests the fit mechanics with n=2 (below CALIB_MIN_N): explicit override
    monkeypatch.setitem(pka_calib.EMPIRICAL_OPTS, "allow_below_min", True)
    import copy
    monkeypatch.setattr(pka_calib, "EMPIRICAL_CALIBRATION", copy.deepcopy(_fake_calib()))
    monkeypatch.setitem(pka_calib.EMPIRICAL_OPTS, "force_class", False)
    # 'amino' is 0→−1; the segment to correct is B→C (−1→−2)
    res = pka_calib.apply_empirical_correction(15.0, "amino", mode="offset",
                                       pka_result={"q_acid": -1, "q_base": -2})
    assert not res["ok"] and "charge class" in res["reason"]
    # same class → applied
    ok = pka_calib.apply_empirical_correction(15.0, "amino", mode="offset",
                                      pka_result={"q_acid": 0, "q_base": -1})
    assert ok["ok"]
    # forced
    monkeypatch.setitem(pka_calib.EMPIRICAL_OPTS, "force_class", True)
    forced = pka_calib.apply_empirical_correction(15.0, "amino", mode="offset",
                                          pka_result={"q_acid": -1, "q_base": -2})
    assert forced["ok"]


# ── Empirical fit ──────────────────────────────────────────────────────

def _calib_xy(monkeypatch, pts):
    monkeypatch.setattr(pka_calib, "EMPIRICAL_CALIBRATION", {"t": [
        {"mol": f"M{i}", "calc_goodvibes": x, "calc_harmonic": x, "exp": y}
        for i, (x, y) in enumerate(pts)]})


def test_fit_empirical_offset_n1_rmse_nan(monkeypatch):
    _calib_xy(monkeypatch, [(11.0, 9.0)])
    monkeypatch.setitem(pka_calib.EMPIRICAL_OPTS, "allow_n1", False)
    assert not pka_calib.fit_empirical_correction("t")["ok"]          # n=1 rejected by default
    monkeypatch.setitem(pka_calib.EMPIRICAL_OPTS, "allow_n1", True)
    fit = pka_calib.fit_empirical_correction("t")
    assert fit["ok"] and fit["n"] == 1 and fit["mode"] == "offset"
    assert math.isnan(fit["rmse"]) and math.isnan(fit["loo_rmse"])
    assert fit["slope"] == 1.0 and fit["intercept"] == pytest.approx(-2.0)


def test_fit_auto_switches_to_linear_n3_span1(monkeypatch):
    # tests the fit mechanics with n=2 (below CALIB_MIN_N): explicit override
    monkeypatch.setitem(pka_calib.EMPIRICAL_OPTS, "allow_below_min", True)
    _calib_xy(monkeypatch, [(2.0, 1.0), (3.0, 2.2), (4.0, 2.9)])    # range = 2 ≥ 1
    assert pka_calib.fit_empirical_correction("t")["mode"] == "linear"
    _calib_xy(monkeypatch, [(2.0, 1.0), (2.4, 1.5), (2.8, 2.1)])    # range = 0.8 < 1
    fit = pka_calib.fit_empirical_correction("t")
    assert fit["mode"] == "offset" and fit["slope"] == 1.0
    assert any("range" in w for w in fit["warnings"])
    _calib_xy(monkeypatch, [(2.0, 1.0), (3.0, 2.2)])                # n=2 → offset
    assert pka_calib.fit_empirical_correction("t")["mode"] == "offset"


def test_loo_rmse_two_points(monkeypatch):
    # tests the fit mechanics with n=2 (below CALIB_MIN_N): explicit override
    monkeypatch.setitem(pka_calib.EMPIRICAL_OPTS, "allow_below_min", True)
    _calib_xy(monkeypatch, [(10.0, 8.0), (12.0, 9.0)])   # biases −2 and −3
    fit = pka_calib.fit_empirical_correction("t", mode="offset")
    assert fit["intercept"] == pytest.approx(-2.5)
    assert fit["loo_rmse"] == pytest.approx(1.0)         # |b0 − b1|
    assert fit["rmse"] == pytest.approx(0.5)


# ── Speciation ─────────────────────────────────────────────────────────

def test_speciation_fractions_sum_to_one_and_monotonic():
    phs = [float(x) for x in np.arange(0, 14.5, 0.5)]
    d = pka_mc.boltzmann_protonation_states(3.0, 9.0, phs)
    tot = d["f_neutral"] + d["f_anion"] + d["f_dianion"]
    assert np.allclose(tot, 1.0)
    assert d["f_neutral"].is_monotonic_decreasing
    assert d["f_dianion"].is_monotonic_increasing
    d5 = pka_mc.boltzmann_5state(2.0, 5.0, 9.0, 0.3, 0.7, phs)
    tot5 = d5["f_cation"] + d5["f_R"] + d5["f_D"] + d5["f_anion"] + d5["f_dianion"]
    assert np.allclose(tot5, 1.0)
    assert d5["f_cation"].is_monotonic_decreasing
    assert d5["f_dianion"].is_monotonic_increasing
    # pH = pKa → half/half in the two-state pair
    d1 = pka_mc.boltzmann_protonation_states(7.0, None, [7.0])
    assert d1["f_neutral"][0] == pytest.approx(0.5)


# ── Monte Carlo ────────────────────────────────────────────────────────

def _fake_compute_pka(monkeypatch):
    monkeypatch.setattr(
        pka_cycle, "compute_pka",
        lambda *a, **k: {"ok": True, "dG_aq_kcal": 13.0, "method": "direct", "warnings": []})


def test_mc_reproducible_with_seed(monkeypatch):
    _fake_compute_pka(monkeypatch)
    kw = dict(data_A={"a": 1}, data_neutral_macro={"n": 1}, data_B={"b": 1},
              data_C={"c": 1}, f_R=1.0, f_D=0.0, pH_values=[7.0, 8.1], n_samples=500)
    r1 = pka_mc.run_chain_montecarlo(seed=7, **kw)
    r2 = pka_mc.run_chain_montecarlo(seed=7, **kw)
    r3 = pka_mc.run_chain_montecarlo(seed=8, **kw)
    assert r1["ok"]
    for k in ("mc_pka0", "mc_pka1", "mc_pka2"):
        assert np.array_equal(r1[k]["pka_samples"], r2[k]["pka_samples"])
    assert not np.array_equal(r1["mc_pka1"]["pka_samples"], r3["mc_pka1"]["pka_samples"])
    assert r1["df_dist_bands"].equals(r2["df_dist_bands"])


def test_mc_shared_proton_draw_reduces_dpKa_variance(monkeypatch):
    _fake_compute_pka(monkeypatch)
    n = 4000
    rng = np.random.default_rng(1)
    shared = rng.normal(0.0, 2.5, size=n)

    def two(shared_draw):
        a = pka_mc.compute_pka_montecarlo({}, {}, n_samples=n, shared_hplus_draw=shared_draw,
                                     rng=np.random.default_rng(11))
        b = pka_mc.compute_pka_montecarlo({}, {}, n_samples=n, shared_hplus_draw=shared_draw,
                                     rng=np.random.default_rng(12))
        return a["pka_samples"] - b["pka_samples"]

    var_shared = np.var(two(shared))
    # without sharing: each segment draws its own proton (different rng)
    a = pka_mc.compute_pka_montecarlo({}, {}, n_samples=n, rng=np.random.default_rng(21))
    b = pka_mc.compute_pka_montecarlo({}, {}, n_samples=n, rng=np.random.default_rng(22))
    var_indep = np.var(a["pka_samples"] - b["pka_samples"])
    assert var_shared < 0.25 * var_indep   # theoretical ≈ 0.12 (σ_H⁺=2.5 vs combined σ_e,g)


# ── Boltzmann multi-T ──────────────────────────────────────────────────

def test_boltzmann_weights_multiT_sum_one():
    import pandas as pd
    e = [-100.000, -99.999, -99.997]
    df = pd.DataFrame({"conformer": ["conf_001", "conf_002", "conf_003"], "E_hartree": e})
    with pytest.warns(UserWarning):
        out = collect_core.compute_boltzmann_multiT(df)             # electronic mode
    assert out.attrs["boltzmann_mode"] == "electronic_only"
    for lbl in core.TEMP_LABELS:
        assert out[f"boltz_{lbl}"].sum() == pytest.approx(1.0)
    # colder → more weight on the minimum
    assert out["boltz_250K"][0] > out["boltz_310K"][0]
    # composite Gibbs mode
    df2 = df.copy()
    df2["thermo_ok"] = True
    for T, lbl in zip(core.TEMP_LABELS, core.TEMP_LABELS):
        g = np.array(e) + np.array([0.0, 0.0005, 0.0002])
        df2[f"G_total_{lbl}"] = g
        df2[f"dG_{lbl}_kcal"] = (g - g.min()) * core.HARTREE_TO_KCAL
    out2 = collect_core.compute_boltzmann_multiT(df2)
    assert out2.attrs["boltzmann_mode"] == "gibbs_composite"
    for lbl in core.TEMP_LABELS:
        assert out2[f"boltz_{lbl}"].sum() == pytest.approx(1.0)
    assert out2["boltz_298K"].equals(out2["boltz_298K"])



def test_build_spectrum_excluded_conformer_gets_zero_weight():
    """A conformer with NaN Boltzmann weight (excluded, e.g. no thermo)
    must not contribute to the curve; it used to get 1/len(df_tddft)."""
    import pandas as pd
    df_conf = pd.DataFrame({"conformer": ["conf_001", "conf_002"],
                            "boltz_298K": [1.0, np.nan]})
    df_tddft = pd.DataFrame({"conformer": ["conf_001", "conf_002"],
                             "wavelength_nm": [250.0, 400.0], "fosc": [0.5, 0.8]})
    x = np.linspace(200, 500, 301)
    y = collect_core._build_spectrum(df_tddft, df_conf, 10.0, x)
    ref = 0.5 * np.exp(-0.5 * ((x - 250.0) / 10.0) ** 2)
    np.testing.assert_allclose(y, ref)

# ── NTO, Multiwfn, ORCA extractors ────────────────────────────────────

def test_nto_selection_dual_criterion():
    st = cubes.ExcitedState(state_idx=1, ntos=[
        cubes.NTOPair(10, 11, 0.95), cubes.NTOPair(9, 12, 0.40),
        cubes.NTOPair(8, 13, 0.06), cubes.NTOPair(7, 14, 0.02)])
    # relative (≥ 0.1·0.95 = 0.095) AND absolute (≥ min_coef)
    sel = cubes.select_ntos_for_state(st, threshold=0.1, min_coef=0.05, max_pairs=None)
    assert [p.coef for p in sel] == [0.95, 0.40]             # 0.06 fails the relative one
    sel = cubes.select_ntos_for_state(st, threshold=0.01, min_coef=0.05, max_pairs=None)
    assert [p.coef for p in sel] == [0.95, 0.40, 0.06]       # 0.02 fails the absolute one
    sel = cubes.select_ntos_for_state(st, threshold=0.0, min_coef=0.0, max_pairs=2)
    assert len(sel) == 2
    assert cubes.select_ntos_for_state(cubes.ExcitedState(2), 0.1, 0.05, None) == []


def test_parse_multiwfn_esp_log():
    log = (
        " Global surface minimum: -0.151 a.u.\n"
        " Minimal value:   -0.15127 a.u. (  -94.92 kcal/mol )\n"
        " Maximal value:    0.12790 a.u. (   80.26 kcal/mol )\n"
        " Overall surface area:      412.5 Bohr^2  (  115.5 Angstrom^2)\n"
        " Positive surface area:     200.0 Bohr^2  (   56.0 Angstrom^2)\n"
        " Negative surface area:     212.5 Bohr^2  (   59.5 Angstrom^2)\n"
        " Overall average value:   0.01000 a.u. (    6.28 kcal/mol )\n"
    )
    r = collect_spectra._parse_multiwfn_esp_log(log)
    assert r["ok"]
    assert r["ESP_min_kcal"] == pytest.approx(-94.92)
    assert r["ESP_max_kcal"] == pytest.approx(80.26)
    assert r["area_total_ang2"] == pytest.approx(115.5)
    assert r["avg_kcal"] == pytest.approx(6.28)
    bad = collect_spectra._parse_multiwfn_esp_log("nothing useful")
    assert not bad["ok"] and bad["warning"]


def test_parse_multiwfn_esp_log_all_negative():
    # Synthetic log in the Multiwfn 2026.6 format: surface entirely negative.
    log = (
        " Minimal value:   -120.00000 kcal/mol   Maximal value:    -20.00000 kcal/mol\n"
        " Overall average value:   -0.11155239 a.u. (    -70.00000 kcal/mol)\n"
        " Positive average value:          NaN a.u. (          NaN kcal/mol)\n"
        " Overall variance (sigma^2_tot):  0.00150000 a.u.^2 (   590.65000 (kcal/mol)^2)\n"
        " Positive variance:        0.00000000 a.u.^2 (      0.00000 (kcal/mol)^2)\n"
        " Balance of charges (nu):   0.00000000\n"
        " Product of sigma^2_tot and nu:   0.00000000 a.u.^2 (    0.00000 (kcal/mol)^2)\n"
        " Internal charge separation (Pi):   0.03187211 a.u. (     20.00000 kcal/mol)\n"
        " Molecular polarity index (MPI):   3.03550000 eV (     70.00000 kcal/mol)\n"
        " Nonpolar surface area (|ESP| <= 10 kcal/mol):      0.00 Angstrom^2  (  0.00 %)\n"
    )
    r = collect_spectra._parse_multiwfn_esp_log(log)
    assert r["ESP_min_kcal"] == pytest.approx(-120.00000)
    assert r["ESP_max_kcal"] == pytest.approx(-20.00000)
    assert r["MPI_kcal"] == pytest.approx(70.00000)
    assert r["nu"] == 0.0
    assert r["pi_kcal2"] == pytest.approx(20.00000)
    assert r["variance_kcal2"] == pytest.approx(590.65000)


def test_adc2_requires_normal_termination(tmp_path):
    # same RIGHT block with and without normal termination
    body = ("SPECTRUM FOR RIGHT TRANSITION MOMENTS\n" + _ABS_BLOCK.format(ev=3.46, nm=357.8))
    cut = tmp_path / "cut.out"
    cut.write_text(body)
    done = tmp_path / "done.out"
    done.write_text(body + "\n   ****ORCA TERMINATED NORMALLY****\n")
    assert orca_out.extract_adc2_lambda(cut) is None
    assert orca_out.extract_adc2_lambda(done)[1] == pytest.approx(3.46)
    assert collect_spectra.parse_adc2_excitations(cut) == []
    assert len(collect_spectra.parse_adc2_excitations(done)) == 1


# ── Calibration, N microstates, calibrated MC ─────────────────

def test_pka_exp_single_source():
    # Asp: IUPAC Reliable (1.99/3.90/9.84), no McMurry (1.88/3.65/9.60)
    assert pka_calib.PKA_EXP["Aspartic"] == {"carboxyl": 1.99, "carboxyl_2": 3.90, "amino": 9.84}
    asp = {p["mol"]: p["exp"] for p in pka_calib.EMPIRICAL_CALIBRATION["carboxyl"]}
    assert asp["Aspartic"] == pka_calib.PKA_EXP["Aspartic"]["carboxyl"]
    assert pka_calib.EMPIRICAL_CALIBRATION["carboxyl_2"][0]["exp"] == pka_calib.PKA_EXP["Aspartic"]["carboxyl_2"]
    tr = {(mol, t["type"]): t["exp"] for mol, spec in calibrate.CALIBRATION_SETS.items()
          for t in spec["transitions"]}
    assert tr[("ASPARTIC", "carboxyl")] == 1.99 and tr[("ASPARTIC", "carboxyl_2")] == 3.90
    # every 'exp' in CALIBRATION_SETS matches PKA_EXP
    for mol, spec in calibrate.CALIBRATION_SETS.items():
        for t in spec["transitions"]:
            assert t["exp"] == pka_calib.PKA_EXP[spec["label"]][t["type"]]


def test_loo_linear(monkeypatch):
    # tests the fit mechanics with n=2 (below CALIB_MIN_N): explicit override
    monkeypatch.setitem(pka_calib.EMPIRICAL_OPTS, "allow_below_min", True)
    pts = [(2.0, 1.0), (3.0, 2.3), (4.0, 2.8), (6.0, 5.1)]
    _calib_xy(monkeypatch, pts)
    fit = pka_calib.fit_empirical_correction("t", mode="linear")
    assert fit["mode"] == "linear"
    # manual LOO with numpy
    res = []
    for k in range(len(pts)):
        xs = [p[0] for i, p in enumerate(pts) if i != k]
        ys = [p[1] for i, p in enumerate(pts) if i != k]
        sl, ic = np.polyfit(xs, ys, 1)
        res.append(pts[k][1] - (sl * pts[k][0] + ic))
    assert fit["loo_rmse"] == pytest.approx(float(np.sqrt(np.mean(np.square(res)))))
    assert fit["loo_rmse"] > fit["rmse"]
    # n=2 linear: no degrees of freedom for the LOO
    _calib_xy(monkeypatch, pts[:2])
    assert math.isnan(pka_calib.fit_empirical_correction("t", mode="linear")["loo_rmse"])


def test_aicc_selects_offset_vs_linear(monkeypatch):
    # constant bias + small noise, n=6, range ≥3 → offset wins
    rng = np.random.default_rng(0)
    xs = [2, 3.5, 5, 7, 9, 11]
    _calib_xy(monkeypatch, [(x, x - 1.5 + rng.normal(0, 0.05)) for x in xs])
    fit = pka_calib.fit_empirical_correction("t", mode="aicc")
    assert fit["mode"] == "offset" and fit["aicc_offset"] < fit["aicc_linear"] + 2
    # true slope 0.7 → linear wins
    _calib_xy(monkeypatch, [(x, 0.7 * x + 0.5 + rng.normal(0, 0.05)) for x in xs])
    assert pka_calib.fit_empirical_correction("t", mode="aicc")["mode"] == "linear"
    # n<5 → always offset, linear AICc undefined
    _calib_xy(monkeypatch, [(2, 1), (5, 3), (8, 4.5), (11, 7)])
    f4 = pka_calib.fit_empirical_correction("t", mode="aicc")
    assert f4["mode"] == "offset" and math.isnan(f4["aicc_linear"])


def _micro(name, G, q=0, n=10):
    return {"mol_name": name, "is_macrostate": True, "G_total_direct_Eh": G,
            "charge": q, "n_atoms": n, "use_smd": False}


def test_macrostate_n_micro_degeneracy(tmp_path):
    T = core.T_STD
    kT = core.R_KCAL * T / core.HARTREE_TO_KCAL      # Eh
    # N=3 microstates degenerate in G, g = 1, 1, 2 → G_macro = G − kT·ln 4
    G0 = -100.0
    micro = [_micro("R", G0), _micro("D", G0), _micro("Dp", G0)]
    res = pka_cycle.compute_micro_equilibrium(micro, degeneracy={"Dp": 2}, T=T)
    assert res["ok"]
    assert res["G_macro_Eh"] == pytest.approx(G0 - kT * math.log(4.0))
    assert res["fractions"]["Dp"] == pytest.approx(0.5)
    assert sum(res["fractions"].values()) == pytest.approx(1.0)
    # without degeneracy and N=2 matches the historical R/D macrostate
    dG = 1.0 / core.HARTREE_TO_KCAL
    two = pka_cycle.compute_micro_equilibrium([_micro("R", G0), _micro("D", G0 + dG)], T=T)
    pair = pka_cycle.compute_tautomer_equilibrium(_micro("R", G0), _micro("D", G0 + dG), T=T)
    assert two["G_macro_Eh"] == pytest.approx(pair["G_macro_Eh"])
    # inconsistent charge → ok=False, no silent fallback
    bad = pka_cycle.compute_micro_equilibrium([_micro("R", G0), _micro("X", G0, q=-1)], T=T)
    assert not bad["ok"]
    # _build_neutral_macrostate with extra_micro + degeneracy
    taut, macro = pka_cycle._build_neutral_macrostate(
        _micro("R", G0), _micro("D", G0), "R", "D", T, verbose=False,
        extra_micro=[_micro("Dp", G0)], degeneracy={"Dp": 2})
    assert macro["G_total_direct_Eh"] == pytest.approx(G0 - kT * math.log(4.0))
    assert macro["mol_name"] == "R/D/Dp"
    # with N microstates, f_R/f_D are the fractions WITHIN the N macrostate (g=1,1,2)
    assert taut["f_R"] == pytest.approx(0.25) and taut["f_D"] == pytest.approx(0.25)
    assert taut["f_micro"]["Dp"] == pytest.approx(0.5)
    # without extras or degeneracy: f_R+f_D = 1 as before and without f_micro
    taut2, _ = pka_cycle._build_neutral_macrostate(
        _micro("R", G0), _micro("D", G0), "R", "D", T, verbose=False)
    assert taut2["f_R"] + taut2["f_D"] == pytest.approx(1.0) and "f_micro" not in taut2


def test_r090_rd_best_conf_vs_abc_ensemble(monkeypatch, tmp_path):
    # Pins the CURRENT behaviour documented in METHODS §5. R/D (and
    # their fallbacks) enter with the best conformer only; A/B/C enter
    # compute_pka() with the ensemble G_boltz. Changing this moves pKa0/pKa1.
    T = core.T_STD
    G_CORR = 0.1
    monkeypatch.setattr(config, "PC_WORK_ROOT", tmp_path)
    monkeypatch.setattr(thermo, "get_thermochem",
                        lambda *a, **k: {"ok": True, "G_corr": G_CORR, "warning": None})

    def _state(name, q, n, e_aq, g_ens, best="c1"):
        return {"mol_name": name, "charge": q, "n_atoms": n, "use_smd": False,
                "best_conf": best, "G_boltz": {"298K": g_ens},
                "df": core.pd.DataFrame([{"conformer": "c1", "E_sp_aq": e_aq}])}

    R = _state("R", 0, 10, -100.0, -99.95)
    D = _state("D", 0, 10, -99.998, -99.95)
    A = _state("A", 1, 11, -100.5, -100.42)
    G_R, G_D = -100.0 + G_CORR, -99.998 + G_CORR

    assert pka_cycle._state_G_total_direct(R, T=T)["G_total_Eh"] == pytest.approx(G_R)
    taut = pka_cycle.compute_tautomer_equilibrium(R, D, T=T)
    assert taut["ok"] and taut["conf_R"] == "c1" and taut["conf_D"] == "c1"
    assert taut["G_R_Eh"] == pytest.approx(G_R) and taut["G_D_Eh"] == pytest.approx(G_D)
    micro = pka_cycle.compute_micro_equilibrium([R, D], T=T)
    assert micro["G_Eh"] == pytest.approx([G_R, G_D])

    kT = core.R_KCAL * T / core.HARTREE_TO_KCAL
    G_macro = min(G_R, G_D) - kT * math.log(
        sum(math.exp(-(g - min(G_R, G_D)) / kT) for g in (G_R, G_D)))
    _, macro = pka_cycle._build_neutral_macrostate(R, D, "R", "D", T, verbose=False)
    assert macro["G_total_direct_Eh"] == pytest.approx(G_macro)

    # D without a representative conformer -> R alone, still best_conf only
    taut_fb, macro_fb = pka_cycle._build_neutral_macrostate(
        R, _state("D", 0, 10, -99.998, -99.95, best=None), "R", "D", T, verbose=False)
    assert taut_fb["f_R"] == 1.0 and macro_fb["G_total_direct_Eh"] == pytest.approx(G_R)

    # pKa0: A uses its ensemble G_boltz, the R/D macrostate the best_conf values
    res = pka_cycle.compute_pka(A, macro, T=T)
    assert res["ok"] and res["conf_acid"].startswith("ensemble Boltzmann")
    assert res["G_total_acid_Eh"] == pytest.approx(-100.42)
    assert res["G_total_base_Eh"] == pytest.approx(G_macro)


def test_extended_temperature_scan_extra_micro_matches_reported():
    # The 298.15 K row of the T scan must equal the reported pKa0/pKa1
    # when the neutral macrostate has extra microstates and degeneracy.
    T = core.T_STD
    G0 = -100.0
    dG = 0.5 / core.HARTREE_TO_KCAL
    R, D, Dp = _micro("R", G0), _micro("D", G0 + dG), _micro("Dp", G0 - dG)
    A, B = _micro("A", G0 - 0.45, q=1, n=11), _micro("B", G0 + 0.42, q=-1, n=9)
    kw = dict(extra_micro=[Dp], degeneracy={"Dp": 2})
    taut, macro = pka_cycle._build_neutral_macrostate(R, D, "R", "D", T, verbose=False, **kw)
    pka0 = pka_cycle.compute_pka(A, macro, T=T, verbose=False, method="direct")
    pka1 = pka_cycle.compute_pka(macro, B, T=T, verbose=False, method="direct")
    assert pka0["ok"] and pka1["ok"]
    scan = pka_report._extended_temperature_scan(A, R, D, B, None, method="direct", **kw)
    assert scan["pKa0"]["298K"]["pKa"] == pytest.approx(pka0["pKa"], abs=1e-9)
    assert scan["pKa1"]["298K"]["pKa"] == pytest.approx(pka1["pKa"], abs=1e-9)
    assert scan["f_D"]["298K"] == pytest.approx(taut["f_D"])
    # without extras the scan keeps the R/D pair and differs from the N-micro values
    pair = pka_report._extended_temperature_scan(A, R, D, B, None, method="direct")
    assert pair["pKa0"]["298K"]["pKa"] != pytest.approx(pka0["pKa"], abs=1e-3)


def test_mc_calibrated_no_hplus(monkeypatch):
    _fake_compute_pka(monkeypatch)                # dG=13 kcal/mol → raw pKa ≈ 9.53
    pts = [(10.0, 8.0), (12.0, 9.0), (11.0, 8.6)]
    _calib_xy(monkeypatch, pts)
    fit = pka_calib.fit_empirical_correction("t", mode="offset")
    fit["group_type"] = "t"
    n = 20000
    kw = dict(n_samples=n)
    draw = pka_mc._calibration_intercept_draw(fit, n, np.random.default_rng(3))
    # huge σ_H⁺ and shared_hplus_draw have no effect in calibrated mode
    a = pka_mc.compute_pka_montecarlo({}, {}, sigma_hplus_kcal=50.0, calibration_fit=fit,
                                 calib_intercept_draw=draw, rng=np.random.default_rng(1), **kw)
    b = pka_mc.compute_pka_montecarlo({}, {}, sigma_hplus_kcal=0.0,
                                 shared_hplus_draw=np.full(n, 99.0), calibration_fit=fit,
                                 calib_intercept_draw=draw, rng=np.random.default_rng(2), **kw)
    assert a["ok"] and a["hplus_draw"] is None
    assert np.array_equal(a["pka_samples"], b["pka_samples"])
    pka_raw = 13.0 / (core.R_KCAL * core.T_STD * core.LN10)
    assert a["pka_mean"] == pytest.approx(pka_raw + fit["intercept"], abs=0.05)
    nn = fit["n"]
    expected = fit["loo_rmse"] * math.sqrt(1 + 1 / nn)
    # t with 2 d.f. has infinite variance: the median of |deviation| is the robust measure
    mad = float(np.median(np.abs(a["pka_samples"] - a["pka_median"])))
    assert 0.4 * expected < mad < 1.6 * expected
    # run_chain_montecarlo: a single draw per class, shared across segments
    r = pka_mc.run_chain_montecarlo(
        data_A={"a": 1}, data_neutral_macro={"n": 1}, data_B={"b": 1}, data_C=None,
        f_R=1.0, f_D=0.0, pH_values=[7.0], n_samples=300, seed=5,
        calibrations={"pKa0": fit, "pKa1": fit})
    assert r["ok"] and r["mc_pka0"]["calibrated"] and r["mc_pka1"]["calibrated"]
    assert np.array_equal(r["mc_pka0"]["pka_samples"], r["mc_pka1"]["pka_samples"])
    # n=1 → no error estimate: falls back to raw MC with a warning
    n1 = dict(fit, n=1, loo_rmse=float("nan"))
    r1 = pka_mc.run_chain_montecarlo(
        data_A={"a": 1}, data_neutral_macro={"n": 1}, data_B={"b": 1}, data_C=None,
        f_R=1.0, f_D=0.0, pH_values=[7.0], n_samples=300, seed=5,
        calibrations={"pKa0": n1})
    assert not r1["mc_pka0"].get("calibrated") and any(
        f"n<{pka_calib.CALIB_MIN_N}" in w for w in r1["warnings"])


def test_double_difference_class(monkeypatch):
    # tests the fit mechanics with n=2 (below CALIB_MIN_N): explicit override
    monkeypatch.setitem(pka_calib.EMPIRICAL_OPTS, "allow_below_min", True)
    def pts(mol_pts):
        return [{"mol": f"M{i}", "calc_goodvibes": x, "calc_harmonic": x, "exp": y}
                for i, (x, y) in enumerate(mol_pts)]
    monkeypatch.setattr(pka_calib, "EMPIRICAL_CALIBRATION", {
        "ammonium_dianion": pts([(17.0, 9.0), (18.0, 10.0)]),     # bias −8 → Δ=−8
        "amidinium":        pts([(10.0, 9.0), (12.0, 11.0)]),     # Δ=−1
        "ammonium":         pts([(12.0, 10.0), (13.0, 11.0)]),    # Δ=−2
    })
    assert pka_calib.EMPIRICAL_TYPE_META["double_difference"]["dq"] == "−1→−2"
    for t in ("amidinium", "ammonium", "ammonium_dianion", "pyridinium_anion"):
        assert t in pka_calib.EMPIRICAL_TYPE_META
    assert pka_calib._dq_of_type("amidinium") == (1, 0) and pka_calib._dq_of_type("ammonium_dianion") == (-1, -2)
    monkeypatch.setitem(pka_calib.EMPIRICAL_OPTS, "force_class", False)
    res = pka_calib.apply_double_difference_correction(
        16.0, mode="offset", pka_result={"q_acid": -1, "q_base": -2})
    # pKa_corr = 16 + (−8) + (−1 − (−2)) = 9
    assert res["ok"] and res["pKa_corrected"] == pytest.approx(9.0)
    assert res["components"] == pytest.approx({"ammonium_dianion": -8.0, "amidinium": -1.0, "ammonium": -2.0})
    # two-point LOO with equal biases → 0 in all three
    assert res["sigma"] == pytest.approx(0.0)
    # wrong charge class → rejected (does not go through --force-charge-class)
    bad = pka_calib.apply_double_difference_correction(
        16.0, pka_result={"q_acid": 0, "q_base": -1})
    assert not bad["ok"] and "−1→−2" in bad["reason"]
    # missing component → explicit error
    monkeypatch.setattr(pka_calib, "EMPIRICAL_CALIBRATION", {"amidinium": pts([(10.0, 9.0), (12.0, 11.0)])})
    miss = pka_calib.apply_double_difference_correction(16.0)
    assert not miss["ok"] and "ammonium_dianion" in miss["reason"]


# ── Minimum calibrators, imaginary inversion, worst case ─────────

def test_calib_min_n_rejects_n2_unless_override(monkeypatch):
    assert pka_calib.CALIB_MIN_N == 3
    _calib_xy(monkeypatch, [(2.0, 1.0), (3.0, 2.2)])
    monkeypatch.setitem(pka_calib.EMPIRICAL_OPTS, "allow_n1", False)
    monkeypatch.setitem(pka_calib.EMPIRICAL_OPTS, "allow_below_min", False)
    fit = pka_calib.fit_empirical_correction("t")
    assert not fit["ok"] and "CALIB_MIN_N" in fit["reason"]
    monkeypatch.setitem(pka_calib.EMPIRICAL_OPTS, "allow_below_min", True)
    fit = pka_calib.fit_empirical_correction("t")
    assert fit["ok"] and any("sensitivity" in w for w in fit["warnings"])
    # the calibrated MC does not use a class below the minimum even if the fit passes
    assert pka_mc._calibration_intercept_draw(fit, 10, np.random.default_rng(0)) is None


def test_calib_min_n_accepts_n3(monkeypatch):
    _calib_xy(monkeypatch, [(2.0, 1.0), (2.2, 1.1), (2.4, 1.5)])
    monkeypatch.setitem(pka_calib.EMPIRICAL_OPTS, "allow_below_min", False)
    fit = pka_calib.fit_empirical_correction("t", mode="offset")
    assert fit["ok"] and fit["n"] == 3
    assert not any("sensitivity" in w for w in fit["warnings"])


def test_gv_invert_args(monkeypatch):
    thermo._GV_INVERT_FLAG.clear()
    monkeypatch.setitem(thermo._GV_INVERT_FLAG, "py", "--invert")
    assert thermo._gv_invert_args("py") == ["--invert", "20"]
    monkeypatch.setattr(thermo, "GV_INVERT_IFREQ", None)
    assert thermo._gv_invert_args("py") == []


def test_worst_case_m3_test():
    # low pKa1: B dominates at pH 8.1 if pKa2 is high
    wc = pka_mc.worst_case_m3_test(2.0, 3.5, 15.0, 0.0, 1.0, bias=4.0, pH=8.1)
    assert wc["robust"] and wc["f_B_shifted"] >= 0.95
    # b* = bias at which f(B) drops to exactly 95%
    pk_crit = 15.0 - wc["bias_star"]
    f_at = pka_mc.boltzmann_5state(2.0, 3.5, pk_crit, 0.0, 1.0, [8.1]).iloc[0]["f_anion"]
    assert f_at == pytest.approx(0.95, abs=1e-6)
    # a bias larger than b* breaks robustness
    wc2 = pka_mc.worst_case_m3_test(2.0, 3.5, 15.0, 0.0, 1.0, bias=wc["bias_star"] + 0.5, pH=8.1)
    assert wc2["robust"] is False
    # without a −1→−2 calibrator only b* is reported
    wc3 = pka_mc.worst_case_m3_test(2.0, 3.5, 15.0, 0.0, 1.0, bias=None, pH=8.1)
    assert wc3["robust"] is None and wc3["bias_star"] is not None


def test_worst_case_bias_uses_minus1_minus2_classes(monkeypatch):
    monkeypatch.setattr(pka_calib, "EMPIRICAL_CALIBRATION", {
        "amino_dianion": [{"mol": "Glu", "calc_goodvibes": 15.7, "calc_harmonic": 15.6, "exp": 9.7}],
        "ammonium_dianion": [{"mol": "IDA", "calc_goodvibes": 14.0, "calc_harmonic": None, "exp": 9.3}],
        "amino": [{"mol": "Gly", "calc_goodvibes": 30.0, "calc_harmonic": 30.0, "exp": 9.6}],
    })
    b = pka_mc.worst_case_bias_m3("goodvibes")
    assert b["ok"] and b["mol"] == "Glu" and b["bias"] == pytest.approx(6.0) and b["n"] == 2


# ── --censo-refine: reading 3_REFINEMENT ────────────────────────────────

def _censo_out(path: Path, rows: list[tuple[str, float, float]]) -> None:
    """Table with the N_PART.out format of CENSO 3 (Gtot, ΔGtot, weight)."""
    lines = ["CONF#  E (DFT)  ΔGsolv  GmRRHO  Gtot  ΔGtot  Boltzmann weight"]
    for name, gtot, w in rows:
        lines.append(f"{name}  -1.0  0.000000  0.01  {gtot:.6f}  0.00  {w:.2f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _censo_xyz(path: Path, names: list[str], x: float) -> None:
    path.write_text("".join(f"1\n{n}\nH {x} 0.0 0.0\n" for n in names))


def test_find_censo_result_prefers_refinement_geometries(tmp_path, monkeypatch):
    crest = tmp_path / "crest_conformers.xyz"
    _censo_xyz(crest, ["CONF1", "CONF2", "CONF3"], 0.0)
    _censo_out(tmp_path / "1_SCREENING.out", [("CONF1", -2.0, 60), ("CONF2", -1.9, 40)])
    _censo_xyz(tmp_path / "1_SCREENING.xyz", ["CONF1", "CONF2"], 0.0)

    monkeypatch.setattr(config, "CENSO_REFINE", True)
    out, ids, geoms = pipeline_censo.find_censo_result(tmp_path, crest)
    assert out.name == "1_SCREENING.out" and geoms[0] == crest
    assert not pipeline_censo.censo_result_complete(out)

    _censo_out(tmp_path / "3_REFINEMENT.out", [("CONF2", -3.0, 80), ("CONF1", -2.9, 20)])
    _censo_xyz(tmp_path / "3_REFINEMENT.xyz", ["CONF2", "CONF1"], 9.0)
    out, ids, geoms = pipeline_censo.find_censo_result(tmp_path, crest)
    assert out.name == "3_REFINEMENT.out" and ids == ["CONF2", "CONF1"]
    # never the GFN2 geometries from CREST for confs already optimized with DFT
    assert geoms == [tmp_path / "3_REFINEMENT.xyz"]
    assert pipeline_censo.censo_result_complete(out)


def test_extract_conformers_by_id_rejects_partial_ensemble(tmp_path, caplog):
    """Missing CONF# must not yield a partial censo ensemble."""
    log = logging.getLogger("maaqc.test_r032")
    src = tmp_path / "crest_conformers.xyz"
    _censo_xyz(src, ["CONF1", "CONF2"], 0.0)
    out = tmp_path / "censo_ensemble_sorted.xyz"
    ids = ["CONF2", "CONF1", "CONF7", "CONF8", "CONF9", "CONF10", "CONF11", "CONF12"]
    with caplog.at_level(logging.WARNING, logger="maaqc.test_r032"):
        assert not pipeline_censo.extract_conformers_by_id(src, ids, out, log)
    assert not out.exists()
    assert "CONF12" in caplog.text and "6 of 8" in caplog.text  # full list, not truncated

    # no CONF# at all -> False as well (fail-open: next geometry source)
    assert not pipeline_censo.extract_conformers_by_id(src, ["CONF5"], out, log)
    assert not out.exists()

    # partial in the first source, complete in the second -> second one is used
    full = tmp_path / "1_SCREENING.xyz"
    _censo_xyz(full, ["CONF1", "CONF2", "CONF3"], 9.0)
    res = (tmp_path / "1_SCREENING.out", ["CONF3", "CONF1"], [src, full])
    assert pipeline_censo._censo_rebuild(res, out, log)
    frames = core.read(str(out), index=":")
    assert [f.positions[0][0] for f in frames] == [9.0, 9.0] and len(frames) == 2
    assert not list(tmp_path.glob(".*tmp*"))

    # no source has every CONF# -> rebuild fails (caller -> _censo_fallback)
    out.unlink()
    res = (tmp_path / "1_SCREENING.out", ["CONF1", "CONF4"], [src, full])
    assert not pipeline_censo._censo_rebuild(res, out, log)
    assert not out.exists()


def test_censo_cli_parts(monkeypatch, tmp_path):
    monkeypatch.setattr(config, "CENSO_RC", None)
    monkeypatch.setattr(config, "CENSO_REFINE", False)
    assert pipeline_censo.censo_cli_parts() == ["--prescreening", "--screening"]
    monkeypatch.setattr(config, "CENSO_REFINE", True)
    parts = pipeline_censo.censo_cli_parts()
    assert parts[:5] == ["--prescreening", "--screening", "--optimization",
                         "--refinement", "--ignore-failed"]
    assert parts[-2:] == ["--inprc", str(config.CENSO_REFINE_RC)]
    assert pipeline_censo.censo_timeout_hours() == config.CENSO_TIMEOUT_HOURS_REFINE


def test_stage_censo_reuses_existing_refinement(tmp_path, monkeypatch):
    mol_dir = tmp_path / "run"
    censo_dir = mol_dir / "01b_censo_prescreen"
    censo_dir.mkdir(parents=True)
    crest = tmp_path / "crest_conformers.xyz"
    _censo_xyz(crest, ["CONF1", "CONF2"], 0.0)
    _censo_out(censo_dir / "3_REFINEMENT.out", [("CONF2", -3.0, 100)])
    _censo_xyz(censo_dir / "3_REFINEMENT.xyz", ["CONF2"], 9.0)
    monkeypatch.setattr(config, "CENSO_REFINE", True)
    monkeypatch.setattr(pipeline_censo, "_run_censo_locked",
                        lambda *a, **k: pytest.fail("should not have relaunched CENSO"))
    out = pipeline_censo.stage_censo_prescreen(crest, mol_dir, 0, LOG)
    assert out.name == "censo_ensemble_sorted.xyz"
    text = out.read_text()
    assert "CONF2" in text and "9.0" in text and "CONF1" not in text
    assert pipeline_select._find_screening_out(mol_dir) == censo_dir / "3_REFINEMENT.out"
    # legacy dir (no fingerprint): reused, but none is written retroactively
    assert not (censo_dir / "maaqc_fingerprint.json").exists()


def _censo_fake(monkeypatch, effect, returncode=1):
    """Simulated CENSO: runs effect(censo_dir) and exits with returncode."""
    def run(cmd, censo_dir, *a, **k):
        effect(censo_dir)
        return subprocess.CompletedProcess(cmd, returncode)
    monkeypatch.setattr(runtime, "_acquire_cpu_pool", lambda *a, **k: [0, 1])
    monkeypatch.setattr(runtime, "_cpu_lock_release", lambda: None)
    monkeypatch.setattr(pipeline_censo, "_run_censo_locked", run)
    monkeypatch.setattr(config, "ALLOW_NO_CENSO", False)
    monkeypatch.setattr(config, "CENSO_REFINE", False)


def test_stage_censo_failed_run_never_yields_stray_xyz(tmp_path, monkeypatch):
    crest = tmp_path / "crest_conformers.xyz"
    _censo_xyz(crest, ["CONF1", "CONF2"], 0.0)
    old = tmp_path / "run" / "01b_censo_prescreen" / "0_PRESCREENING" / "CONF1"
    old.mkdir(parents=True)
    (old / "sp.out").write_text("partial")

    def effect(d):
        _censo_out(d / "0_PRESCREENING.out", [("CONF1", -2.0, 100)])
        _censo_xyz(d / "0_PRESCREENING.xyz", ["CONF1"], 0.0)
        _censo_xyz(d / "censo_ensemble_sorted.xyz", ["CONF1"], 0.0)

    _censo_fake(monkeypatch, effect)
    with pytest.raises(pipeline_censo.CensoUnavailableError):
        pipeline_censo.stage_censo_prescreen(crest, tmp_path / "run", 0, LOG)
    # the interrupted prescreening is set aside, not deleted
    kept = list((tmp_path / "run" / "01b_censo_prescreen").glob(
        "0_PRESCREENING.interrupted_*/CONF1/sp.out"))
    assert len(kept) == 1


def test_stage_censo_ok_run_uses_screening(tmp_path, monkeypatch):
    crest = tmp_path / "crest_conformers.xyz"
    _censo_xyz(crest, ["CONF1", "CONF2"], 0.0)

    def effect(d):
        _censo_out(d / "1_SCREENING.out", [("CONF2", -2.0, 100)])

    _censo_fake(monkeypatch, effect, returncode=0)
    out = pipeline_censo.stage_censo_prescreen(crest, tmp_path / "run", 0, LOG)
    assert "CONF2" in out.read_text() and "CONF1" not in out.read_text()


def test_record_censo_failed_lists_and_records(tmp_path, caplog):
    """'CONFn job failed' lines are warned about and saved per log."""
    (tmp_path / "censo_refine.log").write_text("")
    log_file = tmp_path / "censo.log"
    log_file.write_text(
        "INFO - start\n"
        "WARNING - CONF235 job failed. Error: x. Check output files.\n"
        "WARNING - CONF130 job failed. Error: y. Check output files.\n"
        "WARNING - CONF235 job failed. Error: z. Check output files.\n")
    pipeline_censo._record_censo_failed(tmp_path / "censo_refine.log", LOG)
    with caplog.at_level(logging.WARNING):
        got = pipeline_censo._record_censo_failed(log_file, LOG)
    assert got == ["CONF235", "CONF130"]
    assert "CONF235, CONF130" in caplog.text
    assert json.loads((tmp_path / "censo_failed.json").read_text()) == {
        "censo_refine.log": [], "censo.log": ["CONF235", "CONF130"]}
    # missing log: no exception, nothing recorded
    assert pipeline_censo._record_censo_failed(tmp_path / "nope.log", LOG) == []


def test_stage_censo_ok_run_records_failed_conformers(tmp_path, monkeypatch):
    crest = tmp_path / "crest_conformers.xyz"
    _censo_xyz(crest, ["CONF1", "CONF2", "CONF3"], 0.0)

    def effect(d):
        (d / "censo.log").write_text(
            "WARNING - CONF3 job failed. Error: SCF. Check output files.\n")
        _censo_out(d / "1_SCREENING.out", [("CONF2", -2.0, 100)])

    _censo_fake(monkeypatch, effect, returncode=0)
    out = pipeline_censo.stage_censo_prescreen(crest, tmp_path / "run", 0, LOG)
    assert "CONF2" in out.read_text() and "CONF1" not in out.read_text()
    rec = tmp_path / "run" / "01b_censo_prescreen" / "censo_failed.json"
    assert json.loads(rec.read_text()) == {"censo.log": ["CONF3"]}


def test_stage_censo_live_process_aborts(tmp_path, monkeypatch):
    crest = tmp_path / "crest_conformers.xyz"
    _censo_xyz(crest, ["CONF1"], 0.0)
    monkeypatch.setattr(config, "ALLOW_NO_CENSO", False)
    monkeypatch.setattr(pipeline_censo, "_censo_lock_owner", lambda *a: 4242)
    with pytest.raises(pipeline_censo.CensoUnavailableError):
        pipeline_censo.stage_censo_prescreen(crest, tmp_path / "run", 0, LOG)


def test_censo_standalone_without_result_is_failure(tmp_path, monkeypatch):
    src = tmp_path / "in.xyz"
    _censo_xyz(src, ["CONF1"], 0.0)
    out = tmp_path / "out"
    out.mkdir()
    _censo_fake(monkeypatch, lambda d: None, returncode=0)
    assert pipeline_censo.run_censo_standalone(src, 0, out, 298.15, 2, LOG) is False



def test_censo_standalone_ignores_stale_outputs(tmp_path, monkeypatch):
    """A reused out_dir must not report success from an old N_PART.out."""
    src = tmp_path / "in.xyz"
    _censo_xyz(src, ["CONF1"], 0.0)
    out = tmp_path / "out"
    out.mkdir()
    stale = out / "3_REFINEMENT.out"
    _censo_out(stale, [("CONF9", -3.0, 100)])
    _censo_xyz(out / "3_REFINEMENT.xyz", ["CONF9"], 9.0)
    old = stale.stat().st_mtime - 3600
    os.utime(stale, (old, old))

    # CENSO exits 0 but writes nothing new: the stale refinement is not success
    _censo_fake(monkeypatch, lambda d: None, returncode=0)
    assert pipeline_censo.run_censo_standalone(src, 0, out, 298.15, 2, LOG) is False

    # a fresh screening wins over the stale (more advanced) refinement
    seen = {}
    real_find = pipeline_censo.find_censo_result

    def spy(*a, **k):
        seen["res"] = real_find(*a, **k)
        return seen["res"]

    monkeypatch.setattr(pipeline_censo, "find_censo_result", spy)
    _censo_fake(monkeypatch, lambda d: _censo_out(
        d / "1_SCREENING.out", [("CONF1", -2.0, 100)]), returncode=0)
    assert pipeline_censo.run_censo_standalone(src, 0, out, 298.15, 2, LOG) is True
    assert seen["res"][0].name == "1_SCREENING.out"
    assert stale.exists()  # user data is left untouched

def test_run_goodvibes_on_mol_maps_quasi_harmonic(tmp_path, monkeypatch):
    for c in ("conf_1", "conf_2"):
        (tmp_path / "X" / core.SUBDIR_FREQ / c).mkdir(parents=True)
    monkeypatch.setattr(config, "RC_WORK_ROOT", tmp_path)
    monkeypatch.setattr(thermo, "run_goodvibes", lambda f, **k: {
        "G_total_qh": -1.5, "G_total_harmonic": -9.0, "G_corr_qh": 0.5,
        "S_total_qh": 1e-4, "ZPE": 0.6, "scf_energy": -2.0,
        "ok": True, "warning": None})
    r = collect_core.run_goodvibes_on_mol("X")
    assert set(r) == {"conf_1", "conf_2"}
    assert r["conf_1"]["G_GV"] == -1.5 and r["conf_1"]["G_corr_GV"] == 0.5
    assert r["conf_1"]["warning"] == ""


# ── Exit code ≠0 with partial failures ──────────────────────────────

def test_run_batched_counts_worker_exception_as_partial_failure(monkeypatch):
    def worker(task):
        if task["conf_id"] == "bad":
            raise RuntimeError("boom")
        return {"success": True, "conf_dir": Path("ok"), "elapsed": 0.0}

    monkeypatch.setattr(runtime, "_acquire_cpu_lists", lambda want, nprocs, log, tag: [[0]] * want)
    monkeypatch.setattr(runtime, "_check_cpu_budget", lambda *a: None)
    monkeypatch.setattr(runtime, "_cpu_lock_release", lambda: None)
    runtime._PARTIAL_FAILURES = 0
    tasks = [{"conf_id": "ok", "nprocs": 1}, {"conf_id": "bad", "nprocs": 1}]
    out = pipeline_orca._run_batched(tasks, worker, 2, 1, LOG, "T", result_key="conf_dir")
    assert out == [Path("ok")]
    assert runtime._PARTIAL_FAILURES == 1


def test_run_batched_counts_cpu_budget_break_as_partial_failure(monkeypatch):
    monkeypatch.setattr(runtime, "_acquire_cpu_lists", lambda want, nprocs, log, tag: [])
    monkeypatch.setattr(runtime, "_check_cpu_budget", lambda *a: None)
    monkeypatch.setattr(runtime, "_cpu_lock_busy_cpus", lambda: True)
    runtime._PARTIAL_FAILURES = 0
    tasks = [{"conf_id": "a", "nprocs": 1}, {"conf_id": "b", "nprocs": 1}]
    out = pipeline_orca._run_batched(tasks, lambda t: {}, 2, 1, LOG, "T", result_key="conf_dir")
    assert out == []
    assert runtime._PARTIAL_FAILURES == len(tasks)   # none was attempted


def test_compare_protonation_states_counts_unreadable_mol(tmp_path, monkeypatch):
    import pandas as pd
    for mol in ("OK", "BAD"):
        (tmp_path / mol / "04_sp").mkdir(parents=True)
    monkeypatch.setattr(config, "RC_WORK_ROOT", tmp_path)

    def fake_collect_results(mol):
        if mol == "BAD":
            raise ValueError("corrupt results")
        return pd.DataFrame(), pd.DataFrame()

    monkeypatch.setattr(collect_core, "collect_results", fake_collect_results)
    runtime._PARTIAL_FAILURES = 0
    collect_core.compare_protonation_states()
    assert runtime._PARTIAL_FAILURES == 1


def test_multi_mol_queue_nonzero_rc_on_partial_failure(tmp_path):
    rc = m.main(["run", "--mol", str(tmp_path / "nope1" / "fake.xyz"),
                 "--mol", str(tmp_path / "nope2" / "fake.xyz")])
    assert rc == 1


@pytest.mark.skipif(sys.platform == "win32",
                    reason="run is not supported on native Windows (use WSL)")
def test_multi_mol_queue_zero_rc_when_all_ok(tmp_path, monkeypatch):
    monkeypatch.setattr(pipeline_cli, "_run_one", lambda args, parser: None)
    mol1 = tmp_path / "A"; mol1.mkdir()
    mol2 = tmp_path / "B"; mol2.mkdir()
    rc = m.main(["run", "--mol", str(mol1), "--mol", str(mol2)])
    assert rc == 0


@pytest.mark.skipif(sys.platform == "win32",
                    reason="run is not supported on native Windows (use WSL)")
def test_multi_mol_queue_sys_exit_zero_counts_as_ok(tmp_path, monkeypatch):
    def finish(args, parser):
        raise SystemExit(0)
    monkeypatch.setattr(pipeline_cli, "_run_one", finish)
    mol1 = tmp_path / "A"; mol1.mkdir()
    mol2 = tmp_path / "B"; mol2.mkdir()
    assert m.main(["run", "--mol", str(mol1), "--mol", str(mol2)]) == 0


# ── pka/calibrate exit code ≠0 when pKa or transitions fail ──────────

def _stub_pka_logger(monkeypatch, tmp_path):
    monkeypatch.setattr(pka_cli, "_setup_run_logger",
                        lambda *a: (tmp_path / "x.log", open(tmp_path / "x.log", "w"),
                                    sys.stdout, sys.stderr))


def test_pka_main_rc_follows_failed_pka(tmp_path, monkeypatch):
    _stub_pka_logger(monkeypatch, tmp_path)

    def failing_pair(args, gcorr_source="harmonic"):
        pka_cli._count_failed_pka({"ok": False, "pKa": None})
    monkeypatch.setattr(pka_cli, "_run_pair", failing_pair)
    assert m.main(["pka", "--work-root", str(tmp_path), "--pair", "A", "B",
                   "--no-goodvibes"]) == 1

    pka_cli._FAILED_PKA = 5              # stale counter from an earlier run is reset
    monkeypatch.setattr(pka_cli, "_run_pair", lambda args, gcorr_source="harmonic": None)
    assert m.main(["pka", "--work-root", str(tmp_path), "--pair", "A", "B",
                   "--no-goodvibes"]) == 0


def _fake_pka_inputs(monkeypatch, ok):
    monkeypatch.setattr(pka_cycle, "collect_mol_data",
                        lambda name, **kw: {"mol_name": name, "ok": True})
    monkeypatch.setattr(pka_cycle, "compute_pka",
                        lambda a, b, **kw: {"ok": ok, "pKa": 4.0 if ok else None,
                                            "warnings": []})
    for fn in ("print_mol_summary", "print_pka_summary", "_print_pka_temperature_scan"):
        monkeypatch.setattr(pka_report, fn, lambda *a, **kw: None)
    monkeypatch.setattr(pka_report, "_pka_temperature_scan", lambda *a, **kw: {})


@pytest.mark.parametrize("ok,expected", [(False, 1), (True, 0)])
def test_run_pair_counts_failed_pka(monkeypatch, ok, expected):
    _fake_pka_inputs(monkeypatch, ok)
    args = argparse.Namespace(pair=("A", "B"), verbose=False, spsmd=True,
                              temp=298.15, method="auto")
    monkeypatch.setattr(pka_cli, "_FAILED_PKA", 0)
    pka_cli._run_pair(args)
    assert pka_cli._FAILED_PKA == expected


def test_run_classic_counts_failed_pka(monkeypatch):
    # every pKa came back ok=False: the "no pKa" guard (result is None) does not
    # fire, so the run used to finish normally, with exit code 0
    _fake_pka_inputs(monkeypatch, False)
    args = argparse.Namespace(neutral="N", anion="A", dianion="D", verbose=False,
                              spsmd=True, temp=298.15, method="auto",
                              export=None, plot=False)
    monkeypatch.setattr(pka_cli, "_FAILED_PKA", 0)
    pka_cli._run_classic(args)
    assert pka_cli._FAILED_PKA == 2


def _calib_fake(ok_slots):
    def fake(mol, spec, base, T, meth, gsrc, use_smd=False):
        return {t["slot"]: ({"ok": True, "pKa": 3.5, "method": "direct"}
                            if t["slot"] in ok_slots else
                            {"ok": False, "pKa": None, "warnings": ["boom"]})
                for t in spec["transitions"]}
    return fake


def test_calibrate_all_failed_rc1_and_keeps_out(monkeypatch, tmp_path):
    import copy
    monkeypatch.setattr(pka_calib, "EMPIRICAL_CALIBRATION", copy.deepcopy(pka_calib.EMPIRICAL_CALIBRATION))
    monkeypatch.setattr(calibrate, "_calib_compute_mol", _calib_fake(set()))
    out = tmp_path / "c.json"
    out.write_text("previous", encoding="utf-8")
    rc = m.main(["calibrate", "--base", str(tmp_path), "--mols", "VALINE",
                 "--gcorr", "goodvibes", "--out", str(out)])
    assert rc == 1
    assert out.read_text(encoding="utf-8") == "previous"


def test_calibrate_partial_failure_rc1_writes_out(monkeypatch, tmp_path):
    import copy
    monkeypatch.setattr(pka_calib, "EMPIRICAL_CALIBRATION", copy.deepcopy(pka_calib.EMPIRICAL_CALIBRATION))
    slots = [t["slot"] for t in calibrate.CALIBRATION_SETS["VALINE"]["transitions"]]
    assert len(slots) > 1
    monkeypatch.setattr(calibrate, "_calib_compute_mol", _calib_fake({slots[0]}))
    out = tmp_path / "c.json"
    rc = m.main(["calibrate", "--base", str(tmp_path), "--mols", "VALINE",
                 "--gcorr", "goodvibes", "--out", str(out)])
    assert rc == 1
    pts = json.loads(out.read_text(encoding="utf-8"))["points"]
    assert [p_["ok"] for p_ in pts].count(True) == 1


def test_calibrate_all_ok_rc0(monkeypatch, tmp_path):
    import copy
    monkeypatch.setattr(pka_calib, "EMPIRICAL_CALIBRATION", copy.deepcopy(pka_calib.EMPIRICAL_CALIBRATION))
    slots = {t["slot"] for t in calibrate.CALIBRATION_SETS["VALINE"]["transitions"]}
    monkeypatch.setattr(calibrate, "_calib_compute_mol", _calib_fake(slots))
    assert m.main(["calibrate", "--base", str(tmp_path), "--mols", "VALINE",
                   "--gcorr", "goodvibes", "--out", str(tmp_path / "c.json")]) == 0


# ── MC seed without --mc-seed ─────────────────────────────────────────

def test_pka_montecarlo_without_seed_draws_and_prints_one(tmp_path, capsys):
    """Without --mc-seed and with --montecarlo, main() must draw a seed,
    use it (left in args.mc_seed) and print it so the run can be
    reproduced. It is cut short with SystemExit (runs/ does not exist) BEFORE using it,
    but AFTER drawing it."""
    missing_root = tmp_path / "nope"
    rc = m.main(["pka", "--work-root", str(missing_root), "--montecarlo"])
    assert rc == 2
    out = capsys.readouterr().out
    assert "no --mc-seed" in out
    # the printed seed must be an integer, not empty
    import re
    seed = re.search(r"using seed (\d+)", out)
    assert seed is not None


def test_pka_montecarlo_with_explicit_seed_unchanged(tmp_path, capsys):
    """With an explicit --mc-seed, nothing is drawn and no notice is printed."""
    missing_root = tmp_path / "nope"
    rc = m.main(["pka", "--work-root", str(missing_root), "--montecarlo",
                 "--mc-seed", "42"])
    assert rc == 2
    out = capsys.readouterr().out
    assert "no --mc-seed" not in out


def test_pka_pair_help_warns_pyridinium_rejected_by_default(capsys):
    """The --pair help suggests --empirical-correction pair=pyridinium,
    but that correction has n=1 and is rejected by default (n<CALIB_MIN_N)
    unless --allow-n1: the help must say so."""
    m.main(["pka", "--help"])
    h = capsys.readouterr().out
    assert "pair=pyridinium" in h
    assert f"n<CALIB_MIN_N={pka_calib.CALIB_MIN_N}" in h
    assert "--allow-n1" in h


def test_cli_flags_pka_calibrate(capsys, monkeypatch):
    # the `pka` parser exposes --mc-calibrated, --mc-seed, --mc-samples and aicc mode
    m.main(["pka", "--help"])        # main catches argparse's SystemExit
    h = capsys.readouterr().out
    assert all(f in h for f in ("--mc-calibrated", "--mc-seed", "--mc-samples", "aicc"))
    # `calibrate --fit-mode aicc` reaches the fit table
    m.main(["calibrate", "--help"])
    assert "--fit-mode" in capsys.readouterr().out
    _calib_xy(monkeypatch, [(2, 1), (5, 3), (8, 4.5), (11, 7)])
    monkeypatch.setitem(pka_calib.EMPIRICAL_OPTS, "allow_below_min", True)
    calibrate._calib_print_fits(["t"], "aicc")
    assert "mode aicc" in capsys.readouterr().out


def test_calibrate_no_stale_builtin_points(monkeypatch, tmp_path):
    import copy, json
    monkeypatch.setattr(pka_calib, "EMPIRICAL_CALIBRATION", copy.deepcopy(pka_calib.EMPIRICAL_CALIBRATION))
    monkeypatch.setattr(calibrate, "_calib_compute_mol", lambda mol, spec, base, T, meth, gsrc, use_smd=False:
                        {t["slot"]: {"ok": True, "pKa": 3.5, "method": "born"}
                         for t in spec["transitions"]})
    out = tmp_path / "c.json"
    m.main(["calibrate", "--base", str(tmp_path), "--mols", "VALINE", "--gcorr", "goodvibes",
            "--out", str(out)])
    cal = json.loads(out.read_text(encoding="utf-8"))["EMPIRICAL_CALIBRATION"]
    gly = next(p for p in cal["carboxyl"] if p["mol"] == "Glycine")
    val = next(p for p in cal["carboxyl"] if p["mol"] == "Valine")
    assert gly["calc_goodvibes"] is None and gly["calc_harmonic"] is None
    assert val["calc_goodvibes"] == 3.5 and val["calc_harmonic"] is None


def _calib_seed_out(out, solvent="SMD", method="born", base=None):
    import json
    cal = {"carboxyl": [
        {"mol": "Glycine", "calc_harmonic": 1.1, "calc_goodvibes": 1.2, "exp": 2.34},
        {"mol": "Valine", "calc_harmonic": 2.1, "calc_goodvibes": 2.2, "exp": 2.32}]}
    out.write_text(json.dumps({
        "meta": {"T": 298.15, "method_requested": "auto", "solvent_model": solvent,
                 "method_resolved": method, "gcorr": ["harmonic", "goodvibes"],
                 "base": str(base or out.parent.resolve())},
        "points": [{"mol": "GLYCINE", "slot": "pKa0", "gcorr_source": "harmonic", "ok": True}],
        "EMPIRICAL_CALIBRATION": cal}), encoding="utf-8")


def _calib_partial_run(monkeypatch, out, ok=True, extra=()):
    import copy, json
    monkeypatch.setattr(pka_calib, "EMPIRICAL_CALIBRATION", copy.deepcopy(pka_calib.EMPIRICAL_CALIBRATION))
    monkeypatch.setattr(calibrate, "_calib_compute_mol", lambda mol, spec, base, T, meth, gsrc, use_smd=False:
                        {t["slot"]: ({"ok": True, "pKa": 3.5, "method": "born"} if ok
                                     else {"ok": False, "warnings": ["x"]})
                         for t in spec["transitions"]})
    m.main(["calibrate", "--base", str(out.parent), "--mols", "VALINE", "--gcorr", "goodvibes",
            "--out", str(out), *extra])
    blob = json.loads(out.read_text(encoding="utf-8"))
    pts = blob["EMPIRICAL_CALIBRATION"]["carboxyl"]
    return blob, (next(p for p in pts if p["mol"] == "Glycine"),
                  next(p for p in pts if p["mol"] == "Valine"))


def test_calibrate_partial_merges_existing_out(monkeypatch, tmp_path, capsys):
    out = tmp_path / "c.json"
    _calib_seed_out(out)
    blob, (gly, val) = _calib_partial_run(monkeypatch, out)
    assert (gly["calc_harmonic"], gly["calc_goodvibes"]) == (1.1, 1.2)
    assert (val["calc_harmonic"], val["calc_goodvibes"]) == (2.1, 3.5)
    assert blob["meta"]["gcorr"] == ["harmonic", "goodvibes"]
    assert any(p["mol"] == "GLYCINE" for p in blob["points"])
    o = capsys.readouterr().out
    assert "carboxyl/Glycine/harmonic" in o and "carboxyl/Valine/harmonic" in o


def test_calibrate_partial_failed_keeps_existing(monkeypatch, tmp_path):
    out = tmp_path / "c.json"
    _calib_seed_out(out)
    blob, (gly, val) = _calib_partial_run(monkeypatch, out, ok=False)
    assert (val["calc_harmonic"], val["calc_goodvibes"]) == (2.1, 2.2)
    assert gly["calc_goodvibes"] == 1.2
    assert blob["meta"]["method_resolved"] == "born"


def test_calibrate_partial_no_merge_on_settings_mismatch(monkeypatch, tmp_path, capsys):
    out = tmp_path / "c.json"
    _calib_seed_out(out, solvent="CPCM")
    blob, (gly, val) = _calib_partial_run(monkeypatch, out)
    assert gly["calc_harmonic"] is None and gly["calc_goodvibes"] is None
    assert val["calc_goodvibes"] == 3.5 and blob["meta"]["gcorr"] == ["goodvibes"]
    assert "not merging" in capsys.readouterr().out


def test_calibrate_partial_no_merge_on_method_resolved_mismatch(monkeypatch, tmp_path, capsys):
    out = tmp_path / "c.json"
    _calib_seed_out(out, method="direct")      # this run resolves 'born'
    blob, (gly, val) = _calib_partial_run(monkeypatch, out)
    assert gly["calc_harmonic"] is None and gly["calc_goodvibes"] is None
    assert val["calc_goodvibes"] == 3.5 and blob["meta"]["method_resolved"] == "born"
    assert "method_resolved" in capsys.readouterr().out


def test_calibrate_partial_no_merge_on_base_mismatch(monkeypatch, tmp_path):
    out = tmp_path / "c.json"
    _calib_seed_out(out, base=tmp_path / "other")
    _, (gly, _val) = _calib_partial_run(monkeypatch, out)
    assert gly["calc_harmonic"] is None and gly["calc_goodvibes"] is None


def test_calibrate_smd_default(monkeypatch, tmp_path):
    import copy, json
    monkeypatch.setattr(pka_calib, "EMPIRICAL_CALIBRATION", copy.deepcopy(pka_calib.EMPIRICAL_CALIBRATION))
    seen = []

    def fake(mol, spec, base, T, meth, gsrc, use_smd=False):
        seen.append(use_smd)
        return {t["slot"]: {"ok": True, "pKa": 3.5, "method": "direct"}
                for t in spec["transitions"]}
    monkeypatch.setattr(calibrate, "_calib_compute_mol", fake)
    for extra, smd, name in (([], True, "SMD"), (["--no-spsmd"], False, "CPCM")):
        seen.clear()
        out = tmp_path / "c.json"
        m.main(["calibrate", "--base", str(tmp_path), "--mols", "VALINE",
                "--out", str(out)] + extra)
        assert seen and all(u is smd for u in seen)
        assert json.loads(out.read_text(encoding="utf-8"))["meta"]["solvent_model"] == name


def test_fit_harmonic_none_not_ok(monkeypatch):
    monkeypatch.setattr(pka_calib, "EMPIRICAL_CALIBRATION", {"t": [
        {"mol": "M", "calc_goodvibes": 3.0, "calc_harmonic": None, "exp": 2.0}]})
    assert not pka_calib.fit_empirical_correction("t", gcorr_source="harmonic")["ok"]


def test_mc_linear_slope_uncertainty(monkeypatch):
    # synthetic linear fit (n=6): the MC std grows with |x0 − x̄| according to the formula
    xs = [2.0, 3.0, 4.5, 6.0, 8.0, 10.0]
    ys = [1.0, 2.4, 3.0, 4.9, 6.1, 7.2]
    _calib_xy(monkeypatch, list(zip(xs, ys)))
    fit = pka_calib.fit_empirical_correction("t", mode="linear")
    fit["group_type"] = "t"
    n, xb = fit["n"], float(np.mean(xs))
    sxx = float(np.sum((np.array(xs) - xb) ** 2))
    N = 40000
    draw = pka_mc._calibration_intercept_draw(fit, N, np.random.default_rng(11))
    stds = {}
    for dG in (13.0, 40.0):            # raw pKa ≈ 9.5 (near x̄=5.6) and ≈ 29 (far)
        monkeypatch.setattr(pka_cycle, "compute_pka", lambda *a, dG=dG, **k:
                            {"ok": True, "dG_aq_kcal": dG, "method": "direct", "warnings": []})
        r = pka_mc.compute_pka_montecarlo({}, {}, calibration_fit=fit, calib_intercept_draw=draw,
                                     rng=np.random.default_rng(1), n_samples=N)
        x0 = dG / (core.R_KCAL * core.T_STD * core.LN10)
        scale = fit["loo_rmse"] * math.sqrt(1 + 1 / n + (x0 - xb) ** 2 / sxx)
        mad = float(np.median(np.abs(r["pka_samples"] - r["pka_median"])))
        # median of |t_{n-2}| · scale (robust to the heavy tail)
        t_med = float(np.median(np.abs(np.random.default_rng(5).standard_t(n - 2, size=400000))))
        assert mad == pytest.approx(t_med * scale, rel=0.08)
        stds[dG] = mad
    assert stds[40.0] > 2 * stds[13.0]


def test_cli_extra_micro_degeneracy_flags(capsys):
    m.main(["pka", "--help"])
    h = capsys.readouterr().out
    assert "--extra-micro" in h and "--degeneracy" in h
    members = ["GR", "GD", "GD2"]
    assert pka_cli._parse_degeneracy(["GD=2", "GR=0.5"], members) == {"GD": 2.0, "GR": 0.5}
    for bad in (["GD"], ["GD=x"], ["GD=0"], ["GD=-1"], ["ZZ=2"]):
        with pytest.raises(SystemExit):
            pka_cli._parse_degeneracy(bad, members)


def test_speciation_with_extra_micro(capsys):
    T = core.T_STD
    G0 = -100.0
    taut, _ = pka_cycle._build_neutral_macrostate(
        _micro("R", G0), _micro("D", G0), "R", "D", T, verbose=False,
        extra_micro=[_micro("Dp", G0)], degeneracy={"Dp": 2})
    df = pka_mc.boltzmann_5state(3.0, 9.0, 12.0, taut["f_R"], taut["f_D"], [2.0, 6.0, 10.0])
    assert (df["f_R"] + df["f_D"] < df["f_neutral_macro"] - 1e-9).all()    # Dp missing
    pka_report._add_extra_micro_cols(df, taut)
    cols = [c for c in df.columns if c.startswith("f_") and c != "f_neutral_macro"]
    assert "f_Dp" in cols
    assert df[cols].sum(axis=1).to_numpy() == pytest.approx(1.0)
    pka_report.print_distribution_table_5(df, 3.0, 9.0, 12.0)
    out = capsys.readouterr().out
    assert "f(Dp)" in out and "Σ f(microstates) = f(neutral macrostate)" in out
    # without micro: identical df and historical note
    taut0, _ = pka_cycle._build_neutral_macrostate(_micro("R", G0), _micro("D", G0), "R", "D", T, verbose=False)
    df0 = pka_mc.boltzmann_5state(3.0, 9.0, 12.0, taut0["f_R"], taut0["f_D"], [6.0])
    cols0 = list(df0.columns)
    pka_report._add_extra_micro_cols(df0, taut0)
    assert list(df0.columns) == cols0
    pka_report.print_distribution_table_5(df0, 3.0, 9.0, 12.0)
    assert "f(R)+f(D) = f(total neutral/zwitterion)" in capsys.readouterr().out


def test_extract_sp_energy_returns_the_last_one(tmp_path):
    out = tmp_path / "opt.out"
    out.write_text("FINAL SINGLE POINT ENERGY      -10.5\n"
                   "FINAL SINGLE POINT ENERGY      -11.25\n")
    assert orca_out.extract_sp_energy(out) == -11.25
    assert orca_out.extract_sp_energy(tmp_path / "missing.out") is None


@pytest.mark.parametrize("kind,subdir", [("gas", "04b_sp_gas"), ("smd", "04c_sp_smd")])
def test_sp_solv_worker_paths_and_key(tmp_path, monkeypatch, kind, subdir):
    sp_dir = tmp_path / "04_sp" / "conf_1"
    sp_dir.mkdir(parents=True)
    (sp_dir / "sp.inp").write_text("* xyzfile 0 1 opt_opt.xyz\n")
    (sp_dir / "opt_opt.xyz").write_text("1\n\nH 0 0 0\n")
    seen = {}

    def fake_prep(d, name, text, log, tag, xyz_src=None):
        seen["dir"], seen["name"], seen["tag"] = d, name, tag
        return d / name

    monkeypatch.setattr(jobio, "prepare_orca_job", fake_prep)
    monkeypatch.setattr(pipeline_orca, "run_orca", lambda *a, **k: True)
    task = {"conf_id": "conf_1", "sp_dir": sp_dir, "template": "{CHARGE}{MULT}{NPROCS}{MAXCORE}",
            "nprocs": 1, "maxcore": 100, "mol_dir": tmp_path, "log": logging.getLogger("t")}
    r = pipeline_orca._sp_solv_worker(task, kind)
    expected = tmp_path / subdir / "conf_1"
    assert seen["dir"] == expected and seen["name"] == f"sp_{kind}.inp"
    assert seen["tag"] == f"SP_{kind.upper()}"
    assert r[f"sp_{kind}_dir"] == expected and r["success"]


@pytest.mark.parametrize("cores", [1, 2, 12])
def test_resource_profile_nprocs_never_zero(cores):
    rp = runtime.ResourceProfile(total_cores=cores, ram_mb=32000)
    for v in (rp.nprocs_opt, rp.nprocs_sp, rp.nprocs_tddft):
        assert v >= 1
    if cores == 12:
        assert (rp.nprocs_opt, rp.nprocs_sp, rp.nprocs_tddft) == (4, 4, 6)


def test_pka_help_shows_negative_flags(capsys):
    assert m.main(["pka", "--help"]) == 0
    out = capsys.readouterr().out
    assert "--no-spsmd" in out and "--no-goodvibes" in out


def test_pka_defaults_smd_and_goodvibes(tmp_path, monkeypatch):
    seen = {}
    monkeypatch.setattr(pka_cli, "_run_pair", lambda a, g="harmonic": seen.setdefault("a", a))
    monkeypatch.setattr(pka_cli, "_setup_run_logger",
                        lambda *a: (tmp_path / "x.log", open(tmp_path / "x.log", "w"),
                                    sys.stdout, sys.stderr))
    m.main(["pka", "--work-root", str(tmp_path), "--pair", "A", "B"])
    assert seen["a"].spsmd is True and seen["a"].goodvibes is True


@pytest.mark.parametrize("line,expected", [
    ("-8.70", True), ("-17.61", True), ("-20.00", True),
    ("-20.01", False), ("-123.45", False)])
def test_check_no_imaginary_threshold(tmp_path, line, expected):
    f = tmp_path / "freq.out"
    f.write_text("VIBRATIONAL FREQUENCIES\n-----\n"
                 f"   0:         0.00 cm**-1\n   6:      {line} cm**-1\n"
                 "   7:       50.00 cm**-1\nNORMAL MODES\n")
    assert orca_out.check_no_imaginary(f) is expected
    assert thermo.GV_INVERT_IFREQ == -20.0


@pytest.mark.parametrize("name,charge", [("Cp", None), ("010", None), ("mol_T", None)])
def test_resolve_charge_not_inferable_exits(name, charge):
    with pytest.raises(SystemExit):
        config.resolve_charge(name, charge)


def test_resolve_charge_valid_cases():
    assert config.resolve_charge("Cp", -2) == -2
    assert config.resolve_charge("SB", None) == -1


def test_parse_multiwfn_esp_log_2026():
    # Synthetic log in the Multiwfn 2026.6.2 format: min/max without parentheses,
    # variance with "(kcal/mol)^2" and MPI first in eV.
    log = """ Minimal value:   -130.00000 kcal/mol   Maximal value:     12.00000 kcal/mol
 Overall surface area:        1000.00000 Bohr^2  ( 280.02852 Angstrom^2)
 Overall average value:   -0.07968028 a.u. (    -50.00000 kcal/mol)
 Overall variance (sigma^2_tot):  0.00250000 a.u.^2 (  984.42000 (kcal/mol)^2)
 Balance of charges (nu):   0.01000000
 Internal charge separation (Pi):   0.03984014 a.u. (     25.00000 kcal/mol)
 Molecular polarity index (MPI):   2.16820000 eV (     50.00001 kcal/mol)
 Citation of molecular polarity index (MPI): Carbon, 171, 514 (2021)
"""
    r = collect_spectra._parse_multiwfn_esp_log(log)
    assert r["ok"]
    assert (r["ESP_min_kcal"], r["ESP_max_kcal"]) == (-130.00000, 12.00000)
    assert r["variance_kcal2"] == 984.42000
    assert r["nu"] == 0.01000000
    assert r["pi_kcal2"] == 25.00000
    assert r["MPI_kcal"] == 50.00001


# ── CREST launched by process group (Popen + _active_procs) ─────────

class _FakeCrestPopen:
    """Double of subprocess.Popen for stage_crest: launches nothing real, only
    simulates pid/wait() and records whether _terminate_group() ever asked it
    to kill the group."""

    def __init__(self, cmd, **kwargs):
        self.pid = 999999
        self.args = cmd
        self.returncode = 0
        self.wait_effect = None   # None | subprocess.TimeoutExpired | exception
        self.killed = False

    def wait(self, timeout=None):
        if isinstance(self.wait_effect, BaseException):
            raise self.wait_effect
        return self.returncode


def _patch_fake_crest_popen(monkeypatch, wait_effect=None, returncode=0):
    fake = {}

    def _popen(cmd, **kwargs):
        p = _FakeCrestPopen(cmd, **kwargs)
        p.wait_effect = wait_effect
        p.returncode = returncode
        fake["proc"] = p
        return p

    monkeypatch.setattr(subprocess, "Popen", _popen)
    return fake


def test_stage_crest_registers_and_unregisters_active_proc(tmp_path, monkeypatch):
    """Happy path: Popen (not subprocess.run), registered in _active_procs
    while running, and removed when done."""
    mol_xyz = tmp_path / "mol.xyz"
    mol_xyz.write_text("1\nmol\nH 0.0 0.0 0.0\n")
    mol_dir = tmp_path / "run"

    def _fake_popen(cmd, **kwargs):
        p = _FakeCrestPopen(cmd, **kwargs)
        # Simulates CREST writing the canonical ensemble before exiting
        # (crest_dir already exists: stage_crest creates it before launching Popen).
        (mol_dir / "01_crest" / "crest_conformers.xyz").write_text(
            "1\nCONF1\nH 0.0 0.0 0.0\n"
        )
        return p

    monkeypatch.setattr(subprocess, "Popen", _fake_popen)

    terminated = []
    monkeypatch.setattr(runtime, "_terminate_group", lambda p, grace=10.0: terminated.append(p))

    out = pipeline_stages.stage_crest(mol_xyz, mol_dir, charge=0, log=logging.getLogger("t"))
    assert out == mol_dir / "01_crest" / "crest_conformers.xyz"
    assert runtime._active_procs == []           # removed after finishing
    assert terminated == []                # happy path: nothing was ever killed


def test_stage_crest_timeout_kills_process_group(tmp_path, monkeypatch):
    mol_xyz = tmp_path / "mol.xyz"
    mol_xyz.write_text("1\nmol\nH 0.0 0.0 0.0\n")
    mol_dir = tmp_path / "run"

    fake = _patch_fake_crest_popen(
        monkeypatch, wait_effect=subprocess.TimeoutExpired(cmd="crest", timeout=1))

    terminated = []
    monkeypatch.setattr(runtime, "_terminate_group", lambda p, grace=10.0: terminated.append(p))

    out = pipeline_stages.stage_crest(mol_xyz, mol_dir, charge=0, log=logging.getLogger("t"))
    assert out is None
    assert terminated == [fake["proc"]]
    assert runtime._active_procs == []           # finally removed it from the list


def test_stage_crest_systemexit_kills_process_group_and_propagates(tmp_path, monkeypatch):
    """Ctrl-C (SystemExit, e.g. re-raised from _sigint_handler) during
    proc.wait(): the group is killed and the exception keeps propagating
    (not swallowed -- the main process must keep terminating)."""
    mol_xyz = tmp_path / "mol.xyz"
    mol_xyz.write_text("1\nmol\nH 0.0 0.0 0.0\n")
    mol_dir = tmp_path / "run"

    fake = _patch_fake_crest_popen(monkeypatch, wait_effect=SystemExit(130))

    terminated = []
    monkeypatch.setattr(runtime, "_terminate_group", lambda p, grace=10.0: terminated.append(p))

    with pytest.raises(SystemExit):
        pipeline_stages.stage_crest(mol_xyz, mol_dir, charge=0, log=logging.getLogger("t"))
    assert terminated == [fake["proc"]]
    assert runtime._active_procs == []


# ── CREST requires returncode 0; crest_best.xyz only with a flag ───────

def test_stage_crest_nonzero_returncode_archives_partial_output(tmp_path, monkeypatch):
    """CREST fails (returncode != 0) but leaves a partial
    crest_conformers.xyz: it is not accepted, and is archived instead of being left -- otherwise
    the 'already exists' check of a later run
    would reuse it forever without warning."""
    mol_xyz = tmp_path / "mol.xyz"
    mol_xyz.write_text("1\nmol\nH 0.0 0.0 0.0\n")
    mol_dir = tmp_path / "run"
    crest_dir = mol_dir / "01_crest"

    def _fake_popen(cmd, **kwargs):
        crest_dir.mkdir(parents=True, exist_ok=True)
        (crest_dir / "crest_conformers.xyz").write_text("1\nCONF1\nH 0.0 0.0 0.0\n")
        return _FakeCrestPopen(cmd, **kwargs)

    monkeypatch.setattr(subprocess, "Popen", _fake_popen)
    monkeypatch.setattr(runtime, "_terminate_group", lambda p, grace=10.0: None)

    # The fake Popen always returns returncode=0 by default; we force 1.
    monkeypatch.setattr(_FakeCrestPopen, "wait", lambda self, timeout=None: 1)

    out = pipeline_stages.stage_crest(mol_xyz, mol_dir, charge=0, log=logging.getLogger("t"))
    assert out is None
    assert not (crest_dir / "crest_conformers.xyz").exists()
    archived = list((crest_dir / "_archive").glob("*/crest_conformers.xyz"))
    assert len(archived) == 1


def test_stage_crest_best_not_accepted_by_default(tmp_path, monkeypatch):
    """returncode=0 but only crest_best.xyz (1 structure): without
    --allow-crest-best it is an error, not a silent fallback ensemble."""
    mol_xyz = tmp_path / "mol.xyz"
    mol_xyz.write_text("1\nmol\nH 0.0 0.0 0.0\n")
    mol_dir = tmp_path / "run"
    crest_dir = mol_dir / "01_crest"

    def _fake_popen(cmd, **kwargs):
        crest_dir.mkdir(parents=True, exist_ok=True)
        (crest_dir / "crest_best.xyz").write_text("1\nCONF1\nH 0.0 0.0 0.0\n")
        return _FakeCrestPopen(cmd, **kwargs)

    monkeypatch.setattr(subprocess, "Popen", _fake_popen)
    monkeypatch.setattr(config, "ALLOW_CREST_BEST", False)

    out = pipeline_stages.stage_crest(mol_xyz, mol_dir, charge=0, log=logging.getLogger("t"))
    assert out is None
    assert not (crest_dir / "crest_conformers.xyz").exists()


def test_stage_crest_allow_best_returns_best_without_poisoning_canonical_name(
    tmp_path, monkeypatch
):
    """With --allow-crest-best, crest_best.xyz is used for this run, but
    it is NEVER copied to crest_conformers.xyz -- a later normal run
    (without the flag) must still run CREST in full."""
    mol_xyz = tmp_path / "mol.xyz"
    mol_xyz.write_text("1\nmol\nH 0.0 0.0 0.0\n")
    mol_dir = tmp_path / "run"
    crest_dir = mol_dir / "01_crest"

    def _fake_popen(cmd, **kwargs):
        crest_dir.mkdir(parents=True, exist_ok=True)
        (crest_dir / "crest_best.xyz").write_text("1\nCONF1\nH 0.0 0.0 0.0\n")
        return _FakeCrestPopen(cmd, **kwargs)

    monkeypatch.setattr(subprocess, "Popen", _fake_popen)
    monkeypatch.setattr(config, "ALLOW_CREST_BEST", True)

    out = pipeline_stages.stage_crest(mol_xyz, mol_dir, charge=0, log=logging.getLogger("t"))
    assert out == crest_dir / "crest_best.xyz"
    assert not (crest_dir / "crest_conformers.xyz").exists()


# ── --start opt must not overwrite 01_crest/crest_conformers.xyz ────────

@pytest.mark.skipif(sys.platform == "win32",
                    reason="run is not supported on native Windows (use WSL)")
def test_start_opt_uses_own_file_and_never_touches_real_crest_ensemble(
    tmp_path, monkeypatch
):
    """With --start opt, the single 'conformer' (the --mol molecule) must
    be written to 01_crest/start_opt_single.xyz, NEVER to
    crest_conformers.xyz -- which is the canonical CREST name and the one
    stage_crest treats as 'already exists, skip' in a later normal
    run. A preexisting real CREST ensemble must survive
    byte-identical."""
    mol_xyz = tmp_path / "mol_R.xyz"
    mol_xyz.write_text("1\nmol\nH 0.0 0.0 0.0\n")

    orca_fake = tmp_path / "orca"
    orca_fake.write_text("")
    monkeypatch.setattr(config, "ORCA_BIN", orca_fake)
    monkeypatch.setattr(runtime, "check_required_bins", lambda log: None)

    mol_dir = tmp_path / "runs" / "mol_R"
    crest_dir = mol_dir / "01_crest"
    crest_real = crest_dir / "crest_conformers.xyz"
    crest_dir.mkdir(parents=True)
    crest_real.write_bytes(b"REAL CREST ENSEMBLE -- hours of computing\n")
    original_bytes = crest_real.read_bytes()

    captured = {}

    class _Sentinel(Exception):
        """Cuts _run_one right after building conformers_xyz, before
        touching CENSO/OPT/etc."""

    def _spy(args, conformers_xyz, mol_dir_, charge, natoms_ref_xyz,
             mol_name, log, censo_temperatures, start_idx):
        captured["conformers_xyz"] = conformers_xyz
        raise _Sentinel

    monkeypatch.setattr(pipeline_cli, "_run_downstream_from_crest", _spy)

    with pytest.raises(_Sentinel):
        m.main(["run", "--mol", str(mol_xyz), "--charge", "0", "--start", "opt"])

    assert captured["conformers_xyz"] == crest_dir / "start_opt_single.xyz"
    assert captured["conformers_xyz"].exists()
    # the preexisting real CREST ensemble was not touched
    assert crest_real.read_bytes() == original_bytes


# ── --start freq must not overwrite real OPT results in 02_opt ───────

def _start_freq_setup(tmp_path, monkeypatch):
    mol_xyz = tmp_path / "mol_F.xyz"
    mol_xyz.write_text("1\nuser geometry\nH 0.0 0.0 0.5\n")
    orca_fake = tmp_path / "orca"
    orca_fake.write_text("")
    monkeypatch.setattr(config, "ORCA_BIN", orca_fake)
    monkeypatch.setattr(runtime, "check_required_bins", lambda log: None)
    called = []
    monkeypatch.setattr(pipeline_cli, "_run_downstream_from_crest",
                        lambda *a, **k: called.append(a))
    return mol_xyz, tmp_path / "runs" / "mol_F" / "02_opt", called


@pytest.mark.skipif(sys.platform == "win32",
                    reason="run is not supported on native Windows (use WSL)")
@pytest.mark.parametrize("real_conf", ["conf_1", "conf_5"])
def test_start_freq_refuses_to_overwrite_real_opt(tmp_path, monkeypatch, capsys,
                                                 real_conf):
    mol_xyz, opt_root, called = _start_freq_setup(tmp_path, monkeypatch)
    real = opt_root / real_conf
    real.mkdir(parents=True)
    (real / "opt.out").write_text("REAL OPT\n")
    (real / "opt_opt.xyz").write_text("1\nreal opt\nH 0.0 0.0 0.7\n")
    before = {p: p.read_bytes() for p in real.iterdir()}

    rc = m.main(["run", "--mol", str(mol_xyz), "--charge", "0", "--start", "freq"])

    assert rc == 1
    assert "--start freq would overwrite real OPT results" in capsys.readouterr().err
    assert not called
    assert {p: p.read_bytes() for p in real.iterdir()} == before
    if real_conf != "conf_1":
        assert not (opt_root / "conf_1").exists()


@pytest.mark.skipif(sys.platform == "win32",
                    reason="run is not supported on native Windows (use WSL)")
def test_start_freq_places_geometry_in_fresh_or_own_conf_1(tmp_path, monkeypatch):
    mol_xyz, opt_root, called = _start_freq_setup(tmp_path, monkeypatch)
    m.main(["run", "--mol", str(mol_xyz), "--charge", "0", "--start", "freq"])
    assert (opt_root / "conf_1" / "opt_opt.xyz").read_bytes() == mol_xyz.read_bytes()
    assert len(called) == 1
    # a previous --start freq placement (no opt.inp/opt.out) may be replaced
    mol_xyz.write_text("1\nuser geometry v2\nH 0.0 0.0 0.6\n")
    m.main(["run", "--mol", str(mol_xyz), "--charge", "0", "--start", "freq"])
    assert (opt_root / "conf_1" / "opt_opt.xyz").read_bytes() == mol_xyz.read_bytes()
    assert len(called) == 2


# ── Conformer selection does not silently fall back to the heuristic

class _OptSentinel(Exception):
    """Cuts _run_downstream_from_crest right before stage_opt, once
    selection_mode/nconf/boltz_conf_ids has already been decided."""


def _downstream_args(boltzmann_threshold=5.0, multitemp=False, start="crest",
                     temperature=298.15):
    return argparse.Namespace(
        start=start, multitemp=multitemp,
        boltzmann_threshold=boltzmann_threshold, temperature=temperature,
    )


def _stub_stage_opt(monkeypatch):
    captured = {}

    def _opt(conformers_xyz, mol_dir, charge, nconf, log, conf_ids=None,
             expected_natoms=None):
        captured["nconf"] = nconf
        captured["conf_ids"] = conf_ids
        raise _OptSentinel

    monkeypatch.setattr(pipeline_select, "stage_opt", _opt)
    return captured


def _read_selection_json(mol_dir):
    return json.loads((mol_dir / "02_opt" / "selection.json").read_text())


def test_censo_filtered_unreadable_screening_is_fatal_by_default(
    tmp_path, monkeypatch
):
    """CENSO DID filter the ensemble (stage_censo_prescreen returned a path
    different from CREST's), but there is no readable 1_SCREENING.out:
    without --allow-nconf-fallback it must abort, not silently fall back to
    select_nconf_auto."""
    crest_xyz = tmp_path / "crest_conformers.xyz"
    crest_xyz.write_text("1\nCONF1\nH 0.0 0.0 0.0\n")
    filtered_xyz = tmp_path / "censo_ensemble_sorted.xyz"
    filtered_xyz.write_text("1\nCONF1\nH 0.0 0.0 0.0\n")

    monkeypatch.setattr(pipeline_censo, "stage_censo_prescreen", lambda *a, **k: filtered_xyz)
    monkeypatch.setattr(pipeline_select, "_find_screening_out", lambda *a, **k: None)
    monkeypatch.setattr(config, "ALLOW_NCONF_FALLBACK", False)
    _stub_stage_opt(monkeypatch)

    mol_dir = tmp_path / "run"
    with pytest.raises(SystemExit):
        pipeline_cli._run_downstream_from_crest(
            _downstream_args(), crest_xyz, mol_dir, 0, crest_xyz, "mol", LOG,
            [298.15], 0,
        )


def test_censo_filtered_unreadable_screening_allow_fallback_warns(
    tmp_path, monkeypatch, caplog
):
    """Same case, but with --allow-nconf-fallback: warns loudly and falls back to
    select_nconf_auto, recording selection_mode='heuristic_fallback'."""
    crest_xyz = tmp_path / "crest_conformers.xyz"
    crest_xyz.write_text("1\nCONF1\nH 0.0 0.0 0.0\n")
    filtered_xyz = tmp_path / "censo_ensemble_sorted.xyz"
    filtered_xyz.write_text("1\nCONF1\nH 0.0 0.0 0.0\n")

    monkeypatch.setattr(pipeline_censo, "stage_censo_prescreen", lambda *a, **k: filtered_xyz)
    monkeypatch.setattr(pipeline_select, "_find_screening_out", lambda *a, **k: None)
    monkeypatch.setattr(config, "ALLOW_NCONF_FALLBACK", True)
    monkeypatch.setattr(pipeline_select, "select_nconf_auto", lambda *a, **k: 1)
    _stub_stage_opt(monkeypatch)

    mol_dir = tmp_path / "run"
    with caplog.at_level(logging.WARNING):
        with pytest.raises(_OptSentinel):
            pipeline_cli._run_downstream_from_crest(
                _downstream_args(), crest_xyz, mol_dir, 0, crest_xyz, "mol",
                LOG, [298.15], 0,
            )
    assert any("allow-nconf-fallback" in r.message for r in caplog.records)
    assert _read_selection_json(mol_dir)["selection_mode"] == "heuristic_fallback"


def test_censo_not_filtered_uses_heuristic_without_error(tmp_path, monkeypatch):
    """CENSO did NOT filter anything (fail-open already decided above, e.g.
    --allow-no-censo): conformers_xyz comes out IDENTICAL to the input CREST
    ensemble. select_nconf_auto is the expected path, with no error
    (only a warning that --boltzmann-threshold was not applied)."""
    crest_xyz = tmp_path / "crest_conformers.xyz"
    crest_xyz.write_text("1\nCONF1\nH 0.0 0.0 0.0\n")

    monkeypatch.setattr(pipeline_censo, "stage_censo_prescreen", lambda cx, *a, **k: cx)
    monkeypatch.setattr(pipeline_select, "_find_screening_out", lambda *a, **k: None)
    monkeypatch.setattr(config, "ALLOW_NCONF_FALLBACK", False)
    monkeypatch.setattr(pipeline_select, "select_nconf_auto", lambda *a, **k: 1)
    _stub_stage_opt(monkeypatch)

    mol_dir = tmp_path / "run"
    with pytest.raises(_OptSentinel):
        pipeline_cli._run_downstream_from_crest(
            _downstream_args(), crest_xyz, mol_dir, 0, crest_xyz, "mol", LOG,
            [298.15], 0,
        )
    assert _read_selection_json(mol_dir)["selection_mode"] == "heuristic_no_censo"


def test_boltzmann_success_records_selection_mode(tmp_path, monkeypatch):
    crest_xyz = tmp_path / "crest_conformers.xyz"
    crest_xyz.write_text("1\nCONF1\nH 0.0 0.0 0.0\n")
    filtered_xyz = tmp_path / "censo_ensemble_sorted.xyz"
    filtered_xyz.write_text("1\nCONF1\nH 0.0 0.0 0.0\n")
    screening_out = tmp_path / "1_SCREENING.out"
    screening_out.write_text("fake")

    monkeypatch.setattr(pipeline_censo, "stage_censo_prescreen", lambda *a, **k: filtered_xyz)
    monkeypatch.setattr(pipeline_select, "_find_screening_out", lambda *a, **k: screening_out)
    monkeypatch.setattr(
        pipeline_select, "select_nconf_boltzmann",
        lambda *a, **k: (2, ["CONF7", "CONF3"]),
    )
    captured = _stub_stage_opt(monkeypatch)

    mol_dir = tmp_path / "run"
    with pytest.raises(_OptSentinel):
        pipeline_cli._run_downstream_from_crest(
            _downstream_args(), crest_xyz, mol_dir, 0, crest_xyz, "mol", LOG,
            [298.15], 0,
        )
    assert captured["nconf"] == 2
    assert captured["conf_ids"] == ["CONF7", "CONF3"]
    sel = _read_selection_json(mol_dir)
    assert sel["selection_mode"] == "boltzmann"
    assert sel["conf_ids"] == ["CONF7", "CONF3"]


def test_r030_multitemp_boltzmann_reads_weights_of_opt_temperature(
    tmp_path, monkeypatch
):
    """With --multitemp, CENSO writes its .out under
    01b_censo_prescreen/T{T:.2f}K/. The OPT selection must read the weights
    of the temperature whose ensemble goes to OPT, not a stale .out left in
    the base directory by an earlier run."""
    crest_xyz = tmp_path / "crest_conformers.xyz"
    crest_xyz.write_text("1\nCONF1\nH 0.0 0.0 0.0\n")
    mol_dir = tmp_path / "run"
    base = mol_dir / "01b_censo_prescreen"
    t_dir = base / "T298.15K"
    t_dir.mkdir(parents=True)
    _censo_out(base / "1_SCREENING.out", [("CONF9", -2.0, 100)])
    _censo_out(t_dir / "1_SCREENING.out", [("CONF7", -2.0, 60), ("CONF3", -1.9, 40)])
    filtered_xyz = t_dir / "censo_ensemble_sorted.xyz"
    filtered_xyz.write_text("1\nCONF7\nH 0.0 0.0 0.0\n")

    monkeypatch.setattr(pipeline_censo, "stage_censo_multitemp",
                        lambda **k: {274.15: crest_xyz, 298.15: filtered_xyz})
    seen = {}

    def _spy(conformers_xyz, screening_out, log, threshold=5.0):
        seen["out"] = screening_out
        return 2, ["CONF7", "CONF3"]

    monkeypatch.setattr(pipeline_select, "select_nconf_boltzmann", _spy)
    _stub_stage_opt(monkeypatch)

    with pytest.raises(_OptSentinel):
        pipeline_cli._run_downstream_from_crest(
            _downstream_args(multitemp=True), crest_xyz, mol_dir, 0, crest_xyz,
            "mol", LOG, [274.15, 298.15], 0,
        )
    assert seen["out"] == t_dir / "1_SCREENING.out"
    assert _read_selection_json(mol_dir)["selection_mode"] == "boltzmann"


def test_r030_boltzmann_not_applied_warns(tmp_path, monkeypatch, caplog):
    """If --boltzmann-threshold cannot be applied because CENSO did not
    filter the ensemble, the fallback to select_nconf_auto is a warning,
    not a debug message."""
    crest_xyz = tmp_path / "crest_conformers.xyz"
    crest_xyz.write_text("1\nCONF1\nH 0.0 0.0 0.0\n")
    monkeypatch.setattr(pipeline_censo, "stage_censo_prescreen", lambda cx, *a, **k: cx)
    monkeypatch.setattr(pipeline_select, "select_nconf_auto", lambda *a, **k: 1)
    _stub_stage_opt(monkeypatch)

    mol_dir = tmp_path / "run"
    with caplog.at_level(logging.WARNING):
        with pytest.raises(_OptSentinel):
            pipeline_cli._run_downstream_from_crest(
                _downstream_args(), crest_xyz, mol_dir, 0, crest_xyz, "mol",
                LOG, [298.15], 0,
            )
    assert any(r.levelno == logging.WARNING and "select_nconf_auto" in r.getMessage()
               for r in caplog.records)


def test_parse_boltzmann_weights_narrowed_exceptions(tmp_path):
    """Missing file or with a non-numeric weight value: empty dict
    (nothing propagates) -- missing or malformed is the normal case that
    select_nconf_boltzmann expects to be able to distinguish from a successful parse."""
    assert pipeline_select.parse_boltzmann_weights(tmp_path / "nope.out") == {}
    bad = tmp_path / "bad.out"
    # "1.2.3" does match the regex group ([\d.]+) but float() rejects it
    # with ValueError -- exactly the case the narrowed exception must
    # keep swallowing without breaking the caller.
    bad.write_text("CONF1  -1.0  0.000000  0.01  -1.000000  0.00  1.2.3\n")
    assert pipeline_select.parse_boltzmann_weights(bad) == {}


# ── --inprc censo2rc_screen by default, not ~/.censo2rc ─────────────

def test_censo2rc_screen_matches_snapshot_except_paths():
    """censo2rc_screen (versioned, bundled with the maaqc package) must have EXACTLY
    the same sections/values as the reference ~/.censo2rc snapshot, except [paths] (local
    paths, not part of the chemical specification)."""
    screen = configparser.ConfigParser(interpolation=None)
    screen.read(config.CENSO_SCREEN_RC, encoding="utf-8")
    snapshot = configparser.ConfigParser(interpolation=None)
    snapshot.read(ROOT / "tests" / "fixtures" / "censo2rc_snapshot_2026-12-07", encoding="utf-8")

    screen_sections   = set(screen.sections())   - {"paths"}
    snapshot_sections = set(snapshot.sections()) - {"paths"}
    assert screen_sections == snapshot_sections
    for sect in screen_sections:
        assert dict(screen[sect]) == dict(snapshot[sect]), sect


def test_apply_censo_args_default_is_not_dotfile(monkeypatch):
    """Without --censo-rc or --censo-refine, the default is censo2rc_screen
    (bundled with the maaqc package) -- NOT ~/.censo2rc."""
    pipeline_censo._apply_censo_args(argparse.Namespace(censo_refine=False, censo_rc=None))
    assert config.CENSO_RC == config.CENSO_SCREEN_RC
    assert config.CENSO_RC != Path.home() / ".censo2rc"
    assert config.CENSO_RC.is_file()


def test_materialize_censo_rc_fills_empty_paths_preserves_rest(
    tmp_path, monkeypatch, caplog
):
    rc = tmp_path / "my.rc"
    rc.write_text(
        "[paths]\norca =\nxtb = /custom/xtb\n\n[screening]\nfunc = r2scan-3c\n"
    )
    monkeypatch.setattr(config, "ORCA_BIN", Path("/fake/orca-wrapper"))
    monkeypatch.delenv("MAAQC_XTB_BIN", raising=False)

    work_dir = tmp_path / "job"
    cmd = ["censo", "--inprc", str(rc)]
    with caplog.at_level(logging.INFO):
        pipeline_censo._materialize_censo_rc(cmd, work_dir, LOG)

    assert cmd[-1] != str(rc)              # was replaced by the copy
    materialized = Path(cmd[-1])
    assert materialized.parent == work_dir
    cfg = configparser.ConfigParser(interpolation=None)
    cfg.read(materialized, encoding="utf-8")
    assert cfg["paths"]["orca"] == str(Path("/fake/orca-wrapper"))   # empty -> filled
    assert cfg["paths"]["xtb"] == "/custom/xtb"        # NOT empty -> intact
    assert cfg["screening"]["func"] == "r2scan-3c"     # the rest is kept
    assert any("sha1" in r.message for r in caplog.records)  # provenance logged


def test_materialize_censo_rc_xtb_from_which_without_env(tmp_path, monkeypatch):
    rc = tmp_path / "my.rc"
    rc.write_text("[paths]\norca =\nxtb =\n")
    monkeypatch.setattr(config, "ORCA_BIN", Path("/fake/orca"))
    monkeypatch.delenv("MAAQC_XTB_BIN", raising=False)
    monkeypatch.setattr(shutil, "which",
                        lambda name: "/usr/bin/xtb" if name == "xtb" else None)

    cmd = ["censo", "--inprc", str(rc)]
    pipeline_censo._materialize_censo_rc(cmd, tmp_path / "job", LOG)
    cfg = configparser.ConfigParser(interpolation=None)
    cfg.read(cmd[-1])
    assert cfg["paths"]["xtb"] == "/usr/bin/xtb"


def test_materialize_censo_rc_noop_without_inprc(tmp_path):
    cmd = ["censo", "--prescreening"]
    pipeline_censo._materialize_censo_rc(cmd, tmp_path, LOG)
    assert cmd == ["censo", "--prescreening"]


def test_materialize_censo_rc_missing_file_leaves_cmd_unchanged(tmp_path, caplog):
    missing = tmp_path / "nope.rc"
    cmd = ["censo", "--inprc", str(missing)]
    with caplog.at_level(logging.WARNING):
        pipeline_censo._materialize_censo_rc(cmd, tmp_path / "job", LOG)
    assert cmd[-1] == str(missing)


def test_stage_censo_prescreen_materializes_rc_into_censo_dir(tmp_path, monkeypatch):
    """The real stage (not just censo_cli_parts()) must pass --inprc with the
    materialized COPY inside censo_dir, not the original path bundled
    with the package, and [paths] orca must end up pointing to the resolved ORCA
    (_resolve_orca_bin(), lazily)."""
    crest = tmp_path / "crest_conformers.xyz"
    _censo_xyz(crest, ["CONF1"], 0.0)
    captured = {}

    def run(cmd, censo_dir, *a, **k):
        captured["cmd"] = cmd
        captured["censo_dir"] = censo_dir
        _censo_out(censo_dir / "1_SCREENING.out", [("CONF1", -2.0, 100)])
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(runtime, "_acquire_cpu_pool", lambda *a, **k: [0, 1])
    monkeypatch.setattr(runtime, "_cpu_lock_release", lambda: None)
    monkeypatch.setattr(pipeline_censo, "_run_censo_locked", run)
    monkeypatch.setattr(config, "ALLOW_NO_CENSO", False)
    monkeypatch.setattr(config, "CENSO_REFINE", False)
    monkeypatch.setattr(config, "CENSO_RC", config.CENSO_SCREEN_RC)

    out = pipeline_censo.stage_censo_prescreen(crest, tmp_path / "run", 0, LOG)
    assert "CONF1" in out.read_text()

    cmd = captured["cmd"]
    materialized = Path(cmd[cmd.index("--inprc") + 1])
    assert materialized.parent == captured["censo_dir"]
    cfg = configparser.ConfigParser(interpolation=None)
    cfg.read(materialized, encoding="utf-8")
    assert cfg["paths"]["orca"] == str(config._resolve_orca_bin())


# ── External binaries resolved lazily, no conda lookup ───

def test_resolve_orca_bin_prefers_global_override(monkeypatch):
    monkeypatch.setattr(config, "ORCA_BIN", Path("/override/orca"))
    assert config._resolve_orca_bin() == Path("/override/orca")


def test_resolve_orca_bin_env_var_before_legacy_alias(monkeypatch):
    monkeypatch.setattr(config, "ORCA_BIN", None)
    monkeypatch.setenv("MAAQC_ORCA", "/new/orca")
    monkeypatch.setenv("PIPELINE_ORCA_BIN", "/legacy/orca")
    assert config._resolve_orca_bin() == Path("/new/orca")


def test_resolve_orca_bin_legacy_alias_still_works(monkeypatch):
    monkeypatch.setattr(config, "ORCA_BIN", None)
    monkeypatch.delenv("MAAQC_ORCA", raising=False)
    monkeypatch.setenv("PIPELINE_ORCA_BIN", "/legacy/orca")
    assert config._resolve_orca_bin() == Path("/legacy/orca")


def test_resolve_orca_bin_falls_back_to_which(monkeypatch):
    monkeypatch.setattr(config, "ORCA_BIN", None)
    monkeypatch.delenv("MAAQC_ORCA", raising=False)
    monkeypatch.delenv("PIPELINE_ORCA_BIN", raising=False)
    monkeypatch.setattr(shutil, "which", lambda name: f"/path/bin/{name}")
    assert config._resolve_orca_bin() == Path("/path/bin/orca")


def test_resolve_crest_bin_env_var(monkeypatch):
    monkeypatch.setattr(config, "CREST_BIN", None)
    monkeypatch.setenv("MAAQC_CREST", "/opt/crest")
    assert config._resolve_crest_bin() == Path("/opt/crest")


def test_resolve_censo_bin_env_var(monkeypatch):
    monkeypatch.setattr(config, "CENSO_BIN", None)
    monkeypatch.setenv("MAAQC_CENSO", "/opt/censo")
    assert config._resolve_censo_bin() == Path("/opt/censo")


def test_resolve_bins_never_call_conda(monkeypatch):
    """No more `conda env list` subprocess fallback."""
    monkeypatch.setattr(config, "CREST_BIN", None)
    monkeypatch.setattr(config, "CENSO_BIN", None)
    monkeypatch.delenv("MAAQC_CREST", raising=False)
    monkeypatch.delenv("MAAQC_CENSO", raising=False)
    monkeypatch.setattr(shutil, "which", lambda name: None)

    def _no_subprocess(*a, **k):
        raise AssertionError("must not call subprocess to resolve a binary")

    monkeypatch.setattr(subprocess, "run", _no_subprocess)
    assert config._resolve_crest_bin() == Path("crest")
    assert config._resolve_censo_bin() == Path("censo")


def test_resolve_orca_2mkl_bin_env_var(monkeypatch):
    monkeypatch.setattr(collect_core, "ORCA_2MKL_BIN", None)
    monkeypatch.setenv("MAAQC_ORCA_2MKL", "/opt/orca_2mkl")
    assert collect_core._resolve_orca_2mkl_bin() == "/opt/orca_2mkl"


def test_resolve_orca_2mkl_bin_falls_back_to_orca_sibling(monkeypatch, tmp_path):
    monkeypatch.setattr(collect_core, "ORCA_2MKL_BIN", None)
    monkeypatch.delenv("MAAQC_ORCA_2MKL", raising=False)
    orca = tmp_path / "orca"
    orca.write_text("fake")
    (tmp_path / "orca_2mkl").write_text("fake")
    monkeypatch.setattr(config, "ORCA_BIN", orca)
    assert collect_core._resolve_orca_2mkl_bin() == str(tmp_path / "orca_2mkl")


def test_resolve_multiwfn_bin_env_var(monkeypatch):
    monkeypatch.setattr(collect_core, "MULTIWFN_BIN", None)
    monkeypatch.setenv("MAAQC_MULTIWFN", "/opt/Multiwfn")
    assert collect_core._resolve_multiwfn_bin() == "/opt/Multiwfn"


def test_resolve_orca_plot_bin_env_var(monkeypatch):
    monkeypatch.setenv("MAAQC_ORCA_PLOT", "/opt/orca_plot")
    assert cubes._resolve_orca_plot_bin() == "/opt/orca_plot"


def test_resolve_gv_python_env_var_before_sys_executable(monkeypatch):
    monkeypatch.setattr(thermo, "_GV_PYTHON_CACHE", None)
    monkeypatch.setenv("MAAQC_GV_PYTHON", "/opt/gv/bin/python")
    assert thermo._resolve_gv_python(force=True) == "/opt/gv/bin/python"


def test_resolve_gv_python_defaults_to_sys_executable(monkeypatch):
    monkeypatch.setattr(thermo, "_GV_PYTHON_CACHE", None)
    monkeypatch.delenv("MAAQC_GV_PYTHON", raising=False)
    assert thermo._resolve_gv_python(force=True) == sys.executable


def test_project_root_defaults_to_paper_root_not_home():
    """collect's --project-root default is the same
    auto-detected PAPER_ROOT as `run` (honours PIPELINE_ROOT), not a
    hard-coded folder."""
    assert collect_core._resolve_project_root() == config._resolve_paper_root()


# ── collect --adc2 --export xlsx keeps the ADC2 sheet ──────────────────

@pytest.mark.parametrize("mode_args", [["--state", "A"], ["--compare-states"]])
def test_collect_adc2_xlsx_keeps_adc2_sheet(tmp_path, monkeypatch, mode_args):
    """rc_export_results writes <mol>_results.xlsx in mode 'w'; it must run
    before export_adc2_mol appends the 'ADC2' sheet, not after."""
    openpyxl = pytest.importorskip("openpyxl")
    from maaqc.collect import cli as collect_cli
    (tmp_path / "MOL" / "runs" / "A").mkdir(parents=True)
    monkeypatch.setattr(config, "RC_WORK_ROOT", config.RC_WORK_ROOT)
    pd = core.pd
    df_conf = pd.DataFrame({"conformer": ["conf_1"], "dE_kcal": [0.0],
                            "boltz_298K": [1.0]})
    df_tddft = pd.DataFrame({"conformer": ["conf_1"], "root": [1],
                             "lambda_nm": [300.0]})
    df_adc2 = pd.DataFrame({"conformer": ["conf_1"], "root": [1],
                            "lambda_nm": [290.0]})
    noop = lambda *a, **k: None
    monkeypatch.setattr(collect_core, "collect_results", lambda mol: (df_conf, df_tddft))
    monkeypatch.setattr(collect_core, "compare_protonation_states",
                        lambda ref_mol=None: (pd.DataFrame(), {"A": df_conf}, {"A": df_tddft}))
    monkeypatch.setattr(collect_spectra, "collect_adc2_results", lambda mol: df_adc2)
    monkeypatch.setattr(collect_spectra, "compare_adc2_tddft", lambda mols=None: pd.DataFrame())
    for mod, name in [(collect_core, "print_summary"), (collect_core, "print_comparison"),
                      (collect_spectra, "print_adc2_summary"),
                      (collect_spectra, "print_adc2_tddft_comparison"),
                      (collect_spectra, "export_adc2_comparison")]:
        monkeypatch.setattr(mod, name, noop)

    collect_cli._main_collect(["--mol", "MOL", "--project-root", str(tmp_path),
                               *mode_args, "--adc2", "--export", "xlsx"])

    sheets = openpyxl.load_workbook(tmp_path / "MOL" / "runs" / "A" / "A_results.xlsx").sheetnames
    assert "ADC2" in sheets and "Conformers" in sheets and "TDDFT" in sheets


# ── Nothing runs at import time ───────────────

def test_import_is_side_effect_free_in_fresh_subprocess():
    """A plain `import maaqc` (pytest collection, a notebook, an external
    script that only wants to read a .out) must not install a SIGINT/
    SIGTERM handler -- that would clobber the importing process's own
    Ctrl-C handling -- and must not spawn any subprocess (the old
    `conda env list --json` lookup used to do exactly that)."""
    script = (
        "import signal, sys\n"
        "before_int = signal.getsignal(signal.SIGINT)\n"
        "before_term = signal.getsignal(signal.SIGTERM)\n"
        "spawned = []\n"
        "def _hook(event, args):\n"
        "    if event in ('subprocess.Popen', 'os.posix_spawn', 'os.system'):\n"
        "        spawned.append(event)\n"
        "sys.addaudithook(_hook)\n"
        "import maaqc.cli\n"
        "assert signal.getsignal(signal.SIGINT) == before_int, 'SIGINT handler changed on import'\n"
        "assert signal.getsignal(signal.SIGTERM) == before_term, 'SIGTERM handler changed on import'\n"
        "assert not spawned, f'import spawned a subprocess: {spawned}'\n"
        "print('OK')\n"
    )
    proc = subprocess.run(
        [sys.executable, "-c", script],
        cwd=str(ROOT),  # root maaqc.py shim hands the import over to the real package
        capture_output=True, text=True, timeout=30,
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert proc.stdout.strip() == "OK"


# ── Root maaqc.py shim hands `import maaqc` over to the real package ──

def test_root_shim_hands_import_over_to_real_package():
    """With the repo root (containing the maaqc.py shim) as sys.path[0] and
    nothing installed, `import maaqc` must resolve to the real package
    (has __path__, points at src/maaqc), and `import maaqc.cli`
    writing a global must be visible to a `pka.calib` function reading
    that same global (proves it's the one real module, not a stale
    reference kept by the shim)."""
    script = (
        "import maaqc\n"
        "assert hasattr(maaqc, '__path__'), 'import maaqc did not give a package'\n"
        "import maaqc.cli as m\n"
        "from maaqc.pka import calib as pka_calib\n"
        "pka_calib._CALIBRATION_SOURCE_LOGGED = True\n"
        "assert pka_calib._log_calibration_source_once.__globals__['_CALIBRATION_SOURCE_LOGGED'] is True\n"
        "print('OK')\n"
    )
    proc = subprocess.run(
        [sys.executable, "-c", script],
        cwd=str(ROOT),  # root maaqc.py shim is only reachable via this cwd
        capture_output=True, text=True, timeout=30,
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert proc.stdout.strip() == "OK"


# ── Explicit UTF-8 everywhere ──────────────────────────────

def test_main_reconfigures_stdout_stderr_to_utf8(capsys):
    """main() forces stdout/stderr to UTF-8 (errors="replace") regardless
    of the platform's default console encoding, e.g. cp1252 on Windows,
    since the pipeline prints λmax, Δ, ° etc."""
    m.main(["pka", "--help"])
    assert sys.stdout.encoding == "utf-8"
    assert sys.stderr.encoding == "utf-8"


def test_main_reconfigure_is_best_effort_without_reconfigure_method(monkeypatch):
    """A stream without .reconfigure() (e.g. a plain io.StringIO, or some
    other test double) must not make main() crash."""
    fake_out, fake_err = io.StringIO(), io.StringIO()
    monkeypatch.setattr(sys, "stdout", fake_out)
    monkeypatch.setattr(sys, "stderr", fake_err)
    m.main(["pka", "--help"])   # must not raise even if fake_out/err have no reconfigure()


def test_get_template_override_reads_as_utf8(tmp_path, monkeypatch):
    """An overridden .tmpl file (templates/<step>.inp.tmpl)
    is read with an explicit encoding="utf-8", not the platform's default
    locale encoding -- so a template with a non-ASCII character (e.g. λ
    in a comment) round-trips correctly regardless of the OS/locale."""
    tmpl_dir = tmp_path / "templates"
    tmpl_dir.mkdir()
    (tmpl_dir / "crest.inp.tmpl").write_text("# λ override\n", encoding="utf-8")
    monkeypatch.setattr(config, "TMPL_DIRS", [tmpl_dir])
    monkeypatch.setattr(pipeline_orca, "_TEMPLATE_OVERRIDES_SEEN", set())
    text = pipeline_orca.get_template("crest")
    assert text == "# λ override\n"


def test_analysis_modules_do_not_import_runtime_or_pipeline():
    """Direct imports only: jobio itself imports runtime (provenance)."""
    pkg = ROOT / "src" / "maaqc"
    for path in [pkg / "cubes.py", pkg / "calibrate.py", *sorted((pkg / "pka").glob("*.py"))]:
        names = set()
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Import):
                names |= {a.name for a in node.names}
            elif isinstance(node, ast.ImportFrom):
                names |= {f"{node.module}.{a.name}" for a in node.names}
        bad = [n for n in names if n.startswith(("maaqc.runtime", "maaqc.pipeline"))]
        assert not bad, f"{path.name}: {bad}"


# ── Legacy 03_numfreq fallback and calibration freq_source ───────

_IMAG_FREQ_BLOCK = ("VIBRATIONAL FREQUENCIES\n-----\n"
                    "   0:         0.00 cm**-1\n"
                    "   6:      -123.45 cm**-1 ***imaginary mode***\n"
                    "   7:       250.00 cm**-1\nNORMAL MODES\n")


def _mk_freq(mol_dir: Path, stage: str, conf_id: str, text: str = _IMAG_FREQ_BLOCK) -> Path:
    f = mol_dir / stage / conf_id / "freq.out"
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(text)
    return f


def test_freq_out_file_falls_back_to_legacy_numfreq(tmp_path, monkeypatch):
    monkeypatch.setattr(core, "FREQ_SUBDIRS_READ", set())
    mol = tmp_path / "X"
    # neither exists: analytic path, no warning (callers fail as before)
    assert core.freq_out_file(mol, "conf_1") == mol / core.SUBDIR_FREQ / "conf_1" / "freq.out"
    assert core.FREQ_SUBDIRS_READ == set()
    legacy = _mk_freq(mol, "03_numfreq", "conf_1")
    with pytest.warns(UserWarning, match="03_numfreq"):
        assert core.freq_out_file(mol, "conf_1") == legacy
    assert core.FREQ_SUBDIRS_READ == {"03_numfreq"}
    anal = _mk_freq(mol, core.SUBDIR_FREQ, "conf_1")
    assert core.freq_out_file(mol, "conf_1") == anal   # analytic wins when present
    assert core.SUBDIR_FREQ in core.FREQ_SUBDIRS_READ


def test_collect_results_reads_legacy_numfreq(tmp_path, monkeypatch):
    """an older run (03_numfreq only) must not come out as
    has_imaginary=False just because 03_freq_anal is absent."""
    monkeypatch.setattr(core, "FREQ_SUBDIRS_READ", set())
    mol = tmp_path / "X"
    _mk_sp(mol / core.SUBDIR_SP / "conf_001" / "sp.out", -100.0)
    _mk_freq(mol, "03_numfreq", "conf_001")
    monkeypatch.setattr(config, "RC_WORK_ROOT", tmp_path)
    seen = []
    monkeypatch.setattr(collect_core, "rc_thermochem_multiT",
                        lambda f: seen.append(f) or {"ok": False})
    with pytest.warns(UserWarning, match="03_numfreq"):
        df_conf, _ = collect_core.collect_results("X")
    row = df_conf.set_index("conformer").loc["conf_001"]
    assert bool(row["has_imaginary"]) and row["n_imaginary"] == 1
    assert seen == [mol / "03_numfreq" / "conf_001" / "freq.out"]


def test_pka_collect_mol_data_reads_legacy_numfreq(tmp_path, monkeypatch):
    monkeypatch.setattr(core, "FREQ_SUBDIRS_READ", set())
    mol = tmp_path / "X"
    _mk_sp(mol / core.SUBDIR_SP / "conf_001" / "sp.out", -100.0)
    _mk_freq(mol, "03_numfreq", "conf_001")
    monkeypatch.setattr(config, "PC_WORK_ROOT", tmp_path)
    seen = []
    monkeypatch.setattr(thermo, "get_thermochem",
                        lambda f, **k: seen.append(f) or {
                            "ok": False, "warning": None, "n_imag": None,
                            "H_corr": None, "S_total": None, "ZPE": None})
    with pytest.warns(UserWarning, match="03_numfreq"):
        pka_cycle.collect_mol_data("X")
    assert seen and seen[0] == mol / "03_numfreq" / "conf_001" / "freq.out"


def test_calibration_freq_source_mismatch_warns_once(monkeypatch):
    """calibration_v4 (NumFreq, no freq_source in meta) applied to
    analytic-Hessian data -> exactly one warning per process."""
    monkeypatch.setattr(pka_calib, "_FREQ_SOURCE_WARNED", False)
    monkeypatch.setattr(core, "FREQ_SUBDIRS_READ", {core.SUBDIR_FREQ})
    monkeypatch.setattr(pka_calib, "CALIBRATION_META", {"created": "2026-11-22"})
    import warnings as _w
    with _w.catch_warnings(record=True) as rec:
        _w.simplefilter("always")
        pka_calib._warn_freq_source_mismatch_once()
        pka_calib._warn_freq_source_mismatch_once()
    assert len(rec) == 1 and "03_numfreq" in str(rec[0].message)
    # calibration fitted on analytic data, or a legacy-only run: no warning
    for meta, read in (({"freq_source": [core.SUBDIR_FREQ]}, {core.SUBDIR_FREQ}),
                       ({}, {"03_numfreq"})):
        monkeypatch.setattr(pka_calib, "_FREQ_SOURCE_WARNED", False)
        monkeypatch.setattr(core, "FREQ_SUBDIRS_READ", read)
        monkeypatch.setattr(pka_calib, "CALIBRATION_META", meta)
        with _w.catch_warnings(record=True) as rec:
            _w.simplefilter("always")
            pka_calib._warn_freq_source_mismatch_once()
        assert rec == []


# ── CREST/CENSO stage dirs are reused only with matching inputs ──

def _crest_fake_writes_ensemble(monkeypatch, mol_dir):
    calls = []

    def _popen(cmd, **kwargs):
        calls.append(cmd)
        (mol_dir / "01_crest" / "crest_conformers.xyz").write_text(
            "1\nCONF1\nH 0.0 0.0 0.0\n")
        return _FakeCrestPopen(cmd, **kwargs)

    monkeypatch.setattr(subprocess, "Popen", _popen)
    return calls


def test_stage_crest_fingerprint_blocks_reuse_with_other_inputs(tmp_path, monkeypatch):
    mol_xyz = tmp_path / "mol.xyz"
    mol_xyz.write_text("1\nmol\nH 0.0 0.0 0.0\n")
    mol_dir = tmp_path / "run"
    calls = _crest_fake_writes_ensemble(monkeypatch, mol_dir)

    out = pipeline_stages.stage_crest(mol_xyz, mol_dir, charge=0, log=LOG)
    fp = json.loads((mol_dir / "01_crest" / "maaqc_fingerprint.json").read_text())
    assert fp["charge"] == 0 and fp["mode"] == "normal" and len(calls) == 1

    # same inputs: reused, CREST not relaunched
    assert pipeline_stages.stage_crest(mol_xyz, mol_dir, charge=0, log=LOG) == out
    assert len(calls) == 1
    # other charge / mode / geometry: clear error, nothing reused
    with pytest.raises(SystemExit, match="charge: 0 -> 1"):
        pipeline_stages.stage_crest(mol_xyz, mol_dir, charge=1, log=LOG)
    with pytest.raises(SystemExit, match="mode"):
        pipeline_stages.stage_crest(mol_xyz, mol_dir, charge=0, log=LOG,
                                    autoprotonate=True)
    mol_xyz.write_text("1\nmol\nH 0.0 0.0 1.0\n")
    with pytest.raises(SystemExit, match="input_xyz_sha1"):
        pipeline_stages.stage_crest(mol_xyz, mol_dir, charge=0, log=LOG)
    assert len(calls) == 1


def test_stage_crest_legacy_dir_reused_with_warning_no_fingerprint(
        tmp_path, monkeypatch, caplog):
    mol_xyz = tmp_path / "mol.xyz"
    mol_xyz.write_text("1\nmol\nH 0.0 0.0 0.0\n")
    crest_dir = tmp_path / "run" / "01_crest"
    crest_dir.mkdir(parents=True)
    (crest_dir / "crest_conformers.xyz").write_text("1\nCONF1\nH 0.0 0.0 0.0\n")
    monkeypatch.setattr(subprocess, "Popen",
                        lambda *a, **k: pytest.fail("must not relaunch CREST"))
    with caplog.at_level(logging.WARNING):
        out = pipeline_stages.stage_crest(mol_xyz, tmp_path / "run", charge=1, log=LOG)
    assert out == crest_dir / "crest_conformers.xyz"
    assert "maaqc_fingerprint.json" in caplog.text
    assert not (crest_dir / "maaqc_fingerprint.json").exists()


def test_stage_censo_fingerprint_blocks_reuse_with_other_inputs(tmp_path, monkeypatch):
    crest = tmp_path / "crest_conformers.xyz"
    _censo_xyz(crest, ["CONF1", "CONF2"], 0.0)
    censo_dir = tmp_path / "run" / "01b_censo_prescreen"

    def effect(d):
        _censo_out(d / "1_SCREENING.out", [("CONF2", -2.0, 100)])

    _censo_fake(monkeypatch, effect, returncode=0)
    monkeypatch.setattr(config, "CENSO_RC", config.CENSO_SCREEN_RC)
    pipeline_censo.stage_censo_prescreen(crest, tmp_path / "run", 0, LOG,
                                         temperature=274.15)
    fp = json.loads((censo_dir / "maaqc_fingerprint.json").read_text())
    assert fp["temperature_K"] == "274.15" and fp["censo_rc_sha1"]

    monkeypatch.setattr(pipeline_censo, "_run_censo_locked",
                        lambda *a, **k: pytest.fail("must not relaunch CENSO"))
    out = pipeline_censo.stage_censo_prescreen(crest, tmp_path / "run", 0, LOG,
                                               temperature=274.15)
    assert "CONF2" in out.read_text()
    with pytest.raises(SystemExit, match="temperature_K"):
        pipeline_censo.stage_censo_prescreen(crest, tmp_path / "run", 0, LOG,
                                             temperature=298.15)
    # --allow-no-censo must not turn the mismatch into a silent fallback
    monkeypatch.setattr(config, "ALLOW_NO_CENSO", True)
    with pytest.raises(SystemExit, match="charge"):
        pipeline_censo.stage_censo_prescreen(crest, tmp_path / "run", 1, LOG,
                                             temperature=274.15)
    custom_rc = tmp_path / "my_censo2rc"
    custom_rc.write_text(config.CENSO_SCREEN_RC.read_text() + "\n[extra]\nk = 1\n")
    monkeypatch.setattr(config, "CENSO_RC", custom_rc)
    with pytest.raises(SystemExit, match="censo_rc_sha1"):
        pipeline_censo.stage_censo_prescreen(crest, tmp_path / "run", 0, LOG,
                                             temperature=274.15)


def test_stage_censo_fingerprint_allows_refine_resume(tmp_path, monkeypatch):
    """Screening (screen rc) -> rerun with --censo-refine (refine rc) must
    still resume instead of erroring, and leave the refine fingerprint."""
    crest = tmp_path / "crest_conformers.xyz"
    _censo_xyz(crest, ["CONF1", "CONF2"], 0.0)
    censo_dir = tmp_path / "run" / "01b_censo_prescreen"

    def effect(d):
        _censo_out(d / "1_SCREENING.out", [("CONF2", -2.0, 100)])

    _censo_fake(monkeypatch, effect, returncode=0)
    monkeypatch.setattr(config, "CENSO_RC", config.CENSO_SCREEN_RC)
    pipeline_censo.stage_censo_prescreen(crest, tmp_path / "run", 0, LOG)
    screen_sha1 = json.loads((censo_dir / "maaqc_fingerprint.json").read_text())["censo_rc_sha1"]

    def resume(done_out, charge, temperature, log):
        _censo_out(censo_dir / "3_REFINEMENT.out", [("CONF2", -3.0, 100)])
        _censo_xyz(censo_dir / "3_REFINEMENT.xyz", ["CONF2"], 9.0)
        return pipeline_censo.find_censo_result(censo_dir)

    monkeypatch.setattr(pipeline_censo, "_censo_resume_refine", resume)
    monkeypatch.setattr(config, "CENSO_REFINE", True)
    monkeypatch.setattr(config, "CENSO_RC", config.CENSO_REFINE_RC)
    out = pipeline_censo.stage_censo_prescreen(crest, tmp_path / "run", 0, LOG)
    assert "9.0" in out.read_text()
    refine_sha1 = json.loads((censo_dir / "maaqc_fingerprint.json").read_text())["censo_rc_sha1"]
    assert refine_sha1 != screen_sha1
    # the finished refinement is now reused as is
    assert pipeline_censo.stage_censo_prescreen(crest, tmp_path / "run", 0, LOG) == out


def test_censo_resume_refine_updates_existing_fingerprint_rc(tmp_path, monkeypatch):
    """Screening in the pipeline, refinement via _censo_resume_refine (as
    resume_censo_refine.py does), then a --censo-refine rerun must reuse
    the refinement instead of failing on the rc change."""
    crest = tmp_path / "crest_conformers.xyz"
    _censo_xyz(crest, ["CONF1", "CONF2"], 0.0)
    censo_dir = tmp_path / "run" / "01b_censo_prescreen"

    def screen(d):
        _censo_out(d / "1_SCREENING.out", [("CONF2", -2.0, 100)])
        _censo_xyz(d / "1_SCREENING.xyz", ["CONF2"], 0.0)

    _censo_fake(monkeypatch, screen, returncode=0)
    monkeypatch.setattr(config, "CENSO_RC", config.CENSO_SCREEN_RC)
    pipeline_censo.stage_censo_prescreen(crest, tmp_path / "run", 0, LOG)

    def refine(d):
        _censo_out(d / "3_REFINEMENT.out", [("CONF2", -3.0, 100)])
        _censo_xyz(d / "3_REFINEMENT.xyz", ["CONF2"], 9.0)

    _censo_fake(monkeypatch, refine, returncode=0)
    monkeypatch.setattr(config, "CENSO_REFINE", True)
    monkeypatch.setattr(config, "CENSO_RC", config.CENSO_REFINE_RC)
    res = pipeline_censo._censo_resume_refine(censo_dir / "1_SCREENING.out", 0,
                                              274.15, LOG)
    assert pipeline_censo.censo_result_complete(res[0])

    monkeypatch.setattr(pipeline_censo, "_run_censo_locked",
                        lambda *a, **k: pytest.fail("must not relaunch CENSO"))
    out = pipeline_censo.stage_censo_prescreen(crest, tmp_path / "run", 0, LOG)
    assert "9.0" in out.read_text()


@pytest.mark.parametrize("gcorr, spsmd, expected", [
    ("goodvibes", True, ""),
    ("harmonic", True, "_harmonic"),
    ("goodvibes", False, "_nospsmd"),
    ("harmonic", False, "_harmonic_nospsmd"),
])
def test_pka_output_suffix_per_pass(gcorr, spsmd, expected):
    """Only the primary protocol (qh-GoodVibes + SMD) keeps the bare
    output names; sensitivity passes get distinct suffixes."""
    args = argparse.Namespace(spsmd=spsmd)
    assert pka_cli._output_suffix(args, gcorr) == expected


def test_pka_export_results_suffix_keeps_passes_apart(tmp_path, monkeypatch):
    """The harmonic and goodvibes passes no longer overwrite each
    other's CSV/XLSX exports."""
    monkeypatch.setattr(config, "PC_WORK_ROOT", tmp_path)
    for sfx, val in [("_harmonic", 1.0), ("", 2.0)]:
        df_dist = core.pd.DataFrame({"pH": [7.0], "f_B": [val]})
        pka_report.export_results([], df_dist, [], "both", suffix=sfx)
    for sfx, val in [("_harmonic", 1.0), ("", 2.0)]:
        df = core.pd.read_csv(tmp_path / f"protonation_distribution{sfx}.csv")
        assert df["f_B"].tolist() == [val]
        assert (tmp_path / f"pka_cycle{sfx}.csv").exists()
        assert (tmp_path / f"protonation_cycle_results{sfx}.xlsx").exists()


# ── run_meta, provenance and CENSO lock ──

def _orca_out(state_dir: Path, version: str) -> None:
    d = state_dir / "04_sp" / "conf_1"
    d.mkdir(parents=True)
    (d / "sp.out").write_text(f"\n   Program Version {version}  -  RELEASE   -\n", encoding="utf-8")


def test_run_meta_records_inputs_without_home_or_host(tmp_path, monkeypatch):
    monkeypatch.delenv("MAAQC_RECORD_HOST", raising=False)
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    monkeypatch.setattr(runmeta.thermo, "_gv_version_str", lambda exe: "4.3.0")
    _orca_out(tmp_path / "A", "6.1.1")
    cal = tmp_path / "cal.json"
    cal.write_text("{}", encoding="utf-8")
    out = tmp_path / "run_meta.json"
    runmeta.write_run_meta(out, "pka", ["--work-root", str(tmp_path / "runs")],
                           {"mc_seed": 7}, [tmp_path / "A", tmp_path / "absent"], cal)
    text = out.read_text(encoding="utf-8")
    meta = json.loads(text)
    assert json.dumps(str(tmp_path))[1:-1] not in text and "host" not in meta
    assert meta["argv"][1].startswith("~") and meta["options"]["mc_seed"] == 7
    assert meta["orca_versions"] == ["6.1.1"] and meta["versions"]["goodvibes"] == "4.3.0"
    assert meta["calibration"]["sha1"] == jobio._sha1_bytes(b"{}")
    assert meta["maaqc_sha1"] == jobio._package_sha1()

    monkeypatch.setenv("MAAQC_RECORD_HOST", "1")
    runmeta.write_run_meta(out, "pka", [], {}, [])
    assert json.loads(out.read_text(encoding="utf-8"))["host"]


def test_tilde_leaves_longer_names_alone(monkeypatch):
    monkeypatch.setattr(Path, "home", lambda: Path("/home/ana"))
    home = str(Path("/home/ana"))
    assert jobio._tilde(f"{home}/x --o={home}") == "~/x --o=~"
    assert jobio._tilde(f"{home}bel/x") == f"{home}bel/x"


def test_pka_and_calibrate_write_run_meta(tmp_path, monkeypatch):
    import copy
    monkeypatch.setattr(pka_calib, "EMPIRICAL_CALIBRATION", copy.deepcopy(pka_calib.EMPIRICAL_CALIBRATION))
    _stub_pka_logger(monkeypatch, tmp_path)
    monkeypatch.setattr(pka_cli, "_run_pair", lambda args, gcorr_source="harmonic": None)
    assert m.main(["pka", "--work-root", str(tmp_path), "--pair", "A", "B",
                   "--no-goodvibes", "--montecarlo"]) == 0
    meta = json.loads((tmp_path / "x.meta.json").read_text(encoding="utf-8"))
    assert meta["command"] == "pka" and isinstance(meta["options"]["mc_seed"], int)

    slots = {t["slot"] for t in calibrate.CALIBRATION_SETS["VALINE"]["transitions"]}
    monkeypatch.setattr(calibrate, "_calib_compute_mol", _calib_fake(slots))
    out = tmp_path / "c.json"
    m.main(["calibrate", "--base", str(tmp_path), "--mols", "VALINE",
            "--gcorr", "goodvibes", "--out", str(out)])
    assert json.loads((tmp_path / "c.meta.json").read_text(encoding="utf-8"))["command"] == "calibrate"
    assert json.loads(out.read_text(encoding="utf-8"))["meta"]["constants"] == runmeta.pka_constants()


def test_provenance_ignores_git_of_a_repo_that_does_not_track_the_package(monkeypatch):
    real = subprocess.run

    def run(cmd, **kw):
        if "ls-files" in cmd:
            return subprocess.CompletedProcess(cmd, 1)
        return real(cmd, **kw)
    monkeypatch.setattr(jobio, "_PROVENANCE_CACHE", None)
    monkeypatch.setattr(jobio.subprocess, "run", run)
    prov = jobio._provenance()
    monkeypatch.setattr(jobio, "_PROVENANCE_CACHE", None)
    assert prov["maaqc_git"] is None and prov["maaqc_dirty"] is None


def test_load_calibration_warns_about_missing_types(tmp_path, monkeypatch, capsys):
    import copy
    monkeypatch.setattr(pka_calib, "EMPIRICAL_CALIBRATION", copy.deepcopy(pka_calib.EMPIRICAL_CALIBRATION))
    f = tmp_path / "c.json"
    f.write_text(json.dumps({"EMPIRICAL_CALIBRATION": {"carboxyl": []}}), encoding="utf-8")
    pka_calib.load_calibration_file(f)
    err = capsys.readouterr().err
    assert "OBSOLETE" in err and "'amino'" in err and "'carboxyl'" not in err


def test_censo_lock_blocks_a_second_launch(tmp_path, monkeypatch):
    def no_launch(*a, **k):
        raise AssertionError("CENSO launched over a live lock")
    monkeypatch.setattr(pipeline_censo.subprocess, "Popen", no_launch)
    lock = pipeline_censo._censo_lock_file(tmp_path)
    lock.write_text("123", encoding="utf-8")
    with pytest.raises(pipeline_censo.CensoLockedError):
        pipeline_censo._run_censo_locked(["censo"], tmp_path, tmp_path / "c.log", {}, 1.0)
    assert lock.read_text(encoding="utf-8") == "123"


def test_censo_lock_released_if_launch_fails(tmp_path, monkeypatch):
    def missing(*a, **k):
        raise FileNotFoundError("censo")
    monkeypatch.setattr(pipeline_censo.subprocess, "Popen", missing)
    with pytest.raises(FileNotFoundError):
        pipeline_censo._run_censo_locked(["censo"], tmp_path, tmp_path / "c.log", {}, 1.0)
    assert not pipeline_censo._censo_lock_file(tmp_path).exists()


def test_boltzmann_from_sp_energies():
    # Regression: `math` was not imported in select.py (NameError
    # in the --spsmd conformer selection).
    dE = math.log(3.0) * core.R_KCAL * 298.15 / core.HARTREE_TO_KCAL
    w = pipeline_select.compute_boltzmann_from_energies({"a": -1.0, "b": -1.0 + dE})
    assert w["a"] == pytest.approx(75.0) and w["b"] == pytest.approx(25.0)


@pytest.mark.skipif(sys.platform == "win32",
                    reason="run is not supported on native Windows (use WSL)")
def test_start_tddft_excludes_failed_sp(tmp_path, monkeypatch):
    mol_xyz = tmp_path / "mol_T.xyz"
    mol_xyz.write_text("1\nmol\nH 0.0 0.0 0.0\n")
    monkeypatch.setattr(config, "ORCA_BIN", mol_xyz)   # only .exists() is checked
    monkeypatch.setattr(runtime, "check_required_bins", lambda log: None)
    mol_dir = tmp_path / "runs" / "mol_T"
    crest = mol_dir / "01_crest" / "crest_conformers.xyz"
    crest.parent.mkdir(parents=True)
    crest.write_text("1\nCONF1\nH 0.0 0.0 0.0\n")
    for conf, end in (("conf_1", "****ORCA TERMINATED NORMALLY****"), ("conf_2", "aborted")):
        d = mol_dir / "04_sp" / conf
        d.mkdir(parents=True)
        (d / "sp.out").write_text(end + "\n")
    seen = []
    monkeypatch.setattr(pipeline_select, "stage_tddft",
                        lambda sp_dirs, *a: seen.extend(d.name for d in sp_dirs) or sp_dirs)
    m.main(["run", "--mol", str(mol_xyz), "--charge", "0", "--start", "tddft"])
    assert seen == ["conf_1"]


def test_no_orca_launch_after_sigint(tmp_path, monkeypatch):
    """Batch threads outlive the handler; they must not relaunch."""
    inp, out, calls = _orca_lock_setup(tmp_path, monkeypatch)
    monkeypatch.setattr(runtime, "_shutting_down", runtime.threading.Event())
    monkeypatch.setattr(runtime, "_active_procs", [])
    killed = []
    monkeypatch.setattr(runtime, "_terminate_group", lambda p, grace=10.0: killed.append(p))
    with runtime._procs_lock, pytest.raises(SystemExit):   # main thread may hold the lock
        runtime._sigint_handler(2, None)
    assert pipeline_orca.run_orca(inp, out, LOG) is False
    assert calls == [] and not out.exists()
    late = object()                      # launched just before the signal
    runtime._register_proc(late)
    assert killed == [late]


def test_failed_excel_export_counts_as_partial_failure(tmp_path, monkeypatch):
    import pandas as pd
    monkeypatch.setattr(config, "RC_WORK_ROOT", tmp_path)
    monkeypatch.setattr(runtime, "_PARTIAL_FAILURES", 0)
    (tmp_path / "M").mkdir()
    (tmp_path / "M" / "M_results.xlsx").write_text("not an xlsx")
    df = pd.DataFrame({"a": [1]})
    with pytest.warns(UserWarning, match="ADC2 export"):
        collect_cli.export_adc2_mol(df, "M", "xlsx")
    with pytest.warns(UserWarning, match="ESP export"):
        collect_spectra.export_esp_results(df, "M", "xlsx")
    assert runtime._PARTIAL_FAILURES == 2


def test_mixed_gcorr_sources_are_flagged():
    import warnings as w
    full = {"ok": True, "ZPE": 0.1, "H_corr": 0.2, "S_total": 1e-4, "G_corr": 0.17,
            "G_corr_by_T": dict.fromkeys(core.TEMP_LABELS, 0.17)}
    lbl = core.TEMP_LABELS[0]
    part = {**full, "G_corr_by_T": {**full["G_corr_by_T"], lbl: None}}

    def run(*tcs):
        return collect_core.compute_G_total(core.pd.DataFrame(
            [{"conformer": f"c{i}", "E_hartree": -1.0, "_thermochem": tc} for i, tc in enumerate(tcs)]))
    with pytest.warns(UserWarning, match="mixes sources"):
        df = run(full, part)
    assert df["thermo_warning"].tolist() == ["", f"G_corr extrapolated as H - T*S at {lbl}"]
    assert df[f"G_total_{lbl}"].notna().all()
    with w.catch_warnings():
        w.simplefilter("error")
        run(full, full)
        run(part, part)                  # same source for all: consistent


def test_macrostate_without_zwitterion_is_not_a_valid_pka(tmp_path, monkeypatch):
    """With D unusable the macrostate is R alone: pKa0/pKa1 are flagged
    and counted as failed in `pka`, and rejected in `calibrate`."""
    monkeypatch.setattr(thermo, "get_thermochem",
                        lambda *a, **k: {"ok": True, "G_corr": 0.1, "warning": None})
    charge = {"A": 1, "R": 0, "D": 0, "B": -1}
    no_rep = {"D"}

    def load(name, **kw):
        q = charge[name]
        return {"ok": True, "mol_name": name, "charge": q, "n_atoms": 10 + q,
                "use_smd": False, "best_conf": None if name in no_rep else "c1",
                "G_boltz": {"298K": -100.0 - 0.45 * q},
                "df": core.pd.DataFrame([{"conformer": "c1", "E_sp_aq": -100.1 - 0.45 * q}])}
    monkeypatch.setattr(pka_cycle, "collect_mol_data", load)
    monkeypatch.setattr(config, "PC_WORK_ROOT", tmp_path)

    spec = {"chain": {"protonated": "A", "neutral": "R", "zwitterion": "D", "anion": "B"},
            "transitions": [{"slot": "pKa0"}, {"slot": "pKa1"}]}
    calc = lambda: calibrate._calib_compute_mol(   # noqa: E731
        "M", spec, tmp_path, 298.15, "direct", "harmonic")
    assert not any(r["ok"] for r in calc().values())

    class _Stop(Exception):
        pass

    def stop(*a, **k):
        raise _Stop
    monkeypatch.setattr(pka_report, "print_mol_summary", lambda *a, **k: None)
    monkeypatch.setattr(pka_report, "_extended_temperature_scan", stop)   # right after the count
    args = argparse.Namespace(protonated="A", neutral="R", zwitterion="D", anion="B",
                              dianion=None, extra_micro=[], degeneracy=None, verbose=False,
                              spsmd=False, temp=298.15, method="direct")
    monkeypatch.setattr(pka_cli, "_FAILED_PKA", 0)
    with pytest.raises(_Stop):
        pka_cli._run_extended(args)
    assert pka_cli._FAILED_PKA == 2

    no_rep.clear()                       # D usable: both accepted
    pka_cli._FAILED_PKA = 0
    assert all(r["ok"] for r in calc().values())
    with pytest.raises(_Stop):
        pka_cli._run_extended(args)
    assert pka_cli._FAILED_PKA == 0
