"""
maaqc.py — MAA Quantum Chemistry, single tool
═══════════════════════════════════════════════════════════════════════════════

One executable with subcommands:

    maaqc.py run        compute stages
    maaqc.py status     status of all runs (shortcut for `run --status`)
    maaqc.py collect    results analysis
    maaqc.py pka        protonation/pKa cycle
    maaqc.py calibrate  calibration of the pKa cycle against reference compounds
    maaqc.py cubes      HOMO/LUMO and NTO cubes

numpy, pandas and ase.io are loaded lazily, so `maaqc.py status` does not pay
their startup cost.
"""

from __future__ import annotations

import sys

from maaqc import calibrate
from maaqc import cubes
from maaqc import runtime
from maaqc.collect import cli as collect_cli
from maaqc.pka import cli as pka_cli
from maaqc.pipeline import cli as pipeline_cli


# ══════════════════════════════════════════════════════════════════════════════
#  §  UNIFIED CLI
# Dispatches to the main() function of each subcommand
# ══════════════════════════════════════════════════════════════════════════════

_SUBCOMMANDS = {
    "run":     ("compute stages CREST→CENSO→OPT→NumFreq→SP→TDDFT→ADC2",
                "formerly pipeline.py"),
    "status":  ("status of all runs (shortcut for `run --status`)",
                "formerly pipeline.py --status"),
    "collect": ("results analysis: multi-T Boltzmann, GoodVibes, ESP, ADC2",
                "formerly results_collector.py"),
    "pka":     ("pKa thermodynamic cycle, 5-state chain and Monte Carlo",
                "formerly protonation_cycle.py"),
    "cubes":   ("HOMO/LUMO and NTO hole/particle cubes via orca_plot",
                "formerly extract_tddft_cubes.py"),
    "calibrate": ("systematic pKa calibration (Asp/Glu/Gly/Val/AP) → calibration.json",
                  "new"),
}

_USAGE = """\
maaqc.py — MAA Quantum Chemistry, single tool

usage: maaqc.py <subcommand> [options...]

subcommands:
""" + "\n".join(
    f"  {name:<9s} {desc}\n{'':11s}({origin})"
    for name, (desc, origin) in _SUBCOMMANDS.items()
) + """

Examples:

  maaqc.py run --mol molecules/mglyval.xyz --charge -1 --cores 8
  maaqc.py run --mol molecules/mglyval.xyz --start opt --skipnumfreq
  maaqc.py status
  maaqc.py collect --mol MGLYVAL --state D --export xlsx --plot
  maaqc.py collect --mol MGLYVAL --compare-states --adc2
  maaqc.py pka --mol MGLYVAL --neutral R --anion B --dianion C --plot
  maaqc.py pka --mol MGLYVAL --neutral R --anion B --dianion C \\
               --protonated A --zwitterion D --montecarlo
  maaqc.py cubes --root . --grid 80 --dry-run
  maaqc.py calibrate --list --base calib
  maaqc.py calibrate --base calib --method direct --gcorr both
  maaqc.py pka --mol AP --pair APA APR --method born
  maaqc.py pka --mol MGLYVAL --protonated A --neutral R --zwitterion D --anion B \\
               --dianion C --calibration-file calibration.json \\
               --empirical-correction pKa0=carboxyl,pKa1=carboxyl_2,pKa2=amino_dianion

Help for each one:  maaqc.py <subcommand> --help
"""


def main(argv: "list[str] | None" = None) -> int:
    # Force UTF-8 stdout/stderr regardless of the
    # platform's default console encoding (e.g. cp1252 on Windows) --
    # the pipeline prints λmax, Δ, °, etc. `reconfigure()` isn't
    # guaranteed on every stream (e.g. a non-TextIOWrapper test double),
    # so this is best-effort.
    for _stream in (sys.stdout, sys.stderr):
        try:
            _stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, ValueError):
            pass

    argv = list(sys.argv[1:] if argv is None else argv)

    if not argv or argv[0] in ("-h", "--help", "help"):
        print(_USAGE)
        return 0

    sub, rest = argv[0], argv[1:]

    if sub not in _SUBCOMMANDS:
        print(f"maaqc.py: unknown subcommand: {sub!r}\n", file=sys.stderr)
        print(_USAGE, file=sys.stderr)
        return 2

    try:
        if sub == "status":
            pipeline_cli._main_run(["--status", *rest], prog="maaqc.py status")
            return 0
        if sub == "run":
            runtime._shutting_down.clear()  # main() may be called again after a Ctrl-C
            runtime._PARTIAL_FAILURES = 0   # multi-mol queue and batches with no CPU/with a broken worker
            pipeline_cli._main_run(rest)
            return 1 if runtime._PARTIAL_FAILURES else 0
        if sub == "collect":
            runtime._PARTIAL_FAILURES = 0   # Unreadable molecules in --compare-states
            collect_cli._main_collect(rest)
            return 1 if runtime._PARTIAL_FAILURES else 0
        if sub == "pka":
            return pka_cli._main_pka(rest)   # 1 if any pKa failed
        if sub == "cubes":
            return cubes._main_cubes(rest)
        if sub == "calibrate":
            return calibrate._main_calibrate(rest)   # 1 if any transition failed
    except SystemExit as exc:
        if isinstance(exc.code, str):       # SystemExit("ERROR: ...") was being silently lost
            print(exc.code, file=sys.stderr)
        return exc.code if isinstance(exc.code, int) else (0 if exc.code is None else 1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
