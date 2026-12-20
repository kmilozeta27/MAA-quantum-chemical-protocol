# MAA Quantum-Chemical Protocol (`maaqc`)

![tests](https://github.com/kmilozeta27/MAA-quantum-chemical-protocol/actions/workflows/tests.yml/badge.svg)
![python](https://img.shields.io/badge/python-3.10%2B-blue)
![license](https://img.shields.io/badge/license-MIT-green)

`maaqc` computes conformational ensembles and electronic descriptors of mycosporine-like amino
acids (MAAs), the UV-absorbing compounds of marine algae, in implicit water. Its purpose is to
provide docking studies with ligand structures that account for conformation and protonation
state. The docking studies we reviewed took a single geometry from a public database.

The manuscript (in preparation) focuses on mycosporine-glycine:valine, shinorine and their
precursor 4-deoxygadusol at 274.15, 298.15 and 310 K. The full set also includes
mycosporine-glycine, palythine, asterina-330, palythinol, porphyra-334, usujirene and palythene.
Production calculations are in progress.

## Workflow

| Stage | Method | Software |
|---|---|---|
| Conformer search | iMTD-GC, GFN2-xTB, ALPB(water) | CREST 3.0.2, xTB 6.7.1 |
| Ensemble refinement | r²SCAN-3c optimisation; ωB97X-D3/def2-TZVP/SMD refinement | CENSO 3.0.9 |
| Optimisation and frequencies | ωB97X-D3/def2-SVP, CPCM(water) | ORCA 6.1.1, GoodVibes |
| Single points | ωB97X-D3/def2-TZVPD, CPCM(water) | ORCA 6.1.1 |
| Excited states | TD-DFT, 15 roots, natural transition orbitals | ORCA 6.1.1 |
| Electrostatic potential | 0.001 a.u. isodensity surface | Multiwfn |

The predominant species at pH 7 is assigned from the chemistry of the ionizable groups and
published UV–pH titrations, and checked against tautomers of the same charge. The pKa cycle in
the code is exploratory and is not used for this assignment.

Equations, input keywords, calibration and uncertainty are described in
[docs/METHODS.md](docs/METHODS.md).

## Installation

| System | `collect`, `pka`, `calibrate`, `cubes` | `run`, `status` |
|---|---|---|
| Linux | Yes, tested | Yes, tested; all calculations were done here |
| Windows | Yes, tested | No: CREST has no native Windows build. Use WSL2 and follow the Linux steps (not tested) |
| macOS | Expected to work, not tested | Not tested; jobs are not pinned to cores |

On Linux, WSL2 and macOS, the conda environment has the tested versions of Python, xTB, CREST and
the Python packages:

```bash
conda env create -f environment.yml
conda activate maaqc
pip install --no-deps .
```

On Windows, or where only the analysis is needed:

```bash
pip install .
pip install --no-deps goodvibes==4.3.0    # Windows only: one of its dependencies does not build there
```

Install ORCA, CENSO and Multiwfn separately. `maaqc` looks for each program in its environment
variable and then in `PATH`.

| Program | Tested version | Needed for | Variable |
|---|---|---|---|
| [ORCA](https://orcaforum.kofo.mpg.de) | 6.1.1 | `run`, `cubes` | `MAAQC_ORCA` (full path), `MAAQC_ORCA_PLOT`, `MAAQC_ORCA_2MKL` |
| [CENSO](https://github.com/grimme-lab/CENSO) | 3.0.9 | `run` | `MAAQC_CENSO` |
| CREST, xTB | 3.0.2, 6.7.1 | `run` | `MAAQC_CREST`, `MAAQC_XTB_BIN` |
| [Multiwfn](http://sobereva.com/multiwfn) | 2026.6.2 | `collect --esp` | `MAAQC_MULTIWFN` |
| GoodVibes | 4.3.0 | `collect`, `pka`, `calibrate` | `MAAQC_GV_PYTHON` (its Python; default: the one running `maaqc`) |

CENSO needs Python 3.12 or later and may live in its own environment. The results were computed
with a [CENSO fork](https://github.com/kmilozeta27/CENSO/tree/feat/cosmors-bug) at commit
`2f31d98` (3.0.9.dev1), plus a local patch that adds a watchdog for hung ORCA jobs.

## Usage

The test data include finished ORCA outputs of 4-aminopyridine (`APR`) and its conjugate acid
(`APA`), so the analysis can be tried without ORCA:

```bash
cp -r tests/fixtures/AP AP_example
maaqc collect --mol AP_example --state APR --project-root . --export csv
maaqc pka --work-root AP_example/runs --pair APA APR --method direct
```

The last command gives a raw, uncalibrated pKa of 10.82; the experimental value is 9.11.

A full calculation:

```bash
maaqc run --mol MGLYVAL/molecules/B.xyz --charge -1 --cores 8
maaqc status
maaqc collect --mol MGLYVAL --state B --export xlsx --plot
```

The other subcommands are `calibrate` and `cubes` (orbital cube files); see
`maaqc <subcommand> --help`. `python maaqc.py <subcommand>` works without installing the package.
Interrupted runs resume from the last finished stage.

Without `--charge`, the charge is read from the last letter of the file name: `A` (+1), `R` (0),
`D` (0, zwitterion), `B` (−1) or `C` (−2). Any other ending stops the run with an error.

To run the tests: `pip install -e ".[dev]"`, then `pytest`.

## Limitations

- Implicit solvent does not describe hydrogen bonds to first-shell water.
- TD-DFT overestimates the excitation energy of the protonated chromophore. For the
  mycosporine-glycine:valine monoanion, ωB97X-D3 gives 4.20 eV for S1; the experimental value is
  3.70 eV.
- The protonation state is assigned, not calculated.
- The comparison with database-derived structures has not been run, so an effect on docking
  results is not yet established.

## Data

The repository includes only the ORCA outputs needed by the tests (`tests/fixtures/AP/`) and the
pKa calibration (`src/maaqc/data/`). Optimised geometries and outputs will be released with the manuscript.

## Authorship

Camilo Zúñiga Jara designed the protocol, wrote the code, ran the calculations and is writing the
manuscript. Dr. Ricardo Veloso (Universidad de La Frontera) and Dr. Desmond Macleod (Universidad
Autónoma, Santiago) provided guidance as advising professors.

Parts of the code were written with Claude Code (Anthropic). The author reviewed and verified
all scientific choices, calculations and outputs, and takes full responsibility for them.

To cite the code, use [CITATION.cff](CITATION.cff). License: [MIT](LICENSE).
