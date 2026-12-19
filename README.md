# MAA Quantum-Chemical Protocol (`maaqc`)

![tests](https://github.com/kmilozeta27/MAA-quantum-chemical-protocol/actions/workflows/tests.yml/badge.svg)
![python](https://img.shields.io/badge/python-3.11%2B-blue)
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

## Usage

Install ORCA, CREST, xTB, CENSO and Multiwfn separately, and set the ORCA and xTB paths in
`censo2rc_refine`.

```bash
pip install -r requirements.txt
python maaqc.py run --mol MGLYVAL/molecules/B.xyz --charge -1 --cores 8
python maaqc.py status
python maaqc.py collect --mol MGLYVAL --state B --export xlsx --plot
pytest test_maaqc.py
```

The other subcommands are `pka`, `calibrate` and `cubes` (orbital cube files); see
`python maaqc.py <subcommand> --help`. Interrupted runs resume from the last finished stage.

Without `--charge`, the charge is read from the last letter of the file name: `A` (+1), `R` (0),
`D` (0, zwitterion), `B` (−1) or `C` (−2). Code comments and log messages are in Spanish.

## Limitations

- Implicit solvent does not describe hydrogen bonds to first-shell water.
- TD-DFT overestimates the excitation energy of the protonated chromophore. For the
  mycosporine-glycine:valine monoanion, ωB97X-D3 gives 4.20 eV for S1; the experimental value is
  3.70 eV.
- The protonation state is assigned, not calculated.
- The comparison with database-derived structures has not been run, so an effect on docking
  results is not yet established.

## Data

The repository includes only the ORCA outputs needed by the tests (`AP/`) and the pKa calibration
(`calibration/`). Optimised geometries and outputs will be released with the manuscript.

## Authorship

Camilo Zúñiga Jara designed the protocol, wrote the code, ran the calculations and is writing the
manuscript. Dr. Ricardo Veloso (Universidad de La Frontera) and Dr. Desmond Macleod (Universidad
Autónoma, Santiago) provided guidance as advising professors.

Parts of `maaqc.py` were written with Claude Code (Anthropic). The author reviewed and verified
all scientific choices, calculations and outputs, and takes full responsibility for them.

To cite the code, use [CITATION.cff](CITATION.cff). License: [MIT](LICENSE).
