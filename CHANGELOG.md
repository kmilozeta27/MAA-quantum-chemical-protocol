# Changelog

Format based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).

## [0.9.0] - not released yet

First version as an installable package. The calculations are the same: input templates and job
fingerprints (`spec_sha1`) did not change, so finished jobs are reused.

### Breaking changes
- `maaqc.py` is now the package `src/maaqc/`, installed with `pip install .` as the command
  `maaqc`. `python maaqc.py <subcommand>` still works without installing. Code that imported
  functions from `maaqc.py` must import them from the modules of the package.
- `maaqc_sha1` in manifests and logs covers the whole package, so it cannot be compared with
  values written by the single-file version. It is only informative: no job is recomputed.
- ORCA, CREST, CENSO, Multiwfn and the GoodVibes interpreter are found through `MAAQC_*`
  environment variables and then `PATH`. There are no built-in paths and no search in conda
  environments.
- All messages are in English. Scripts that search the logs must look for `PIPELINE FINISHED`.
- `collect --project-root` defaults to the detected project root instead of a fixed folder.
- The CPU lock moved to a folder per user. Do not run this version and the single-file one at the
  same time on one machine: they do not see each other's reservations.

### Changes in results
- `collect` evaluates GoodVibes at each temperature. Free energies and Boltzmann weights at
  temperatures other than 298.15 K differ from earlier versions.
- UV-Vis curves give zero weight to conformers excluded from the Boltzmann average.
- The temperature scan of the extended pKa chain uses the extra microstates and degeneracies.

### Stricter behaviour
- `run`, `collect`, `pka` and `calibrate` return exit code 1 if part of the work failed.
- `run` stops, instead of continuing with a guess, if the CENSO weights needed to select
  conformers cannot be read (`--allow-nconf-fallback` restores the old behaviour), and does not
  accept partial CREST output (`--allow-crest-best` accepts `crest_best.xyz`).
- `--start opt` and `--start freq` no longer overwrite existing CREST or OPT results.
- CREST and CENSO folders are not reused if charge, temperature, settings or geometry changed.
- Two runs cannot work on the same ORCA job or CENSO folder at once.
- `pka --zwitterion` marks pKa0 and pKa1 as not valid when the zwitterion has no usable data, and
  `calibrate` rejects those points.
- `run` and `status` refuse to start on native Windows.

### Added
- `*meta.json` files with the provenance of each result, `environment.yml` and
  `requirements-lock.txt`.

