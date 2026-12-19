"""maaqc.collect.cli -- the `collect` subcommand: result exports and the
argument parsing / dispatch of `_main_collect`."""
from __future__ import annotations

import argparse
import warnings
from pathlib import Path

from maaqc import config
from maaqc import core
from maaqc import runmeta
from maaqc import runtime
from maaqc.collect import core as collect_core
from maaqc.collect import spectra as collect_spectra


# ─────────────────────────────────────────────
#  EXPORT
# ─────────────────────────────────────────────

def rc_export_results(df_conf: core.pd.DataFrame, df_tddft: core.pd.DataFrame,
                   mol_name: str, fmt: str):
    mol_dir = config.RC_WORK_ROOT / mol_name

    # Add Boltzmann columns for all temperatures to df_tddft
    if not df_tddft.empty and not df_conf.empty:
        boltz_cols = [c for c in df_conf.columns if c.startswith("boltz_")]
        df_tddft = df_tddft.merge(
            df_conf[["conformer"] + boltz_cols + ["dE_kcal"]],
            on="conformer", how="left"
        )

    if fmt in ("csv", "both"):
        df_conf.to_csv(mol_dir / "conformers.csv", index=False)
        df_tddft.to_csv(mol_dir / "tddft_excitations.csv", index=False)
        print(f"  CSVs saved in {mol_dir}/")

    if fmt in ("xlsx", "both"):
        xlsx_path = mol_dir / f"{mol_name}_results.xlsx"
        with core.pd.ExcelWriter(xlsx_path, engine="openpyxl") as writer:
            df_conf.to_excel(writer, sheet_name="Conformers", index=False)
            df_tddft.to_excel(writer, sheet_name="TDDFT", index=False)

            # CREST→DFT summary sheet
            crest_cols = [c for c in df_conf.columns
                          if c in ("conformer", "rank_crest", "rank_dft",
                                   "rank_change", "dE_xtb_kcal",
                                   "dE_kcal", "dE_reranking_kcal")]
            if len(crest_cols) > 2:
                df_conf[crest_cols].to_excel(
                    writer, sheet_name="CREST_vs_DFT", index=False
                )

            # Multi-T Boltzmann sheet
            boltz_cols = ["conformer"] + [c for c in df_conf.columns
                                           if c.startswith("boltz_")]
            if len(boltz_cols) > 1:
                df_conf[boltz_cols].to_excel(
                    writer, sheet_name="Boltzmann_multiT", index=False
                )

        print(f"  Excel saved to: {xlsx_path}")


def export_adc2_mol(df_adc2: core.pd.DataFrame, mol_name: str, fmt: str):
    """Export ADC2 excitations of a molecule to the state CSV/XLSX."""
    if df_adc2.empty:
        return
    mol_dir = config.RC_WORK_ROOT / mol_name
    if fmt in ("csv", "both"):
        out = mol_dir / "adc2_excitations.csv"
        df_adc2.to_csv(out, index=False)
        print(f"  ADC2 CSV -> {out}")
    if fmt in ("xlsx", "both"):
        xlsx_path = mol_dir / f"{mol_name}_results.xlsx"
        mode = "a" if xlsx_path.exists() else "w"
        kw   = {"if_sheet_exists": "replace"} if mode == "a" else {}
        try:
            with core.pd.ExcelWriter(xlsx_path, engine="openpyxl", mode=mode, **kw) as w:
                df_adc2.to_excel(w, sheet_name="ADC2", index=False)
            print(f"  ADC2 -> {xlsx_path} (sheet: ADC2)")
        except Exception as exc:
            warnings.warn(f"[ADC2 export] {exc}")
            runtime._PARTIAL_FAILURES += 1


def export_comparison(df_cmp: core.pd.DataFrame, fmt: str):
    if df_cmp.empty:
        return
    out = config.RC_WORK_ROOT / "comparison_protonation_states"
    if fmt in ("csv", "both"):
        df_cmp.to_csv(out.with_suffix(".csv"), index=False)
        print(f"  Comparison CSV saved to: {out.with_suffix('.csv')}")
    if fmt in ("xlsx", "both"):
        df_cmp.to_excel(out.with_suffix(".xlsx"), index=False)
        print(f"  Comparison Excel saved to: {out.with_suffix('.xlsx')}")


# ─────────────────────────────────────────────
#  ENTRY POINT
# ─────────────────────────────────────────────

def _main_collect(argv: "list[str] | None" = None) -> None:
    parser = argparse.ArgumentParser(
        prog="maaqc.py collect",
        description="Collect and analyze ORCA results: energies, "
                    "multi-T Boltzmann, CREST→DFT reranking, "
                    "and comparison between protonation states.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  maaqc.py collect --mol MGLYVAL --state D
  maaqc.py collect --mol MGLYVAL --state D --export xlsx --plot
  maaqc.py collect --mol MGLYVAL --state D --goodvibes
  maaqc.py collect --mol MGLYVAL --state D --goodvibes --export csv
  maaqc.py collect --mol MGLYVAL --state D --esp --export xlsx
  maaqc.py collect --mol MGLYVAL --compare-states
  maaqc.py collect --mol MGLYVAL --compare-states --plot --ref N
  maaqc.py collect --mol MGLYVAL --state D --project-root /path/to/project
        """,
    )

    parser.add_argument("--mol", metavar="MOL", required=True,
                        help="name of the molecule (folder under "
                             "PROJECT_ROOT/<MOL>/runs/), e.g. MGLYVAL")
    parser.add_argument("--project-root", metavar="PATH", default=None,
                        help=f"project root where <MOL>/runs/ lives "
                             f"(default: {collect_core._resolve_project_root()})")

    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--state",   metavar="NAME",
                      help="analyze a single protonation state "
                           "(directory name in <MOL>/runs/), e.g. D")
    mode.add_argument("--compare-states", action="store_true",
                      help="compare all protonation states "
                           "available in <MOL>/runs/")

    parser.add_argument("--ref",    metavar="NAME", default=None,
                        help="reference state for relative dE (only with --compare-states)")
    parser.add_argument("--export", choices=["csv", "xlsx", "both"], default=None,
                        help="export tables")
    parser.add_argument("--plot",   action="store_true",
                        help="plot the UV-Vis spectrum/spectra")
    parser.add_argument("--goodvibes", action="store_true",
                        help="run GoodVibes (mRRHO Grimme) on each "
                             "freq.out and compare against ORCA's G_corr "
                             "(only with --state). Prints and exports the "
                             "comparison appendix to <MOL>/runs/<state>/.")
    parser.add_argument("--adc2",   action="store_true",
                        help="extract lambda_max ADC(2) and compare with TD-DFT. "
                             "With --state: analyzes that state. "
                             "With --compare-states: compares all states and "
                             "evaluates the systematicity of the "
                             "TDDFT-ADC2 shift.")
    parser.add_argument("--esp",    action="store_true",
                        help="run molecular surface ESP analysis via "
                             "Multiwfn (orca_2mkl -> molden -> Multiwfn) on "
                             "each conf_* in 05_tddft/ (only with --state). "
                             "Prints and exports the ESP_min/ESP_max/MPI "
                             "summary to <MOL>/runs/<state>/.")
    parser.add_argument("--sigma",  type=float, default=20.0,
                        help="Gaussian width in nm for the plots (default: 20)")
    parser.add_argument("--xmin",   type=float, default=200.0,
                        help="lower limit of the lambda axis in nm (default: 200)")
    parser.add_argument("--xmax",   type=float, default=500.0,
                        help="upper limit of the lambda axis in nm (default: 500)")
    args = parser.parse_args(argv)

    # ── Resolve WORK_ROOT = PROJECT_ROOT / <MOL> / "runs" ──────────────────
    project_root = Path(args.project_root) if args.project_root else collect_core._resolve_project_root()
    config.RC_WORK_ROOT = project_root / args.mol / "runs"

    if not config.RC_WORK_ROOT.exists():
        parser.error(
            f"Could not find the runs folder for molecule '{args.mol}': "
            f"{config.RC_WORK_ROOT}\n"
            f"Check --mol and/or --project-root (default: {collect_core._resolve_project_root()})."
        )

    x_range = (args.xmin, args.xmax)

    if args.state:
        df_conf, df_tddft = collect_core.collect_results(args.state)
        collect_core.print_summary(df_conf, df_tddft, args.state)

        # Write the base workbook (mode 'w') before any sheet is appended to it
        # (ADC2, GoodVibes, ESP); otherwise it would wipe those sheets.
        if args.export:
            rc_export_results(df_conf, df_tddft, args.state, args.export)

        if args.adc2:
            df_adc2 = collect_spectra.collect_adc2_results(args.state)
            collect_spectra.print_adc2_summary(df_adc2, args.state, df_conf)
            if args.export:
                export_adc2_mol(df_adc2, args.state, args.export)
            if not df_adc2.empty:
                df_cmp_adc2 = collect_spectra.compare_adc2_tddft(mols=[args.state])
                collect_spectra.print_adc2_tddft_comparison(df_cmp_adc2)
                if args.export:
                    collect_spectra.export_adc2_comparison(df_cmp_adc2, args.export)

        if args.plot:
            collect_core.plot_spectrum(df_tddft, df_conf, args.state,
                          sigma=args.sigma, x_range=x_range)
        if args.goodvibes:
            print(f"\n{chr(9472)*74}")
            print(f"  GOODVIBES (mRRHO Grimme) vs ORCA (RRHO) -- {args.mol}/{args.state}")
            print(f"{chr(9472)*74}")
            gv_results = collect_core.run_goodvibes_on_mol(args.state)
            df_gv = collect_core.compute_gv_appendix(args.state, df_conf, gv_results)
            print(df_gv.to_string(index=False))
            if args.export:
                collect_core.export_gv_appendix(df_gv, args.state, args.export)

        if args.esp:
            esp_results = collect_spectra.run_multiwfn_esp_on_mol(args.state)
            df_esp = collect_spectra.compute_esp_summary_df(df_conf, esp_results)
            collect_spectra.print_esp_summary(df_esp, args.state)
            if args.export:
                collect_spectra.export_esp_results(df_esp, args.state, args.export)

    elif args.compare_states:
        result = collect_core.compare_protonation_states(ref_mol=args.ref)
        if isinstance(result, tuple):
            df_cmp, dfs_conf, dfs_tddft = result
        else:
            df_cmp = result
            dfs_conf = dfs_tddft = {}

        collect_core.print_comparison(df_cmp, ref_mol=args.ref)

        for mol in sorted(dfs_conf.keys()):
            collect_core.print_summary(dfs_conf[mol], dfs_tddft.get(mol, core.pd.DataFrame()), mol)

        # Per-molecule workbooks first, so the ADC2 sheet appended below
        # survives.
        if args.export:
            export_comparison(df_cmp, args.export)
            for mol in sorted(dfs_conf.keys()):
                if not dfs_conf[mol].empty:
                    rc_export_results(dfs_conf[mol],
                                   dfs_tddft.get(mol, core.pd.DataFrame()),
                                   mol, args.export)

        if args.adc2:
            mols_available = sorted(dfs_conf.keys()) or None
            df_cmp_adc2 = collect_spectra.compare_adc2_tddft(mols=mols_available)
            collect_spectra.print_adc2_tddft_comparison(df_cmp_adc2)
            for mol in sorted(dfs_conf.keys()):
                df_c   = dfs_conf.get(mol, core.pd.DataFrame())
                df_adc2 = collect_spectra.collect_adc2_results(mol)
                collect_spectra.print_adc2_summary(df_adc2, mol, df_c)
                if args.export and not df_adc2.empty:
                    export_adc2_mol(df_adc2, mol, args.export)
            if args.export:
                collect_spectra.export_adc2_comparison(df_cmp_adc2, args.export)
            if args.plot:
                collect_spectra.plot_adc2_tddft_comparison(
                    df_cmp_adc2, dfs_conf, dfs_tddft,
                    sigma=args.sigma, x_range=x_range
                )

        if args.plot and not args.adc2:
            collect_core.plot_comparison(dfs_conf, dfs_tddft,
                            sigma=args.sigma, x_range=x_range)

    if args.export or args.plot:
        out_dir = config.RC_WORK_ROOT / args.state if args.state else config.RC_WORK_ROOT
        states = [out_dir] if args.state else [d for d in out_dir.iterdir() if d.is_dir()]
        runmeta.write_run_meta(out_dir / "run_meta.json", "collect", argv, vars(args), states)
        print(f"  Provenance saved to: {out_dir / 'run_meta.json'}")
