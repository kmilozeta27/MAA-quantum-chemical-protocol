"""maaqc.collect.spectra -- `collect` spectra and ESP: Multiwfn/ESP surface
analysis and the ADC(2) vs TD-DFT lambda_max comparison."""
from __future__ import annotations

import os
import re
import subprocess
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Optional

from maaqc import config
from maaqc import core
from maaqc import orca_out
from maaqc import runtime
from maaqc.collect import core as collect_core


# ═══════════════════════════════════════════════════════════════════════════════
#  MULTIWFN/ESP MODULE — molecular surface electrostatic potential
# ═══════════════════════════════════════════════════════════════════════════════
#
#  Background:
#  The ESP mapped on the electron density isosurface (0.001 a.u.,
#  Bader/Politzer criterion) identifies sites susceptible to
#  electrophilic/nucleophilic attack -- relevant for rationalizing reactivity and
#  solvation patterns of MAAs. Multiwfn computes extrema (minima and
#  local maxima), positive/negative area, average, variance and indices of
#  molecular polarity (MPI, Π, ν) from the wavefunction (.molden).
#
#  Problem solved by this module:
#  Multiwfn is 100% interactive via a numeric menu over stdin. Inside the
#  quantitative surface analysis submenu there is a
#  console DISPLAY command ("view minima and maxima") that activates a
#  paging mode and waits for an extra Enter before returning control to the
#  menu. If the rest of the post-processing commands are sent via stdin without
#  count that extra Enter exactly, the sequence gets out of sync and
#  Multiwfn "hangs" (or swallows later commands as if they were
#  the response to the paging prompt).
#
#  Strategy (without blindly counting Enters):
#    1. The interactive "view" extrema command on the console is never invoked.
#       Instead, the command to EXPORT those same data to a
#       file is used -- it is a disk-write operation, it always returns
#       cleanly to the menu without paging.
#    2. The full batch of menu numbers is built as a single string
#       (_build_multiwfn_esp_batch) and sent all at once via
#       subprocess.run(input=...), never interacting line by line with the
#       live process: the OS pipe buffers the whole stdin regardless of
#       the exact timing at which Multiwfn reads it.
#    3. subprocess.run(..., timeout=MULTIWFN_TIMEOUT) bounds the worst case: if
#       anyway something ends up waiting for input, the process kills itself
#       instead of blocking the entire pipeline.
#    4. Success verification is BY CONTENT of the log (it looks for the
#       strings that Multiwfn prints upon completing the quantitative analysis:
#       "Minimal value" / "Maximal value" / "Global surface..."), never by
#       a count of lines or answered prompts.
#
#  Flow per conformer (runs/<mol>/05_tddft/conf_XXX/):
#    _find_esp_wavefunction()    → locates the .gbw of that stage
#    _generate_molden_input()    → orca_2mkl <base> -molden
#    _build_multiwfn_esp_batch() → builds the batch of menu commands
#    run_multiwfn_esp_on_conf()  → runs Multiwfn with that batch (subprocess.run
#                                   with input=..., timeout=..., no live interaction)
#                                   and parses the log + locates the exported file
#    run_multiwfn_esp_on_mol()   → iterates over all conf_* in 05_tddft/
#    compute_esp_summary_df()    → builds the summary DataFrame (+ Boltzmann if applicable)
#    print_esp_summary()         → table formatted in the script's style
#    export_esp_results()        → CSV/XLSX (sheet "ESP_Multiwfn")
#
# ═══════════════════════════════════════════════════════════════════════════════

# ── Multiwfn menu sequence for the ESP analysis ─────────────────────────────
# Verify against the installed version (these are for 2026.6.2) by running Multiwfn interactively once on a
# test .molden.input. If the numbers differ, only these constants need
# to be touched -- the rest of the harness (single batch + timeout + content-
# based verification) does not depend on the exact values.
MULTIWFN_ESP_MENU_MAIN           = "12"  # Quantitative analysis of molecular surface
MULTIWFN_ESP_MENU_START          = "0"   # Start analysis now! (ESP is the default mapped function)
MULTIWFN_ESP_MENU_EXPORT_EXTREMA = "2"   # Export surface extrema to file
                                          # (deliberately NOT the "view"/display option
                                          #  on the console -- that is the one that hangs)
MULTIWFN_ESP_MENU_BACK            = "q"   # go back one menu level
MULTIWFN_ESP_MENU_QUIT           = "q"   # exit Multiwfn cleanly

# IMPORTANT NOTE: in the post-analysis menu of the
# surface, the numbered option "0" is NOT a generic "go back" -- before
# running the analysis "0" = "Start analysis now!", but ONCE the analysis
# has already run, that same "0" changes meaning to "Enter the graphical
# interface" (opens a GUI visualization window that only closes with a
# manual click on "Return" inside the window; see sobereva.com/196, section 2). Under subprocess.run(input=...)
# without an interactive display, Multiwfn is left waiting for that interaction
# forever. The correct Multiwfn convention for going back a
# menu level is "q", never a number -- numbers are always context-specific
# menu options.


def _build_multiwfn_esp_batch() -> str:
    """
    Builds the full batch of Multiwfn menu commands for the quantitative
    ESP surface analysis as a SINGLE string separated by line breaks,
    ready to be passed whole to subprocess.run(input=...).

    By sending it all at once (instead of interacting with the live process),
    the exact timing of each prompt stops mattering; the only thing that matters
    is that the SEQUENCE of responses is correct. Any "view"/"show on console"
    command is explicitly avoided (see the module docstring), using the
    EXPORT to file command instead, and reusing "0" for "go back" is avoided
    (see note above) using "q" instead.
    """
    commands = [
        MULTIWFN_ESP_MENU_MAIN,              # 1. enter quantitative surface analysis
        MULTIWFN_ESP_MENU_START,              # 2. start analysis (prints summary: min/max/area/...)
        MULTIWFN_ESP_MENU_EXPORT_EXTREMA,     # 3. export extrema to a file (NOT "show" on the console)
        MULTIWFN_ESP_MENU_BACK,               # 4. go back to function 12 menu (NOT "0" -- that opens the GUI)
        MULTIWFN_ESP_MENU_BACK,               # 5. go back to the Multiwfn main menu
        MULTIWFN_ESP_MENU_QUIT,               # 6. exit Multiwfn
    ]
    return "\n".join(commands) + "\n"


def _find_esp_wavefunction(conf_dir: Path) -> Optional[Path]:
    """
    Locates the .gbw to convert for the ESP analysis inside conf_dir
    (runs/<mol>/05_tddft/conf_XXX/). "tddft.gbw" is prioritized (standard name
    of that stage's job); if it does not exist, falls back to the most recent
    .gbw by mtime present in the directory.
    """
    preferred = conf_dir / "tddft.gbw"
    if preferred.exists():
        return preferred
    candidates = sorted(conf_dir.glob("*.gbw"), key=lambda p: p.stat().st_mtime, reverse=True)
    return candidates[0] if candidates else None


def _generate_molden_input(gbw_path: Path, esp_dir: Path) -> tuple[Optional[Path], str]:
    """
    Runs `orca_2mkl <base> -molden` (cwd = .gbw directory) to generate
    <base>.molden.input, and moves it to esp_dir to avoid cluttering 05_tddft/.

    Returns (path_to_molden_input | None, warning_message).
    """
    base = gbw_path.stem  # e.g. "tddft" from "tddft.gbw"
    orca_2mkl_bin = collect_core._resolve_orca_2mkl_bin()
    try:
        proc = subprocess.run(
            [orca_2mkl_bin, base, "-molden"],
            capture_output=True, text=True, encoding="utf-8", errors="replace",
            timeout=collect_core.ORCA_2MKL_TIMEOUT,
            cwd=str(gbw_path.parent),
        )
    except subprocess.TimeoutExpired:
        return None, f"orca_2mkl timeout (>{collect_core.ORCA_2MKL_TIMEOUT}s) on {gbw_path.name}"
    except FileNotFoundError:
        return None, (f"orca_2mkl not found at {orca_2mkl_bin} -- set "
                      f"MAAQC_ORCA_2MKL to its full path, or put it on PATH")

    molden_src = gbw_path.parent / f"{base}.molden.input"
    if proc.returncode != 0 or not molden_src.exists():
        return None, (f"orca_2mkl returned code {proc.returncode} or did not generate "
                       f"{molden_src.name}. stderr: {proc.stderr[:300]}")

    esp_dir.mkdir(exist_ok=True)
    molden_dst = esp_dir / molden_src.name
    try:
        molden_src.replace(molden_dst)
    except OSError as exc:
        return None, f"Could not move {molden_src} -> {molden_dst}: {exc}"

    return molden_dst, ""


def _find_extrema_export(esp_dir: Path) -> Optional[Path]:
    """Locates the surface extrema file exported by Multiwfn (if it exists)."""
    for pattern in ("*extrem*", "*CPs*", "surfanalysis*.txt", "surfanalysis*.pdb"):
        hits = sorted(esp_dir.glob(pattern))
        if hits:
            return hits[0]
    return None


def _parse_multiwfn_esp_log(log_text: str) -> dict:
    """
    Extracts from the Multiwfn log the quantitative surface ESP summary
    block that is printed automatically after "Start analysis now!".

    Tolerant of minor format variations between versions (loose regexes);
    any field not found is left as None without aborting the parsing of the
    others -- same defensive criterion as the rest of the script's parsers.
    """
    result = {
        "ESP_min_kcal": None, "ESP_max_kcal": None,
        "area_total_ang2": None, "area_pos_ang2": None, "area_neg_ang2": None,
        "avg_kcal": None, "variance_kcal2": None,
        "MPI_kcal": None, "nu": None, "pi_kcal2": None,
        "ok": False, "warning": "",
    }
    if not log_text or ("Minimal value" not in log_text and "Global surface" not in log_text):
        result["warning"] = ("ESP summary block not detected in the Multiwfn log "
                              "(check the full log and adjust the menu if the version differs)")
        return result

    def _grab(pattern: str) -> Optional[float]:
        m = re.search(pattern, log_text)
        if not m:
            return None
        try:
            return float(m.group(1))
        except (ValueError, IndexError):
            return None

    # Multiwfn usually reports in a.u. and, in parentheses, in kcal/mol —
    # we prioritize kcal/mol for consistency with the rest of the script.
    # Patterns anchored to the exact labels of the "Summary of surface
    # analysis" block of Multiwfn 2026.6 (min/max without parentheses, rest in kcal/mol
    # in parentheses).
    result["ESP_min_kcal"] = (
        _grab(r"Minimal value:\s*([-\d.]+)\s*kcal/mol")
        or _grab(r"Minimal value[^\n]*?\(\s*([-\d.]+)\s*kcal/mol\s*\)")
    )
    result["ESP_max_kcal"] = (
        _grab(r"Maximal value:\s*([-\d.]+)\s*kcal/mol")
        or _grab(r"Maximal value[^\n]*?\(\s*([-\d.]+)\s*kcal/mol\s*\)")
    )
    result["area_total_ang2"] = _grab(r"Overall surface area[^\n]*?\(\s*([\d.]+)\s*Angstrom")
    result["area_pos_ang2"]   = _grab(r"Positive surface area[^\n]*?\(\s*([\d.]+)\s*Angstrom")
    result["area_neg_ang2"]   = _grab(r"Negative surface area[^\n]*?\(\s*([\d.]+)\s*Angstrom")
    result["avg_kcal"]        = _grab(r"Overall average value[^\n]*?\(\s*([-\d.]+)\s*kcal/mol\s*\)")
    result["variance_kcal2"]  = _grab(r"Overall variance \(sigma\^2_tot\):[^\n]*?\(\s*([-\d.]+)\s*\(kcal/mol\)\^2")
    result["nu"]              = _grab(r"Balance of charges \(nu\):\s*([-\d.]+)")
    result["MPI_kcal"]        = _grab(r"\(MPI\):[^\n]*?\(\s*([-\d.]+)\s*kcal/mol")
    result["pi_kcal2"]        = _grab(r"\(Pi\):[^\n]*?\(\s*([-\d.]+)\s*kcal/mol")

    # Minimal success: at least the surface min/max pair (the original data
    # we wanted to obtain without the process getting stuck).
    result["ok"] = result["ESP_min_kcal"] is not None or result["ESP_max_kcal"] is not None
    if not result["ok"]:
        result["warning"] = ("Could not extract ESP_min/ESP_max from the log -- check the output "
                              "format of this Multiwfn version and adjust the regex "
                              "patterns in _parse_multiwfn_esp_log().")
    return result


def run_multiwfn_esp_on_conf(conf_dir: Path) -> dict:
    """
    Runs the full ESP/Multiwfn flow for a single conformer:
      1. Locates the .gbw of the TDDFT stage.
      2. orca_2mkl -> .molden.input (in conf_dir/esp_multiwfn/)
      3. Multiwfn with the pre-built batch, via subprocess.run(input=...)
      4. Parses the log looking for the quantitative summary block.

    Does not interrupt the pipeline if something fails: returns a dict with "ok": False and
    "warning" describing the problem, same as run_goodvibes_on_mol().
    """
    null_entry = {
        "ESP_min_kcal": None, "ESP_max_kcal": None,
        "area_total_ang2": None, "area_pos_ang2": None, "area_neg_ang2": None,
        "avg_kcal": None, "variance_kcal2": None,
        "MPI_kcal": None, "nu": None, "pi_kcal2": None,
        "ok": False, "log_path": None, "extrema_path": None, "warning": "",
    }

    gbw_path = _find_esp_wavefunction(conf_dir)
    if gbw_path is None:
        null_entry["warning"] = f"Could not find .gbw in {conf_dir}"
        return null_entry

    esp_dir = conf_dir / core.ESP_SUBDIR
    # Reuse a valid previous log (newer than the .gbw) instead of recomputing.
    old_log = esp_dir / "multiwfn_esp.log"
    if old_log.exists() and old_log.stat().st_mtime > gbw_path.stat().st_mtime:
        parsed = _parse_multiwfn_esp_log(old_log.read_text(encoding="utf-8", errors="replace"))
        if parsed["ok"]:
            parsed["log_path"] = old_log
            parsed["extrema_path"] = _find_extrema_export(esp_dir)
            return parsed

    molden_path, warn = _generate_molden_input(gbw_path, esp_dir)
    if molden_path is None:
        null_entry["warning"] = warn
        return null_entry

    batch = _build_multiwfn_esp_batch()

    # OMP_NUM_THREADS controls Multiwfn's internal parallelization for the
    # ESP surface analysis. MKL/OpenBLAS are set to 1 to avoid
    # core oversubscription (same criterion as the rest of the
    # reference environment pipeline).
    multiwfn_env = os.environ.copy()
    multiwfn_env["OMP_NUM_THREADS"] = str(collect_core.MULTIWFN_NTHREADS)
    multiwfn_env["MKL_NUM_THREADS"] = "1"
    multiwfn_env["OPENBLAS_NUM_THREADS"] = "1"

    multiwfn_bin = collect_core._resolve_multiwfn_bin()
    try:
        proc = subprocess.run(
            [multiwfn_bin, str(molden_path), "-nt", str(collect_core.MULTIWFN_NTHREADS)],
            input=batch,
            capture_output=True, text=True, encoding="utf-8", errors="replace",
            timeout=collect_core.MULTIWFN_TIMEOUT,
            cwd=str(esp_dir),
            env=multiwfn_env,
        )
    except subprocess.TimeoutExpired as exc:
        # Even if the timeout has expired, we save what managed to
        # be produced in stdout to be able to diagnose the point of blockage.
        log_path = esp_dir / "multiwfn_esp.log"
        partial = exc.stdout if isinstance(exc.stdout, str) else ""
        if partial:
            log_path.write_text(partial, encoding="utf-8", errors="replace")
        null_entry["warning"] = (
            f"Multiwfn timeout (>{collect_core.MULTIWFN_TIMEOUT}s) on {molden_path.name}. "
            f"{'Partial log at ' + str(log_path) if partial else 'No output captured.'}"
        )
        return null_entry
    except FileNotFoundError:
        null_entry["warning"] = (f"Multiwfn not found at {multiwfn_bin} -- "
                                 f"set MAAQC_MULTIWFN to its full path, or put "
                                 f"it on PATH")
        return null_entry

    log_path = esp_dir / "multiwfn_esp.log"
    log_path.write_text(proc.stdout + "\n\n[stderr]\n" + proc.stderr, encoding="utf-8", errors="replace")

    parsed = _parse_multiwfn_esp_log(proc.stdout)
    parsed["log_path"] = log_path
    parsed["extrema_path"] = _find_extrema_export(esp_dir) if parsed["ok"] else None
    if not parsed["ok"] and not parsed["warning"]:
        parsed["warning"] = f"See the full log at {log_path}"
    return parsed


def run_multiwfn_esp_on_mol(mol_name: str) -> dict[str, dict]:
    """
    Runs the ESP/Multiwfn analysis on all conformers of
    runs/<mol>/05_tddft/conf_*/.

    Returns dict conf_id -> result (see run_multiwfn_esp_on_conf). A
    conformer that fails does not interrupt the rest, same as in GoodVibes.
    """
    mol_dir   = config.RC_WORK_ROOT / mol_name
    tddft_dir = mol_dir / core.ESP_SOURCE_SUBDIR

    if not tddft_dir.exists():
        warnings.warn(f"[Multiwfn/ESP] {tddft_dir} does not exist — skipping {mol_name}.")
        return {}

    conf_dirs = collect_core._ensemble_conf_dirs(tddft_dir, "tddft.gbw")
    if not conf_dirs:
        warnings.warn(f"[Multiwfn/ESP] No conf_* subdirectories in {tddft_dir}.")
        return {}

    multiwfn_bin = collect_core._resolve_multiwfn_bin()
    if not Path(multiwfn_bin).exists():
        warnings.warn(f"[Multiwfn/ESP] Could not find the binary at {multiwfn_bin} "
                      f"-- set MAAQC_MULTIWFN to its full path, or put it on PATH.")
        return {c.name: {"ok": False, "warning": f"Multiwfn not available at {multiwfn_bin}"}
                for c in conf_dirs}
    orca_2mkl_bin = collect_core._resolve_orca_2mkl_bin()
    if not Path(orca_2mkl_bin).exists():
        warnings.warn(f"[Multiwfn/ESP] Could not find orca_2mkl at {orca_2mkl_bin} "
                      f"-- set MAAQC_ORCA_2MKL to its full path, or put it on PATH.")
        return {c.name: {"ok": False, "warning": f"orca_2mkl not available at {orca_2mkl_bin}"}
                for c in conf_dirs}

    print(f"  [Multiwfn/ESP] {len(conf_dirs)} conformer(s) in {tddft_dir}")

    with ThreadPoolExecutor(max_workers=collect_core.MULTIWFN_PARALLEL) as pool:
        futs = {c.name: pool.submit(run_multiwfn_esp_on_conf, c) for c in conf_dirs}
        for conf_id, fut in futs.items():
            res = fut.result()
            print(f"    · {conf_id} ... " + ("OK" if res["ok"] else f"SKIPPED ({res['warning'][:80]})"),
                  flush=True)

    return {conf_id: fut.result() for conf_id, fut in futs.items()}


def compute_esp_summary_df(df_conf: core.pd.DataFrame,
                            esp_results: dict[str, dict]) -> core.pd.DataFrame:
    """
    Builds the ESP/Multiwfn summary DataFrame. If df_conf (from collect_results)
    carries boltz_* columns, a merge by conformer is done to be able to cross
    ESP extrema with the Boltzmann population of each conformer.
    """
    rows = []
    known = (list(df_conf["conformer"])
             if df_conf is not None and not df_conf.empty and "conformer" in df_conf.columns
             else [])
    for conf_id, res in esp_results.items():
        row = {"conformer": collect_core._canon_conf_id(conf_id, known)}  # conf_6 ≡ conf_006
        row.update({k: v for k, v in res.items()
                     if k not in ("log_path", "extrema_path")})
        row["log_path"]     = str(res.get("log_path") or "")
        row["extrema_path"] = str(res.get("extrema_path") or "")
        rows.append(row)

    df = core.pd.DataFrame(rows)
    if df.empty:
        return df

    if df_conf is not None and not df_conf.empty and "conformer" in df_conf.columns:
        boltz_cols = [c for c in df_conf.columns if c.startswith("boltz_")]
        if boltz_cols:
            df = df.merge(df_conf[["conformer"] + boltz_cols], on="conformer", how="left")

    return df


def print_esp_summary(df_esp: core.pd.DataFrame, mol_name: str):
    print(f"\n{chr(9472)*74}")
    print(f"  SURFACE ESP (Multiwfn) -- {mol_name}")
    print(f"{chr(9472)*74}")

    if df_esp.empty:
        print("  No ESP results available (see warnings above).")
        return

    n_ok = int(df_esp["ok"].sum()) if "ok" in df_esp.columns else 0
    print(f"  Conformers with successful analysis: {n_ok}/{len(df_esp)}")

    cols = [c for c in ("conformer", "ESP_min_kcal", "ESP_max_kcal",
                         "area_total_ang2", "avg_kcal", "MPI_kcal", "ok")
            if c in df_esp.columns]
    print(df_esp[cols].to_string(index=False))


def export_esp_results(df_esp: core.pd.DataFrame, mol_name: str, fmt: str):
    if df_esp.empty:
        return
    mol_dir = config.RC_WORK_ROOT / mol_name
    if fmt in ("csv", "both"):
        out = mol_dir / "esp_multiwfn_summary.csv"
        df_esp.to_csv(out, index=False)
        print(f"  ESP CSV -> {out}")
    if fmt in ("xlsx", "both"):
        xlsx_path = mol_dir / f"{mol_name}_results.xlsx"
        mode = "a" if xlsx_path.exists() else "w"
        kw   = {"if_sheet_exists": "replace"} if mode == "a" else {}
        try:
            with core.pd.ExcelWriter(xlsx_path, engine="openpyxl", mode=mode, **kw) as w:
                df_esp.to_excel(w, sheet_name="ESP_Multiwfn", index=False)
            print(f"  ESP -> {xlsx_path} (sheet: ESP_Multiwfn)")
        except Exception as exc:
            warnings.warn(f"[ESP export] {exc}")
            runtime._PARTIAL_FAILURES += 1


# ═══════════════════════════════════════════════════════════════════════════════
#  ADC(2) MODULE — λ_max extraction and comparison with TD-DFT
# ═══════════════════════════════════════════════════════════════════════════════
#
#  Background:
#  ADC(2) (Algebraic Diagrammatic Construction, second order) is an
#  ab initio method for excited states more accurate than TD-DFT but also
#  more expensive. The systematic comparison between λ_max(TD-DFT) and λ_max(ADC2)
#  allows evaluating whether the functional error is systematic (constant
#  shift) and whether it can be empirically corrected by applying a Δλ = λ_TDDFT - λ_ADC2
#  as for the TD-DFT UV-Vis spectrum.
#
#  Expected file structure:
#    runs/<mol>/07_adc2/conf_<id>/adc2.out
#
#  For each conformer ONE root is parsed (nroots 1), extracting:
#    - E_eV     : vertical excitation energy (eV)
#    - wl_nm    : wavelength (nm)
#    - fosc     : oscillator strength (from the LEFT-RIGHT block, the most balanced)
#
#  Then the Boltzmann-averaged ADC2 λ_max is computed as for TDDFT and
#  compared state by state with the TDDFT λ_max.
#
# ═══════════════════════════════════════════════════════════════════════════════


def parse_adc2_excitations(adc2_out: Path) -> list[dict]:
    """
    Extracts the excitation(s) from the ADC(2) block of an ORCA 6 output.

    Looks for the "ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS"
    block of the LEFT-RIGHT spectrum (the most balanced of the three that ORCA
    prints for ADC2: RIGHT, LEFT and LEFT-RIGHT). If it does not find the LEFT-RIGHT
    block, uses the RIGHT block as a fallback.

    Data line format (ORCA 6):
        0-1A  ->  1-1A    3.464792   27945.4   357.8   0.416153266   ...

    Returns a list of dicts with:
        state      : int  — root number (1, 2, …)
        E_eV       : float — excitation energy (eV)
        E_cm1      : float — energy in cm⁻¹
        wl_nm      : float — wavelength (nm)
        fosc       : float — oscillator strength (LEFT-RIGHT if available)
        fosc_right : float — RIGHT oscillator strength (always available)
        fosc_left  : float — LEFT oscillator strength (if available)
        source     : str  — which block was used as the main fosc
    """
    if not adc2_out.exists():
        return []
    if not orca_out.check_success(adc2_out):   # truncated ADC(2): partial tables are not reliable
        return []

    try:
        text = adc2_out.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return []

    lines = text.splitlines()

    # Pattern for excitation lines of the absorption block:
    # "  0-1A  ->  1-1A    3.464792   27945.4   357.8   0.416153266  ..."
    pat_line = re.compile(
        r"^\s*(\d+)-\S+\s*->\s*(\d+)-\S+\s+"   # initial_root -> final_root
        r"([\d.]+)\s+"                           # E_eV
        r"([\d.]+)\s+"                           # E_cm-1
        r"([\d.]+)\s+"                           # wl_nm
        r"([\d.]+)"                              # fosc
    )

    # Look for the three absorption blocks that ADC2 prints.
    # ORCA 6 prints them in this order: RIGHT, LEFT, LEFT-RIGHT.
    # Each block is preceded by its title and the column header.
    block_tags = {
        "right":      "SPECTRUM FOR RIGHT TRANSITION MOMENTS",
        "left":       "SPECTRUM FOR LEFT TRANSITION MOMENTS",
        "left_right": "SPECTRUM FOR LEFT-RIGHT TRANSITION MOMENTS",
    }
    # The absorption data line comes after the "---" separator and the header;
    # we mark the start of the block with "ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC"
    abs_header = "ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS"

    # Collect excitations by block type
    collected: dict[str, list[dict]] = {"right": [], "left": [], "left_right": []}

    current_block: Optional[str] = None
    in_abs_block   = False

    for line in lines:
        # Detect which transition moment block we entered
        for key, tag in block_tags.items():
            if tag in line:
                current_block = key
                in_abs_block  = False
                break

        # Inside the correct block, wait for the absorption header
        if current_block and not in_abs_block and abs_header in line:
            in_abs_block = True
            continue

        if in_abs_block and current_block:
            m = pat_line.match(line)
            if m:
                root_final   = int(m.group(2))
                # The excited state is root_final (ORCA convention: "0->1" = S1)
                state_n = root_final if root_final > 0 else 1
                collected[current_block].append({
                    "state":  state_n,
                    "E_eV":   float(m.group(3)),
                    "E_cm1":  float(m.group(4)),
                    "wl_nm":  float(m.group(5)),
                    "fosc":   float(m.group(6)),
                })
            # Exit the block if we find a blank line followed by "---"
            # or the start of another block (will be detected in the outer loop)

    # Build the final list by joining the three blocks
    # Use LEFT-RIGHT as the main fosc; if missing, RIGHT.
    primary   = collected["left_right"] or collected["right"]
    right_map = {e["state"]: e["fosc"] for e in collected["right"]}
    left_map  = {e["state"]: e["fosc"] for e in collected["left"]}

    result = []
    for exc in primary:
        s = exc["state"]
        result.append({
            "state":      s,
            "E_eV":       exc["E_eV"],
            "E_cm1":      exc["E_cm1"],
            "wl_nm":      exc["wl_nm"],
            "fosc":       exc["fosc"],
            "fosc_right": right_map.get(s, float("nan")),
            "fosc_left":  left_map.get(s, float("nan")),
            "source":     "left_right" if collected["left_right"] else "right",
        })
    return result


def collect_adc2_results(mol_name: str) -> core.pd.DataFrame:
    """
    Collects all ADC(2) excitations from the conformers of a molecule.

    Expected structure:
        runs/<mol>/07_adc2/conf_<id>/adc2.out

    Returns a DataFrame with columns:
        conformer, state, E_eV, E_cm1, wl_nm, fosc, fosc_right, fosc_left, source
    Or an empty DataFrame if there are no files.
    """
    mol_dir   = config.RC_WORK_ROOT / mol_name
    adc2_dir  = mol_dir / core.ADC2_SUBDIR
    if not adc2_dir.exists():
        return core.pd.DataFrame()

    rows = []
    # canonical id = the one from 04_sp (to cross with boltz_*); conf_6 ≡ conf_006
    known_ids = [d.name for d in collect_core._ensemble_conf_dirs(mol_dir / core.SUBDIR_SP)]
    for conf_dir in collect_core._ensemble_conf_dirs(adc2_dir, "adc2.out"):
        conf_id  = collect_core._canon_conf_id(conf_dir.name, known_ids)
        adc2_out = conf_dir / "adc2.out"
        for exc in parse_adc2_excitations(adc2_out):
            rows.append({"conformer": conf_id, **exc})

    return core.pd.DataFrame(rows) if rows else core.pd.DataFrame()


def compute_adc2_lambda_max(
    df_adc2: core.pd.DataFrame,
    df_conf: core.pd.DataFrame,
    temp_label: str = "298K",
) -> Optional[float]:
    """
    Computes Boltzmann-averaged ADC(2) λ_max (same as in TDDFT).

    Uses the boltz_{temp_label} column of df_conf.
    Only considers the S1 state (state == 1).

    Returns λ_max in nm or None if there is not enough data.
    """
    if df_adc2.empty or df_conf.empty:
        return None

    col_b = f"boltz_{temp_label}"
    if col_b not in df_conf.columns:
        return None

    s1 = df_adc2[df_adc2["state"] == 1].copy()
    if s1.empty:
        return None

    s1 = s1.merge(df_conf[["conformer", col_b]], on="conformer", how="left")
    w  = s1[col_b].fillna(0)
    if w.sum() <= 0:
        return None

    return float((s1["wl_nm"] * w).sum() / w.sum())


# ─────────────────────────────────────────────
#  ADC2 vs TDDFT COMPARISON (ΔTDDFT-ADC2)
# ─────────────────────────────────────────────

def compare_adc2_tddft(
    mols: Optional[list[str]] = None,
    temp_label: str = "298K",
) -> core.pd.DataFrame:
    """
    Compares λ_max(TD-DFT) vs λ_max(ADC2) between protonation states.

    For each molecule available in runs/ that has both TD-DFT AND ADC2 data,
    computes:
        lambda_tddft_nm   : Boltzmann-averaged TD-DFT λ_max (nm)
        lambda_adc2_nm    : Boltzmann-averaged ADC2 λ_max (nm)
        delta_nm          : λ_TDDFT - λ_ADC2 (nm)
                            > 0 → TDDFT overestimates λ (redshift)
                            < 0 → TDDFT underestimates λ (blueshift)
        delta_eV          : conversion to eV  (positive Δ = TDDFT too low in energy)
        n_confs_adc2      : number of conformers with completed ADC2
        n_confs_tddft     : number of conformers with TDDFT available

    Also prints a systematicity analysis:
        - Is Δ constant between states? (std_delta → viable systematic correction)
        - Recommended empirical correction: shift = mean(Δ) ± std(Δ)

    Parameters
    ----------
    mols        : list of mol names (directories in runs/). None → all.
    temp_label  : temperature for the Boltzmann (default "298K").

    Returns a DataFrame with one row per molecule.
    """
    if mols is None:
        mols = sorted(p.name for p in config.RC_WORK_ROOT.iterdir()
                      if p.is_dir() and (p / core.SUBDIR_SP).exists())

    rows = []
    for mol in mols:
        # ── Load TDDFT ───────────────────────────────────────────────────
        try:
            df_conf, df_tddft = collect_core.collect_results(mol)
        except Exception as e:
            warnings.warn(f"[ADC2 vs TDDFT] {mol}: error loading TDDFT — {e}")
            runtime._PARTIAL_FAILURES += 1
            df_conf  = core.pd.DataFrame()
            df_tddft = core.pd.DataFrame()

        lmax_tddft: Optional[float] = None
        n_confs_tddft = 0
        if not df_tddft.empty and not df_conf.empty:
            lmax_tddft    = df_conf.attrs.get("lambda_max_boltz_298K") \
                            if temp_label == "298K" else \
                            _boltz_weighted_lmax(df_tddft, df_conf, temp_label)
            n_confs_tddft = int(df_tddft["conformer"].nunique())

        # ── Load ADC2 ────────────────────────────────────────────────────
        df_adc2      = collect_adc2_results(mol)
        lmax_adc2: Optional[float] = None
        n_confs_adc2 = 0
        if not df_adc2.empty and not df_conf.empty:
            lmax_adc2    = compute_adc2_lambda_max(df_adc2, df_conf, temp_label)
            n_confs_adc2 = int(df_adc2["conformer"].nunique())

        # ── Δ = TDDFT − ADC2 ──────────────────────────────────────────────
        delta_nm: Optional[float] = None
        delta_eV: Optional[float] = None
        if lmax_tddft is not None and lmax_adc2 is not None and lmax_adc2 > 0:
            delta_nm = lmax_tddft - lmax_adc2
            # eV conversion: E = hc/λ → ΔE ≈ -hc·Δλ/λ² (energy difference)
            # We compute it directly as an energy difference in eV:
            ev_tddft = 1239.84193 / lmax_tddft   # eV
            ev_adc2  = 1239.84193 / lmax_adc2    # eV
            delta_eV = ev_tddft - ev_adc2         # >0 → TDDFT underestimates E (redshift)

        rows.append({
            "molecule":        mol,
            "lambda_tddft_nm": lmax_tddft,
            "lambda_adc2_nm":  lmax_adc2,
            "delta_nm":        delta_nm,        # TDDFT − ADC2 in nm
            "delta_eV":        delta_eV,        # TDDFT − ADC2 in eV
            "n_confs_tddft":   n_confs_tddft,
            "n_confs_adc2":    n_confs_adc2,
        })

    return core.pd.DataFrame(rows)


def _boltz_weighted_lmax(
    df_tddft: core.pd.DataFrame,
    df_conf:  core.pd.DataFrame,
    temp_label: str,
) -> Optional[float]:
    """Helper: Boltzmann-averaged TDDFT λ_max at an arbitrary temperature."""
    col_b = f"boltz_{temp_label}"
    if col_b not in df_conf.columns:
        return None
    s1 = df_tddft[df_tddft["state"] == 1].copy()
    if s1.empty:
        return None
    s1 = s1.merge(df_conf[["conformer", col_b]], on="conformer", how="left")
    w  = s1[col_b].fillna(0)
    return float((s1["wavelength_nm"] * w).sum() / w.sum()) if w.sum() > 0 else None


def print_adc2_summary(df_adc2: core.pd.DataFrame, mol_name: str,
                       df_conf: core.pd.DataFrame):
    """Print the ADC2 excitation table of a molecule."""
    sep = "─" * 74
    print(f"\n{sep}")
    print(f"  ADC(2) EXCITATIONS — {mol_name}")
    print(sep)

    if df_adc2.empty:
        print(f"  No ADC2 data for '{mol_name}'.")
        print(f"  Expected path: runs/{mol_name}/{core.ADC2_SUBDIR}/conf_*/adc2.out")
        print(f"{sep}\n")
        return

    # S1 per conformer with Boltzmann weights
    col_b = "boltz_298K"
    s1 = df_adc2[df_adc2["state"] == 1].copy()
    if not s1.empty and not df_conf.empty and col_b in df_conf.columns:
        s1 = s1.merge(df_conf[["conformer", col_b]], on="conformer", how="left")
        disp_cols = ["conformer", "wl_nm", "E_eV", "fosc", col_b]
        disp_cols = [c for c in disp_cols if c in s1.columns]
        print("\n  ── S1 by conformer (ADC2, weighted 298 K) ──")
        print(s1[disp_cols].to_string(index=False,
              float_format=lambda x: f"{x:.4f}"))

    lmax = compute_adc2_lambda_max(df_adc2, df_conf, "298K")
    if lmax:
        print(f"\n  Boltzmann-averaged ADC2 λ_max (298 K, S1): {lmax:.1f} nm")

    n = df_adc2["conformer"].nunique()
    print(f"  Completed ADC2 conformers: {n}")
    print(f"{sep}\n")


def print_adc2_tddft_comparison(df_cmp: core.pd.DataFrame):
    """
    Prints the ADC2 vs TDDFT comparison table with systematicity analysis.
    """
    sep = "═" * 80
    print(f"\n{sep}")
    print("  ADC(2) vs TD-DFT COMPARISON — Boltzmann-averaged λ_max (298 K)")
    print(sep)

    if df_cmp.empty:
        print("  No data to compare.")
        return

    # ── Table by protonation state ──────────────────────────────────────────
    print(f"\n  {'Molecule':<25} {'λ_TDDFT(nm)':>12} {'λ_ADC2(nm)':>12} "
          f"{'Δ(nm)':>10} {'Δ(eV)':>10} {'N_ADC2':>7}")
    print(f"  {'─'*25} {'─'*12} {'─'*12} {'─'*10} {'─'*10} {'─'*7}")

    valid_rows = []
    for _, row in df_cmp.iterrows():
        tddft = row.get("lambda_tddft_nm")
        adc2  = row.get("lambda_adc2_nm")
        delta = row.get("delta_nm")
        devv  = row.get("delta_eV")
        n     = row.get("n_confs_adc2", 0)

        flag = ""
        if tddft is None or adc2 is None:
            flag = "  ⚠ incomplete data"

        print(f"  {row['molecule']:<25} "
              f"{'—':>12}" if tddft is None else
              f"  {row['molecule']:<25} {tddft:>12.1f}", end="")
        print(f" {adc2:>12.1f}" if adc2 is not None else f" {'—':>12}", end="")
        print(f" {delta:>+10.1f}" if delta is not None else f" {'—':>10}", end="")
        print(f" {devv:>+10.4f}" if devv is not None else f" {'—':>10}", end="")
        print(f" {int(n):>7}{flag}")

        if delta is not None:
            valid_rows.append(row)

    if not valid_rows:
        print("\n  No complete TDDFT+ADC2 pairs for systematicity analysis.")
        print(f"{sep}\n")
        return

    # ── Systematicity analysis ───────────────────────────────────────────────
    deltas_nm = [r["delta_nm"] for r in valid_rows]
    deltas_eV = [r["delta_eV"] for r in valid_rows]

    mean_nm = float(core.np.mean(deltas_nm))
    std_nm  = float(core.np.std(deltas_nm, ddof=1)) if len(deltas_nm) > 1 else 0.0
    mean_eV = float(core.np.mean(deltas_eV))
    std_eV  = float(core.np.std(deltas_eV, ddof=1)) if len(deltas_eV) > 1 else 0.0

    print("\n  ── Consistency of the TDDFT − ADC2 shift ──")
    print(f"  N valid pairs       : {len(deltas_nm)}")
    print(f"  Mean Δ (nm)           : {mean_nm:+.2f} ± {std_nm:.2f}")
    print(f"  Mean Δ (eV)           : {mean_eV:+.4f} ± {std_eV:.4f}")

    # Systematicity evaluation: if std < |mean|/3 the shift is systematic
    systematic = (std_nm < abs(mean_nm) / 3.0) if mean_nm != 0 else (std_nm < 2.0)

    if systematic and len(deltas_nm) > 1:
        direction = "redshift" if mean_nm > 0 else "blueshift"
        print(f"\n  ✓  SYSTEMATIC shift ({direction}):")
        print(f"     TD-DFT predicts λ_max {abs(mean_nm):.1f} nm more {direction.replace('shift','ed')}"
              f" than ADC2 (CV = {std_nm/abs(mean_nm)*100:.1f}%)")
        print("\n  ► Recommended empirical correction:")
        print(f"     λ_corr(nm) = λ_TDDFT(nm) − ({mean_nm:+.1f} nm)")
        print(f"     E_corr(eV) = E_TDDFT(eV) − ({mean_eV:+.4f} eV)")
        print(f"     Uncertainty: ±{std_nm:.1f} nm  (±{std_eV:.4f} eV)")
    elif len(deltas_nm) == 1:
        print("\n  ⚠  Only 1 pair: cannot assess systematicity.")
        print(f"     Observed shift: {mean_nm:+.1f} nm ({mean_eV:+.4f} eV)")
    else:
        print(f"\n  ⚠  NOT systematic shift (std/|mean| = "
              f"{std_nm/abs(mean_nm)*100:.1f}% > 33%).")
        print(f"     The empirical correction has high uncertainty (±{std_nm:.1f} nm).")
        print("     Consider reviewing geometries or expanding the conformational ensemble.")

    # ADC2 inter-states: relative comparison
    if len(valid_rows) > 1:
        lmax_adc2_vals = [r["lambda_adc2_nm"] for r in valid_rows]
        mols_valid     = [r["molecule"]        for r in valid_rows]
        print("\n  ── ADC2 λ_max comparison between protonation states ──")
        adc2_min  = min(lmax_adc2_vals)
        adc2_max  = max(lmax_adc2_vals)
        mol_min   = mols_valid[lmax_adc2_vals.index(adc2_min)]
        mol_max   = mols_valid[lmax_adc2_vals.index(adc2_max)]
        print(f"  ADC2 range: {adc2_min:.1f} – {adc2_max:.1f} nm")
        print(f"  State with the lowest ADC2 λ_max: {mol_min} ({adc2_min:.1f} nm)")
        print(f"  State with the highest ADC2 λ_max: {mol_max} ({adc2_max:.1f} nm)")

    print(f"\n{sep}\n")


def export_adc2_comparison(df_cmp: core.pd.DataFrame, fmt: str):
    """Exports the ADC2 vs TDDFT comparison table to CSV and/or XLSX."""
    if df_cmp.empty:
        return
    out = config.RC_WORK_ROOT / "comparison_adc2_tddft"
    if fmt in ("csv", "both"):
        df_cmp.to_csv(out.with_suffix(".csv"), index=False)
        print(f"  CSV ADC2 vs TDDFT → {out.with_suffix('.csv')}")
    if fmt in ("xlsx", "both"):
        df_cmp.to_excel(out.with_suffix(".xlsx"), index=False)
        print(f"  XLSX ADC2 vs TDDFT → {out.with_suffix('.xlsx')}")


def plot_adc2_tddft_comparison(df_cmp: core.pd.DataFrame,
                                dfs_conf: dict, dfs_tddft: dict,
                                sigma: float = 20.0,
                                x_range: tuple = (200, 500)):
    """
    Plots the ADC2 vs TDDFT comparison showing for each state:
      - TDDFT spectrum (Gaussian, normalized)
      - Vertical line λ_max TDDFT
      - Vertical line λ_max ADC2
      - Arrows showing the Δ shift

    Bottom panel: Δ(nm) bar by protonation state.
    """
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not available — skipping ADC2 plot")
        return

    if df_cmp.empty:
        return

    # Keep only rows with complete data
    valid = df_cmp.dropna(subset=["lambda_tddft_nm", "lambda_adc2_nm"])
    if valid.empty:
        print("  No TDDFT+ADC2 pairs to plot.")
        return

    palette = [
        "#4477AA", "#EE6677", "#228833", "#CCBB44",
        "#66CCEE", "#AA3377", "#BBBBBB"
    ]

    fig, axes = plt.subplots(
        2, 1, figsize=(11, 9),
        gridspec_kw={"height_ratios": [3, 1.2]}
    )
    ax_spec, ax_delta = axes

    x = core.np.linspace(x_range[0], x_range[1], 1500)

    for i, (_, row) in enumerate(valid.iterrows()):
        mol   = row["molecule"]
        color = palette[i % len(palette)]

        df_t = dfs_tddft.get(mol, core.pd.DataFrame())
        df_c = dfs_conf.get(mol, core.pd.DataFrame())

        # TDDFT spectrum
        if not df_t.empty and not df_c.empty:
            y = collect_core._build_spectrum(df_t, df_c, sigma, x, temp_label="298K")
            y_norm = y / y.max() if y.max() > 0 else y
            ax_spec.plot(x, y_norm, lw=1.8, alpha=0.7,
                         label=mol.replace("_", " "), color=color)

        # λ_max TDDFT
        lmax_td = row["lambda_tddft_nm"]
        ax_spec.axvline(lmax_td, color=color, lw=1.5, ls="--", alpha=0.85,
                        label=f"λ_TDDFT {mol.replace('_', ' ')} = {lmax_td:.0f} nm")

        # λ_max ADC2
        lmax_a2 = row["lambda_adc2_nm"]
        ax_spec.axvline(lmax_a2, color=color, lw=2.0, ls=":",
                        label=f"λ_ADC2  {mol.replace('_', ' ')} = {lmax_a2:.0f} nm")

        # Arrow TDDFT → ADC2
        y_arrow = 0.85 - i * 0.12
        if 0 < y_arrow < 1:
            ax_spec.annotate(
                "", xy=(lmax_a2, y_arrow), xytext=(lmax_td, y_arrow),
                arrowprops=dict(arrowstyle="<->", color=color, lw=1.4)
            )
            mid = (lmax_td + lmax_a2) / 2
            ax_spec.text(mid, y_arrow + 0.03,
                         f"Δ={row['delta_nm']:+.1f}nm",
                         ha="center", va="bottom", fontsize=8, color=color)

    ax_spec.set_xlabel("Wavelength (nm)", fontsize=12)
    ax_spec.set_ylabel("TD-DFT intensity (norm.)", fontsize=12)
    ax_spec.set_title(
        f"TD-DFT vs ADC(2) — λ_max by protonation state  "
        f"(σ = {sigma} nm, T = 298 K)", fontsize=12
    )
    # Compact legend: only the spectrum lines
    handles = [
        plt.Line2D([0], [0], color=palette[i % len(palette)], lw=1.8, alpha=0.7,
                   label=row["molecule"].replace("_", " "))
        for i, (_, row) in enumerate(valid.iterrows())
    ]
    handles += [
        plt.Line2D([0], [0], color="gray", lw=1.5, ls="--", label="λ_max TD-DFT"),
        plt.Line2D([0], [0], color="gray", lw=2.0, ls=":", label="λ_max ADC(2)"),
    ]
    ax_spec.legend(handles=handles, fontsize=8, loc="upper right")

    # Lower panel: Δ(nm) per state
    mols_bar  = valid["molecule"].tolist()
    delta_bar = valid["delta_nm"].tolist()
    colors_bar = [palette[i % len(palette)] for i in range(len(mols_bar))]
    y_pos = range(len(mols_bar))

    bars = ax_delta.barh(list(y_pos), delta_bar, color=colors_bar, alpha=0.85)
    ax_delta.axvline(0, color="black", lw=0.8, ls="-")

    # Add numeric value on each bar
    for bar, val in zip(bars, delta_bar):
        xpos = val + 0.3 if val >= 0 else val - 0.3
        ha   = "left" if val >= 0 else "right"
        ax_delta.text(xpos, bar.get_y() + bar.get_height() / 2,
                      f"{val:+.1f} nm", va="center", ha=ha, fontsize=9)

    ax_delta.set_yticks(list(y_pos))
    ax_delta.set_yticklabels([m.replace("_", " ") for m in mols_bar], fontsize=9)
    ax_delta.set_xlabel("Δλ = λ_TDDFT − λ_ADC2  (nm)", fontsize=11)
    ax_delta.set_title("TD-DFT vs ADC(2) shift  "
                       "[positive = TDDFT redshifted]", fontsize=10)

    plt.tight_layout()
    out_png = config.RC_WORK_ROOT / "comparison_adc2_tddft.png"
    plt.savefig(out_png, dpi=150)
    print(f"  ADC2 vs TDDFT plot saved to: {out_png}")
    plt.close()
