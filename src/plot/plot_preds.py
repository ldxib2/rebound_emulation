"""
Python plotting for the FTT-E3ME rebound emulator predictions.

Drop-in Python replacement for plot_sobol.py (which tried to call the R .rds
emulators directly and therefore could never run) plus the plots from
plots_all.ipynb. All emulator predictions are pre-computed in R by
Emulation/code/predict/predict_plot_grids.R; this script only reads CSVs and
draws -- no R bridge, no .rds access.

Usage:
    python Emulation/code/plot/plot_predictions.py [--emulator em_Diff_GDP]

Inputs (paths resolved from Emulation/code/config/config.json):
    Emulation/data/predictions/plot_pd_preds.csv        <- predict_plot_grids.R
    Emulation/data/predictions/plot_interaction_preds.csv
    Emulation/data/predictions/plot_scenario_preds.csv
    Emulation/data/predictions/preds_combined_fac.csv   (plots_all.ipynb input;
        falls back to predictions/plot_combined_preds.csv, see --combined-preds)
    Emulation/data/figures/<emulator>_*_sobol_indices.csv   (from sensitivity/gsa_gen.R)
    Emulation/data/scenarios/lhc_scenarios_rescaled.csv     (training design points)

Outputs (written to Emulation/data/figures/python/ so nothing existing is
overwritten):
    1_sobol_bar.png, 2_partial_dep.png, 3_interaction_heatmap.png,
    4_uncertainty_map.png, 5_scenario_lines.png   (the plot_sobol.py plots)
    emiss_gbl.png                                 (the plots_all.ipynb KDE plot)
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from scipy.stats import gaussian_kde

# Paths resolve relative to this file, not the cwd, so the script works from
# anywhere (same convention as sampler_plots.py).
CODE_DIR = Path(__file__).resolve().parent.parent      # Emulation/code
REPO_ROOT = CODE_DIR.parent.parent                     # repo root

# The three inputs varied on the plot grids -- KEEP IN SYNC with the KNOBS in
# Emulation/code/predict/predict_plot_grids.R
ACTIVE = ["trans_turnover", "trans_rebound", "heat_rebound"] #TODO gen. determine from
VAR_PD = ACTIVE[0]      # x-axis of the partial-dependence plot & scenario lines
VAR_MAP_X = ACTIVE[1]   # x-axis of the interaction heatmap / uncertainty map
VAR_MAP_Y = ACTIVE[0]   # y-axis of the interaction heatmap / uncertainty map

THEME = dict(axis=14, tick=12, strip=13, legend=12)


def resolve_path(paths: dict, key: str) -> Path:
    """Build an absolute path from a modular config.json 'paths' entry."""
    p = paths[key]
    if key.startswith("code_"):
        return REPO_ROOT / paths["code_dir"] / p
    if key.startswith("data_"):
        return REPO_ROOT / paths["data_dir"] / p
    return REPO_ROOT / p


def save(fig, outdir: Path, name: str, dpi: int = 120) -> None:
    out = outdir / name
    fig.savefig(out, dpi=dpi)
    plt.close(fig)
    print(f"saved {out}")


def load_emulator_preds(preds_dir: Path, filename: str, emulator: str) -> pd.DataFrame:
    """Read one of the plot_*.csv files and subset to one emulator (clear error
    if the emulator is missing, e.g. after restricting emulator_selections in R)."""
    df = pd.read_csv(preds_dir / filename)
    if emulator not in set(df["emulator"]):
        avail = sorted(df["emulator"].unique())
        raise ValueError(f"emulator '{emulator}' not found in {filename}; "
                         f"available emulators: {avail}")
    return df[df["emulator"] == emulator]


# ---- 1. Sobol bar chart (input CSV from sensitivity/gsa_gen.R) -----------------
def plot_sobol_bar(fig_dir: Path, emulator: str, outdir: Path) -> None:
    cands = sorted(fig_dir.glob(f"{emulator}_*_sobol_indices.csv"))
    if not cands:
        raise FileNotFoundError(
            f"no {emulator}_*_sobol_indices.csv in {fig_dir} - "
            "run sensitivity/gsa_gen.R first")
    sobol_csv = next((c for c in cands if "QMC" in c.name.upper()), cands[0])
    print(f"sobol indices: {sobol_csv}")
    sobol = pd.read_csv(sobol_csv)

    # the CSV stores shares as percent strings (" 95.0%") in the model column
    val_col = "bam" if "bam" in sobol.columns else "mean"
    kind_col = "effect" if "effect" in sobol.columns else "kind"
    sobol["value"] = (sobol[val_col].astype(str).str.strip()
                      .str.rstrip("%").astype(float))
    colors = sobol[kind_col].map({"main": "#4C72B0",
                                  "interaction": "#DD8452"}).fillna("#4C72B0")

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.barh(sobol["term"][::-1], sobol["value"][::-1], color=colors[::-1])
    ax.set_xlabel("Sobol index (%)")
    fig.tight_layout()
    save(fig, outdir, "1_sobol_bar.png")


# ---- 2. partial dependence of the top variable ---------------------------------
def plot_partial_dependence(preds_dir: Path, emulator: str, outdir: Path) -> None:
    df = load_emulator_preds(preds_dir, "plot_pd_preds.csv", emulator)
    g = df.groupby("grid_value")
    mean = g["prediction"].mean()
    # total predictive SD = spread across the background sample + emulator SD
    sd = np.sqrt(g["prediction"].var(ddof=1).fillna(0.0)
                 + g["pred_sd"].apply(lambda s: float(np.mean(np.square(s)))))
    grid = mean.index.to_numpy(float)

    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(grid, mean.to_numpy(), lw=2, color="#4C72B0", label="marginal effect")
    ax.fill_between(grid, (mean - 1.96 * sd).to_numpy(),
                    (mean + 1.96 * sd).to_numpy(), alpha=0.25,
                    color="#4C72B0", label="95% band")
    ax.set_xlabel(VAR_PD)
    ax.set_ylabel("predicted output")
    ax.legend()
    fig.tight_layout()
    save(fig, outdir, "2_partial_dep.png")


# ---- 3./4. 2-D grid plots (interaction heatmap & uncertainty map) -------------
def plot_grid(preds_dir: Path, emulator: str, outdir: Path, *,
              value: str, cmap: str, name: str, cbar_label: str | None = None,
              scatter: pd.DataFrame | None = None) -> None:
    df = load_emulator_preds(preds_dir, "plot_interaction_preds.csv", emulator)
    piv = df.pivot_table(index=VAR_MAP_Y, columns=VAR_MAP_X, values=value)
    g1, g2 = np.meshgrid(piv.columns.to_numpy(float), piv.index.to_numpy(float))

    fig, ax = plt.subplots(figsize=(6, 5))
    cf = ax.contourf(g1, g2, piv.to_numpy(), levels=20, cmap=cmap)
    fig.colorbar(cf, ax=ax, label=cbar_label)
    if scatter is not None:
        ax.scatter(scatter[VAR_MAP_X], scatter[VAR_MAP_Y], s=8, c="white",
                   alpha=0.6, label="existing LHS runs")
        ax.legend()
    ax.set_xlabel(VAR_MAP_X)
    ax.set_ylabel(VAR_MAP_Y)
    fig.tight_layout()
    save(fig, outdir, name)


# ---- 5. scenario lines ----------------------------------------------------------
def plot_scenario_lines(preds_dir: Path, emulator: str, outdir: Path) -> None:
    df = load_emulator_preds(preds_dir, "plot_scenario_preds.csv", emulator)

    fig, ax = plt.subplots(figsize=(6, 4))
    for lvl, col in zip(sorted(df["reb_level"].unique()),
                        ["#DD8452", "#4C72B0", "#55A868"]):
        s = df[df["reb_level"] == lvl].sort_values("grid_value")
        ax.plot(s["grid_value"], s["prediction"], color=col, lw=2,
                label=f"{VAR_MAP_X} = {lvl}")
    ax.set_xlabel(VAR_PD)
    ax.set_ylabel("predicted output")
    ax.legend()
    fig.tight_layout()
    save(fig, outdir, "5_scenario_lines.png")


# ---- 6. emissions KDE plot from plots_all.ipynb --------------------------------
def plot_emissions_kde(combined_csv: Path, outdir: Path,
                       name: str = "emiss_gbl.png") -> None:
    df = pd.read_csv(combined_csv, low_memory=False)

    # rebound inputs are obsolete for the no-rebound emulators (as in the notebook)
    reb_cols = ["trans_rebound", "heat_rebound"]
    df.loc[df["emulator"].str.contains("No_RB", na=False), reb_cols] = np.nan
    # drop mixed rebound/turnover combinations
    df = df[~df["combined"].str.contains("Mixed", na=False)]
    # same subset as the notebook: No_RB vs RB GtCO2, fast transition, non-mixed
    ems = ["em_No_RB_GtCO2", "em_RB_GtCO2"]
    combinations = ["Low rebound - Low turnover", "High rebound - High turnover"]
    df = df[df["emulator"].isin(ems)
            & df["combined"].isin(combinations)
            & (df["pw_transition_tri"] == "Fast transition")
            & df["reb_turn_tri"].isna()]

    if df.empty:
        missing = [e for e in ems if e not in set(pd.read_csv(combined_csv, usecols=["emulator"])["emulator"])]
        print(f"emissions KDE: no rows left after filtering {combined_csv.name}"
              + (f" (missing emulators: {missing} - check emulator_selections in "
                 "predict_plot_grids.R)" if missing else "")
              + " - skipping")
        return

    palette = matplotlib.colormaps["magma"](np.linspace(0.1, 0.9, 9))  # sns "magma", 9
    levels = list(dict.fromkeys(df["combined"].tolist()))

    fig, ax = plt.subplots(figsize=(10, 8))
    for i, lvl in enumerate(levels):
        grp = df.loc[df["combined"] == lvl, "prediction"].dropna().to_numpy(float)
        if grp.size < 2 or np.std(grp) == 0:
            continue
        color = palette[i % len(palette)]
        xs = np.linspace(grp.min(), grp.max(), 200)
        ys = gaussian_kde(grp)(xs)
        ax.plot(xs, ys, color=color, alpha=0.5, label=lvl)
        ax.fill_between(xs, ys, alpha=0.3, color=color)
        ax.axvline(grp.mean(), color=color, linestyle="--", linewidth=0.8)

    ax.set_title("Fast transition", fontsize=THEME["strip"])
    ax.set_xlabel(r"Emissions Levels (GtCO$_2$ cumulative)",
                  fontsize=THEME["axis"], fontweight="bold")
    ax.set_ylabel("Density", fontsize=THEME["axis"], fontweight="bold")
    for label in ax.get_xticklabels():
        label.set_fontsize(THEME["tick"])
        label.set_fontweight("bold")
        label.set_rotation(45)
        label.set_ha("right")
    for label in ax.get_yticklabels():
        label.set_fontsize(THEME["tick"])

    handles = [mpatches.Patch(color=palette[i % len(palette)], label=lbl, alpha=0.5)
               for i, lbl in enumerate(levels)]
    fig.legend(handles=handles, loc="lower center", ncol=2,
               fontsize=THEME["legend"], title="Rebound level",
               title_fontsize=THEME["legend"], bbox_to_anchor=(0.5, 0))
    fig.tight_layout(rect=[0, 0.06, 1, 1])
    save(fig, outdir, name, dpi=100)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--emulator", default="em_Diff_GDP",
                    help="emulator to plot (default: em_Diff_GDP, matching the "
                         "default Sobol-index CSV); must exist in both the plot_*.csv "
                         "files and a figures/<emulator>_*_sobol_indices.csv")
    ap.add_argument("--combined-preds", default=None,
                    help="CSV with combined scenario predictions + policy factors for "
                         "the emissions KDE. Default: predictions/preds_combined_fac.csv "
                         "if present, else predictions/plot_combined_preds.csv")
    args = ap.parse_args()

    with open(CODE_DIR / "config" / "config.json") as f:
        cfg = json.load(f)
    paths = cfg["paths"]
    preds_dir = resolve_path(paths, "data_predictions_dir")
    fig_dir = resolve_path(paths, "data_figures_dir")
    scen_levels = resolve_path(paths, "data_scen_levels")
    scen_rescaled = scen_levels.with_name(scen_levels.stem + "_rescaled.csv")

    # all plots go to a new subfolder so no existing figure is overwritten
    outdir = fig_dir / "python"
    outdir.mkdir(parents=True, exist_ok=True)

    for f in ["plot_pd_preds.csv", "plot_interaction_preds.csv", "plot_scenario_preds.csv"]:
        if not (preds_dir / f).exists():
            raise FileNotFoundError(
                f"{preds_dir / f} not found - run first:\n"
                f"  Rscript Emulation/code/predict/predict_plot_grids.R")

    plot_sobol_bar(fig_dir, args.emulator, outdir)
    plot_partial_dependence(preds_dir, args.emulator, outdir)
    plot_grid(preds_dir, args.emulator, outdir,
              value="prediction", cmap="viridis",
              name="3_interaction_heatmap.png")
    lhc = pd.read_csv(scen_rescaled)   # training design points for the overlay
    plot_grid(preds_dir, args.emulator, outdir,
              value="pred_sd", cmap="magma", name="4_uncertainty_map.png",
              cbar_label="predictive SD", scatter=lhc)
    plot_scenario_lines(preds_dir, args.emulator, outdir)

    combined = (Path(args.combined_preds) if args.combined_preds
                else preds_dir / "preds_combined_fac.csv")
    if not combined.exists():
        combined = preds_dir / "plot_combined_preds.csv"
    if combined.exists():
        plot_emissions_kde(combined, outdir)
    else:
        print(f"combined predictions not found ({combined}) - skipping the "
              "emissions KDE; run predict_plot_grids.R with make_combined = TRUE "
              "or pass --combined-preds")


if __name__ == "__main__":
    main()
