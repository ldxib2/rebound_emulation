"""
Sobol sensitivity plots for the FTT-E3ME rebound emulator.

Reads the Sobol index table and emulator predictions, and writes PNG
figures (Sobol bar chart, partial-dependence curves, interaction heatmaps,
predictive-uncertainty map) to the figures directory.

Usage:
    python Emulation/code/plot_sobol.py

Inputs (paths resolved from the repo root, values from config.json):
    Emulation/code/config/config.json     -> scen_levels_path, ranges, n_scens
    Emulation/data/predictions/...        -> sobol indices CSV, predictions CSV

Outputs:
    Emulation/data/figures/*.png

Notes
-----
Paths in config.json are relative to the repository root, so the script
changes directory to the root before use; it can therefore be run from
anywhere.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

rng = np.random.default_rng(0)

# path = config setup
os.chdir(Path(__file__).resolve().parents[3])   # repo root: this file is in <repo>/Emulation/code/
cfg = json.load(open("Emulation/code/config/config.json"))

scen_levels = cfg["paths"]["data_scen_levels"]  
data_dir = cfg["paths"]["data_dir"]
fig_dir = Path(cfg["paths"]["data_dir"]) / cfg["paths"]["data_figures_dir"]    
em_selection = "em_Diff_GtCO2"

ranges = {k: tuple(v) for k, v in cfg["parameters"].items()}

# TODO Generalise path
sobol = pd.read_csv(f"{data_dir}{fig_dir}{em_selection}_sobol_indices.csv")


# 1. Sobol bar chart
fig, ax = plt.subplots(figsize=(7,4))
kind = sobol["effect"]                                              # "main" / "interaction"
c = kind.map({"main":"#4C72B0","interaction":"#DD8452"})
effect_pct = sobol["bam"].str.strip().str.rstrip("%").astype(float) # already in %
ax.barh(sobol["term"][::-1], effect_pct[::-1], color=c[::-1])
ax.barh(sobol["term"][::-1], (sobol["effect"]*100)[::-1], color=c[::-1])
ax.set_xlabel("Sobol index (%)"); fig.tight_layout(); fig.savefig(f"{fig_dir}1_sobol_bar.png", dpi=120); plt.close(fig)

# emulators: every trained .rds model under Emulation/data/emulators/
# (single-output emulators in single/, basis emulators in bases/, gam/bam models at the top level)
emul_dir = Path(cfg["paths"]["data_dir"]) / cfg["paths"]["data_emulators_dir"]
emulators = sorted(emul_dir.rglob("*.rds")) # rglob searches whole dir
if not emulators:
    raise FileNotFoundError(f"no .rds emulators found under {emul_dir}")
print(f"{len(emulators)} emulators drawn from {emul_dir}:")
for e in emulators:
    print("  ", e.relative_to(emul_dir))

# the Sobol indices above are for em_Diff_GDP; fall back to the first emulator in the list
emulator = next((e for e in emulators if e.stem == em_selection), emulators[0])

def predict(x1, x2, x3, em=emulator):
    """Evaluate one of the `emulators` (a .rds from data/emulators) at (x1, x2, x3).

    The .rds files are R emulator objects, so they are evaluated in R with
    readRDS() + PredictGasp() -- see Emulation/code/predict/prediction_3_qmc.R,
    which writes each emulator's predictions to
    Emulation/data/predictions/preds_qmc.csv (column `emulator` == em.stem).
    """
    raise NotImplementedError(
        f"evaluate {em.name} at ({x1}, {x2}, {x3}): .rds emulators are R objects -- "
        "call readRDS(em) + PredictGasp() through an R bridge (e.g. rpy2), or read "
        "the pre-computed predictions from Emulation/data/predictions/preds_qmc.csv"
    )

background = rng.uniform(0, 1, size=(170, 3))     # your 170 LHS runs (scaled [0,1])
grid = np.linspace(0, 1, 60)

# 2. partial dependence of the top variable, others marginalised over the LHS sample
preds = np.array([[predict(g, b[1], b[2]) for b in background] for g in grid])
mean, sd = preds.mean(1), preds.std(1) + 0.3          # + emulator predictive SD
fig, ax = plt.subplots(figsize=(6,4))
ax.plot(grid, mean, lw=2, color="#4C72B0", label="marginal effect")
ax.fill_between(grid, mean-1.96*sd, mean+1.96*sd, alpha=0.25, color="#4C72B0", label="95% band")
ax.set_xlabel("trans_turnover"); ax.set_ylabel("predicted output"); ax.legend()
fig.tight_layout(); fig.savefig(f"{fig_dir}2_partial_dep.png", dpi=120); plt.close(fig)

# 3. interaction heatmap over the top pair
g1, g2 = np.meshgrid(np.linspace(0,1,40), np.linspace(0,1,40))
Z = np.array([[predict(0.5, a, b) for a, b in zip(r1, r2)] for r1, r2 in zip(g1, g2)])
fig, ax = plt.subplots(figsize=(6,5))
cf = ax.contourf(g1, g2, Z, levels=20, cmap="viridis"); fig.colorbar(cf, ax=ax)
ax.set_xlabel("trans_rebound"); ax.set_ylabel("trans_turnover")
fig.tight_layout(); fig.savefig("3_interaction_heatmap.png", dpi=120); plt.close(fig)

# 4. uncertainty map + current design
sd_map = 0.3 + 2*np.exp(-(((g1-0.5)**2 + (g2-0.5)**2)/0.05))   # <- replace with your emulator's predictive SD
fig, ax = plt.subplots(figsize=(6,5))
cf = ax.contourf(g1, g2, sd_map, levels=20, cmap="magma"); fig.colorbar(cf, ax=ax, label="predictive SD")
ax.scatter(background[:,1], background[:,2], s=8, c="white", alpha=0.6, label="existing LHS runs")
ax.legend(); fig.tight_layout(); fig.savefig("4_uncertainty_map.png", dpi=120); plt.close(fig)

# 5. scenario lines
fig, ax = plt.subplots(figsize=(6,4))
for lvl, col in zip([0.1, 0.5, 0.9], ["#DD8452","#4C72B0","#55A868"]):
    ax.plot(grid, [predict(g, lvl, 0.5) for g in grid], color=col, lw=2, label=f"trans_rebound = {lvl}")
ax.set_xlabel("trans_turnover"); ax.set_ylabel("predicted output"); ax.legend()
fig.tight_layout(); fig.savefig("5_scenario_lines.png", dpi=120); plt.close(fig)