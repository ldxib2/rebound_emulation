import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import qmc

# Paths resolve relative to this file (Emulation/code/design/), not the cwd.
CODE_DIR = Path(__file__).resolve().parent.parent            # Emulation/code
REPO_ROOT = CODE_DIR.parent.parent                            # rebound_emulation
CONFIG_PATH = CODE_DIR / "config" / "config.json"

#--------------Reproducibility--------------

SEED = 31
np.random.seed(SEED)

#--------------Load Config File--------------

with open(CONFIG_PATH, "r") as f:
    config = json.load(f)

# Build absolute paths from the modular config entries, from the root down:
# repo_root -> main folders (code_dir / data_dir) -> code_* / data_* children.
paths = config["paths"]
CODE_DIR_CFG = REPO_ROOT / paths["code_dir"]
DATA_DIR_CFG = REPO_ROOT / paths["data_dir"]


def resolve_path(key):
    p = paths[key]
    if key.startswith("code_"):
        return CODE_DIR_CFG / p
    if key.startswith("data_"):
        return DATA_DIR_CFG / p
    return REPO_ROOT / p


OUT_DIR = resolve_path("code_data_outputs_dir")

n_scens = config["n_scens"]
parameters = config["parameters"]

param_names = list(parameters.keys())
n_params = len(param_names)

#--------------Latin Hyper Cube Sampling--------------

sampler = qmc.LatinHypercube(d=n_params, seed=SEED)
sample = sampler.random(n=n_scens)

#--------------Scale to Bounds--------------

lower_bounds = np.array([parameters[p][0] for p in param_names])
upper_bounds = np.array([parameters[p][1] for p in param_names])

scaled_sample = qmc.scale(sample, lower_bounds, upper_bounds)   

coal_idx = param_names.index("coal_phase_out")
scaled_sample[:, coal_idx] = np.round(scaled_sample[:, coal_idx]).astype(int)

#--------------Save Results--------------  

df = pd.DataFrame(scaled_sample, columns=param_names)

df.insert(0, "scenario", range(1, n_scens + 1))

OUT_DIR.mkdir(parents=True, exist_ok=True)
df.to_csv(OUT_DIR / "lhc_scenarios(new).csv", index=False)
