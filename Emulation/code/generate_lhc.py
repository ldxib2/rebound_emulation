import json
import numpy as np
import pandas as pd
from scipy.stats import qmc

#--------------Reproducibility--------------

SEED = 31
np.random.seed(SEED)

#--------------Load Config File--------------

with open("config/config.json", "r") as f:
    config = json.load(f)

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

df.to_csv("data_outputs/lhc_scenarios(new).csv", index=False)
