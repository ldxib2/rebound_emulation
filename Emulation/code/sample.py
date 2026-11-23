import argparse
import json
import numpy as np
import pandas as pd
from scipy.stats import qmc

# -------------- Reproducibility --------------

SEED = 31
np.random.seed(SEED)

# -------------- Sampler Factory --------------

SAMPLERS = {
    "lhs": lambda d, seed, **kw: qmc.LatinHypercube(d=d, seed=seed),
    "sobol": lambda d, seed, **kw: qmc.Sobol(d=d, scramble=True, seed=seed),
    "halton": lambda d, seed, **kw: qmc.Halton(d=d, scramble=True, seed=seed),
}


def generate_sample(method, n_params, n_scens, seed=SEED):
    """Return an (n_scens, n_params) array of samples in [0, 1)."""
    method = method.lower()
    if method not in SAMPLERS:
        raise ValueError(
            f"Unknown sampling method '{method}'. Choose from: {list(SAMPLERS)}"
        )

    sampler = SAMPLERS[method](n_params, seed)

    if method == "sobol":
        # Sobol' sequences keep their balance properties only for n = 2^m.
        m = int(np.ceil(np.log2(n_scens)))
        if 2**m != n_scens:
            print(
                f"Note: Sobol' works best with a power-of-2 sample size. "
                f"Drawing 2^{m} = {2**m} points and keeping the first {n_scens}."
            )
            return sampler.random_base2(m=m)[:n_scens]
        return sampler.random_base2(m=m)

    return sampler.random(n=n_scens)


# -------------- Main --------------

def main():
    parser = argparse.ArgumentParser(description="Generate scenario samples.")
    parser.add_argument(
        "--method",
        choices=list(SAMPLERS),
        default=None,
        help="Sampling method (overrides config). Default: config value or 'lhs'.",
    )
    parser.add_argument("--config", default="config/config.json")
    args = parser.parse_args()

    # Load config
    with open(args.config, "r") as f:
        config = json.load(f)

    n_scens = config["n_scens"]
    parameters = config["parameters"]
    method = args.method or config.get("sampling_method", "lhs")

    param_names = list(parameters.keys())
    n_params = len(param_names)

    # Sample
    sample = generate_sample(method, n_params, n_scens)

    # Scale to bounds
    lower_bounds = np.array([parameters[p][0] for p in param_names])
    upper_bounds = np.array([parameters[p][1] for p in param_names])
    scaled_sample = qmc.scale(sample, lower_bounds, upper_bounds)

    # Integer-valued parameters
    if "coal_phase_out" in param_names:
        coal_idx = param_names.index("coal_phase_out")
        scaled_sample[:, coal_idx] = np.round(scaled_sample[:, coal_idx])

    # Save
    df = pd.DataFrame(scaled_sample, columns=param_names)
    if "coal_phase_out" in df.columns:
        df["coal_phase_out"] = df["coal_phase_out"].astype(int)
    df.insert(0, "scenario", range(1, n_scens + 1))

    out_path = f"data_outputs/{method}_scenarios.csv"
    df.to_csv(out_path, index=False)
    print(f"Saved {n_scens} scenarios ({method}) to {out_path}")


if __name__ == "__main__":
    main()