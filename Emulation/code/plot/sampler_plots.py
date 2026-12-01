import argparse
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import qmc

# Paths resolve relative to this file, not the cwd, so the script works from
# anywhere. sample.py lives in the sibling design/ folder.
CODE_DIR = Path(__file__).resolve().parent.parent            # Emulation/code
REPO_ROOT = CODE_DIR.parent.parent                            # rebound_emulation
ROOT = REPO_ROOT
sys.path.insert(0, str(CODE_DIR / "design"))                  # for `from sample import ...`

# Re-use the sampler code from Emulation/code/design/sample.py
from sample import SAMPLERS, generate_sample


def get_samples(method, parameters, n_scens):
    """Return (unit-cube sample, sample scaled to parameter bounds)."""
    names = list(parameters)
    lower = np.array([parameters[p][0] for p in names])
    upper = np.array([parameters[p][1] for p in names])

    unit = generate_sample(method, len(names), n_scens)
    scaled = qmc.scale(unit, lower, upper)

    # Match the integer treatment used when saving scenarios
    if "coal_phase_out" in names:
        scaled[:, names.index("coal_phase_out")] = np.round(
            scaled[:, names.index("coal_phase_out")]
        )
    return unit, scaled, lower, upper


def pairs_plot(data, names, lower, upper, title, out_path, bins=10):
    """
    R-style pairs plot:
      - diagonal: histogram of each parameter (flat = well stratified)
      - lower triangle: pairwise scatter plots
      - upper triangle: pairwise Pearson correlation
    All panels share the parameter bounds, so methods are directly comparable.
    """
    k = len(names)
    size = max(1.6 * k + 1, 5)
    fig, axes = plt.subplots(k, k, figsize=(size, size), squeeze=False)

    for i in range(k):          # row    -> y variable
        for j in range(k):      # column -> x variable
            ax = axes[i, j]

            if i == j:
                ax.hist(data[:, i], bins=bins, range=(lower[i], upper[i]),
                        color="steelblue", edgecolor="white")
                ax.set_xlim(lower[i], upper[i])
                ax.set_yticks([])
                ax.set_title(names[i], fontsize=8)
            elif i > j:
                ax.scatter(data[:, j], data[:, i], s=8, alpha=0.7,
                           color="steelblue", linewidths=0)
                ax.set_xlim(lower[j], upper[j])
                ax.set_ylim(lower[i], upper[i])
            else:
                r = np.corrcoef(data[:, j], data[:, i])[0, 1]
                ax.text(0.5, 0.5, f"r = {r:.2f}", ha="center", va="center",
                        fontsize=9, transform=ax.transAxes)
                ax.set_xticks([])
                ax.set_yticks([])

            # Only label the outer edges, like R's pairs()
            ax.tick_params(labelsize=6,
                           labelbottom=(i == k - 1),
                           labelleft=(j == 0 and i > 0))
            if i == k - 1:
                ax.set_xlabel(names[j], fontsize=8)
            if j == 0 and i > 0:
                ax.set_ylabel(names[i], fontsize=8)

    fig.suptitle(title, fontsize=12)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Pairs plots per sampling method.")
    parser.add_argument("--config", default=str(CODE_DIR / "config" / "config.json"))
    parser.add_argument("--methods", nargs="+", default=list(SAMPLERS),
                        choices=list(SAMPLERS))
    parser.add_argument("--outdir", default=None,
                        help="Output directory for the pairs plots. "
                             "Default: paths.code_data_outputs_dir from config.json.")
    args = parser.parse_args()

    config_path = ROOT / args.config
    with open(config_path) as f:
        config = json.load(f)

    # Build absolute paths from the modular config entries, from the root down:
    # repo_root -> main folders (code_dir / data_dir) -> code_* / data_* children.
    paths = config["paths"]
    code_dir_cfg = ROOT / paths["code_dir"]
    data_dir_cfg = ROOT / paths["data_dir"]

    def resolve_path(key):
        p = paths[key]
        if key.startswith("code_"):
            return code_dir_cfg / p
        if key.startswith("data_"):
            return data_dir_cfg / p
        return ROOT / p

    outdir = ROOT / args.outdir if args.outdir else resolve_path("code_data_outputs_dir")
    outdir.mkdir(parents=True, exist_ok=True)

    n_scens = config["n_scens"]
    parameters = config["parameters"]
    names = list(parameters)

    print(f"{'method':<8} {'centered discrepancy (lower = more uniform)'}")
    for method in args.methods:
        unit, scaled, lower, upper = get_samples(method, parameters, n_scens)

        out_path = outdir / f"pairs_{method}.png"
        pairs_plot(scaled, names, lower, upper,
                   f"{method.upper()} (n = {len(scaled)})", out_path)

        # Numeric companion to the plots: space-filling quality in the unit cube
        print(f"{method:<8} {qmc.discrepancy(unit):.3e}   -> {out_path}")


if __name__ == "__main__":
    main()