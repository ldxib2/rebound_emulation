import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy import stats
from src.data_loader import load_csv

def smooth_kde(values, pad=0.15):
    x = np.asarray(values, dtype=float)
    kde = stats.gaussian_kde(x, bw_method=0.5)
    x_min, x_max = x.min(), x.max()
    span = x_max - x_min
    xs = np.linspace(x_min - pad * span, x_max + pad * span, 800)
    ys = kde(xs)
    return xs, ys

def main():
    plt.style.use("default")

    df_a = load_csv("figure_7a.csv")
    df_b = load_csv("figure_7b.csv")  * 0.000041868  # convert to EJ

    takeback_vals = []
    rebound_vals = []
    results = []

    for n in range(1, 101):
        rb_col = f"RB_{n}"
        no_rb_col = f"No_RB_{n}"
        s_norb_col = f"S_No_RB_{n}"

        rb = df_a[rb_col].iloc[0]
        no_rb = df_a[no_rb_col].iloc[0]
        ff = df_b["FF"].iloc[0]
        s_norb = df_b[s_norb_col].iloc[0]

        takeback = rb - no_rb
        expected_savings = ff - s_norb

        if expected_savings != 0:
            rebound_pct = (takeback / expected_savings) * 100
            results.append({
                "scenario": n,
                "takeback": takeback,
                "rebound_pct": rebound_pct,
                "expected_savings": expected_savings
            })

    df_results = pd.DataFrame(results)
    df_results.to_csv("data/processed/figure_2_rebound_summary.csv", index=False)

    takeback_vals = np.array([r["takeback"] for r in results])
    rebound_vals = np.array([r["rebound_pct"] for r in results])

    median_tb = np.median(takeback_vals)
    median_rb = np.median(rebound_vals)

    fig, (ax1, ax2) = plt.subplots(
        1, 2, 
        figsize=(7.6, 3.9)
    )

    # PANEL a: TAKEBACK (EJ)

    xs1, ys1 = smooth_kde(takeback_vals)

    ax1.plot(
        xs1, 
        ys1, 
        color="#0B5351", 
        lw=2
    )

    ax1.fill_between(
        xs1, 
        ys1, 
        0, 
        color="#0b5351", 
        alpha=0.25
    )

    ax1.axvline(
        median_tb, 
        color="black", 
        linestyle="--", 
        lw=1.5,
        label=f"Median = {median_tb:.2f} EJ"
    )

    ax1.text(
        -0.08, 1.02, "a", 
        transform=ax1.transAxes, 
        fontsize=9, 
        fontweight="bold"
    )

    ax1.set_xlabel("Takeback (EJ)", fontsize=8)
    ax1.set_ylabel("Density")

    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.tick_params(labelsize=8)
    
    ax1.legend(
            loc="upper left",
            fontsize=8,
            frameon=False
    )

    # PANEL b: REBOUND (%)

    xs2, ys2 = smooth_kde(rebound_vals)

    ax2.plot(
        xs2, 
        ys2, 
        color="#8797AF", 
        lw=2
    )

    ax2.fill_between(
        xs2, 
        ys2, 
        0, 
        color="#8797AF", 
        alpha=0.25
    )

    ax2.axvline(
        median_rb, 
        color="black", 
        linestyle="--", 
        lw=1.5,
        label=f"Median = {median_rb:.1f}%"
    )

    ax2.text(
        -0.08, 1.02, "b", 
        transform=ax2.transAxes, 
        fontsize=9, 
        fontweight="bold"
    )

    ax2.set_xlabel("Rebound (%)", fontsize=8)
    ax2.set_ylabel("Density", fontsize=8)

    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.tick_params(labelsize=8)

    ax2.legend(
        loc="upper left",
        fontsize=8,
        frameon=False
    )

    plt.tight_layout()
    #plt.savefig("plots/Figure 7.png", dpi=300)
    plt.show()

if __name__ == "__main__":
    main()