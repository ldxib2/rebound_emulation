"""
Plots for the global sensitivity analysis, from the CSVs written by gsa_export.R.
 
Run from the project root:
    python plot_gsa.py
    python plot_gsa.py --data-dir Emulation/data --top-n 6
 
Reads  <data-dir>/gsa/{gsa_indices.csv, design_preds.csv, gsa_meta.json,
                       gsa_second_order.csv (optional)}
Writes <data-dir>/figures/gsa/*.png
"""
import argparse
import json
from pathlib import Path
 
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde
 
ROOT = Path.cwd()
COL = {"S1": "#4C72B0", "ST": "#DD8452"}
CENTRE = ["mean", "draw"]   # realisations used for the central estimate
 
 
# ---------------------------------------------------------------- helpers ----
def load(data_dir):
    gsa = data_dir / "gsa"
    idx = pd.read_csv(gsa / "gsa_indices.csv")
    idx["value"] = idx["value"].clip(0, 1)          # tidy numerical noise
    sample = pd.read_csv(gsa / "design_preds.csv")
    s2_path = gsa / "gsa_second_order.csv"
    s2 = pd.read_csv(s2_path) if s2_path.exists() else None
    with open(gsa / "gsa_meta.json") as f:
        meta = json.load(f)
    return idx, sample, s2, meta
 
 
def summarise(df):
    """Central estimate and 95% interval per variable/index, pooling all
    replicate x realisation rows (so the interval covers scramble spread,
    emulator draws, or the lower/upper surfaces, whichever was run)."""
    key = ["variable", "index"]
    out = pd.DataFrame({
        "mean": df[df["realisation"].isin(CENTRE)].groupby(key)["value"].mean(),
        "lo": df.groupby(key)["value"].quantile(0.025),
        "hi": df.groupby(key)["value"].quantile(0.975),
    }).reset_index()
    return out
 
 
def order_by(s, index="ST"):
    return (s[s["index"] == index].sort_values("mean", ascending=False)["variable"].tolist())
 
 
def grid(n, ncols=3, w=4.2, h=3.2):
    rows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(rows, ncols, figsize=(w * ncols, h * rows), squeeze=False)
    axes = axes.ravel()
    for ax in axes[n:]:
        ax.axis("off")
    return fig, axes
 
 
def heatmap(ax, mat, xlabels, ylabels, cmap="YlOrRd", vmax=None, fmt="{:.2f}"):
    vmax = vmax if vmax is not None else np.nanmax(mat)
    im = ax.imshow(mat, cmap=cmap, vmin=0, vmax=vmax, aspect="auto")
    ax.set_xticks(range(len(xlabels)))
    ax.set_xticklabels(xlabels, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(ylabels)))
    ax.set_yticklabels(ylabels, fontsize=8)
    for (i, j), v in np.ndenumerate(mat):
        if np.isfinite(v):
            ax.text(j, i, fmt.format(v), ha="center", va="center", fontsize=7,
                    color="white" if v > 0.6 * vmax else "black")
    return im
 
 
def save(fig, path):
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print("  saved", path.name)
 
 
# ------------------------------------------------------------------ plots ----
def plot_indices(s, order, title, path):
    """1. S1 vs ST, ranked, with uncertainty bars."""
    fig, ax = plt.subplots(figsize=(7, 0.5 * len(order) + 1.5))
    y, h = np.arange(len(order)), 0.38
    for off, idx in [(-h / 2, "S1"), (h / 2, "ST")]:
        d = s[s["index"] == idx].set_index("variable").loc[order]
        err = [(d["mean"] - d["lo"]).clip(lower=0), (d["hi"] - d["mean"]).clip(lower=0)]
        ax.barh(y + off, d["mean"], h, color=COL[idx], label=idx, xerr=err,
                error_kw=dict(lw=1, capsize=2))
    ax.set_yticks(y)
    ax.set_yticklabels(order)
    ax.invert_yaxis()
    ax.set_xlabel("Sensitivity index")
    ax.set_title(title)
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, path)
 
 
def plot_pareto(s, title, path):
    """8. Sorted ST with cumulative share of total ST."""
    st = s[s["index"] == "ST"].sort_values("mean", ascending=False)
    cum = (st["mean"] / st["mean"].sum()).cumsum().values
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.bar(st["variable"], st["mean"], color=COL["ST"])
    ax.set_ylabel("ST")
    ax.tick_params(axis="x", rotation=45)
    ax2 = ax.twinx()
    ax2.plot(st["variable"], cum, color="k", marker="o", ms=4)
    ax2.axhline(0.9, color="grey", ls="--", lw=0.8)
    ax2.set_ylim(0, 1.02)
    ax2.set_ylabel("Cumulative share of total ST")
    ax.set_title(title)
    save(fig, path)
 
 
def binned(sample, v, bins=25):
    g = sample.groupby(pd.cut(sample[v], bins=bins), observed=True)
    return pd.DataFrame({
        "x": g[v].mean(),
        "m": g["prediction"].mean(),
        "lo": g["prediction"].quantile(0.05),
        "hi": g["prediction"].quantile(0.95),
    })
 
 
def plot_main_effects(sample, order, title, path):
    """2. Mean output vs each input, with 5-95% ribbon."""
    fig, axes = grid(len(order), ncols=4, w=3.4, h=2.8)
    for ax, v in zip(axes, order):
        b = binned(sample, v)
        ax.fill_between(b["x"], b["lo"], b["hi"], color="skyblue", alpha=0.4)
        ax.plot(b["x"], b["m"], color="k", lw=1.2)
        ax.set_title(v, fontsize=9)
        ax.set_xlim(0, 1)
    fig.suptitle(title)
    save(fig, path)
 
 
def plot_hexbins(sample, order, title, path):
    """6. Output vs the top inputs as hexbin density."""
    fig, axes = grid(len(order), ncols=3)
    for ax, v in zip(axes, order):
        ax.hexbin(sample[v], sample["prediction"], gridsize=40, cmap="viridis", mincnt=1)
        b = binned(sample, v)
        ax.plot(b["x"], b["m"], color="white", lw=1.5)
        ax.set_title(v, fontsize=9)
    fig.suptitle(title)
    save(fig, path)
 
 
def plot_ridgeline(sample, var, title, path, nbins=5):
    """5. Output density by quantile bin of the top driver."""
    y = sample["prediction"]
    grid_y = np.linspace(y.quantile(0.001), y.quantile(0.999), 300)
    cols = plt.cm.viridis(np.linspace(0.1, 0.9, nbins))
    dens, labels = [], []
    for lvl, g in sample.groupby(pd.qcut(sample[var], nbins), observed=True):
        kde = gaussian_kde(g["prediction"].sample(min(len(g), 5000), random_state=0))
        dens.append(kde(grid_y))
        labels.append(f"{lvl.left:.2f}-{lvl.right:.2f}")
    scale = 1.5 / max(d.max() for d in dens)
    fig, ax = plt.subplots(figsize=(7, 5))
    for k, d in enumerate(dens):
        ax.fill_between(grid_y, k, k + d * scale, color=cols[k], alpha=0.85, zorder=nbins - k)
        ax.plot(grid_y, k + d * scale, color="k", lw=0.6, zorder=nbins - k)
    ax.set_yticks(range(nbins))
    ax.set_yticklabels(labels, fontsize=8)
    ax.set_ylabel(f"{var} (quantile bins, low to high)")
    ax.set_xlabel("Predicted output")
    ax.set_title(title)
    ax.spines[["top", "right", "left"]].set_visible(False)
    save(fig, path)
 
 
def plot_rank_probs(df, order, title, path):
    """7a. How often each input takes each ST rank across replicates/realisations."""
    st = df[df["index"] == "ST"].copy()
    st["rank"] = st.groupby(["replicate", "realisation"])["value"].rank(
        ascending=False, method="first").astype(int)
    tab = st.groupby(["variable", "rank"]).size().unstack(fill_value=0)
    tab = tab.div(tab.sum(axis=1), axis=0).reindex(order)
    fig, ax = plt.subplots(figsize=(0.5 * tab.shape[1] + 3, 0.4 * len(order) + 1.5))
    heatmap(ax, tab.values, [str(c) for c in tab.columns], order, cmap="Blues", vmax=1, fmt="{:.2f}")
    ax.set_xlabel("ST rank (1 = most influential)")
    ax.set_title(title)
    save(fig, path)
 
 
def plot_convergence(df, order, title, path, top=6):
    """7b. ST vs N, band across replicates/realisations."""
    st = df[df["index"] == "ST"]
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for v in order[:top]:
        d = st[st["variable"] == v]
        cen = d[d["realisation"].isin(CENTRE)].groupby("N")["value"].mean()
        g = d.groupby("N")["value"]
        (line,) = ax.plot(cen.index, cen.values, marker="o", label=v)
        ax.fill_between(cen.index, g.quantile(0.05).loc[cen.index],
                        g.quantile(0.95).loc[cen.index], color=line.get_color(), alpha=0.2)
    ax.set_xscale("log", base=2)
    ax.set_xlabel("N (Sobol' base sample size)")
    ax.set_ylabel("ST")
    ax.set_title(title)
    ax.legend(frameon=False, fontsize=8)
    save(fig, path)
 
 
def plot_second_order(s2, em, params_order, title, path):
    """4. Pairwise S2 heatmap."""
    d = s2[s2["emulator"] == em]
    if d.empty:
        return
    mat = pd.DataFrame(np.nan, index=params_order, columns=params_order)
    for _, r in d.iterrows():
        if r["var1"] in mat.index and r["var2"] in mat.columns:
            mat.loc[r["var1"], r["var2"]] = mat.loc[r["var2"], r["var1"]] = max(r["value"], 0)
    fig, ax = plt.subplots(figsize=(0.6 * len(params_order) + 2, 0.6 * len(params_order) + 1.5))
    im = heatmap(ax, mat.values, params_order, params_order, cmap="Purples")
    fig.colorbar(im, ax=ax, label="S2")
    ax.set_title(title)
    save(fig, path)
 
 
def plot_cross_emulator(idx, path):
    """3. ST for every input x emulator."""
    final = idx[idx["N"] == idx["N"].max()]
    st = final[final["index"] == "ST"]
    cen = st[st["realisation"].isin(CENTRE)].groupby(["variable", "emulator"])["value"].mean().unstack()
    cen = cen.loc[cen.mean(axis=1).sort_values(ascending=False).index]
    fig, ax = plt.subplots(figsize=(1.2 * cen.shape[1] + 3, 0.4 * len(cen) + 1.5))
    im = heatmap(ax, cen.values, list(cen.columns), list(cen.index), vmax=1)
    fig.colorbar(im, ax=ax, label="ST")
    ax.set_title("Total-order index by emulator")
    save(fig, path)
 
 
# ------------------------------------------------------------------- main ----
def main():
    ap = argparse.ArgumentParser(description="Plot GSA outputs exported from R.")
    ap.add_argument("--data-dir", default="Emulation/data",
                    help="data_path used by the R scripts (relative to the root)")
    ap.add_argument("--top-n", type=int, default=6, help="inputs shown in hexbin/convergence plots")
    args = ap.parse_args()
 
    data_dir = ROOT / args.data_dir
    out = data_dir / "figures" / "gsa"
    out.mkdir(parents=True, exist_ok=True)
 
    idx, sample_all, s2, meta = load(data_dir)
    print(f"UQ mode: {meta['uq_mode']} | replicates: {meta['n_rep']} | N levels: {meta['N_levels']}")
 
    for em in meta["emulators"]:
        print(f"Emulator: {em}")
        d = idx[idx["emulator"] == em]
        dN = d[d["N"] == d["N"].max()]
        s = summarise(dN)
        order_st, order_s1 = order_by(s, "ST"), order_by(s, "S1")
        sample = sample_all[sample_all["emulator"] == em]
        top = order_st[: args.top_n]
 
        plot_indices(s, order_st, f"{em}: first- and total-order indices", out / f"{em}_indices.png")
        plot_pareto(s, f"{em}: cumulative share of total ST", out / f"{em}_pareto.png")
        plot_main_effects(sample, order_s1, f"{em}: main effects (mean, 5-95% band)", out / f"{em}_main_effects.png")
        plot_hexbins(sample, top, f"{em}: output vs top inputs", out / f"{em}_hexbins.png")
        plot_ridgeline(sample, order_st[0], f"{em}: output distribution by {order_st[0]}", out / f"{em}_ridgeline.png")
        plot_rank_probs(dN, order_st, f"{em}: rank probabilities (ST)", out / f"{em}_rank_probs.png")
        plot_convergence(d, order_st, f"{em}: convergence of ST", out / f"{em}_convergence.png", top=args.top_n)
        if s2 is not None:
            plot_second_order(s2, em, order_st, f"{em}: second-order indices", out / f"{em}_second_order.png")
 
    if idx["emulator"].nunique() > 1:
        plot_cross_emulator(idx, out / "cross_emulator_ST.png")
 
 
if __name__ == "__main__":
    main()
 