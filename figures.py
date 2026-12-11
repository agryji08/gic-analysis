"""Plot the manuscript's quantitative panels as standalone SVGs."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd
import scienceplots  # Registers the SciencePlots styles.
import seaborn as sns

HIGHLIGHTS = {"B73": "#4E79A7", "Mo17": "#F28E2B"}
BOX_COLOR = "#A3A500"


def configure(usetex):
    plt.style.use(["science", "ieee"] if usetex else ["science", "ieee", "no-latex"])
    if not usetex:
        plt.rcParams["font.serif"] = ["STIXGeneral", "DejaVu Serif"]
        plt.rcParams["mathtext.fontset"] = "stix"
    # Stable generated SVG element IDs help when comparing two runs.
    plt.rcParams["svg.hashsalt"] = "maize-phenotyping-2024"


def style_axes(ax):
    ax.minorticks_off()
    ax.tick_params(top=False, right=False)


def save(fig, path: Path, *, fixed_canvas=False):
    if not fixed_canvas:
        fig.tight_layout()
    fig.savefig(path, bbox_inches=fig.bbox_inches if fixed_canvas else "tight", metadata={"Date": None})
    plt.close(fig)


def trajectory(data, y, ylabel, path, *, log=False, last_dap=None, sampling_days=()):
    figsize = (5, 2.5) if last_dap is not None else (7, 2.5)
    fig, ax = plt.subplots(figsize=figsize)
    seen = set()
    for (genotype, _), line in data.sort_values("DAP").groupby(["Genotype", "Rep"]):
        highlighted = genotype in HIGHLIGHTS
        label = genotype if highlighted and genotype not in seen else None
        ax.plot(line["DAP"], line[y], color=HIGHLIGHTS.get(genotype, "lightgray"),
                marker="o" if highlighted else None, linewidth=1, label=label,
                zorder=3 if highlighted else 1)
        seen.add(genotype)
    for day in sampling_days:
        ax.axvline(day, color="gray", linestyle="--", linewidth=0.8)
    ax.set(xlabel="DAP", ylabel=ylabel,
           xlim=(data["DAP"].min() - 1, (last_dap or data["DAP"].max()) + 1))
    if log:
        ax.set_yscale("log")
    style_axes(ax)
    if ax.get_legend_handles_labels()[0]:
        ax.legend(frameon=False, loc="best" if last_dap else "upper left")
    save(fig, path)


def flowering_period(anthesis, path):
    fig, ax = plt.subplots(figsize=(3, 3))
    genotypes = anthesis["Genotype"].to_list()
    for position, (genotype, first, last, average) in enumerate(anthesis.itertuples(index=False, name=None)):
        ax.hlines(position, first, last, color=HIGHLIGHTS.get(genotype, "gray"), linewidth=1)
        ax.plot(average, position, "o", color=HIGHLIGHTS.get(genotype, BOX_COLOR), markersize=4)
    ax.set_yticks(np.arange(len(genotypes)), genotypes, va="center")
    ax.set(xlabel="Anthesis (DAP)", ylim=(-0.5, len(genotypes)))
    style_axes(ax)
    ax.tick_params(axis="y", length=2)
    save(fig, path)


def correlation(data, x, y, xlabel, ylabel, path, *, identity_padding=None, figsize=(3, 3), background_alpha=1):
    pairs = data.dropna(subset=[x, y])
    if len(pairs) < 2 or pairs[x].nunique() < 2 or pairs[y].nunique() < 2:
        raise ValueError(f"{path.name} requires two or more nonconstant paired observations.")
    fig, ax = plt.subplots(figsize=figsize)
    base = pairs[~pairs["Genotype"].isin(HIGHLIGHTS)]
    ax.scatter(base[x], base[y], color="gray", s=25, edgecolors="white",
               linewidths=0.4, alpha=background_alpha, zorder=2)
    for genotype, color in HIGHLIGHTS.items():
        subset = pairs[pairs["Genotype"].eq(genotype)]
        if not subset.empty:
            ax.scatter(subset[x], subset[y], color=color, s=25,
                       edgecolors="white", linewidths=0.4, label=genotype, zorder=3)

    if identity_padding is not None:
        lower, upper = identity_padding
        lo = min(pairs[x].min(), pairs[y].min()) - lower
        hi = max(pairs[x].max(), pairs[y].max()) + upper
        ax.plot([lo, hi], [lo, hi], "r--")
        ax.set(xlim=(lo, hi), ylim=(lo, hi))
    else:
        fit_x = np.linspace(pairs[x].min(), pairs[x].max(), 100)
        fit_y = np.polyval(np.polyfit(pairs[x], pairs[y], 1), fit_x)
        ax.plot(fit_x, fit_y, "r--", zorder=4)

    r = float(pairs[x].corr(pairs[y]))
    ax.text(0.05, 0.95, f"r = {r:.2f}", transform=ax.transAxes, va="top", ha="left")
    ax.set(xlabel=xlabel, ylabel=ylabel)
    style_axes(ax)
    if ax.get_legend_handles_labels()[0]:
        ax.legend()
    save(fig, path)
    return {"n": len(pairs), "pearson_r": r}


def biomass_bars(means, path):
    fig, ax = plt.subplots(figsize=(7, 2.5))
    positions = np.arange(len(means))
    bottom = np.zeros(len(means))
    for organ, color in zip(["Stem", "Leaf", "Cob"], ["#F39B7FB2", "#00A087B2", "#3C5488B2"]):
        ax.bar(positions, means[organ], width=0.4, bottom=bottom, color=color, label=organ)
        bottom += means[organ].to_numpy()
    ax.set_xticks(positions, means["Genotype"], rotation=30)
    ax.set_ylabel("Weight (g)")
    style_axes(ax)
    ax.tick_params(axis="x", length=2)
    ax.legend()
    save(fig, path)


def phyllotaxy_box(data, path):
    fig, ax = plt.subplots(figsize=(1.5, 4.5))
    sns.boxplot(y=data["phyllotaxy_deg"], color=BOX_COLOR, ax=ax, boxprops={"alpha": 0.5}, width=0.4)
    rng = np.random.default_rng(2024)
    genotypes = data["Genotype"]
    groups = [(~genotypes.isin(HIGHLIGHTS), "gray", 20, 0.7)]
    groups.extend((genotypes.eq(name), color, 40, 1) for name, color in HIGHLIGHTS.items())
    for mask, color, size, alpha in groups:
        values = data.loc[mask, "phyllotaxy_deg"]
        ax.scatter(rng.uniform(-0.08, 0.08, len(values)), values, color=color,
                   edgecolors="none", s=size, alpha=alpha, zorder=3)
    ax.set(ylabel="Phyllotaxy", xlim=(-0.3, 0.3))
    style_axes(ax)
    ax.tick_params(bottom=False)
    save(fig, path)


def daily_box(daily, path):
    fig = plt.figure(figsize=(205.92 / 72, 61.92 / 72))
    ax = fig.add_axes([3.6 / 205.92, (61.92 - 38.344049) / 61.92,
                       198.72 / 205.92, (38.344049 - 3.6) / 61.92])
    sns.boxplot(x=daily["pearson_r"], color=BOX_COLOR, ax=ax, boxprops={"alpha": 0.5}, width=0.4)
    ax.set_xlabel("Pearson r (field vs. greenhouse leaf angle)", labelpad=1)
    ax.set_ylim(-0.3, 0.3)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:.1f}"))
    style_axes(ax)
    ax.tick_params(bottom=False)
    save(fig, path, fixed_canvas=True)
