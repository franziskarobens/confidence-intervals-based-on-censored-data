"""Plot comparison of CI methods. Use data generated in comparison.py"""


import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from itertools import cycle
from pathlib import Path

OUT_DIR = Path("figures") / "compare_all_methods"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------

ALPHA = 0.1
NU = 2               # in {0.5, 1, 2}
THETA = 1.0
N_SIM = 3000

CSV_FILE = f"data_comparison/archive/ci_comparison_alpha{ALPHA}_nsim{N_SIM}.csv"

COLORS = [
    "#3e63dc",
    "#000000",
    "#29e208",
    "#f60707",
    "#f9ee56"
]
LINESTYLES = ["-", "--", "-."]

# ------------------------------------------------------------------
# Load and filter
# ------------------------------------------------------------------
# sep=None lets pandas detect tab / comma / semicolon automatically
df = pd.read_csv(CSV_FILE, sep=None, engine="python")

df = df[(df["nu"] == NU) & (df["theta"] == THETA)].copy()
df["non_coverage"] = 1 - df["coverage"]
df = df.sort_values(["method", "n"])

if df.empty:
    raise ValueError(f"No rows found for nu={NU}, theta={THETA}")

# ------------------------------------------------------------------
# Plot helper
# ------------------------------------------------------------------

def tag():
    # "p" instead of "." so that LaTeX can handle the filename
    f = lambda x: str(x).replace(".", "p")
    return f"theta{f(THETA)}_nu{f(NU)}_alpha{f(ALPHA)}_nsim{N_SIM}"


def plot_metric(y, ylabel, title, basename, logy=False, hline=None, ylimits=None):
    fig, ax = plt.subplots(figsize=(7, 4.5))

    methods = sorted(df["method"].unique())
    for i, method in enumerate(methods):
        g = df[df["method"] == method]
        ax.plot(g["n"], g[y],
                color=COLORS[i % len(COLORS)],
                linestyle=LINESTYLES[(i // len(COLORS)) % len(LINESTYLES)] if len(methods) > len(COLORS)
                        else LINESTYLES[i % len(LINESTYLES)],
                linewidth=1,
                label=method)

    if hline is not None:
        ax.axhline(hline, color="black", linestyle="--", linewidth=1,
                   label=f"nominal ({hline})")

    if logy:
        ax.set_yscale("log")

    ax.set_xlabel("n")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.set_xticks(sorted(df["n"].unique()))
    ax.set_ylim(ylimits)
    #ax.grid(True, alpha=0.3)
    ax.xaxis.set_major_locator(MultipleLocator(5))
    ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5),
          fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(OUT_DIR / f"{basename}_{tag()}.png", dpi=300, bbox_inches="tight")
    return fig


if __name__ == "__main__":

    subtitle = rf"($\nu={NU}$, $\theta={THETA}$)"

    plot_metric("ms_per_ci", "ms per CI",
                f"Computation time per confidence interval {subtitle}",
                "n_vs_ms_per_ci_logy.png", logy=True)

    plot_metric("ms_per_ci", "ms per CI",
                f"Computation time per confidence interval {subtitle}",
                "n_vs_ms_per_ci_nonlogy.png", logy=False, ylimits=[-5, 120])

    plot_metric("mean_width", "mean width",
                f"Mean interval width {subtitle}",
                "n_vs_mean_width.png", ylimits=[0, 6])

    plot_metric("non_coverage", "non-coverage",
                f"Non-coverage probability {subtitle}",
                "n_vs_non_coverage.png", hline=ALPHA, ylimits=[0.08,0.14])

    plt.show()