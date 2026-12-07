"""Figure for chunk 5: iterations against N (log-log) for Jacobi, Gauss-Seidel and SOR(omega*), b = ones.

Markers are measured counts; solid lines are the predictions ln(1/rtol) / (-ln rho) with rho = rho_J, rho_J^2 and
the 3/4 law (omega* - 1)^(3/4); the dashed line is Young's SOR prediction rho = omega* - 1 (the same count for
every b, so it is also the guide for the thin lines). Thin lines: the measured SOR(omega*) counts for
b = out_first (P(player 1 out first)) and b = random.
Reads results/e05_iterations.csv only.
    python figures/f05_iterations.py [--results DIR] [--outdir DIR]
"""
import argparse
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
BLUE, ORANGE, GREEN = "#2a78d6", "#eb6834", "#1baf7a"  # categorical slots 1-3 (same palette as f06, f07)
STYLE = {"jacobi": (BLUE, "o", "Jacobi"), "gauss_seidel": (ORANGE, "s", "Gauss-Seidel"),
         "sor": (GREEN, "^", "SOR(omega*)")}
SOR_OTHER = {"out_first": ("v", (0, (1, 1)), "b = P(player 1 out first)"), "random": ("x", (0, (3, 1)), "b = random")}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", default="results")
    parser.add_argument("--outdir", default="figures")
    args = parser.parse_args()
    every_b = pd.read_csv(pathlib.Path(args.results) / "e05_iterations.csv").sort_values("N")
    df = every_b[every_b["b_kind"] == "ones"]

    fig, ax = plt.subplots(figsize=(7, 6), dpi=200)
    for method, (color, marker, label) in STYLE.items():
        d = df[df["method"] == method]
        ax.plot(d["N"], d["iterations"], color=color, marker=marker, linestyle="none", markersize=7,
                label=f"{label}: measured")
        pred = "3/4 law" if method == "sor" else ("rho_J^2" if method == "gauss_seidel" else "rho_J")
        ax.plot(d["N"], d["predicted_iterations"], color=color, linewidth=1.5, label=f"{label}: predicted ({pred})")
        if method == "sor":
            ax.plot(d["N"], d["young_predicted_iterations"], color=color, linewidth=1.5, linestyle=(0, (4, 3)),
                    label="SOR: Young's prediction (rho = omega* - 1)")
    for b_kind, (marker, dash, label) in SOR_OTHER.items():
        d = every_b[(every_b["method"] == "sor") & (every_b["b_kind"] == b_kind)]
        ax.plot(d["N"], d["iterations"], color=GREEN, marker=marker, markersize=4, linewidth=0.9, linestyle=dash,
                label=f"SOR: measured, {label}")
    ax.set_xscale("log")
    ax.set_yscale("log")
    Ns = sorted(df["N"].unique())
    ax.set_xticks(Ns)
    ax.set_xticklabels([str(N) for N in Ns])
    ax.minorticks_off()
    ax.grid(color=GRID, linewidth=0.8)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(MUTED)
    ax.tick_params(colors=MUTED)
    ax.set_xlabel("N (chips)", color=INK)
    ax.set_ylabel("sweeps to relative residual 1e-10\n(b = 1; thin lines: SOR, other b)", color=INK)
    ax.set_title("Stationary methods: O(N^2) sweeps for Jacobi and Gauss-Seidel, O(N) for SOR",
                 color=INK, fontsize=10, loc="left")
    ax.legend(frameon=False, fontsize=8.5, labelcolor=INK, loc="upper left", bbox_to_anchor=(-0.1, -0.1), ncol=2)  # below the axes
    fig.tight_layout()
    outdir = pathlib.Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    path = outdir / "f05_iterations.png"
    fig.savefig(path)
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
