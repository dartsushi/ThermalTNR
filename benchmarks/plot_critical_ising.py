"""Draw the 160-sweep critical-Ising weight scan and the alpha=10 RG spectrum."""

import argparse
import csv
import math
from pathlib import Path

import matplotlib.pyplot as plt
from plot_free_energy_comparison import (
    BLUE, COLUMN_WIDTH, FOLDER, log_error_axis, paper_style, save_figure, scientific,
)

WEIGHTS = (0, 0.25, 0.5, 1, 2, 4, 6, 8, 10, 12, 16, 24, 32)
EXACT_DIMENSIONS = (0, 1/8, 1, 9/8, 2, 17/8, 3, 25/8)
ALPHA_STYLES = dict(color=BLUE, marker="o", markerfacecolor="white")
SPECTRUM_STYLES = {
    "dimensions": dict(label=r"Scaling dimensions $\Delta$", color="black", marker="x",
                       markersize=3.0, markeredgewidth=0.57),
    "central": dict(label=r"Central charge $c$", color="red", marker="x", markersize=3.2,
                    markerfacecolor="white", markeredgewidth=0.85),
}


def read_tsv(name):
    path = Path(name)
    if not path.is_absolute():
        choices = [FOLDER / path] + [FOLDER.parent / "archive" / group / path.name
                                    for group in ("convergence", "reference", "exploration")]
        path = next((p for p in choices if p.is_file()), FOLDER / path)
    with path.open(newline="") as data:
        return list(csv.DictReader(data, delimiter="\t"))


def spectrum_filename(chi, ctm_sweeps=160):
    if chi == 16 and ctm_sweeps == 160:
        return "ising_fig2_spectrum.tsv"
    suffix = "" if ctm_sweeps == 160 else f"_sweeps{ctm_sweeps}"
    return f"ising_fig2_chi{chi}{suffix}.tsv"


def make_alpha_figure(rows, *, styles=ALPHA_STYLES, line_color="#63737D", label_minimum=True):
    rows = sorted((r for r in rows if int(r["ctm_maxiter"]) == 160),
                  key=lambda r: float(r["alpha"]))
    x = [float(r["alpha"]) for r in rows]
    if tuple(x) != WEIGHTS:
        raise ValueError("Expected one 160-sweep measurement at each of the 13 weights")
    y = [float(r["abs_error"]) for r in rows]
    if not all(math.isfinite(e) and e > 0 for e in y):
        raise ValueError("Invalid critical free-energy error")

    fig, ax = plt.subplots(figsize=(COLUMN_WIDTH, 2.42))
    fig.subplots_adjust(left=0.162, right=0.973, bottom=0.205, top=0.97)
    ax.plot(x, y, linewidth=1.0, color=line_color, zorder=2)
    style = dict(linestyle="none", markersize=4.6, markeredgewidth=0.95, zorder=3)
    style.update(styles)
    markers, = ax.plot(x, y, **style)
    ax.set_xscale("symlog", base=2, linthresh=1, linscale=0.7)
    ax.set_xlim(-0.07, 36)
    ticks = [0, 0.5, 1, 2, 4, 6, 10, 16, 24, 32]
    ax.set_xticks(ticks, [f"{a:g}" for a in ticks])
    ax.set_xticks([0.25, 8, 12], minor=True)
    log_error_axis(ax)
    ax.set_ylim(6.6e-11, 4.2e-8)
    ax.set_xlabel(r"$\alpha$")
    ax.set_ylabel(r"$|f-f_{\mathrm{ex}}|$")
    if label_minimum:
        best = y.index(min(y))
        color = markers.get_color()
        ax.annotate(scientific(y[best], digits=3), xy=(x[best], y[best]),
                    xytext=(-13, 7), textcoords="offset points", ha="right", va="center",
                    color=color, fontsize=8.6,
                    arrowprops={"arrowstyle": "-", "color": color, "lw": 0.55,
                                "shrinkA": 1, "shrinkB": 3.7})
    return fig, ax


def make_spectrum_figure(rows, *, chi=24, styles=SPECTRUM_STYLES, max_delta=4, show_exact=True):
    if not math.isfinite(max_delta) or max_delta <= 0:
        raise ValueError("The upper scaling-dimension cutoff must be positive")
    steps, dimensions, central = [], [], {}
    for row in rows:
        if float(row["alpha"]) != 10 or int(row["chi"]) != chi:
            continue
        step = int(row["rg_step"])
        delta, c = float(row["delta"]), float(row["central_charge"])
        if not math.isfinite(delta) or not math.isfinite(c):
            raise ValueError(f"Nonfinite Ising CFT observable at step {step}")
        if central.setdefault(step, c) != c:
            raise ValueError(f"Inconsistent central charge at step {step}")
        if 0 <= delta <= max_delta:
            steps.append(step)
            dimensions.append(delta)
    all_steps = list(range(1, 41))
    if sorted(central) != all_steps or sorted(set(steps)) != all_steps:
        raise ValueError(f"Expected the alpha=10, chi={chi} spectrum at all 40 RG steps")

    fig, ax = plt.subplots(figsize=(COLUMN_WIDTH, 2.42))
    fig.subplots_adjust(left=0.127, right=0.973, bottom=0.19, top=0.955)
    ax.plot(steps, dimensions, ls="none", zorder=2, **styles["dimensions"])
    ax.plot(all_steps, [central[s] for s in all_steps], ls="none", zorder=3, **styles["central"])
    if show_exact:
        for level in EXACT_DIMENSIONS:
            if level <= max_delta:
                ax.axhline(level, color="#87949B", linewidth=0.57,
                           linestyle=(0, (3.5, 2.6)), zorder=0)
        ax.axhline(0.5, color="#B6787F", linewidth=0.65, linestyle=(0, (3.5, 2.6)), zorder=0)
    ax.set_xlim(0, 41)
    ax.set_ylim(-0.09, max(max_delta, max(central.values())) + 0.10)
    ax.set_xticks(range(0, 41, 5))
    ax.set_yticks(range(math.floor(max_delta) + 1))
    ax.tick_params(top=True, right=True)
    ax.set_xlabel("RG step")
    ax.set_ylabel(r"$\Delta,\;c$", labelpad=2)
    return fig, ax


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("alpha", "spectrum", "both"), default="both", nargs="?")
    parser.add_argument("--chi", type=int, default=24, help="CFT bond dimension (default: 24)")
    parser.add_argument("--ctm-sweeps", type=int, default=160,
                        help="CTM sweep cap of the CFT input data (default: 160)")
    args = parser.parse_args()
    paper_style()
    if args.mode in ("alpha", "both"):
        fig, _ = make_alpha_figure(read_tsv("ising_alpha.tsv"))
        save_figure(fig, "ising_alpha")
    if args.mode in ("spectrum", "both"):
        spectrum_file = spectrum_filename(args.chi, args.ctm_sweeps)
        fig, _ = make_spectrum_figure(read_tsv(spectrum_file), chi=args.chi)
        save_figure(fig, "ising_fig2")
