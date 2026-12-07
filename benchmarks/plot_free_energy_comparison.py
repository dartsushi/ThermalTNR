"""Draw the two-panel PRL free-energy benchmark and its individual panels."""

import argparse
import csv
import math
import os
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter, LogLocator, MultipleLocator, NullFormatter
from matplotlib.transforms import offset_copy

FOLDER = Path(__file__).resolve().parent
COLUMN_WIDTH = 3.375  # inches; native single-column PDF width
BENCHMARK_WIDTH = 7.0  # inches; two-column horizontal comparison
INK = "#20262A"
BLUE = "#245D83"
COPPER = "#A24E2C"
GLOBAL = "#A52E48"
PAPER_METHODS = ("TRG", "GTRG", "CTM", "Loop-TNR", "GlobalTNR")
TABLE_STYLES = {
    "Ising": dict(label=r"Ising at $T_c$", color=BLUE, marker="o", linestyle="-"),
    "Square ice": dict(label="Six-vertex ice", color=COPPER, marker="D", linestyle=(0, (4, 1.6))),
}
SWEEP_STYLES = {
    "TRG": dict(color="#535B60", marker="s", linestyle=(0, (4, 2))),
    "BTRG": dict(color="#A95114", marker="v", linestyle=(0, (5, 1.6, 1, 1.6))),
    "HOTRG": dict(color="#13786D", marker="^", linestyle="-"),
    "CTM": dict(color=BLUE, marker="D", linestyle=(0, (2.5, 1.5))),
    "Loop-TNR": dict(color="#775288", marker="o", linestyle=(0, (5, 1.6, 1, 1.6))),
    "GlobalTNR": dict(label=r"GlobalTNR ($\alpha=10$)", color=GLOBAL, marker="P", linestyle="-",
                      markerfacecolor="auto"),
}


def paper_style():
    mpl.rcParams.update({
        "font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 9,
        "axes.labelsize": 10, "axes.titlesize": 9.5, "legend.fontsize": 8.7,
        "axes.linewidth": 0.64, "axes.labelpad": 2.5, "axes.axisbelow": True,
        "xtick.labelsize": 8.7, "ytick.labelsize": 8.7,
        "xtick.direction": "in", "ytick.direction": "in",
        "xtick.major.size": 3, "ytick.major.size": 3,
        "xtick.minor.size": 1.65, "ytick.minor.size": 1.65,
        "xtick.major.width": 0.62, "ytick.major.width": 0.62,
        "xtick.minor.width": 0.45, "ytick.minor.width": 0.45,
        "xtick.major.pad": 2.8, "ytick.major.pad": 3,
        "xtick.color": INK, "ytick.color": INK, "axes.edgecolor": INK,
        "text.color": INK, "axes.labelcolor": INK,
        "legend.frameon": False, "legend.borderpad": 0, "legend.borderaxespad": 0,
        "legend.handletextpad": 0.4, "legend.columnspacing": 1.0,
        "legend.labelspacing": 0.28, "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def save_figure(fig, name):
    output = Path(os.environ.get("THERMALTNR_OUTPUT_DIR", FOLDER.parent / "output")).resolve()
    pdf_dir, png_dir = output / "pdf", output / "png"
    pdf_dir.mkdir(parents=True, exist_ok=True)
    png_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(png_dir / f"{name}.png", dpi=300, facecolor="white")
    fig.savefig(pdf_dir / f"{name}.pdf", facecolor="white")
    plt.close(fig)


def log_error_axis(ax):
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=12))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=(2, 5), numticks=12))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.tick_params(axis="y", which="both", right=True)
    ax.grid(axis="y", which="major", color="#D9DDE0", linewidth=0.38)


def read_results(path):
    with path.open(newline="") as data:
        rows = list(csv.DictReader(data, delimiter="\t"))
    points = {}
    for row in rows:
        ratio = None if row["T_over_Tc"] == "missing" else float(row["T_over_Tc"])
        key = row["model"], row["method"], ratio
        if key in points:
            raise ValueError(f"Repeated solve for {key}")
        exact, f = float(row["exact"]), float(row["free_energy"])
        if not math.isclose(float(row["rel_error"]), abs(f - exact)/abs(exact), rel_tol=1e-13):
            raise ValueError(f"Inconsistent error for {key}")
        if int(row["chi"]) != 16 or row["julia_threads"] != "8" or row["blas_threads"] != "1":
            raise ValueError(f"Unexpected benchmark settings for {key}")
        points[key] = row
    return points


def scientific(x, digits=2):
    mantissa, exponent = f"{float(x):.{digits - 1}e}".split("e")
    return rf"${mantissa}\times 10^{{{int(exponent)}}}$"


def write_table(points):
    names = {"CTM": "CTMRG",
             "GlobalTNR": r"GlobalTNR ($\alpha=10$)"}
    lines = [
        r"\begin{table}[tb]",
        r"\centering",
        r"\caption{Absolute bulk free-energy errors per original site at "
        r"$\chi=\chi_{\mathrm{env}}=16$ where applicable. The zero-field Ising model "
        r"is at $T_c$ with $J=k_B=1$. The six-vertex model is at the square-ice "
        r"point $a=b=c=1$, $\beta=1$. GTRG uses CTM-HOTRG. "
        r"All entries are from the present calculations.}",
        r"\label{tab:globaltnr-free-energy}",
        r"\begin{tabular}{@{}lrr@{}}",
        r"\hline",
        r"Method & Ising & Six-vertex \\",
        r" & \texttt{Z2Irrep} & \texttt{CU1Irrep} \\",
        r"\hline",
    ]
    for method in PAPER_METHODS:
        ising = points["Ising", method, 1.0]
        ice = points["Square ice", method, None]
        lines.append(f"{names.get(method, method)} & {scientific(ising['abs_error'])} "
                     f"& {scientific(ice['abs_error'])} " + r"\\")
    lines.extend((r"\hline", r"\end{tabular}", r"\end{table}"))
    (FOLDER / "table1.tex").write_text("\n".join(lines) + "\n")


def draw_table(ax, points, *, styles=TABLE_STYLES, label_values=True):
    x = range(len(PAPER_METHODS))
    for model, ratio in (("Ising", 1.0), ("Square ice", None)):
        y = [float(points[model, method, ratio]["abs_error"]) for method in PAPER_METHODS]
        style = dict(linewidth=1.1, markersize=4.2, markerfacecolor="white", markeredgewidth=0.9)
        style.update(styles[model])
        line, = ax.plot(x, y, **style)
        if not label_values:
            continue
        for i, value in enumerate(y):
            if model == "Square ice" and i < len(y) - 1:
                dx, dy, ha, va = 1.5, 3.4, "center", "bottom"
            elif i == 0:
                dx, dy, ha, va = 2.5, -10, "center", "top"
            else:
                dx, dy, ha, va = 4, -3.8, "right", "top"
            ax.annotate(scientific(value), (i, value), xytext=(dx, dy),
                        textcoords="offset points", ha=ha, va=va, color=line.get_color(), fontsize=8.5)
    log_error_axis(ax)
    ax.set_ylim(4.8e-11, 2.1e-3)
    ax.set_xlim(-0.43, 4.43)
    ax.set_xticks(list(x), ["TRG", "GTRG", "CTMRG", "Loop-TNR", "GlobalTNR\n" + r"$\alpha=10$"])
    ax.tick_params(axis="x", length=0, labelsize=8.15)
    ax.set_xlabel("Algorithm", labelpad=1.0)
    ax.set_ylabel(r"$|f-f_{\mathrm{ex}}|$")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 0),
              bbox_transform=offset_copy(ax.transAxes, fig=ax.figure, y=-40.5, units="points"),
              ncol=2, handlelength=1.75)


def draw_sweep(ax, points, *, styles=SWEEP_STYLES):
    ratios = [i / 1000 for i in range(994, 1007, 2)]
    tc = float(points["Ising", "TRG", 1.0]["T"])
    ax.axvline(tc, color="#85898C", linestyle=(0, (3.2, 2.7)), linewidth=0.73, zorder=1)
    for method, settings in styles.items():
        series = [points["Ising", method, ratio] for ratio in ratios]
        x = [float(row["T"]) for row in series]
        y = [float(row["abs_error"]) for row in series]
        if not all(value > 0 for value in y):
            raise ValueError(f"Cannot show a nonpositive error on a log scale for {method}")
        style = dict(label=method, linewidth=1.0, markersize=4.2, markeredgewidth=0.85,
                     markerfacecolor="white", zorder=2)
        style.update(settings)
        ax.plot(x, y, **style)
    log_error_axis(ax)
    ax.set_ylim(4.8e-11, 2.1e-3)
    ax.set_xlim(tc * (ratios[0] - 0.0005), tc * (ratios[-1] + 0.0005))
    ax.set_ylabel(r"$|f-f_{\mathrm{ex}}|$")
    ax.set_xlabel(r"$T$ ($J/k_{\mathrm{B}}$)")
    ax.xaxis.set_major_locator(MultipleLocator(0.01))
    ax.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.xaxis.set_minor_locator(MultipleLocator(0.005))
    handles, labels = ax.get_legend_handles_labels()
    # Matplotlib fills legend columns vertically. Read the methods across each row.
    order = [i for column in range(3) for i in range(column, len(labels), 3)]
    ax.legend([handles[i] for i in order], [labels[i] for i in order],
              loc="upper center", bbox_to_anchor=(0.5, 0),
              bbox_transform=offset_copy(ax.transAxes, fig=ax.figure, y=-28.5, units="points"),
              ncol=3, fontsize=8.5, columnspacing=0.92, handlelength=1.65)


def make_benchmark_figure(points, *, table_styles=TABLE_STYLES, sweep_styles=SWEEP_STYLES,
                          label_values=True, panel_label_size=14):
    fig, (left, right) = plt.subplots(1, 2, sharey=True, figsize=(BENCHMARK_WIDTH, 3.25))
    fig.subplots_adjust(left=0.11, right=0.982, bottom=0.285, top=0.90, wspace=0.11)
    draw_sweep(left, points, styles=sweep_styles)
    draw_table(right, points, styles=table_styles, label_values=label_values)
    right.set_ylabel("")
    for ax, letter in ((left, "(a)"), (right, "(b)")):
        ax.annotate(letter, xy=(0, 1), xycoords="axes fraction", xytext=(0, 4),
                    textcoords="offset points", ha="left", va="bottom",
                    fontsize=panel_label_size, fontweight="bold")
    return fig, (left, right)


def draw_benchmarks(points, mode):
    if mode == "combined":
        fig, _ = make_benchmark_figure(points)
        save_figure(fig, "free_energy_benchmarks")
    elif mode == "table":
        fig, ax = plt.subplots(figsize=(COLUMN_WIDTH, 2.70))
        fig.subplots_adjust(left=0.162, right=0.974, bottom=0.32, top=0.96)
        draw_table(ax, points)
        save_figure(fig, "table1_errors")
    else:
        fig, ax = plt.subplots(figsize=(COLUMN_WIDTH, 2.70))
        fig.subplots_adjust(left=0.162, right=0.974, bottom=0.295, top=0.86)
        draw_sweep(ax, points)
        save_figure(fig, "ising_near_tc")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("combined", "table", "figure", "both"),
                        default="combined", nargs="?")
    parser.add_argument("--data", type=Path, default=FOLDER / "free_energy_comparison.tsv")
    args = parser.parse_args()
    paper_style()
    points = read_results(args.data)
    if args.mode in ("table", "both"):
        write_table(points)
    for mode in (("combined", "table", "figure") if args.mode == "both" else (args.mode,)):
        draw_benchmarks(points, mode)
