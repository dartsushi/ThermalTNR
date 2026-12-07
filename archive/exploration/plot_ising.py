"""Plot the matched Ising runs at the 600-iteration, 160-sweep budget."""

import csv
from pathlib import Path

import matplotlib.pyplot as plt


folder = Path(__file__).resolve().parent
with (folder / "ising_z2.tsv").open() as data:
    rows = list(csv.DictReader(data, delimiter="\t"))
with (folder / "ising_convergence.tsv").open() as data:
    rows.extend(row for row in csv.DictReader(data, delimiter="\t")
                if float(row["alpha"]) == 10 and int(row["ctm_maxiter"]) == 160
                and int(row["opt_maxiter"]) == 600)

fig, axes = plt.subplots(1, 3, sharey=True, figsize=(8.2, 3.6))
series = [
    (0, r"Local ($\alpha=0$)", "#884b33", "s", "--"),
    (1, r"CTM ($\alpha=1$)", "#006d77", "o", "-"),
    (10, r"CTM ($\alpha=10$)", "#593f88", "D", "None"),
]
for axis, temperature in zip(axes, (0.95, 1.00, 1.05)):
    for alpha, label, color, marker, linestyle in series:
        points = sorted(
            (int(row["chi"]), float(row["rel_error"]))
            for row in rows
            if float(row["T_over_Tc"]) == temperature and float(row["alpha"]) == alpha
        )
        x, y = zip(*points)
        axis.plot(x, y, label=label, color=color, marker=marker, linestyle=linestyle,
                  linewidth=1.7, markersize=5.5, markerfacecolor="white" if alpha == 0 else color)
    axis.set_title(r"$T = T_c$" if temperature == 1 else rf"$T = {temperature:g}\,T_c$")
    axis.set_xscale("log", base=2)
    axis.set_xticks([4, 8, 16], ["4", "8", "16"])
    axis.set_xlim(3.4, 18.7)
    axis.set_yscale("log")
    axis.grid(axis="y", which="major", color="#dce1e4")
    axis.spines[["top", "right"]].set_visible(False)

axes[0].set_ylabel(r"$|f-f_{\rm exact}|\,/\,|f_{\rm exact}|$")
fig.supxlabel(r"Loop bond dimension $\chi$", y=0.13, fontsize=10)
fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center",
           bbox_to_anchor=(0.5, -0.01), ncol=3, frameon=False)
fig.subplots_adjust(left=0.12, right=0.98, top=0.88, bottom=0.29, wspace=0.18)
fig.savefig(folder / "ising_z2.png", dpi=180, facecolor="white")
