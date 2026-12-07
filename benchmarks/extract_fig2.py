"""Recover the plotted coordinates of Fig. 2 from the vector artwork in arXiv:2508.05406v2."""

import argparse
import csv
import math
import subprocess
import tempfile
from pathlib import Path
from statistics import mean
from xml.etree import ElementTree

BLUE = "rgb(0%, 0%, 100%)"
RED = "rgb(100%, 0%, 0%)"
REFERENCE_LEVELS = (0, 0.125, 1, 1.125, 2, 2.125, 3, 3.125)


def segment(path):
    move, x0, y0, line, x1, y1 = path.get("d").split()
    if (move, line) != ("M", "L"):
        raise ValueError("Unexpected path in Fig. 2")
    return tuple(map(float, (x0, y0, x1, y1)))


def read_markers(paper):
    with tempfile.TemporaryDirectory() as working:
        svg = Path(working) / "page.svg"
        subprocess.run(["pdftocairo", "-f", "2", "-l", "2", "-svg",
                        str(paper), str(svg)], check=True)
        paths = list(ElementTree.parse(svg).iter("{http://www.w3.org/2000/svg}path"))
    red_line, = [p for p in paths if p.get("stroke") == RED and p.get("stroke-dasharray")]
    plot = [p for p in paths if p.get("transform") == red_line.get("transform")]
    ys = sorted(segment(p)[1] for p in plot if p.get("stroke") == BLUE and p.get("stroke-dasharray"))
    if len(ys) != len(REFERENCE_LEVELS):
        raise ValueError("Unexpected Ising reference levels")
    # Calibrate against all eight reference lines to account for PDF rounding.
    u, v = mean(REFERENCE_LEVELS), mean(ys)
    scale = sum((x-u)*(y-v) for x, y in zip(REFERENCE_LEVELS, ys)) / sum((x-u)**2 for x in REFERENCE_LEVELS)
    zero = v - scale*u
    if abs((segment(red_line)[1] - zero)/scale - 0.5) > 0.0002:
        raise ValueError("The red c=1/2 line failed calibration")

    marks = []
    for path in plot:
        color = path.get("stroke")
        if color not in (BLUE, RED) or path.get("stroke-dasharray"):
            continue
        x, y, tx, ty = segment(path)
        # A cross is four strokes with the same starting point. Select one arm
        # per drawn cross, preserving overlaps from degenerate levels.
        if tx > x and ty > y and math.isclose(tx-x, ty-y, abs_tol=0.03):
            marks.append((x, "c" if color == RED else "delta", (y-zero)/scale))
    centers = sorted(x for x, kind, _ in marks if kind == "c")
    if len(centers) != 40 or len(set(centers)) != 40:
        raise ValueError("Expected one red cross at each of the 40 RG steps")
    steps = {x: i+1 for i, x in enumerate(centers)}
    return sorted((steps[x], kind, y) for x, kind, y in marks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paper", type=Path)
    parser.add_argument("--output", type=Path,
                        default=Path(__file__).resolve().parents[1] / "results" / "ising_fig2_published.tsv")
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    rows = read_markers(args.paper)
    with args.output.open("w", newline="") as file:
        writer = csv.writer(file, delimiter="\t", lineterminator="\n")
        writer.writerow(("rg_step", "quantity", "value"))
        writer.writerows((step, kind, f"{round(value, 4) + 0.0:.4f}") for step, kind, value in rows)
