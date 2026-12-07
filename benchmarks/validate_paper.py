"""Validate the public Ising and six-vertex manuscript inputs."""

import csv
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "benchmarks"
ALPHAS = (0, .25, .5, 1, 2, 4, 6, 8, 10, 12, 16, 24, 32)
TABLE_METHODS = ("TRG", "GTRG", "CTM", "Loop-TNR", "GlobalTNR")
SWEEP_METHODS = ("TRG", "BTRG", "HOTRG", "CTM", "Loop-TNR", "GlobalTNR")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def tsv(path):
    with Path(path).open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        rows = list(reader)
    require(all(None not in r and None not in r.values() for r in rows),
            f"Incomplete TSV row in {path}")
    return rows


def error_consistency(row, exact_key="exact"):
    f, exact = float(row["free_energy"]), float(row[exact_key])
    absolute, relative = float(row["abs_error"]), float(row["rel_error"])
    require(all(map(math.isfinite, (f, exact, absolute, relative))), "Nonfinite free-energy record")
    require(math.isclose(absolute, abs(f-exact), rel_tol=1e-8, abs_tol=2e-15),
            "Stored absolute error disagrees with the free energy")
    require(math.isclose(relative, absolute/abs(exact), rel_tol=1e-8, abs_tol=2e-15),
            "Stored relative error disagrees with the free energy")
    require((int(row["julia_threads"]), int(row["blas_threads"])) == (8, 1),
            "Expected eight Julia threads and one BLAS thread")


def comparison_key(row):
    ratio = None if row["T_over_Tc"] == "missing" else float(row["T_over_Tc"])
    return row["model"], row["method"], ratio


def validate_comparison(rows, complete=True):
    keys = [comparison_key(r) for r in rows]
    require(len(set(keys)) == len(keys), "Duplicate model/method/temperature record")
    expected = {("Ising", method, i/1000) for i in range(994, 1007, 2) for method in SWEEP_METHODS}
    expected |= {(model, method, 1.0 if model == "Ising" else None)
                 for model in ("Ising", "Square ice") for method in TABLE_METHODS}
    require(set(keys) == expected if complete else set(keys) <= expected,
            "The benchmark does not contain the requested paper points")
    beta_c = math.log1p(math.sqrt(2))/2
    for row in rows:
        error_consistency(row)
        model, method, ratio = comparison_key(row)
        require(int(row["chi"]) == 16 and int(row["max_dimension"]) <= 16,
                "Incorrect benchmark bond dimension")
        require(row["symmetry"] == ("Z2Irrep" if model == "Ising" else "CU1Irrep"),
                "Unexpected symmetry sector")
        require(math.isclose(float(row["beta"]), beta_c/ratio if model == "Ising" else 1,
                             rel_tol=1e-13), "Incorrect inverse temperature")
        if method in ("GlobalTNR", "Loop-TNR"):
            require(float(row["alpha"]) == (10 if method == "GlobalTNR" else 0),
                    "Incorrect environment weight")
        if model == "Square ice":
            require(int(row["vertices_per_input"]) == 4, "Six-vertex block must contain four vertices")
            require(math.isclose(float(row["exact"]), -1.5*math.log(4/3), abs_tol=1e-14),
                    "Incorrect Lieb reference free energy")
    return len(rows)


def validate_alpha(rows):
    require(tuple(sorted(float(r["alpha"]) for r in rows)) == ALPHAS,
            "Expected exactly one measurement at each of the 13 weights")
    for row in rows:
        error_consistency(row)
        alpha = float(row["alpha"])
        require((int(row["chi"]), int(row["chi_env"])) == (16, 0 if alpha == 0 else 16),
                "Incorrect alpha-scan bond dimension")
        require((int(row["steps"]), int(row["opt_maxiter"]), int(row["ctm_maxiter"])) == (40, 600, 160),
                "Incorrect alpha-scan solver budgets")
    return len(rows)


def validate_spectrum(rows):
    groups = defaultdict(list)
    seen = set()
    for row in rows:
        step, charge, level = (int(row[k]) for k in ("rg_step", "z2_charge", "level_in_sector"))
        key = step, charge, level
        require(key not in seen, f"Duplicate CFT mode {key}")
        seen.add(key)
        require(float(row["alpha"]) == 10 and (int(row["chi"]), int(row["chi_env"])) == (24, 24),
                "Incorrect manuscript CFT settings")
        require(0 <= float(row["eigen_residual"]) <= 1e-9, "Unresolved CFT eigenvalue")
        groups[step, charge].append(row)
    require(set(groups) == {(n, q) for n in range(1, 41) for q in (0, 1)},
            "Expected both Z2 sectors at each of 40 RG steps")
    def eigenvalue(row):
        return complex(float(row["lambda4_over_lambda2_re"]), float(row["lambda4_over_lambda2_im"]))
    for n in range(1, 41):
        even = sorted(groups[n, 0], key=lambda r: int(r["level_in_sector"]))
        vacuum = abs(eigenvalue(even[0]))
        require(vacuum > 0, "Missing CFT vacuum")
        central = -12/math.pi*math.log(vacuum)
        for charge in (0, 1):
            modes = sorted(groups[n, charge], key=lambda r: int(r["level_in_sector"]))
            require([int(r["level_in_sector"]) for r in modes] == list(range(1, len(modes)+1))
                    and len(modes) <= 25, "Incorrect retained CFT levels")
            previous = -math.inf
            for row in modes:
                delta = -math.log(abs(eigenvalue(row))/vacuum)/math.pi
                require(math.isclose(float(row["central_charge"]), central, abs_tol=2e-11),
                        "CFT central charge disagrees with strip normalization")
                require(math.isclose(float(row["delta"]), delta, abs_tol=2e-11),
                        "CFT dimension disagrees with transfer eigenvalue")
                require(delta >= previous-1e-11, "CFT levels are not ordered")
                previous = delta
    return len(rows)


def validate_hashes():
    lock = json.loads((DATA / "paper_data_sha256.json").read_text())
    for name, expected in lock.items():
        require(hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == expected,
                f"Scientific input changed: {name}; review it before updating the hash record")
    return len(lock)


def validate_all(data_dir=DATA):
    folder = Path(data_dir).resolve()
    result = dict(comparison_points=validate_comparison(tsv(folder / "free_energy_comparison.tsv")),
                  alpha_points=validate_alpha(tsv(folder / "ising_alpha.tsv")),
                  cft_modes=validate_spectrum(tsv(folder / "ising_fig2_chi24.tsv")))
    metadata = tsv(folder / "ising_fig2_chi24_run.tsv")
    require(len(metadata) == 1, "Expected one CFT flow metadata record")
    error_consistency(metadata[0])
    require((int(metadata[0]["chi"]), int(metadata[0]["chi_env"]), int(metadata[0]["ctm_maxiter"]))
            == (24, 24, 160), "Incorrect CFT solver metadata")
    if folder == DATA:
        result["unchanged_inputs"] = validate_hashes()
    return result


def compare_reference(path, baseline=DATA / "free_energy_comparison.tsv"):
    """Compare fresh solves with recorded values, allowing hardware roundoff."""
    reference = {comparison_key(r): r for r in tsv(baseline)}
    rows = tsv(path)
    validate_comparison(rows, complete=False)
    require(bool(rows), "There are no fresh calculations to compare")
    result = []
    for row in rows:
        key = comparison_key(row)
        delta = abs(float(row["free_energy"]) - float(reference[key]["free_energy"]))
        tolerance = 5e-11 if key[0] == "Ising" else 5e-9
        require(delta <= tolerance, f"Fresh free energy differs at {key}: {delta} > {tolerance}")
        result.append(dict(model=key[0], method=key[1], ratio=key[2],
                           free_energy_difference=delta, tolerance=tolerance))
    return result
