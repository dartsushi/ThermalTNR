# ThermalTNR paper reproduction

Code, measured data, editable notebooks, and checks for the Ising and
six-vertex figures. The environment-weighted Loop-TNR implementation
is in [`src/EnvironmentTNR.jl`](src/EnvironmentTNR.jl).

## Setup

The calculations were made with Julia **1.12.0-beta3**, TNRKit **0.8.0** at
commit `d72b76dd51dc6d8aaae86d1519528342c51d0861`, TensorKit **0.17.3**, and
OptimKit **0.5.1**. The plotting environment was Python **3.12.9**.

From this directory:

```sh
python3 -m pip install -r requirements.txt
python3 reproduce.py setup
python3 reproduce.py check
python3 reproduce.py figures
```

Setup fetches the pinned [TNRKit source](https://github.com/dartsushi/ThermalTNRKit.jl)
into the ignored `.dependencies/TNRKit/` directory. To use an existing
checkout instead, pass `--tnrkit-path /path/to/ThermalTNRKit.jl`; its files
are left untouched. With the Julia packages already installed, add
`--offline`. The exact revision and source checks are recorded in
[`scripts/setup.jl`](scripts/setup.jl).
Use `python3 reproduce.py --julia /path/to/julia ...` if Julia is not on `PATH`.
The root Julia environment contains the numerical dependencies.

## Recreate the figures from the measured data

This step needs Python only. Julia is required for numerical tests and
fresh tensor-network calculations.

```sh
python3 reproduce.py validate
python3 reproduce.py figures
```

| Figure | Editable source | PDF |
| --- | --- | --- |
| Ising temperature scan and Ising/six-vertex algorithm errors | [PRL notebook](benchmarks/prl_figures.ipynb) | [Free-energy comparison](output/pdf/free_energy_benchmarks.pdf) |
| Critical Ising CFT, chi=24, alpha=10, CTM cap 160 | [PRL notebook](benchmarks/prl_figures.ipynb) | [Ising spectrum](output/pdf/ising_fig2.pdf) |
| Critical Ising alpha scan, chi=16, CTM cap 160 | [PRL notebook](benchmarks/prl_figures.ipynb) | [Alpha dependence](output/pdf/ising_alpha.pdf) |

The figure command executes copies of the notebooks, preserving the editable
sources and their styling. PDFs go to `output/pdf/`, PNG previews to
`output/png/`, and executed notebook copies to `output/notebooks/`. It performs no tensor-network calculations.
Use `--output-dir DIR` to write elsewhere. The public workflow covers only
Ising and six-vertex ice; it requires no private simulation inputs.

## Recalculate the Ising and six-vertex results

All calculations use **8 Julia threads and 1 BLAS thread**, with stages run
sequentially. New runs write to `results/reproduced/` and never replace the
stored paper inputs in `benchmarks/`.

```sh
# Two full-budget GlobalTNR calculations: critical Ising and six-vertex ice.
python3 reproduce.py calculate --tasks reference
python3 reproduce.py compare

# Full paper calculations; considerably longer than the tests.
python3 reproduce.py calculate --tasks table sweep alpha spectrum
python3 reproduce.py validate --data-dir results/reproduced
python3 reproduce.py figures --data-dir results/reproduced --output-dir results/reproduced/figures
```

The `reference` stage is also part of `table`; completed points are reused.
Here alpha weights the relative-normalized objective defined in the
[methods notes](docs/benchmark_notes.md#normalization-convention); its value depends on that convention.
The table and sweep share the same critical-temperature records. The alpha
stage uses the 13 stored weights. The spectrum stage uses chi=chi_env=24,
alpha=10, 40 RG steps, and a 160-sweep CTM cap. The optional `ctm480` stage
repeats that flow at the larger cap; it is a convergence study rather than
the selected manuscript spectrum.

Every run writes `run.toml` with source hashes, Julia version, TNRKit revision,
and thread settings. Reusing a results directory with changed numerical
source or settings is rejected. TSV rows are flushed after each completed
solve, and completed alpha points are resumed. Spectrum tensors are saved
under `checkpoints/` before transfer measurements, allowing the latter to
resume without recalculating the RG flow. A `.partial` file is never treated
as a completed spectrum.

`compare` checks fresh free energies against the stored values, with absolute
tolerances of 5e-11 for Ising and 5e-9 for six-vertex ice. It reports every
point checked. Timing and exact optimizer trajectories can vary by machine.
Several paper runs reach their fixed iteration caps; their convergence
diagnostics are retained rather than interpreted as fully converged solves.

## Tests and layout

```sh
python3 reproduce.py check --python-only
julia --project=. --threads=8 test/runtests.jl
```

The Julia tests compare the objective and gradient with independent dense
contractions, CTM expectations with exact finite environments, periodic Ising
and six-vertex partition functions, CFT strip normalization, and safe resume
behavior. Python tests check all recorded inputs, the free-energy arithmetic,
CFT eigenvalue normalization and thread metadata. They do not rerun the full parameter scans.

| Directory | Contents |
| --- | --- |
| `src/` | Numerical implementation and package entry point |
| `test/` | Julia numerical tests and Python scientific-data tests |
| `benchmarks/` | Paper calculation drivers, measured TSVs, plotting helpers, notebooks |
| `scripts/` | Pinned dependency setup |
| `output/` | Three manuscript PDFs and PNG previews; other generated files are local only |
| `results/` | New calculations and tensor checkpoints; ignored by Git |
| `docs/` | Detailed methods and verification notes |
| `archive/` | Classical convergence controls, reference coordinates, and earlier figure variants |

`EnvironmentTNR.jl` retains the earlier include path for the public numerical
implementation. Personal input tensors, local experiment runners, scratch
files, executed notebooks, and legacy working copies are ignored by Git.
They are not needed by any command above. Only the three selected figure
PDFs and their PNG previews are included from `output/`.

Detailed numerical conventions and convergence comparisons are in
[the methods notes](docs/benchmark_notes.md). The final validation record is
in [`docs/validation.md`](docs/validation.md).

PRL manuscript additions are supplied as [main text](docs/manuscript/main_text.tex),
[appendix methods](docs/manuscript/appendix.tex), and shared
[figure captions](docs/manuscript/captions.tex). The
[REVTeX preview source](docs/manuscript/preview.tex) contains integration and
compilation instructions for these three classical-model figures.
