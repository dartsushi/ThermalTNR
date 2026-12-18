# ThermalTNR paper reproduction

Code, measured data, editable notebooks, and checks for the Ising and
six-vertex figures. The environment-weighted Loop-TNR implementation
is in [`src/EnvironmentTNR.jl`](src/EnvironmentTNR.jl).

## Recreate the figures from the measured data

From the root of the `global` checkout, use Julia **1.12** to install the plotting environment,
validate the recorded measurements, and generate the manuscript figures.

```sh
julia reproduce.jl setup --figures-only
julia reproduce.jl validate
julia reproduce.jl figures
```

These commands run entirely in Julia, including on machines without a display.
The first run compiles the plotting packages. Their versions are recorded in
the [benchmark manifest](benchmarks/Manifest.toml).

| Figure | Editable source | PDF |
| --- | --- | --- |
| Ising temperature scan and Ising/six-vertex algorithm errors | [PRL notebook](benchmarks/prl_figures.ipynb) | [Free-energy comparison](output/pdf/free_energy_benchmarks.pdf) |
| Critical Ising CFT, chi=24, alpha=10, CTM cap 160 | [PRL notebook](benchmarks/prl_figures.ipynb) | [Ising spectrum](output/pdf/ising_fig2.pdf) |
| Critical Ising alpha scan, chi=16, CTM cap 160 | [PRL notebook](benchmarks/prl_figures.ipynb) | [Alpha dependence](output/pdf/ising_alpha.pdf) |

The `figures` command executes the [Julia notebook source](benchmarks/prl_figures.jl)
with Literate and renders the plots with CairoMakie. It writes vector PDFs to
`output/pdf/`, 300 dpi PNGs to `output/png/`, LaTeX Table I to
`output/table1.tex`, and an executed Julia notebook to `output/notebooks/`.
Use `--output-dir DIR` to save a draft. The default spectrum uses the
160-sweep CTM cap. To plot the archived convergence control, pass
`--spectrum-sweeps 480`.

For interactive work, open [prl_figures.ipynb](benchmarks/prl_figures.ipynb)
in Jupyter with a Julia 1.12 kernel and run the cells in order. Each figure
has editable styles, named Makie axes, and an inline preview. The final cell
exports your edits. If you need a kernel, run
`julia -e 'using Pkg; Pkg.add("IJulia")'` from your usual Julia environment.
Launch Jupyter from the repository root with `julia -e 'using IJulia; notebook(dir=pwd())'`.
For changes you want the command line to pick up, edit
`benchmarks/prl_figures.jl`. Regenerate the checked-in notebook with
`julia --project=benchmarks benchmarks/render_notebook.jl --source`.

## Recalculate the Ising and six-vertex results

The paper calculations used Julia **1.12.0-beta3**, TNRKit **0.8.0** at commit
`d72b76dd51dc6d8aaae86d1519528342c51d0861`, TensorKit **0.17.3**, and
OptimKit **0.5.1**. Setup uses Git and tar to fetch and unpack the [pinned TNRKit source](https://github.com/dartsushi/ThermalTNRKit.jl)
into `.dependencies/TNRKit/` and instantiates the root numerical environment
and the benchmark environment. To reuse a local clone, pass
`--tnrkit-path /path/to/ThermalTNRKit.jl`. Add `--offline` if the packages
and artifacts are already installed. Use `--numerics-only` on a compute node.
The source checks are in [scripts/setup.jl](scripts/setup.jl).

```sh
julia reproduce.jl setup

# Two full-budget GlobalTNR calculations, critical Ising and six-vertex ice
julia reproduce.jl calculate --tasks reference
julia reproduce.jl compare

# Full paper dataset
julia reproduce.jl calculate --tasks table sweep alpha spectrum
julia reproduce.jl validate --data-dir results/reproduced
julia reproduce.jl figures --data-dir results/reproduced --output-dir results/reproduced/figures
```

The driver starts Julia with **8 threads and 1 BLAS thread** and runs the
stages sequentially. New measurements go under `results/reproduced/`.
Use `calculate --output-dir DIR` to choose another results directory.
The notebook's optional calculation cell calls the same driver.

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

## Hubbard Figure 5

The [Figure 5 workflow](benchmarks/fig5/README.md) provides a Julia PEPO
generator, resumable native LoopTNR scan, CairoMakie figure, and IJulia
notebook for the three chemical potentials in the finite-temperature
Hubbard figure. It uses χτ = 12, χ = 32, 12 loop sweeps, and RG step 13.
Its numerical inputs and dependency environment are described separately
from the classical-model benchmarks above. The verification record documents
an unresolved discrepancy between the fresh μ₊ = 0 curve and the manuscript.

## Tests and layout

```sh
julia reproduce.jl check              # data checks and numerical tests
julia reproduce.jl check --data-only  # just the scientific-data checks
```

The Julia tests compare the objective and gradient with independent dense
contractions, CTM expectations with exact finite environments, periodic Ising
and six-vertex partition functions, CFT strip normalization, and safe resume
behavior. The data checks verify the input hashes, free-energy arithmetic,
CFT eigenvalue normalization, thread counts, and comparisons with fresh runs.

| Directory | Contents |
| --- | --- |
| `src/` | Numerical implementation and package entry point |
| `test/` | Julia numerical and scientific-data tests |
| `benchmarks/` | Paper calculation drivers, measured TSVs, plotting helpers, notebooks |
| `scripts/` | Pinned dependency setup |
| `output/` | Three manuscript PDFs and PNG previews; other generated files are local only |
| `results/` | New calculations and tensor checkpoints; ignored by Git |
| `docs/` | Detailed methods and verification notes |
| `archive/` | Classical convergence controls, reference coordinates, and earlier figure variants |

`EnvironmentTNR.jl` retains the earlier include path for the public numerical
implementation. Personal input tensors, local experiment runners, scratch
files, executed notebooks, and legacy working copies are ignored by Git.
They are not needed by the classical-model commands above. Fresh Figure 5
scans require the separately generated PEPO inputs. Only the three selected figure
PDFs and their PNG previews are included from `output/`.

Detailed numerical conventions and convergence comparisons are in
[the methods notes](docs/benchmark_notes.md). The final validation record is
in [`docs/validation.md`](docs/validation.md).

PRL manuscript additions are supplied as [main text](docs/manuscript/main_text.tex),
[appendix methods](docs/manuscript/appendix.tex), and shared
[figure captions](docs/manuscript/captions.tex). The
[REVTeX preview source](docs/manuscript/preview.tex) contains integration and
compilation instructions for these three classical-model figures.
