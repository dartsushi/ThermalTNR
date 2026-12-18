# Reproduce manuscript Figure 5 in Julia

This workflow uses the numerical algorithm in the supplied `cft_scan.jl`.
It traces each already evolved PEPO, applies native nuclear-norm LoopTNR,
and measures the conformal spectrum. The three curves use the generator's
exciton parameters `t=1`, `V=4`, `μ₋=0.5`, and `μ₊=0,0.15,0.3`.
The PEPO cutoff is `D=12`, spatial cutoff `χ=32`, sweep count `12`,
and plotted RG step `13`. The grid is `β=4:0.1:8`.

**Reproduction status:** the new driver exactly matches the supplied scan
at the verified reference point. The μ₊ = 0.15 and 0.3 curves agree with
checked manuscript markers, but the μ₊ = 0 curve differs near the
transition. The [verification record](VALIDATION.md) documents this
unresolved discrepancy. The stored table and figure preserve the fresh
calculation; they are not an exact reproduction of all three paper curves.

The [follow-up investigation](investigation/REPORT.md) tests Loop-TNR
parameters, equivalent virtual bases, thermal cutoff 16, and matched
local/global TNR controls. Its [Julia notebook and commands](investigation/README.md)
regenerate the diagnostic comparison from the recorded numerical tables.

The subsequent [converged β = 7 free-energy comparison](investigation/beta7_free_energy/README.md)
enforces graded C4 and reflection symmetry for both methods. At matched
χτ = 12 and χ = 32, global TNR (α = 10) has about 15.75 times smaller
spatial free-energy error than the local α = 0 control. Its Julia notebook
includes the CTM, loop-gradient, and reference-cutoff checks.
The separate [Trotter versus cluster-expansion PEPO comparison](investigation/pepo_free_energy/README.md)
tracks thermal normalization factors and compares two timesteps at β = 7.
Its converged construction difference nearly halves when Δβ changes from
0.01 to 0.005 at thermal bond cap 12.

The corrected manuscript `(3).pdf` now specifies the attractive Hubbard
coupling `U=-4` in both the text and Fig. 5 caption; the earlier caption's
`U=4` was a typo. The generator uses the particle-hole-transformed exciton
convention with `V=4`, so this correction does not change its numerical
input. This workflow follows the supplied generator's explicit Hamiltonian
and records `μ` as `μ₊`. The revised Hamiltonian couples `μ₋` to density and
`μ₊` to spin imbalance; the caption's remaining word “Zeeman” for `μ₋`
does not match that equation. See the [revision audit](investigation/beta7_c4/audit.md#corrected-manuscript).
The supplied generator initially defines only `μ₊=0`; the figure needs
all three chemical potentials.

## Calculate

Set up the numerical environment from the repository root:

```sh
julia scripts/setup.jl
```

To generate the PEPOs from the supplied model, use the separate
[generation environment](generation/README.md). It pins a compatible public
ClusterExpansions revision and keeps its dependencies isolated from the scan:

```sh
julia --project=benchmarks/fig5/generation -e 'using Pkg; Pkg.instantiate()'
julia --project=benchmarks/fig5/generation --threads=8 benchmarks/fig5/generate.jl
julia --project=. --threads=8 benchmarks/fig5/scan.jl \
  --input-dir=results/fig5-pepos --measure-rgs=13
```

The attachments do not identify their original ClusterExpansions revision.
The pinned generator environment is a reconstruction, not a claim about
the original producer's exact dependency versions.

Provide these evolved-PEPO files in `PEPO_hubbard/`, or select another
directory with `--input-dir`:

```text
BKT_U_4.0_h_0.5_plus_0.0_D_12.jld2
BKT_U_4.0_h_0.5_plus_0.15_D_12.jld2
BKT_U_4.0_h_0.5_plus_0.3_D_12.jld2
```

Each file must contain `parameters` and the saved tensors at the requested
`β_<value>` keys. These input files are available in the local workspace;
they are excluded from Git and are not downloaded by setup.

```sh
julia --project=. --threads=8 benchmarks/fig5/scan.jl --measure-rgs=13
```

Omit `--measure-rgs=13` to measure the full RG history, as in the original
script. Selecting only step 13 skips intermediate spectrum calculations;
every RG step still performs the same normalization and tensor update.
Use `--mu=0 --betas=6.8` for a one-point calculation. A separate results
directory is required when changing numerical settings or source code:

```sh
julia --project=. --threads=8 benchmarks/fig5/scan.jl \
  --mu=0 --betas=6.8 --measure-rgs=13 --output-dir=results/fig5-check
```

The driver saves each completed point atomically and resumes compatible
points. It records input SHA-256 hashes, dependency versions, the pinned
environment, source hashes, and thread counts. `summary.tsv` contains
the measurements for plotting; per-point JLD2 files retain the spectra,
normalization history, solver warnings, and failures. Missing sectors and
invalid measurements remain missing. An unmeasured RG step is marked
`measured=false`.

## Plot or open the Julia notebook

```sh
julia reproduce.jl setup --figures-only
julia --project=benchmarks benchmarks/fig5/plot.jl benchmarks/fig5/data/summary.tsv
julia --project=benchmarks benchmarks/fig5/render_notebook.jl
```

Replace the stored summary path with `results/fig5/summary.tsv` to plot a
fresh scan. The notebook uses the stored measurements by default, so
plotting does not require the large PEPO input files.

The plot exports `output/pdf/hubbard_fig5_reproduction.pdf` and
`output/png/hubbard_fig5_reproduction.png`. The executed notebook is
`output/notebooks/hubbard_fig5.ipynb`. The editable Julia notebook source
is `notebook.jl`; `hubbard_fig5.ipynb` is its unexecuted IJulia form.
Set `FIG5_SUMMARY` and `FIG5_OUTPUT` to use other data or output directories
when running the notebook.

The default plot requires all 123 measured temperature/chemical-potential
points. `--allow-partial` explicitly enables a progress plot. Lines break
at missing or invalid samples. Both signed sector minima are stored;
the figure uses `xq = (x(+q) + x(-q))/2` in NS sectors
`(parity,N,Sz)=(0,0,±q)`. The horizontal lines are `c=1`, `x1=1/8`, and
`x2=1/2`. Their crossings are finite-RG diagnostics, not extrapolated
critical temperatures.

This scan is separate from the historical local `hubbard_bkt` experiments,
which used other thermal cutoffs, optimization budgets, and algorithms.
Those measurements are not substituted into the Figure 5 dataset.

## Checks and parallel runs

```sh
julia --project=. benchmarks/fig5/test_scan.jl
julia --project=. benchmarks/fig5/test_merge.jl
julia --project=benchmarks benchmarks/fig5/test_plot.jl
julia --project=benchmarks benchmarks/fig5/test_data.jl
```

Independent chemical potentials may be run in separate processes with
separate output directories. Never write concurrently to one scan directory.
The merger checks settings, source hashes, input hashes, and duplicate
coordinates before copying completed point files unchanged:

```sh
julia --project=. benchmarks/fig5/merge.jl --output-dir=results/fig5 \
  results/fig5-mu0 results/fig5-mu015 results/fig5-mu03
```
