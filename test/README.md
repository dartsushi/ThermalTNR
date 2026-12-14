# Tests

From the repository root, install the environments and run both Julia suites.

```sh
julia reproduce.jl setup
julia reproduce.jl check
```

The numerical tests run with eight Julia threads and one BLAS thread.
`environment_tnr.jl` checks independent dense objectives, finite-difference
gradients, finite environments, periodic normalization and CU1Irrep reflections.
`ising_transfer_spectrum.jl` checks strip geometry and tensor normalization.
`general_global_tnr.jl` and `ctm_convergence.jl` check the general objective
and convergence residuals. `benchmark_io.jl` exercises resumable calculations.

`paper_data.jl` checks the four measured input hashes, free-energy arithmetic,
thread metadata, the CFT normalization, malformed records, archived spectra,
and comparison of partial or complete fresh results. These checks use the
benchmark environment and run independently of the tensor solvers.

```sh
julia reproduce.jl setup --figures-only
julia reproduce.jl check --data-only
```

For a figure export, use `julia reproduce.jl figures`. For two full-budget
reference solves, use `julia reproduce.jl calculate --tasks reference`
and `julia reproduce.jl compare`. The [root instructions](../README.md)
list the full temperature, weight and spectrum stages.
