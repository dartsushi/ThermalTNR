# Optional PEPO generation environment

The Fig. 5 scan can use existing evolved PEPO files directly. This environment
also runs `../generate.jl`, an adaptation of the supplied
`CFT_PEPOs_clean.jl` model and evolution algorithm. The default generation
covers all three displayed chemical potentials, μ₊ = 0, 0.15, 0.3, with
V = 4, μ₋ = 0.5, p = 3, 256-bit BigFloat cluster expansion, Δβ = 0.01,
D = 12, and β up to 10. The PEPO model is in the particle-hole-transformed
exciton convention.

From the repository root:

```sh
julia --project=benchmarks/fig5/generation -e 'using Pkg; Pkg.instantiate()'
julia --project=benchmarks/fig5/generation --threads=8 benchmarks/fig5/generate.jl
```

This produces `results/fig5-pepos/BKT_U_4.0_h_0.5_plus_<mu>_D_12.jld2`.
Pass that directory as the scan's `--input-dir`. The script saves the initial
β = 0.01 layer and every evolved layer by default. `--help` lists output,
step-size, checkpoint-stride, and cutoff options. Existing files are never
overwritten. An interrupted run leaves a `.jld2.partial` file, and restarting
requires a fresh destination.

A small API/serialization check uses:

```sh
julia --project=benchmarks/fig5/generation --threads=2 benchmarks/fig5/generate.jl \
  --mu=0 --beta-max=0.02 --output-dir=/tmp/fig5-generator-check
```

## Dependency provenance

The attachment does not specify the original ClusterExpansions revision.
This environment pins the public `all` branch commit
`5dfe0b2e150e8783d171fa6ed5818de27ecc18ce` of
[ClusterExpansions](https://github.com/sanderdemeyer/ClusterExpansions/tree/5dfe0b2e150e8783d171fa6ed5818de27ecc18ce)
and includes a resolved Manifest. It is a reconstruction environment, not a
verified identification of the original manuscript's PEPO producer.
A matching Hamiltonian and settings alone do not prove numerical identity
with the supplied PEPO files.

ClusterExpansions 0.2.0 requires MPSKit 0.13.13 and TimerOutputs 0.5.29.
TensorKit 0.17.3 in the root numerical environment instead requires
TimerOutputs 1. This isolated environment therefore uses TensorKit 0.17.1,
matching the upstream ClusterExpansions Manifest. Root dependencies remain
unchanged. Generated outputs record the generator, Project and Manifest
hashes, dependency revision, numerical settings, and thread counts.

The attached generator's SHA-256 is
`fbc8c0e2b6b3ff42cb06f9477ae001ba7533ccd2a1d9e42a00929596b4224f24`.
Its `exciton_CFT_operators` definition is retained verbatim.

## Validation performed

The two-layer μ₊ = 0 smoke calculation completed successfully at β = 0.01
and 0.02. Both saved TensorMaps were loaded in the root TensorKit 0.17.3
environment. Their spaces, types, and parameters matched the existing local
PEPO input, and both the full-tensor relative difference and the traced
2D-tensor relative difference were exactly zero at each of these two β
values. This validates the initial cluster expansion, first time step, and
serialization compatibility. An additional continuation from the freshly
generated layers applied the same native `NoEnvTruncation` update and normalization through β = 6.8.
At β = 1.0, 4.0, and 6.8, the regenerated μ₊ = 0 full tensors and traced 2D
tensors were also exactly equal to the existing local inputs. This checks
680 accumulated time slices for the μ₊ = 0 case. It does not identify the
original generating revision or validate agreement with the manuscript's
plotted CFT values.

Before generation, the script checks the active environment and loaded
versions of ClusterExpansions, TensorKit, TensorKitTensors, and JLD2. It also
hashes each actual package directory with Git's tree algorithm and compares
it against its resolved Manifest tree. The ClusterExpansions revision and
tree must match the pinned values. These observed package versions and
source hashes are recorded in the output provenance.

The continuation diagnostic is available as `../check_generation.jl`. After
running the two-layer generator check above, use a complete reference PEPO
file with the matching parameters:

```sh
julia --project=benchmarks/fig5/generation --threads=2 benchmarks/fig5/check_generation.jl \
  --generated=/tmp/fig5-generator-check/BKT_U_4.0_h_0.5_plus_0.0_D_12.jld2 \
  --reference=PEPO_hubbard/BKT_U_4.0_h_0.5_plus_0.0_D_12.jld2 \
  --betas=1,4,6.8 --output-dir=results/fig5-generator-check
```

The initial β = 0.01 and 0.02 comparisons are always included. The check
uses the same fixed elementary layer, native oblique truncation, and
normalization as `time_evolve`, without repeating the BigFloat cluster
expansion. It writes the compared tensors and observed differences to
JLD2 and TSV files. Nonzero tensor differences can reflect virtual gauge
changes and do not alone demonstrate a physical difference.
