# Reproduction validation

## Julia reproduction workflow, 14 December 2026

The Julia port was checked with Julia **1.12.0-beta3**, TNRKit **0.8.0** at
revision `d72b76dd51dc6d8aaae86d1519528342c51d0861`, TensorKit **0.17.3**,
OptimKit **0.5.1**, and CairoMakie **0.15.17**. Setup in a clean public export
fetched the pinned TNRKit tree and instantiated both Julia manifests.

| Check | Result |
| --- | --- |
| Scientific-data tests | 19 passed, including incomplete runs and corrupt records |
| Numerical and resume tests | 181 passed with eight Julia threads and one BLAS thread |
| SHA-256 | All four stored manuscript TSVs match the recorded hashes |
| Free energies | 48 distinct model, method and temperature points, plus all 13 weights |
| Ising CFT | 1,926 transfer modes validated in both sectors across all 40 RG steps |
| Manuscript export | Three vector PDFs and three PNG previews, with PDF widths of 7 and 3⅜ inches |
| Julia notebook | The IJulia kernel and headless Literate run both displayed three figures and exported identical PNGs |
| Table I | Julia's generated LaTeX matches the checked-in table byte for byte |
| Fig. 2 vector coordinates | All 1,429 markers extracted from arXiv:2508.05406v2 match the archived TSV byte for byte |
| Convergence controls | The archived χ = 16 and CTM480 spectra were loaded and rendered |

```sh
julia reproduce.jl setup
julia reproduce.jl check
julia reproduce.jl validate
julia reproduce.jl figures --output-dir results/figures
```

The checked-in PDFs and PNGs are the original manuscript artwork. The Julia
renderer uses the same measured series, limits and panel widths. Font metrics
and marker shapes can differ between renderers.

## Original public export, 6 December 2026

Before the Julia port, a clean export passed 181 numerical and resume tests
and five Python scientific-data tests. The original Python 3.12.9 renderer
reproduced the stored artwork at a 1,200-pixel comparison width.

## Full-budget reference calculations

Fresh runs on 26 November and 14 December 2026 gave the values below.
Both reference solves used chi=chi_env=16, alpha=10,
40 RG steps, 600 loop iterations, CTM cap 160, gradient tolerance 5e-8,
CTM tolerance 1e-7, eight Julia threads, and one BLAS thread. The six-vertex
value is per original vertex after the exact 2x2 starting block.

| Model | Fresh free energy | Absolute error | Difference from stored value |
| --- | ---: | ---: | ---: |
| Critical Ising, Z2Irrep | -2.109651145166499 | 5.582920792335244e-10 | 0.0 |
| Six-vertex ice, CU1Irrep | -0.43152355053603636 | 4.4185836500787445e-7 | 0.0 |

```sh
julia reproduce.jl calculate --tasks reference
julia reproduce.jl compare
```

Re-running the reference stage verified that completed solves were reused
without changing measured TSV bytes. The fixed-budget loop/CTM tolerance
misses were 35/38 for Ising and 3/8 for six-vertex ice. These are retained
solver diagnostics, not claims that every inner fit was converged.

The Julia port was verified against the stored full temperature, weight and
spectrum scans. The two reference points above were recalculated from the
microscopic tensors.
