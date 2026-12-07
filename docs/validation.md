# Reproduction validation

The public Ising/six-vertex workflow was checked on **6 December 2026**
with Julia **1.12.0-beta3**, Python **3.12.9**, TNRKit **0.8.0** at revision
`d72b76dd51dc6d8aaae86d1519528342c51d0861`, TensorKit **0.17.3**, and
OptimKit **0.5.1**.

## Clean public export

Checks were run in a separate export containing only files eligible for
Git, with personal experiment directories and tensor inputs absent.
The numerical source and dependency manifests were unchanged by cleanup.

| Check | Result |
| --- | --- |
| Julia numerical and resume tests, eight threads / BLAS 1 | 181 passed |
| Python scientific-data tests | 5 passed |
| Public input SHA-256 checks | All four TSV inputs unchanged |
| Table/temperature data | 48 unique measured points validated |
| Weight scan | All 13 weights validated |
| Ising CFT | 1,926 modes; both sectors at all 40 RG steps; normalization and residuals validated |
| Figure generation | Editable PRL notebook executed in the clean export |
| Figure rendering | All three regenerated PDFs render identically to the stored figures at 1,200-pixel width |
| Calculation entry point | Reference dry run selects eight Julia threads and sequential stages |

```sh
python3 reproduce.py validate
python3 reproduce.py check --python-only
julia --project=. --threads=8 test/runtests.jl
python3 reproduce.py figures
python3 reproduce.py calculate --tasks reference --dry-run
```

The full numerical parameter scans were not repeated during directory
cleanup. The stored measurements, hashes, normalizations, numerical test
suite, and figure regeneration were checked independently.

## Previously verified full-budget reference calculations

On 26 November 2026, both reference solves used chi=chi_env=16, alpha=10,
40 RG steps, 600 loop iterations, CTM cap 160, gradient tolerance 5e-8,
CTM tolerance 1e-7, eight Julia threads, and one BLAS thread. The six-vertex
value is per original vertex after the exact 2x2 starting block.

| Model | Fresh free energy | Absolute error | Difference from stored value |
| --- | ---: | ---: | ---: |
| Critical Ising, Z2Irrep | -2.109651145166499 | 5.582920792335244e-10 | 0.0 |
| Six-vertex ice, CU1Irrep | -0.43152355053603636 | 4.4185836500787445e-7 | 0.0 |

```sh
python3 reproduce.py calculate --tasks reference
python3 reproduce.py compare
```

Re-running the reference stage verified that completed solves were reused
without changing measured TSV bytes. The fixed-budget loop/CTM tolerance
misses were 35/38 for Ising and 3/8 for six-vertex ice. These are retained
solver diagnostics, not claims that every inner fit was converged.
