# Figure 5 verification

The completed table contains 123 fresh measurements: 41 temperatures for
each of the three chemical potentials. All 123 central-charge measurements
are valid, and both plotted sector means are available at all 63 points in
the β ≥ 6 panel. The five notebook code cells execute without errors and
produce an inline figure plus PDF and PNG exports. Both exported formats
were visually inspected.

## Numerical equivalence to the supplied scan

An unmodified copy of the supplied `cft_scan.jl` was run with `ROBUST=1`,
`NBLAS=2`, eight Julia threads, μ₊ = 0, β = 6.8, D = 12, χ = 32, and
13 RG steps. It measured all steps. The new driver measured only step 13
while applying the same tensor updates and normalization at every step.

Both runs gave `c = 0.9976000093454097`. Their accumulated logarithmic
normalization and all 750 final scaling dimensions across 34 sectors were
identical, with absolute differences of zero. The new driver's sector-label parser
also handles the TensorKit display format explicitly. The original script's
quick printed neutral-sector lookup does not recognize that display format;
its stored spectra remain available and were used for this comparison.

The public helper tests cover scan arguments, saved-beta selection, sector
extraction, merge provenance and input hashes, duplicate rejection, masking,
missing-point gaps, and sector means. They comprise 21 scan tests,
15 merge tests, and 27 plotting tests, all passing. The completed 123-point
dataset also passes 14 integrity and reference-comparison checks.

## Agreement with the manuscript

The manuscript embeds Figure 5 as a raster image, not vector data. The
reference values below are approximate readings of its marker positions.
They are used only for comparison and never as calculated data.

| μ₊ | β | Observable | Fresh calculation | Manuscript, approximately |
| ---: | ---: | :--- | ---: | ---: |
| 0 | 6.0 | c | 0.319474 | 0.623 |
| 0 | 6.0 | x₁ | 0.592400 | 0.377 |
| 0.15 | 6.0 | c | 0.344552 | 0.345 |
| 0.15 | 6.0 | x₁ | 0.570727 | 0.571 |
| 0.3 | 6.0 | c | 0.165296 | 0.166 |
| 0.3 | 6.0 | x₁ | 0.783957 | 0.783 |
| 0 | 6.4 | c | 0.939691 | 0.985 |
| 0 | 6.4 | x₁ | 0.195946 | 0.161 |
| 0 | 6.4 | x₂ | 0.689581 | 0.604 |
| 0 | 6.8 | x₂ | 0.545736 | 0.523 |
| 0.15 | 6.8 | x₂ | 0.550237 | 0.550 |
| 0.3 | 6.8 | x₂ | 0.562492 | 0.562 |

The μ₊ = 0.15 and 0.3 checks agree within raster-reading precision. The
μ₊ = 0 discrepancy is substantially larger. Matching the supplied script
in the current environment therefore does not establish an exact
reproduction of the manuscript's blue curve. The exact producing
configuration remains unresolved; the attachments do not identify the
original TNRKit/Julia/BLAS environment. The
[follow-up investigation](investigation/REPORT.md) records loop-budget,
degenerate-cut, strict-D16, and matched global-TNR controls.
All fresh results are retained unchanged, with the actual input and source
hashes. No older dataset or fitted curve is substituted for μ₊ = 0.

The `valid` flag checks finite CFT data and reported measurement-solver
convergence. It does not certify convergence with bond dimension, RG depth,
or the fixed 12-sweep optimization budget.

## PEPO generation check

The model function in `generate.jl` is identical to the supplied generator.
The separate pinned generation environment successfully generated β = 0.01
and 0.02 for μ₊ = 0. Both tensors loaded in the numerical root environment
and matched the corresponding complete local PEPOs exactly: relative tensor
and traced-tensor differences were zero. Continuing the same NoEnvTruncation
evolution from these generated layers to β = 6.8 gave exact tensor and
traced-tensor equality at β = 1, 4, and 6.8 as well. This verifies the
available input's construction and thermal evolution at those checkpoints;
it does not identify the original manuscript's TNRKit/BLAS environment.

A separate μ₊ = 0.05 diagnostic also fails to match the manuscript blue
curve: at β = 6, it gives `c = 0.3146839559`, compared with approximately
0.623 in the figure. It is not included in the three-curve dataset.

The earlier attached PEPO copies were also inspected. They are truncated
byte prefixes of the complete local files, not independent input datasets.
They cannot supply an alternative μ₊ = 0 curve.
