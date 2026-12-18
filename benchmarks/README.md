# Paper benchmarks

From the repository root, run `julia reproduce.jl setup --figures-only` and
`julia reproduce.jl figures` to redraw the paper from the stored measurements.
For fresh calculations, run `julia reproduce.jl setup` and select the stages
with `julia reproduce.jl calculate --tasks table sweep alpha spectrum`.
See the [root instructions](../README.md) for individual stages and settings.

| File | Purpose |
| --- | --- |
| `free_energy_comparison.jl` | Table I and seven-temperature scan at χ = 16 |
| `critical_ising.jl` | Resumable α scan and CFT tensor checkpoints |
| `ising_transfer_spectrum.jl` | Strip spectra and central-charge normalization |
| `reproduce.jl`, `common.jl` | Sequential calculation stages, provenance, and TSV resume checks |
| `paper_data.jl` | Typed TSV loading, validation of paper observables, and comparison of fresh solves |
| `prl_figures.jl` | Editable Julia source for the three manuscript figures and Table I |
| `prl_figures.ipynb` | The same cells for interactive use with IJulia |
| `paper_figures.jl` | CairoMakie axes, series styles, and PDF, PNG and LaTeX export |
| `Project.toml`, `Manifest.toml` | Julia environment for analysis, plotting and notebook execution |
| `free_energy_comparison.tsv` | 48 measured model, method and temperature points |
| `ising_alpha.tsv` | 13 weights at the 160-sweep CTM cap |
| `ising_fig2_chi24.tsv`, `ising_fig2_chi24_run.tsv` | Selected CFT spectrum and solver diagnostics |
| `paper_data_sha256.json` | SHA-256 hashes of the four manuscript input files |
| [`fig5/`](fig5/README.md) | Julia generator, native LoopTNR scan and notebook for Hubbard Figure 5 |

The plotting notebook and command line accept `THERMALTNR_DATA_DIR`,
`THERMALTNR_OUTPUT_DIR`, `THERMALTNR_SPECTRUM_CHI`, and
`THERMALTNR_SPECTRUM_SWEEPS`. Command-line options take precedence.
The stored dataset includes access to the archived χ = 16 and CTM480 spectra.
A custom data directory supplies its own spectrum and run metadata.

To render individual panels, select an archived spectrum, or extract the
published vector coordinates, use the following commands from the root.
The benchmark environment supplies the Poppler executable used by the extractor.

```sh
julia --project=benchmarks benchmarks/plot_free_energy_comparison.jl both --output-dir results/panels
julia --project=benchmarks benchmarks/plot_critical_ising.jl spectrum --chi 24 --ctm-sweeps 480 --output-dir results/ctm480
julia --project=benchmarks benchmarks/extract_fig2.jl /path/to/2508.05406v2.pdf
```

New runs belong in `results/`. Review deliberate changes to the measured TSVs
before updating their hash record. Historical sweeps, figure variants and
digitized coordinates are described in the [archive](../archive/README.md)
and [methods notes](../docs/benchmark_notes.md).
