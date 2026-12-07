# Paper benchmarks

Use the root [`reproduce.py`](../reproduce.py) entry point for setup, checks,
fresh calculations, and figure generation. See the [root instructions](../README.md)
for complete commands and solver settings.

| File | Purpose |
| --- | --- |
| `free_energy_comparison.jl` | Table I and seven-temperature scan at chi=16 |
| `critical_ising.jl` | Resumable alpha scan and CFT tensor checkpoints |
| `ising_transfer_spectrum.jl` | Strip spectra and central-charge normalization |
| `reproduce.jl` | Sequential eight-thread stages and run provenance |
| `common.jl` | Strict TSV readers and append handling |
| `free_energy_comparison.tsv` | 48 measured model/method/temperature points |
| `ising_alpha.tsv` | 13 alpha values, CTM cap 160 |
| `ising_fig2_chi24.tsv`, `ising_fig2_chi24_run.tsv` | Selected CFT spectrum and solver diagnostics |
| `paper_data_sha256.json` | Hashes of the four public TSV inputs |
| `prl_figures.ipynb` | Editable Ising/six-vertex manuscript figures |

The stored scientific input files are treated as reference measurements.
Their hashes are checked by the tests. Review deliberate measurement changes
before updating `paper_data_sha256.json`; fresh calculations belong in `results/`.
Calculations default to `results/reproduced/`, and generated figures go under
`output/`. The plotting helpers honor `THERMALTNR_OUTPUT_DIR`; the PRL notebook
also honors `THERMALTNR_DATA_DIR` for a fresh calculation directory.

The earlier chi=16 and CTM480 spectra remain accessible through the plotting
helper's archive lookup. Historical sweeps, old figure variants, and digitized
published coordinates are in [`archive/`](../archive/README.md). Their detailed
interpretation is retained in [`docs/benchmark_notes.md`](../docs/benchmark_notes.md).
