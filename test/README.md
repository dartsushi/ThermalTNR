# Tests

From the project root:

```sh
python3 reproduce.py check
```

The public checks cover Ising and six-vertex ice. They need no personal
input tensors or local experimental datasets.

`runtests.jl` runs the numerical tests with eight Julia threads and one
BLAS thread. `environment_tnr.jl` checks independent dense objectives,
finite-difference gradients, finite environments, periodic normalization,
and CU1Irrep reflections. `ising_transfer_spectrum.jl` checks strip geometry
and tensor-normalization invariance. `general_global_tnr.jl` and
`ctm_convergence.jl` check the general objective and convergence residuals.
`benchmark_io.jl` verifies safe resume and rejects duplicate or incompatible
output records.

`test_reproduction.py` checks the four measured input hashes, free-energy
arithmetic, thread metadata, the selected CFT normalization, and invalid
records. It uses only Python's standard library. Run it separately with:

```sh
python3 reproduce.py check --python-only
```

`python3 reproduce.py figures` executes a copy of the editable PRL notebook
and exports the three manuscript figures. Full numerical scans are separate:
use `calculate --tasks reference` followed by `compare` for two full-budget
reference solves, or the temperature/alpha/spectrum stages listed in the
root README.
