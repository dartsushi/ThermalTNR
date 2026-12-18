# Thermal Ising PEPO comparison

This benchmark uses the square-lattice Hamiltonian
\(H=-\sum_{\langle ij\rangle} Z_i Z_j -g\sum_i X_i\), with Pauli matrices, \(J=k_B=1\), and \(g=1\). All free energies are per spin. Entry 21 in each supplied archive corresponds to this field on the grid `0:0.05:3.1`.

The [bulk free-energy plot](../../output/pdf/ising_g1_pepo_free_energy.pdf) shows both PEPOs at each time step, with their absolute difference in the inset. The [referee response](referee_response.md) gives the numerical comparison and measured computational costs.

| Three-site cluster input | SHA-256 |
|---|---|
| `Sym_pepo_list_0.1.jld2` | `f8b97d08d4278205f34e5a6a05e4c2c6bb0f4efe5fda65186dd4a1e5a2620a57` |
| `Sym_pepo_list_0.01.jld2` | `69cee596aef32565e82434bd7a5cbf2110ad62256dbe01a0a645f3c7ecdd5bc5` |

The cluster PEPO has elementary virtual dimension 3. The second-order Trotter PEPO has dimension 2. Its layer is a half field step, a full step of all commuting Ising bonds, and a second half field step. Expanding each bond exponential into its identity and \(Z_iZ_j\) terms gives its dimension-two representation. Both constructions use the same physical time step, temperature, spin-flip sectors, and retained bond dimensions.

## Reproduce the calculations

Run these commands from the ThermalTNR repository root after setting up its Julia project. Set `ISING_PEPO_DIR` to the directory containing the two JLD2 archives. It defaults to `~/Downloads`.

```sh
julia --project=. --threads=8 benchmarks/ising_pepo/finite.jl
julia --project=. --threads=8 benchmarks/ising_pepo/check_column.jl
julia --project=. --threads=8 benchmarks/ising_pepo/bulk.jl 12 16 24 32
julia --project=. benchmarks/ising_pepo/comparison.jl --cutoffs
julia --project=benchmarks benchmarks/ising_pepo/plot.jl
julia --project=. --threads=8 benchmarks/ising_pepo/profile.jl cluster 0.01 7.0
julia --project=. --threads=8 benchmarks/ising_pepo/profile.jl cluster 0.01 0.5
```

The bulk calculation traces the physical indices of the streamed column and contracts the resulting uniform infinite square network with C4v CTMRG. Each thermal addition selects the leading singular vectors of a fused leg, using the same basis on all four legs. Each site's spatial tensor is checked for rotation and reflection symmetry. For a normalized column with accumulated log scale \(s\), the reported density is \(f=-(s+\log Z_{\rm spatial}/N)/\beta\).

The common grid is \(\beta=0.1,0.2,\ldots,7.0\). The fine-step run at \(\chi_\tau=12\) also samples \(0.41,0.42,\ldots,0.49\). Both \(\chi_\tau=12\) and 24 cover the common grid, with 16 and 32 checked at selected temperatures. The comparison table and figure use \(\chi_\tau=24\) and CTM boundary dimension 16. At eight common temperatures the boundary dimension is also increased to 24 for each temporal cutoff. The individual bulk tables include CTMRG sweep counts and the changes in the normalized fourth powers of the corner singular values, with a target of \(10^{-10}\).

The open \(3\times3\) test contracts each complete elementary PEPO into a \(512\times512\) matrix and diagonalizes it. Its eigenvalues give the thermal trace of any integer power of that layer without intermediate projections. The reference diagonalizes the original Hamiltonian on precisely the same nine sites and twelve bonds. An independent product of the field and interaction matrices checks the open-boundary Trotter PEPO, including its boundary normalization. A separate \(2\times2\) periodic test verifies the full two-layer operator, including the normalization of all four sites, against the square of the one-layer operator at untruncated temporal rank.

The profiling script starts from a supplied elementary layer and times the streamed thermal pass and a 12-step Global-TNR spatial contraction separately. It runs the same trajectory once to warm the kernels, then runs garbage collection. Overall peak resident memory, read from `Sys.maxrss()`, includes Julia, compilation, and warm-up. Stage timing starts with the elementary PEPO in memory. Julia uses eight threads, with BLAS and TensorKit's internal manipulation and transformation each set to one thread. The bulk scan distributes independent trajectories over the Julia threads. Run each profile in a fresh process with other benchmarks idle during the timed pass.

The Global-TNR profile uses \(\chi_\tau=12\), maximum spatial and environment dimensions of 10, and \(\alpha=10\). Its stopping tolerances are \(10^{-7}\) on the CTM spectrum residual and \(5\times10^{-8}\) on the loop gradient norm. The per-step tables record both residuals, iteration counts, actual spatial dimensions, and the free energy including the thermal normalization.
