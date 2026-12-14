# Detailed numerical notes

These notes preserve the methods and convergence history. Use the root
[README](../README.md) for the current setup, output locations, and reproduction commands.

# Environment-weighted Loop-TNR for the square-lattice Ising model

The calculation uses zero field, isotropic nearest-neighbor coupling $J=1$, and $k_B=1$. Both the loop bond dimension `χ` and the CTM boundary dimension `χenv` count the total number of states across the even and odd `Z2Irrep` sectors.

## Manuscript figures

Open the [plotting notebook](../benchmarks/prl_figures.ipynb) with a Julia 1.12 kernel to edit the colors, markers, axis limits, legends and panel spacing. It reads the measured TSV files, previews each figure inline and exports the three PDFs in its final cell. The [REVTeX figure blocks](../benchmarks/prl_figures.tex) contain the captions and size the horizontal benchmark to the text width. The horizontal benchmark is 7 inches wide, and the spectrum and appendix plots are 3⅜ inches wide. [APS figure guidelines](https://journals.aps.org/authors/style-basics)

| Manuscript location | Figure |
| --- | --- |
| Main text, Table I replacement | [(a) The near-critical temperature sweep and (b) errors by algorithm](../output/pdf/free_energy_benchmarks.pdf) |
| Main text, Fig. 2 | [Critical Ising spectrum at $\alpha=10$ and $\chi=24$](../output/pdf/ising_fig2.pdf) |
| Appendix | [Critical Ising weight dependence at the 160-sweep CTM cap](../output/pdf/ising_alpha.pdf) |

## Table I and the near-critical temperature sweep

[Table I (LaTeX)](../benchmarks/table1.tex) gives measured absolute errors $|f-f_{\rm exact}|$ at bond dimension 16. The two columns use critical Ising with `Z2Irrep` and equal-weight six-vertex ice with `CU1Irrep`. GTRG uses CTM-HOTRG. The archived Ising comparison gives $6.9057\times10^{-7}$ for this variant, which rounds to the paper's GTRG entry. The local Loop-TNR and GlobalTNR rows use the same symmetric loop optimizer at $\alpha=0$ and $10$, respectively. [Ueda et al., Table I](https://arxiv.org/abs/2508.05406v2) · [Table I as a vector figure](../archive/figures/table1_errors.pdf)

![Absolute error versus temperature on the left and algorithm on the right](../output/png/free_energy_benchmarks.png)

For square ice, $a=b=c=1$, $\Delta=1/2$, and $\beta=1$. The exact free energy per vertex is $-\tfrac32\log(4/3)$. All five methods start from the same exactly contracted $2\times2$ block. Two microscopic arrows can fuse to a neutral charge, giving the CTM a nonzero symmetry-preserving boundary. The input leg dimension is four, and the reported free energies include the factor of one quarter per original vertex. The dimension cap counts both states of a nonzero-charge doublet. [Lieb's square-ice solution](https://doi.org/10.1103/PhysRev.162.162)

The symmetric loop uses charge conjugation when reflecting a leg. It exchanges the two states of a charged doublet and contributes a minus sign in the reflection-odd neutral singlet. This sign is needed in the filtering, loop assembly and CTM reflections. Checks against an independent periodic row transfer give $Z_{2\times2}=18$, $Z_{4\times4}=2970$ and $Z_{8\times8}=2{,}901{,}094{,}068{,}042$. Both loop splits needed for the last check fit exactly at $\chi=16$.

At $\alpha=10$ the absolute errors are $5.58\times10^{-10}$ for critical Ising and $4.42\times10^{-7}$ for ice. The matched local errors are $2.36\times10^{-8}$ and $8.85\times10^{-6}$. The critical Ising TRG, GTRG and CTMRG values reproduce Table I to its printed precision. Table I gives $3.5\times10^{-8}$ for its local Loop-TNR calculation.

The temperature panel plots $|f-f_{\rm Onsager}|$ at seven temperatures, $T/T_c=0.994,0.996,\ldots,1.006$. The dashed line marks $T_c=2/\log(1+\sqrt2)$. Each symbol is a separate temperature solve. The table and figure share their critical-point runs. [Vector figure](../archive/figures/ising_near_tc.pdf) · [Numerical results, including convergence diagnostics](../benchmarks/free_energy_comparison.tsv) · [Onsager's solution](https://doi.org/10.1103/PhysRev.65.117)

GlobalTNR has the lowest relative error at all seven retained temperatures. Its critical-point relative error is $2.65\times10^{-10}$. An independent 65-decimal evaluation of Onsager's integral agreed with the stored Float64 references to within $4.7\times10^{-16}$. The four endpoint temperatures from the earlier sweep are archived separately. [Earlier endpoint measurements](../archive/exploration/ising_temperature_endpoints.tsv)

The runs use eight Julia threads and one BLAS thread. TRG, BTRG ($k=-1/2$), and both loop methods use 40 RG steps. HOTRG and GTRG use 20 steps, each increasing the represented area by four. The standalone CTM uses the square-symmetric corner-transfer algorithm with a $10^{-12}$ tolerance on the normalized corner-density spectrum and a 10,000-sweep cap. GTRG allows 10,000 initial environment sweeps with tolerance $10^{-11}$ and uses 31 updates per RG step. Each GlobalTNR loop fit allows 600 L-BFGS iterations and 160 CTM sweeps, as in the earlier weight comparison below. At critical Ising, 35 of 40 loop fits and 38 CTM solves exceeded their tolerances. For ice those counts were 3 and 8. Timings are elapsed solve times and can include Julia compilation.

Run the following from the project root. The Julia driver resumes completed points from the TSV and accepts a different output path as its second argument for a fresh run.

```sh
julia --project=. --threads=8 benchmarks/free_energy_comparison.jl table
julia --project=. --threads=8 benchmarks/free_energy_comparison.jl sweep
julia --project=benchmarks benchmarks/plot_free_energy_comparison.jl
```

## Critical Ising weight dependence and the Fig. 2 spectrum

The appendix weight scan uses $J=k_B=1$, $T=T_c$, `Z2Irrep`, $\chi=\chi_{\rm env}=16$, and the same 40 RG steps and solver tolerances as Table I. Every weight starts from the same microscopic tensor. The vertical axis gives the absolute error per spin. Open circles mark the sampled weights. The horizontal axis is linear up to $\alpha=1$ and logarithmic above it. All plotted weights use a 160-sweep CTM cap and $\alpha=0$ skips CTM. [Weight-scan figure](../output/pdf/ising_alpha.pdf) · [Full-precision data and convergence counts](../benchmarks/ising_alpha.tsv) · [Separate sweep-cap checks](../archive/exploration/ising_convergence.tsv)

Across the 13 weights, the absolute error falls from $2.36\times10^{-8}$ at $\alpha=0$ to a sampled minimum of $1.21\times10^{-10}$ at $\alpha=6$, rises to $2.75\times10^{-9}$ at $\alpha=8$, and reaches $5.58\times10^{-10}$ at $\alpha=10$. The signed error changes from negative at $\alpha=16$ to positive at $\alpha=24$. At $\alpha=6$, 35 of 40 loop fits and 38 of 40 CTM solves exceeded their tolerances at the original caps. Raising the CTM cap to 480 gave $2.39\times10^{-9}$ at $\alpha=6$ and $1.79\times10^{-9}$ at $\alpha=10$, reversing their ordering.

Fig. 2 uses the normalized tensor at each of 40 RG steps of the $\alpha=10$, $\chi=\chi_{\rm env}=24$ flow. The black crosses show scaling dimensions up to 4 and the red crosses show the central charge. For comparison, the data files also contain the independently calculated $\alpha=1$ flow and the published marker centers extracted from the v2 PDF, with graphical precision of about $2\times10^{-4}$. [Vector figure](../output/pdf/ising_fig2.pdf) · [Transfer eigenvalues and residuals at χ = 24](../benchmarks/ising_fig2_chi24.tsv) · [Run settings and free-energy diagnostics](../benchmarks/ising_fig2_chi24_run.tsv) · [Earlier χ = 16 spectra](../archive/convergence/ising_fig2_spectrum.tsv) · [Original Fig. 2](https://arxiv.org/pdf/2508.05406v2#page=2) · [Published marker coordinates](../archive/reference/ising_fig2_published.tsv)

For square isotropy, the normalization strip has height and circumference $(2,2)$ and the tilted strip has $(\sqrt2,2\sqrt2)$ in coarse-lattice units. Both contain four tensors, so the bulk normalization cancels in the ratio of their even-sector vacuum eigenvalues $\lambda_4/\lambda_2$. For tilted-strip eigenvalue $\lambda_j$ the observables are

$$
c=-\frac{12}{\pi}\log\frac{\lambda_4}{\lambda_2},\qquad
\Delta_j=-\frac{1}{\pi}\log\left|\frac{\lambda_j}{\lambda_4}\right|.
$$

The strip calculation keeps up to 25 nonzero eigenvalues per $\mathbb Z_2$ sector. It uses direct diagonalization for small blocks and seeded Arnoldi iterations otherwise. Each displayed central charge is measured from the vacua. The horizontal lines mark the exact Ising values.

In the earlier $\chi=16$ study, at $\alpha=1$ the computed central charge and lowest odd scaling dimension agree with the published markers within $1.3\times10^{-4}$ at every step through 30. At RG step 20 the flow gives $c=0.500005$ and lowest odd scaling dimension $\Delta_\sigma=0.125032$, close to the exact $1/2$ and $1/8$. At step 40 they drift to $0.49150$ and $0.16009$. The published markers there give approximately $0.4922$ and $0.1585$. The $\alpha=10$ flow stays closer to the exact values at step 40, with $c=0.49881$ and $\Delta_\sigma=0.13753$. The largest scaled eigenvalue residual in either run was $5.3\times10^{-13}$.

At $\chi=\chi_{\rm env}=24$ and $\alpha=10$, RG step 20 gives $c=0.5000061$ and $\Delta_\sigma=0.1250044$. At step 40 these are $0.4998096$ and $0.1299598$, compared with $0.4988072$ and $0.1375279$ at $\chi=16$. The final absolute free-energy error is $1.77\times10^{-10}$. The 40-step flow took 1,014 s with eight Julia threads and one BLAS thread. It used the same 600-iteration loop-fit and 160-sweep CTM caps as the earlier study. The gradient tolerance was missed at 35 steps and the CTM spectrum tolerance at all 40. The largest scaled transfer-eigenvalue residual was $9.8\times10^{-13}$.

Increasing only the CTM cap from 160 to 480 sweeps gave $c=0.4993589$, $\Delta_\sigma=0.1340768$, and $\Delta_\epsilon=1.0006301$ at step 40. The 160-sweep values were $0.4998096$, $0.1299598$, and $1.0001876$. Thus the larger cap increased all three late-RG errors, while reducing the absolute free-energy error to $3.69\times10^{-11}$. The 480-sweep flow took 1,633 s with eight Julia threads and one BLAS thread. The CTM tolerance was missed at 34 of 40 steps and the loop-gradient tolerance at 35. At step 40 the CTM converged in 132 sweeps with residual $9.96\times10^{-8}$. The largest scaled transfer-eigenvalue residual was $5.3\times10^{-13}$. The manuscript plot selects the 160-sweep data for its smaller late-RG CFT errors. [480-sweep trial figure](../archive/figures/ising_fig2_sweeps480.pdf) · [480-sweep spectrum](../archive/convergence/ising_fig2_chi24_sweeps480.tsv) · [480-sweep run settings and diagnostics](../archive/convergence/ising_fig2_chi24_sweeps480_run.tsv)

```sh
julia --project=. --threads=8 benchmarks/critical_ising.jl alpha
julia --project=. --threads=8 benchmarks/critical_ising.jl spectrum 24
julia --project=. --threads=8 benchmarks/critical_ising.jl spectrum 24 10 480
julia --project=benchmarks benchmarks/plot_critical_ising.jl
julia --project=. --threads=8 test/ising_transfer_spectrum.jl
```

The Julia spectrum command accepts a bond dimension, an optional weight and a CTM sweep cap, for example `spectrum 24 10 480`. The Julia plotting command accepts `--chi 16` for the earlier bond dimension and `--ctm-sweeps 480` for the larger CTM cap. In the notebook, set `spectrum_chi` and `spectrum_sweeps` in the data-loading cell and rerun the spectrum and export cells. To re-extract the published reference coordinates, run `julia --project=benchmarks benchmarks/extract_fig2.jl /path/to/2508.05406v2.pdf`. The benchmark environment includes Poppler.

## Normalization convention

The implementation fixes the otherwise arbitrary scale of the two objective
terms by dividing the local residual by the squared plaquette norm and the
environment residual by the squared target contraction. Thus the recorded
alpha=10 belongs to the relative-normalized objective written below.
Multiplying this objective by the squared plaquette norm gives an
unnormalized environment coefficient

$$
\alpha_{\mathrm{effective}}=\alpha\frac{\|A\|_F^2}{|\Gamma A|^2}.
$$

Comparing numerical alpha values with Eq. (1) of the paper requires matching
the tensor and environment normalization conventions. In each inner fit,
the CTM environment and the preconditioner constructed from the initial loop
are held fixed. The environment is recomputed at the next RG scale.

## Run a calculation

From the project root, start Julia with `julia --project=. --threads=8`. The paper environment is installed by `julia reproduce.jl setup`, which creates a pinned local TNRKit snapshot. The benchmarks used Julia 1.12.0-beta3, TNRKit 0.8.0 at commit `d72b76d`, TensorKit 0.17.3 and OptimKit 0.5.1. On a machine with the TNRKit checkout in a different location, pass `--tnrkit-path /path/to/ThermalTNRKit.jl` to setup.

```julia
using LinearAlgebra, TensorKit, TNRKit
BLAS.set_num_threads(1)
include("EnvironmentTNR.jl")
using .EnvironmentTNR

β = Float64(ising_βc)
r = ising_free_energy(β; χ=16, χenv=16, steps=40)
r.free_energy
r.history[end]
```

The same scheme accepts a TNRKit tensor and supports its standard runner and finalizers.

```julia
s = GlobalLoopTNR(classical_ising(Z2Irrep, β); χenv=16)
norms = TNRKit.run!(s, truncrank(16), maxiter(40); verbosity=0)
f = TNRKit.free_energy(s, norms, β)
```

## What the environment optimizes

At each RG scale, TNRKit's `entanglement_filtering` and `ef_oneloop` supply the filtered, open 2×2 plaquette $A$ and an initial three-leg tensor $S$ for its loop approximation $B(S)$. CTMRG starts from a parity-even boundary at each scale. It grows the reflected cell with TNRKit's `block_four_corner`, giving four corners and eight edges around the plaquette. Keeping these fixed, the fit minimizes

$$
\frac{\|B(S)-A\|_F^2}{\|A\|_F^2}
+ \alpha\left(\frac{\Gamma B(S)-\Gamma A}{\Gamma A}\right)^2.
$$

The relative normalization makes the weight independent of the arbitrary tensor and boundary scales. The original three-temperature benchmark below uses α = 1. Its matched local control uses α = 0 and skips CTMRG. Both use reflection-related copies of $S$, the same analytic gradient for the local term, preconditioned L-BFGS, and TNRKit's `combine_4S` for coarse graining. The preconditioner uses the normal matrix $M$ formed by the other seven sites of the initial loop, with diagonal shift $10^{-6}\|M\|_F$. This implements the plaquette objective of Ueda et al. and uses the corner-and-edge representation of the environment described by Morita and Kawashima. [Ueda et al., Eq. 1 and Fig. 1](https://arxiv.org/abs/2508.05406v2) · [Morita and Kawashima, Sec. II](https://doi.org/10.1103/PhysRevB.103.045131)

Each RG step halves the number of sites. With Frobenius normalization factors $n_r$ starting at the microscopic tensor and a final normalized tensor $T_N$, the finite-depth estimate is

$$
-\beta f_N = \sum_{r=0}^{N} 2^{-r}\log n_r
+ \frac{\log Z_{2\times2}(T_N)}{4\,2^N}.
$$

The last term closes a periodic square of four tensors. The reported Onsager errors use the thermodynamic-limit free energy.

## Measured accuracy

The 18-run sweep used 40 RG steps, eight Julia threads and one BLAS thread on Apple M2-class hardware. Each solve was timed after compilation warm-up. The loop fit allowed 600 iterations with gradient tolerance $5\times10^{-8}$. The CTM allowed 160 sweeps with tolerance $10^{-7}$ on the largest change in normalized corner-density spectra across the cell. Each global run used $\chi_{\rm env}=\chi$.

![Relative free-energy errors for three temperatures and three loop bond dimensions](../archive/figures/ising_z2.png)

The χ = 16 table gives absolute free-energy error per spin and wall time. The additional α = 10 runs used the same loop and CTM budgets at all three temperatures.

| $T/T_c$ | Local, α = 0 | CTM, α = 1 | CTM, α = 10 |
| ---: | ---: | ---: | ---: |
| 0.95 | 6.44 × 10⁻⁹ (11.7 s) | 3.76 × 10⁻⁹ (16.1 s) | 3.11 × 10⁻¹⁰ (17.7 s) |
| 1.00 | 2.36 × 10⁻⁸ (65.7 s) | 1.05 × 10⁻⁸ (124.8 s) | 5.58 × 10⁻¹⁰ (129.2 s) |
| 1.05 | 1.76 × 10⁻⁸ (15.1 s) | 1.88 × 10⁻⁹ (20.8 s) | 1.75 × 10⁻¹⁰ (24.0 s) |

The default environment weight reduced the error in eight of the nine matched comparisons. The exception was χ = 4 at $1.05T_c$. At criticality and χ = 16 the final RG step changed $f$ by about $3\times10^{-13}$. The α = 1 loop gradient exceeded its tolerance at 35 of 40 steps and the CTM spectrum residual exceeded its tolerance at 36. [Full sweep](../archive/exploration/ising_z2.tsv)

### Sensitivity to the environment and optimization

At χ = 16 and $T_c$, increasing the CTM budget to 480 sweeps reduced the α = 1 absolute error to $6.25\times10^{-9}$. Subsequently increasing the optimizer cap to 2,400 iterations gave $f=-2.109651150810785$, with absolute error $6.20\times10^{-9}$ and relative error $2.94\times10^{-9}$ in 385 s. The matched local fit had absolute error $1.37\times10^{-8}$ in 184 s. The tighter environment run exceeded the gradient tolerance at 34 steps and the CTM tolerance at 39. For comparison, Table I reports $\delta f=8.5\times10^{-10}$ at χ = 16. [Convergence runs](../archive/exploration/ising_convergence.tsv) · [Ueda et al., Table I](https://arxiv.org/abs/2508.05406v2)

Increasing only the boundary dimension from 8 to 16 at χ = 8 and $T_c$ changed the absolute error from $3.58\times10^{-7}$ to $3.67\times10^{-7}$ at the original sweep cap. [Boundary-dimension comparison](../archive/exploration/ising_convergence.tsv)

With α = 10, the 160-sweep critical run gave $f=-2.109651145166499$, or $5.58\times10^{-10}$ absolute error. Raising only the CTM cap to 480 sweeps gave $f=-2.109651146402397$, or $1.79\times10^{-9}$ absolute error in 211 s. The latter run recorded 35 loop fits above the gradient tolerance and 35 CTM solves above the spectrum tolerance. Both settings improved on α = 1 at the same budgets, while the smaller of the two errors was sensitive to the CTM cap. [Environment-weight and sweep comparisons](../archive/exploration/ising_convergence.tsv)

The native TNRKit CTM-TRG reference at χ = χenv = 16 gave absolute error $4.72\times10^{-7}$ in 0.76 s at $T_c$. This run allowed 160 initial CTM iterations, four boundary updates per coarse-graining step, and 20 steps with area factor four. The loop runs above used 40 steps with area factor two. [CTM-TRG reference results](../archive/exploration/ctm_trg_z2.tsv)

## Reproduce the benchmarks and checks

```sh
julia --project=. --threads=8 archive/exploration/ising.jl
julia --project=. --threads=8 archive/exploration/ising.jl --convergence
julia --project=. --threads=8 archive/exploration/ising.jl --ctm-trg
julia --project=. --threads=8 test/environment_tnr.jl
julia --project=benchmarks archive/exploration/plot_ising.jl
```

The benchmark commands write TSV to standard output. Passing bond dimensions after `ising.jl` selects a smaller sweep. The CairoMakie script reads the sweep and convergence TSV files. The tests check the weighted objective against an explicit eight-leg contraction, its gradient by finite differences, the CTM defect expectation against exact open-square transfer matrices, and the normalization against periodic 2×2 and 4×4 Ising lattices.
