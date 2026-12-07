# Transfer-matrix observables for the isotropic, reflection-symmetric Ising flow.
using LinearAlgebra, Random, TensorKit
import TNRKit

const SPECTRUM_COLUMNS = ("alpha", "rg_step", "z2_charge", "level_in_sector",
    "delta", "central_charge", "lambda2", "lambda4_over_lambda2_re",
    "lambda4_over_lambda2_im", "eigen_residual", "chi", "chi_env")

# A seeded start allows all momenta within each parity sector. Explicit small
# blocks preserve exact multiplicities at the first coarse-graining steps.
function strip_eigenvalues(tm, charge, λ2, step; nkeep=25)
    aux = Vect[Z2Irrep](Z2Irrep(charge) => 1)
    x = randn(Xoshiro(10_000 + 2 * step + charge), Float64, domain(tm) ← aux)
    n = length(x.data)
    apply(v) = tm(v) / λ2
    if n <= 128
        matrix = zeros(n, n)
        for j in 1:n
            fill!(x.data, 0)
            x.data[j] = 1
            matrix[:, j] .= apply(x).data
        end
        e = eigen(matrix)
        vals = e.values
        residuals = [norm(matrix * v - λ*v) for (λ, v) in zip(vals, eachcol(e.vectors))]
    else
        # The transfer product can be non-Hermitian. All residuals are measured
        # after scaling by the small-strip vacuum eigenvalue.
        solve(k) = TNRKit.eigsolve(apply, x, nkeep, :LM; krylovdim=min(k, n),
            maxiter=100, tol=2e-12, verbosity=0)
        vals, _, info = solve(60)
        if any(>(1e-10), info.normres)
            vals, _, info = solve(90)
        end
        residuals = info.normres
    end
    order = sortperm(abs.(vals); rev=true)
    significant = filter(i -> abs(vals[i]) > 1e-11, order)
    select = significant[1:min(end, nkeep)]
    all(i -> residuals[i] <= 1e-9, select) || error("Unresolved strip eigenvalue at RG step $step in sector $charge")
    return [(λ=ComplexF64(vals[i]), residual=residuals[i]) for i in select]
end

function ising_strip_spectrum(T, step)
    # Same reflected checkerboard as the authors' cft_inv. The two transfer
    # geometries each contain four tensors, so their vacuum ratio cancels the
    # bulk normalization. Square isotropy fixes the modular parameter to i.
    A = flip(permute(T, ((1, 2), (3, 4))), (1, 2))
    B = flip(permute(A, ((4, 2), (3, 1))), (1, 4))
    λ2 = TNRKit.area_term(A, B)
    isfinite(λ2) && λ2 > 0 || error("Invalid 2×2 vacuum at RG step $step")
    tm = TNRKit.CFTTransferMatrix(A, B, [sqrt(2), 2 * sqrt(2), 0])
    spectra = [strip_eigenvalues(tm, q, λ2, step) for q in 0:1]
    vacuum = first(spectra[1]).λ
    real(vacuum) > 0 && abs(imag(vacuum)) <= 1e-10 * abs(vacuum) || error("Invalid even-sector vacuum")
    normvac = abs(vacuum)
    c = -(12/π)*log(normvac)
    rows = [(; charge=q, level=j, delta=-log(abs(e.λ)/normvac)/π, c, λ2, value=e.λ, e.residual)
        for q in 0:1 for (j, e) in enumerate(spectra[q+1])]
    return rows
end

function write_ising_spectrum(io, α, tensors; χ=16, χenv=χ)
    # Work on four independent RG steps at a time within the eight-thread pool.
    for batch in Iterators.partition(eachindex(tensors), 4)
        jobs = [Threads.@spawn ising_strip_spectrum(tensors[step], step) for step in batch]
        for (step, job) in zip(batch, jobs)
            for r in fetch(job)
                println(io, join((α, step, r.charge, r.level, r.delta, r.c, r.λ2,
                    real(r.value), imag(r.value), r.residual, χ, χenv), '\t'))
            end
        end
        flush(io)
        @info "Measured transfer spectra" alpha=α through_step=last(batch)
    end
end
