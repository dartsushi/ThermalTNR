module IsingPEPO

using LinearAlgebra, JLD2, TensorKit
import TNRKit, ThermalTNR

export layer, column!, spatial_tensor, boundary_free_energy, configure, data_dir,
    g_field, beta_grid, check_betas, write_tsv, output_dir

const g_field = 1.0
const beta_grid = (1:70) ./ 10
const output_dir = joinpath(@__DIR__, "data")
data_dir() = get(ENV, "ISING_PEPO_DIR", joinpath(homedir(), "Downloads"))

function configure()
    BLAS.set_num_threads(1)
    TensorKit.set_num_transformer_threads(1)
    TensorKit.set_num_manipulation_threads(1)
end

function layer(method, dt; g=g_field)
    if method == "cluster"
        index = 1 + round(Int, g/0.05)
        1 <= index <= 63 && isapprox((index-1)*0.05, g; atol=1e-14) ||
            error("Field must lie on the input grid")
        list = JLD2.load_object(joinpath(data_dir(), "Sym_pepo_list_$(dt).jld2"))
        length(list) == 63 || error("Expected the 63-field Ising archive")
        site = list[index]
        all(isreal, site.data) || error("Expected a real Ising PEPO")
        A = real(site)
        d = convert(Array, A)
        size(d) == (2,2,3,3,3,3) || error("Unexpected PEPO dimensions")
        isapprox(d[:,:,1,1,1,1], Diagonal(exp.(dt*g .* [1,-1])); atol=1e-13) ||
            error("Vacuum block does not match the field and time step")
        return A
    end
    method == "trotter" || error("Unknown layer method $method")
    # In the X basis the physical field is diagonal and Z flips the spin.
    # On a bond exp(dt ZZ) = cosh(dt) II + sinh(dt) ZZ.
    P = Z2Space(0=>1, 1=>1)
    d = zeros(2,2,2,2,2,2)
    for (w,n,e,s) in Iterators.product(ntuple(_ -> 1:2, 4)...)
        k = w+n+e+s-4
        weight = sqrt(cosh(dt))^(4-k) * sqrt(sinh(dt))^k
        local_gate = iseven(k) ? Diagonal(exp.(dt*g .* [1,-1])) : [0.0 1.0; 1.0 0.0]
        d[:,:,w,n,e,s] .= weight .* local_gate
    end
    return TensorMap(d, P ⊗ P', P ⊗ P ⊗ P' ⊗ P')
end

function check_betas(betas, dt)
    steps = round.(Int, betas ./ dt)
    all(steps .> 0) && all(isapprox.(steps .* dt, betas; atol=2e-13, rtol=0)) ||
        error("Each target beta must be a positive integer multiple of dt")
    return steps
end

"""Stream the column and visit selected layer counts. Keep all normalization factors."""
function column!(visit, A, stops, cap)
    issorted(stops) && allunique(stops) && !isempty(stops) || error("Invalid layer counts")
    scale = log(norm(A))
    site = A / norm(A)
    target = 1
    for step in 1:last(stops)
        if step > 1
            # For a reflected real site the two fused-leg Gram matrices coincide.
            # The same retained orthonormal basis serves all four virtual bonds.
            R = TNRKit.QR_two_pepo_left(site, A, 3)
            _, _, Vh = svd_trunc(R; trunc=truncrank(cap))
            site = ThermalTNR.ThermalEvolution.compose_wnes(site, A, Vh', Vh', Vh, Vh)
            n = norm(site)
            isfinite(n) && n > 0 || error("Invalid column normalization")
            site /= n
            scale += log(n)
        end
        if step == stops[target]
            visit(step, site, scale)
            target += 1
        end
    end
    return nothing
end

function spatial_tensor(site)
    T = TNRKit.pepo_to_2d(site)
    U = permute(flip(T, (1,2); inv=true), ((),(3,4,2,1)))
    residual = max(norm(T-T'), norm(U-TNRKit.rotl90_pf(U))) / norm(T)
    residual < 1e-10 || error("C4v residual $residual")
    return T
end

function boundary_free_energy(T, scale, beta, cap; tol=1e-10, maxiter=5000)
    ctm = TNRKit.c4vCTM(T; symmetrize=true)
    previous = nothing
    residual = Inf
    sweeps = 0
    while residual > tol && sweeps < maxiter
        S = TNRKit.step!(ctm, truncrank(cap) & trunctol(atol=1e-14))
        if !isnothing(previous)
            residual = ThermalTNR.EnvironmentTNR.spectrum_distance(previous, S)
        end
        previous = S
        sweeps += 1
    end
    return (f=-(scale + TNRKit.lnz(ctm))/beta, sweeps=sweeps, residual=residual)
end

function write_tsv(path, rows)
    mkpath(dirname(path))
    open(path * ".partial", "w") do io
        println(io, join(keys(first(rows)), '\t'))
        for row in rows
            println(io, join(values(row), '\t'))
        end
    end
    mv(path * ".partial", path; force=true)
end

end
