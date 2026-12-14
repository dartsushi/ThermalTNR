using Test, LinearAlgebra, Random, TensorKit
import TNRKit
using TNRKit: classical_ising, classical_ising_inv, ising_βc, f_onsager
isdefined(@__MODULE__, :EnvironmentTNR) || include(joinpath(@__DIR__, "..", "EnvironmentTNR.jl"))
using .EnvironmentTNR
const ET = EnvironmentTNR
if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
end

# Independent dense references are small enough to keep all eight open legs.
function open_plaquette(X)
    @tensor A[-1 -2 -3 -4; -5 -6 -7 -8] := X[-1 1 -2 2] * X[-3 3 -4 2] *
        X[-5 1 -6 4] * X[-7 3 -8 4]
    return A
end

function boundary_ring(B)
    @tensor Γ[-1 -2 -3 -4; -5 -6 -7 -8] := B[1 2 -1 -2] * B[3 2 -3 -4] *
        B[1 4 -5 -6] * B[3 4 -7 -8]
    return Γ
end

@testset "Eight-leg residual and its gradient" begin
    rng = Xoshiro(73)
    X = ET.pair_matrix(classical_ising_inv(0.39))
    V = space(X, 1)
    S = randn(rng, Float64, V ⊗ V ← V)
    S *= 1.4 / norm(S)
    direction = normalize(randn(rng, Float64, space(S)))
    env = ET.plaquette_environment(X, 4, 4, 1e-12)
    target = open_plaquette(convert(Array, X))
    trial = open_plaquette(convert(Array, S * S'))
    diff = trial - target
    Γ = boundary_ring(convert(Array, env.boundary))
    for α in (0.0, 1.0)
        fg = ET.loop_objective(X, iszero(α) ? nothing : env.boundary, α)
        loss, grad = fg(S)
        @test loss ≈ sum(abs2, diff) / sum(abs2, target) +
            α * (dot(Γ, diff) / dot(Γ, target))^2
        h = 1e-5
        fd = (first(fg(S + h*direction)) - first(fg(S - h*direction))) / (2h)
        @test dot(grad, direction) ≈ fd rtol=2e-6 atol=1e-9
    end
    base = ET.loop_objective(X, env.boundary, 1.0)(S)
    rescaled = ET.loop_objective(X, 3 * env.boundary, 1.0)(S)
    @test base[1] ≈ rescaled[1]
    @test base[2] ≈ rescaled[2]
end

# Row transfer on an open Ising square. Intra-plaquette and inter-plaquette
# couplings differ. Only the four bonds in the central plaquette change.
function open_square_logz(layers, Kin, Kout, Kcenter)
    L = 2layers + 2
    mid = layers + 1
    rows = [2 * ((s >> (j-1)) & 1) - 1 for s in 0:(2^L-1), j in 1:L]
    weights = ones(size(rows, 1))
    for i in 1:L
        horizontal = zeros(size(weights))
        for j in 1:L-1
            K = iseven(j-mid) ? Kin : Kout
            i in mid:mid+1 && j == mid && (K = Kcenter)
            horizontal .+= K .* rows[:, j] .* rows[:, j+1]
        end
        if i > 1
            vertical = fill(iseven(i-1-mid) ? Kin : Kout, L)
            i-1 == mid && (vertical[mid:mid+1] .= Kcenter)
            weights = exp.(rows * Diagonal(vertical) * rows') * weights
        end
        weights .*= exp.(horizontal)
    end
    return log(sum(weights))
end

function staggered_site(Kin, Kout)
    T = classical_ising_inv(Kout)
    V = space(T, 2)
    W = id(Float64, V)
    block(W, Z2Irrep(0)) .*= sqrt(cosh(Kin) / cosh(Kout))
    block(W, Z2Irrep(1)) .*= sqrt(sinh(Kin) / sinh(Kout))
    @tensor X[-1 -2 -3 -4] := T[-1 1 -3 2] * W[-2; 1] * W[-4; 2]
    return ET.pair_matrix(X)
end

@testset "CTM against exact finite environments" begin
    Kin, Kout, Ktrial = 0.31, 0.53, 0.66
    X, Y = staggered_site(Kin, Kout), staggered_site(Ktrial, Kout)
    for layers in 1:2
        env = ET.plaquette_environment(X, 16, layers, 1e-16)
        z(A) = ET.four_corners(ET.regroup(env.boundary * ET.regroup(A)))
        exact = open_square_logz(layers, Kin, Kout, Ktrial) -
            open_square_logz(layers, Kin, Kout, Kin)
        @test log(z(Y) / z(X)) ≈ exact atol=3e-13
    end
end

function periodic_ising(L, β)
    # Row transfer for a periodic L×L square, counting the two bonds per site.
    rows = [2 * ((s >> (j-1)) & 1) - 1 for s in 0:(2^L-1), j in 1:L]
    inrow = sum(rows .* circshift(rows, (0, 1)); dims=2)
    transfer = exp.(β .* (rows * rows' .+ inrow))
    return -log(tr(transfer^L)) / (β * L^2)
end

@testset "Normalization, periodic closure and Z2" begin
    β = Float64(ising_βc)
    for (steps, L) in ((0, 2), (2, 4))
        r = ising_free_energy(β; χ=8, steps, ctm_maxiter=3)
        @test r.free_energy ≈ periodic_ising(L, β) atol=8e-13
        @test length(r.norms) == steps + 1
        @test sectortype(r.tensor) === Z2Irrep
    end
    @test_throws ArgumentError ising_free_energy(0.0)
    @test_throws ArgumentError ising_free_energy(β; α=-1)
end

@testset "TNRKit driver and a truncated critical flow" begin
    β = Float64(ising_βc)
    T = classical_ising(Z2Irrep, β)
    @test GlobalLoopTNR(T; χenv=0, α=0).χenv == 0
    @test_throws ArgumentError GlobalLoopTNR(T; χenv=0)
    s = GlobalLoopTNR(T; χenv=4, opt_maxiter=250, ctm_maxiter=80)
    norms = TNRKit.run!(s, truncrank(4), TNRKit.maxiter(28); verbosity=0)
    f = TNRKit.free_energy(s, norms, β)
    control = ising_free_energy(β; χ=4, steps=28, α=0, opt_maxiter=250)
    @test length(norms) == 29
    @test sectortype(s.T) === Z2Irrep
    @test s.last_fit.ctm_sweeps > 0
    @test all(row -> iszero(row.ctm_sweeps), control.history)
    @test abs(f - f_onsager) < 8e-6
    @test abs(f - f_onsager) < 0.75 * abs(control.free_energy - f_onsager)
end

# Count square-ice configurations with periodic arrows. For fixed vertical
# arrows the trace of the product of 2×2 horizontal transfer matrices is the
# number of ways to complete one row. Both winding numbers are unrestricted.
function periodic_ice_count(L)
    rows = 0:(2^L - 1)
    transfer = zeros(Int, length(rows), length(rows))
    for north in rows, south in rows
        horizontal = Matrix{Int}(I, 2, 2)
        for j in 0:L-1
            n, s = (north >> j) & 1, (south >> j) & 1
            horizontal *= [Int(w + s == n + e) for w in 0:1, e in 0:1]
        end
        transfer[north+1, south+1] = tr(horizontal)
    end
    return tr(transfer^L)
end

@testset "Square ice with CU1Irrep" begin
    T = TNRKit.sixvertex(CU1Irrep)
    for (steps, L, count) in ((0, 2, 18), (2, 4, 2970))
        r = loop_free_energy(T, 1.0; χ=16, α=10, steps, ctm_maxiter=4, opt_maxiter=20)
        @test sectortype(r.tensor) === CU1Irrep
        @test periodic_ice_count(L) == count
        @test -r.free_energy ≈ log(count)/L^2 atol=8e-13
    end
    # The benchmark's exact block contains four original vertices.
    Q = TNRKit.block_tensors(fill(T, 2, 2))
    r = loop_free_energy(Q, 1.0; χ=16, steps=0)
    @test -r.free_energy/4 ≈ log(periodic_ice_count(4))/16 atol=8e-13
    # Both exact diagonal ranks still fit in 16 here. The odd singlet on
    # the blocked legs makes this closure sensitive to its reflection sign.
    r = loop_free_energy(Q, 1.0; χ=16, α=10, steps=2, ctm_maxiter=4, opt_maxiter=60)
    count8 = periodic_ice_count(8)
    @test count8 == 2_901_094_068_042
    @test -r.free_energy/4 ≈ log(count8)/64 atol=8e-12

    rng = Xoshiro(74)
    for X in (T, Q)
        V = space(X, 1)
        S = normalize(randn(rng, Float64, V ⊗ V ← fuse(V ⊗ V)))
        B = ET.plaquette_environment(X, 8, 3, 1e-12).boundary
        @test sectortype(B) === CU1Irrep && norm(B) > 0
        target = open_plaquette(convert(Array, X))
        diff = open_plaquette(convert(Array, S*S')) - target
        ring = boundary_ring(convert(Array, B))
        fg = ET.loop_objective(X, B, 10)
        loss, grad = fg(S)
        @test loss ≈ sum(abs2, diff)/sum(abs2, target) + 10*(dot(ring, diff)/dot(ring, target))^2
        d = normalize(randn(rng, Float64, space(S)))
        h = 1e-5
        @test dot(grad, d) ≈ (first(fg(S+h*d)) - first(fg(S-h*d)))/(2h) rtol=2e-6 atol=1e-9
    end
end
