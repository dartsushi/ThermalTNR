module EnvironmentTNR

using LinearAlgebra
using OptimKit: LBFGS, optimize
using TensorKit
import TNRKit

export GlobalLoopTNR, ising_free_energy, loop_free_energy

"""
    GlobalLoopTNR(T; χenv, α=1.0, ctm_maxiter=160, ctm_tol=1e-7,
                  opt_maxiter=600, gradtol=5e-8)

Environment-weighted symmetric Loop-TNR on the reflected square plaquette.
Accepts a real Float64 Z2Irrep or CU1Irrep site in TNRKit's W,S,N,E convention, either
as a (2,2) map or with all four legs outgoing. The site must be symmetric
under the diagonal reflection (W,S) ↔ (N,E).

Use `TNRKit.run!(scheme, truncrank(χ), maxiter(steps))`, then
`TNRKit.free_energy(scheme, norms, β)` with the returned normalizations.
`scheme.last_fit` contains the diagnostics for the most recent loop fit.
"""
mutable struct GlobalLoopTNR{V, TT, O} <: TNRKit.TNRScheme{Float64, V}
    T::TT
    χenv::Int
    α::Float64
    ctm_maxiter::Int
    ctm_tol::Float64
    optimizer::O
    last_fit::Union{Nothing, NamedTuple}
end

function GlobalLoopTNR(T::AbstractTensorMap{Float64, V, 4, 0}; χenv::Int,
        α::Real=1.0, ctm_maxiter::Int=160, ctm_tol::Real=1e-7,
        opt_maxiter::Int=600, gradtol::Real=5e-8) where {V}
    sectortype(T) in (Z2Irrep, CU1Irrep) || throw(ArgumentError("Expected Z2Irrep or CU1Irrep"))
    isfinite(α) && α >= 0 || throw(ArgumentError("α must be finite and nonnegative"))
    χenv >= (iszero(α) ? 0 : 1) || throw(ArgumentError(
        "χenv must be positive for a CTM fit and nonnegative for a local fit"))
    ctm_maxiter > 0 && opt_maxiter > 0 || throw(ArgumentError("Iteration budgets must be positive"))
    all(x -> isfinite(x) && x > 0, (ctm_tol, gradtol)) || throw(ArgumentError("Invalid tolerance"))
    X = pair_matrix(T)
    codomain(X) == domain(X) && isapprox(X, X'; rtol=1e-12) ||
        throw(ArgumentError("Expected diagonal reflection symmetry in W,S,N,E order"))
    optimizer = LBFGS(10; maxiter=opt_maxiter, gradtol, verbosity=0)
    return GlobalLoopTNR{V, typeof(T), typeof(optimizer)}(
        T, χenv, α, ctm_maxiter, ctm_tol, optimizer, nothing)
end

function GlobalLoopTNR(T::AbstractTensorMap{Float64, V, 2, 2}; kwargs...) where {V}
    return GlobalLoopTNR(permute(reflection_flip(T, (3, 4)), (1, 2, 3, 4)); kwargs...)
end

Base.show(io::IO, s::GlobalLoopTNR) = print(io, "GlobalLoopTNR(χenv=", s.χenv,
    ", α=", s.α, ", bond dimension=", dim(space(s.T, 1)), ")")

# For a CU(1) doublet, physical charge conjugation exchanges +q and -q.
# On the reflection-odd singlet it acts by -1, whereas the canonical
# TensorKit arrow flip on that self-dual singlet acts by +1. Using the
# physical reflection on every turned bond makes a reflected half S truly
# the adjoint of its partner, including after the odd singlet appears.
function reflection_flip(T, inds)
    F = flip(T, inds)
    if sectortype(T) === CU1Irrep
        odd = CU1Irrep(0, 1)
        for (out, input) in fusiontrees(F)
            charges = (out.uncoupled..., input.uncoupled...)
            if isodd(count(i -> charges[i] == odd, inds))
                F[out, input] .*= -1
            end
        end
    end
    return F
end

# TNRKit's symmetric loop uses four outgoing legs in W,S,N,E order.
pair_matrix(T) = permute(reflection_flip(T, (3, 4)), ((1, 2), (3, 4)))
regroup(X) = permute(X, ((1, 3), (2, 4)))

# The four vertices of the square are related by reflections. Filtering can
# put the inner and outer legs in different gauges, even at isotropy.
mirror_x(X) = reflection_flip(permute(X, ((4, 2), (3, 1))), (1, 4))
mirror_y(X) = reflection_flip(permute(X, ((1, 3), (2, 4))), (2, 3))
function reflected_cell(X)
    right = mirror_x(X)
    return [X right; mirror_y(X) mirror_y(right)]
end

function initial_corner(X)
    west, north = space(X, 1)', space(X, 3)'
    aux = oneunit(west)
    # A single square-ice arrow carries half-integer charge. Allow the edge
    # to exchange that charge with its boundary when there is no singlet.
    for physical in (west, north)
        if iszero(dim(aux ⊗ physical ← aux))
            aux = aux ⊕ fuse(physical)
        end
    end
    corner = copy(id(Float64, aux))
    left = ones(Float64, aux ⊗ west ← aux)
    top = ones(Float64, aux ⊗ north ← aux)
    return (; corner, left, top)
end

# This map takes the exposed (W,N) legs into the two CTM boundary bonds.
function corner_boundary(env)
    @tensor boundary[-1 -2; -3 -4] := env.left[-1 -3; 1] *
        env.corner[1; 2] * env.top[2 -4; -2]
    return boundary
end

function grow_left(X, left, bottom_basis, top_basis)
    @tensor opt=true enlarged[-1 -2; -3] := conj(bottom_basis[1 2; -1]) *
        left[1 3; 4] * X[3 2; 5 -2] * top_basis[4 5; -3]
    return normalize!(enlarged)
end

function grow_top(X, top, left_basis, right_basis)
    @tensor opt=true enlarged[-1 -2; -3] := conj(left_basis[1 2; -1]) *
        top[1 3; 4] * X[2 -2; 3 5] * right_basis[4 5; -3]
    return normalize!(enlarged)
end

function ctm_sweep(cell, env, trunc)
    # At either cut the other three quadrants are mirror images. The reduced
    # density matrices are (K*K')^2 and (K'*K)^2 for enlarged corner K.
    jobs = map(CartesianIndices(cell)) do p
        Threads.@spawn begin
            K = TNRKit.block_four_corner(cell[p], env[p].corner, env[p].left, env[p].top)
            U, s, Vh = svd_trunc(K; trunc)
            (; U, s=normalize!(s), V=adjoint(Vh))
        end
    end
    bases = fetch.(jobs)
    return map(CartesianIndices(cell)) do p
        i, j = Tuple(p)
        up, west = 3 - i, 3 - j
        corner = bases[up, west].s
        left = grow_left(cell[i, west], env[i, west].left, bases[i, west].U, bases[up, west].U)
        top = grow_top(cell[up, j], env[up, j].top, bases[up, west].V, bases[up, j].V)
        (; corner, left, top)
    end
end

function spectrum_distance(a, b)
    space(a) == space(b) || return Inf
    ρa, ρb = a^4, b^4
    return norm(ρa / tr(ρa) - ρb / tr(ρb))
end

function plaquette_environment(X, χenv, max_sweeps, tol)
    cell = reflected_cell(X)
    env = initial_corner.(cell)
    trunc = truncrank(χenv) & trunctol(atol=1e-14)
    for sweep in 1:max_sweeps
        next = ctm_sweep(cell, env, trunc)
        residual = maximum(spectrum_distance(a.corner, b.corner) for (a, b) in zip(next, env))
        env = next
        if residual <= tol || sweep == max_sweeps
            return (; boundary=corner_boundary(env[1, 1]), sweeps=sweep, residual)
        end
    end
end

# Close four reflected copies of a quadrant through its half-plane product.
function four_corners(M)
    half = M * M'
    return real(dot(half, half))
end

# Analytic reverse contraction of tr((M*M')^2) for real tensors.
function plaquette_pullback(product)
    M = regroup(product)
    half = M * M'
    return real(dot(half, half)), regroup(4 * (half * M))
end

function loop_objective(X, boundary, α)
    target = regroup(X)
    local_norm = four_corners(regroup(target' * target))
    env_target = isnothing(boundary) ? 1.0 : four_corners(regroup(boundary * target))
    isfinite(local_norm) && local_norm > 0 || error("Invalid plaquette norm $local_norm")
    isfinite(env_target) && env_target > 0 || error("Invalid CTM contraction $env_target")

    function value_gradient(S)
        trial = regroup(S * S')
        ss, dss = plaquette_pullback(trial' * trial)
        ts, dts = plaquette_pullback(target' * trial)
        loss = (local_norm + ss - 2ts) / local_norm
        grad = (trial * (dss + dss') - 2 * (target * dts)) / local_norm

        if !isnothing(boundary)
            env_trial, denv = plaquette_pullback(boundary * trial)
            mismatch = (env_trial - env_target) / env_target
            loss += α * mismatch^2
            grad += (2α * mismatch / env_target) * (boundary' * denv)
        end
        pair_grad = regroup(grad)
        return loss, (pair_grad + pair_grad') * S
    end
    return value_gradient
end

# One-site normal matrix of the eight-site loop. Removing a site leaves a
# chain of seven double tensors. Its inverse whitens the two virtual legs of
# the L-BFGS search direction, including their correlations within each irrep.
function loop_preconditioner(S)
    @tensor R[-1 -2; -3 -4] := S[1 -1; -3] * conj(S[1 -2; -4])
    two = R * R'
    seven = (two * two) * (two * R)
    metric = permute(seven, ((2, 4), (1, 3)))
    metric = (metric + metric') / 2
    scale = norm(metric)
    ridge = 1e-6 * scale
    inverse = scale * inv(metric + ridge * id(Float64, domain(metric)))
    return function (_, grad)
        row = permute(grad, ((1,), (2, 3)))
        return permute(row * inverse, ((1, 2), (3,)))
    end
end

function cu1_loop_state(T, leg, opposite)
    reflected = reflection_flip(T, (1, 2, 3, 4))
    A = permute(T, ((leg[1],), Base.tail(leg)))
    B = permute(reflected, ((opposite[1],), Base.tail(opposite)))
    return [A, B, A, B]
end

# Reuse TNRKit's loop projectors and SVD split with the physical CU(1)
# reflection in the alternating sites of both filtered rings.
function filter_and_split(T, trunc)
    if sectortype(T) !== CU1Irrep
        F = TNRKit.entanglement_filtering(T)
        return F, TNRKit.ef_oneloop(F, trunc)
    end
    criterion = TNRKit.maxiter(100) & TNRKit.convcrit(1e-12, (_, history) -> abs(last(history)))
    cutoff = trunctol(atol=1e-12)
    center(A) = cu1_loop_state(A, (2, 1, 3, 4), (4, 3, 1, 2))
    corner = cu1_loop_state(T, (3, 4, 2, 1), (1, 2, 4, 3))
    _, inside = TNRKit.find_projectors(center(T), fill(1, 4), fill(3, 4), criterion, cutoff)
    _, outside = TNRKit.find_projectors(corner, fill(1, 4), fill(3, 4), criterion, cutoff)
    P, Q = inside[1], outside[3]
    @tensor F[-1 -2 -3 -4] := T[1 2 3 4] * Q[-1; 1] * P[-2; 2] * Q[-3; 3] * P[-4; 4]
    ring = [s for A in center(F) for s in TNRKit.SVD12(A, truncrank(2 * trunc.howmany))]
    right, _ = TNRKit.find_projectors(ring, fill(1, 8), fill(2, 8), criterion, trunc)
    @tensor S[-2 -1; -3] := ring[1][-1; -2 1] * right[2][1; -3]
    return F, S
end

function combine_loop(S)
    sectortype(S) === CU1Irrep || return TNRKit.combine_4S(S)
    R = reflection_flip(S, (1, 2))
    @tensor T[-1 -2 -3 -4] := S[1 2; -4] * R[1 4; -3] * S[3 4; -1] * R[3 2; -2]
    return T
end

function TNRKit.step!(scheme::GlobalLoopTNR, trunc::typeof(truncrank(1)))
    trunc.howmany > 0 || throw(ArgumentError("Loop bond dimension must be positive"))
    filtered, S = filter_and_split(scheme.T, trunc)
    X = pair_matrix(filtered)
    env = iszero(scheme.α) ? (; boundary=nothing, sweeps=0, residual=NaN) :
        plaquette_environment(X, scheme.χenv, scheme.ctm_maxiter, scheme.ctm_tol)
    fg = loop_objective(X, env.boundary, scheme.α)
    fitted, loss, grad, _, trace = optimize(fg, S, scheme.optimizer; precondition=loop_preconditioner(S))
    isfinite(loss) && isfinite(norm(grad)) || error("Nonfinite loop fit")
    scheme.T = combine_loop(fitted)
    scheme.last_fit = (; initial_loss=trace[1, 1], loss,
        gradnorm=norm(grad), iterations=size(trace, 1)-1,
        ctm_sweeps=env.sweeps, ctm_residual=env.residual)
    return scheme
end

function TNRKit.finalize!(scheme::GlobalLoopTNR)
    n = norm(scheme.T)
    isfinite(n) && n > 0 || error("Invalid site tensor norm $n")
    scheme.T /= n
    return n
end

# In a periodic 2×2 cell the two horizontal bonds of a row join the same
# two vertices. Group W,E against S,N to evaluate its partition function.
function torus_logz(T)
    M = permute(T, ((1, 4), (2, 3)))
    return log(four_corners(M)) / 4
end

"""Free energy including the terminal 2×2 cell. Supply norms starting at step zero."""
function TNRKit.free_energy(scheme::GlobalLoopTNR, norms, β::Real)
    isempty(norms) && throw(ArgumentError("Include the microscopic normalization"))
    isfinite(β) && β > 0 || throw(ArgumentError("β must be finite and positive"))
    logz = -TNRKit.free_energy(norms, 1.0)
    return -(logz + exp2(1 - length(norms)) * torus_logz(scheme.T)) / β
end

"""
    ising_free_energy(β; χ=8, χenv=χ, steps=40, α=1.0, ...)

Free energy per spin of the isotropic, zero-field square-lattice Ising model
with J = k_B = 1. Each symmetric Loop-TNR step halves the number of sites.
Fit the filtered plaquette to the relative squared Frobenius residual plus
`α` times the squared relative contraction residual in a fixed CTMRG
environment. Setting `α=0` selects the matched local Loop-TNR control.

The result contains `free_energy`, the final normalized `tensor`, all
`norms` (including the microscopic one), and per-step `history`. Each
history entry includes the free energy with a periodic 2×2 terminal cell,
the optimizer gradient norm, and the CTM spectrum residual. The latter is
NaN for the local control and can be Inf while sector dimensions change.
"""
function ising_free_energy(β::Real; kwargs...)
    isfinite(β) && β > 0 || throw(ArgumentError("β must be finite and positive"))
    return loop_free_energy(TNRKit.classical_ising_inv(Float64(β)), β; kwargs...)
end

"""Run symmetric Loop-TNR on a site tensor and return the free energy per input site."""
function loop_free_energy(T::AbstractTensorMap, β::Real; χ::Int=8, χenv::Int=χ,
        steps::Int=40, kwargs...)
    isfinite(β) && β > 0 || throw(ArgumentError("β must be finite and positive"))
    χ > 0 || throw(ArgumentError("χ must be positive"))
    steps >= 0 || throw(ArgumentError("steps must be nonnegative"))
    scheme = GlobalLoopTNR(T; χenv, kwargs...)
    norms = [TNRKit.finalize!(scheme)]
    f = TNRKit.free_energy(scheme, norms, β)
    history = NamedTuple[]
    for step in 1:steps
        TNRKit.step!(scheme, truncrank(χ))
        push!(norms, TNRKit.finalize!(scheme))
        f = TNRKit.free_energy(scheme, norms, β)
        push!(history, (; step, free_energy=f, bond_dimension=dim(space(scheme.T, 1)), scheme.last_fit...))
    end
    return (; free_energy=f, tensor=scheme.T, norms, history)
end

end # module
