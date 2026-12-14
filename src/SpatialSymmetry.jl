module SpatialSymmetry

using LinearAlgebra, Logging, TensorKit
import TNRKit

export planar_rotate, canonical_rotate, directional_spectrum, diagonal_c4_gauge

"""Rotate a W,S,N,E tensor without inserting fermionic crossings.

The rotated arrows are retained. This is suitable for rotating an entire
network; comparing the resulting arrays without aligning gauges is not a
symmetry test.
"""
function planar_rotate(T, n::Integer=1)
    for _ in 1:mod(n,4)
        T = transpose(T,((3,1),(4,2)))
    end
    return T
end

# Opposite ends use inverse flips. Using the same flip at both ends would
# insert a fermionic parity operator into the rotated network.
canonical_rotate(T) = flip(flip(planar_rotate(T),(1,);inv=true),(4,))
bond_turn(X) = flip(flip(transpose(X,((2,),(1,))),(1,);inv=true),(2,))
gauge_site(T,X,Y=X) = (X⊗Y)*T*(inv(Y)⊗inv(X))

function diagonal_basis(V)
    result = typeof(id(Float64,V))[]
    for (c,b) in blocks(id(Float64,V)), j in axes(b,1)
        D = zeros(Float64,V←V)
        block(D,c)[j,j] = 1
        push!(result,D)
    end
    return result
end

# Linear congruences over Z/(2^k), including noninvertible even pivots.
# Odd pivots are eliminated first; the remaining system is divided by two.
function solve_phases_mod(A,b,m::Int=8)
    m > 0 && ispow2(m) || throw(ArgumentError("Modulus must be a power of two"))
    n = size(A,2)
    m == 1 && return zeros(Int,n)
    C = mod.(hcat(Int.(A),Int.(b)),m)
    pivots = Int[]
    row = 1
    for col in 1:n
        row > size(C,1) && break
        j = findfirst(isodd,@view C[row:end,col])
        isnothing(j) && continue
        j += row-1
        C[[row,j],:] = C[[j,row],:]
        C[row,:] = mod.(C[row,:]*invmod(C[row,col],m),m)
        for i in axes(C,1)
            i == row && continue
            C[i,:] = mod.(C[i,:]-C[i,col]*C[row,:],m)
        end
        push!(pivots,col)
        row += 1
    end
    free = setdiff(1:n,pivots)
    remainder = C[row:end,[free; n+1]]
    any(isodd,remainder) && throw(ArgumentError("Inconsistent discrete rotation phases"))
    x = zeros(Int,n)
    x[free] = solve_phases_mod(div.(remainder[:,1:end-1],2),
        div.(remainder[:,end],2),m÷2)
    for (i,p) in enumerate(pivots)
        x[p] = mod(C[i,end]-sum(C[i,j]*x[j] for j in free;init=0),m)
    end
    return x
end

function discrete_phase_solution(C,phi;tol=1e-8,weights=nothing,phase_tol=tol)
    Ci = round.(Int,C)
    maximum(abs,C-Ci;init=0.0) < tol ||
        throw(ArgumentError("Rotation does not act by diagonal bond phases"))
    # Eighth roots allow the square roots of fermionic quarter-turn phases.
    rhs = -round.(Int,4 .* phi ./ pi)
    defect = abs.(exp.(im .* (phi+pi/4 .* rhs)).-1)
    if isnothing(weights)
        maximum(defect;init=0.0) < phase_tol ||
            throw(ArgumentError("Rotation phases are not eighth roots of unity"))
        keep = trues(length(phi))
    else
        length(weights) == length(phi) && all(x -> isfinite(x) && x >= 0,weights) &&
            norm(weights) > 0 || throw(ArgumentError("Invalid phase weights"))
        norm(weights.*defect)/norm(weights) < phase_tol ||
            throw(ArgumentError("Rotation has a significant nondiscrete phase component"))
        # Near-zero tensor entries have unreliable phases. They must not
        # determine a discrete gauge even when their relative phase error is
        # large. Their absolute contribution is checked above, and the full
        # tensor (including these entries) is checked after applying the gauge.
        keep = defect .< 1e-2
    end
    return pi/4 .* solve_phases_mod(Ci[keep,:],rhs[keep],8)
end

"""Put an Abelian tensor in an explicit C4 gauge using unitary bond phases.

This is a gauge transformation, not a tensor average. It is deliberately
restricted to diagonal, discrete rotation intertwiners, as used by the
supplied Hubbard layer and the shared-projector evolution. A tensor outside
that gauge class is rejected. The final full-tensor relation is checked.
"""
function diagonal_c4_gauge(T;tol=1e-9)
    V = space(T,1)
    all(dim(c)==1 for c in sectors(V)) ||
        throw(ArgumentError("Diagonal C4 gauges currently require Abelian sectors"))
    codomain(T) == V⊗V && domain(T) == V⊗V ||
        throw(ArgumentError("Expected four identical bond bases"))
    R = canonical_rotate(T)
    space(R) == space(T) || throw(ArgumentError("The retained space is not closed under rotation"))
    scale = norm(T)
    isfinite(scale) && scale > 0 || throw(ArgumentError("Invalid tensor norm"))
    norm(abs.(T.data)-abs.(R.data))/scale < tol ||
        throw(ArgumentError("C4 requires a nondiagonal gauge, or the input breaks C4"))
    basis = diagonal_basis(V)
    inds = findall(>(1e-12*maximum(abs,T.data))∘abs,T.data)
    columns = map(Iterators.product(1:2,eachindex(basis))) do (axis,j)
        D = basis[j]
        dT = axis == 1 ? (D⊗id(V))*T-T*(id(V)⊗D) :
                          (id(V)⊗D)*T-T*(D⊗id(V))
        real.(canonical_rotate(dT).data[inds]./R.data[inds] - dT.data[inds]./T.data[inds])
    end
    # product iterates axes first; group the x and y coefficients explicitly.
    C = hcat(columns[1,:]...,columns[2,:]...)
    phi = angle.(R.data[inds]./T.data[inds])
    angles = discrete_phase_solution(C,phi;weights=abs.(T.data[inds]),phase_tol=tol)
    n = length(basis)
    X = sum(exp(im*angles[j])*basis[j] for j in 1:n)
    Y = sum(exp(im*angles[j+n])*basis[j] for j in 1:n)
    F = gauge_site(T,X,Y)
    residual = norm(F-canonical_rotate(F))/norm(F)
    residual < tol || throw(ArgumentError("C4 gauge verification failed: $residual"))
    return (;tensor=F,X,Y,residual)
end

"""Compare transfer eigenvalues along the four spatial orientations.

Use the same width-two, height-two cylinder and spin structure in every
orientation. `charges` excludes the vacuum. Because turning bond arrows can
conjugate charge labels, `charged_spread` compares the sorted magnitudes of
the supplied charge set; supply complete conjugate pairs. This finite-width
necessary check does not prove the full local C4 intertwiner relation.
Eigensolver failures are exposed through `valid` and `warnings`.
"""
function directional_spectrum(A, B=A; charges=(), pbc=nothing,
        tol=1e-12, maxiter=100, krylovdim=40)
    I = sectortype(A)
    periodic = isnothing(pbc) ? BraidingStyle(I) != Fermionic() : pbc
    qs = [one(I), charges...]
    warning_log = IOBuffer()
    converged = Bool[]
    values = with_logger(SimpleLogger(warning_log,Logging.Warn)) do
        [begin
            tm = TNRKit.CFTTransferMatrix(planar_rotate(A,r),planar_rotate(B,r),[2,2,0])
            [begin
                V = I == Trivial ? field(A)^1 : Vect[I](q=>1)
                x = ones(eltype(A),domain(tm) ← V)
                if dim(x) == 0
                    push!(converged,false)
                    complex(NaN,NaN)
                else
                    result=parentmodule(@__MODULE__).HubbardCFT.checked_dominant(
                        x->tm(x;pbc=periodic),x;krylovdim,maxiter,tol)
                    push!(converged,result.converged)
                    result.converged || @warn "Directional eigenvalue failed independent starts" q r
                    complex(result.value)
                end
            end for q in qs]
        end for r in 0:3]
    end
    vacuum = abs.([v[1] for v in values])
    ratios = [abs.(v[2:end]./v[1]) for v in values]
    sorted_ratios = sort.(ratios)
    vacuum_spread = (maximum(vacuum)-minimum(vacuum))/maximum(vacuum)
    charged_spread = isempty(charges) ? 0.0 : maximum(
        (maximum(v[k] for v in sorted_ratios)-minimum(v[k] for v in sorted_ratios)) /
        max(maximum(v[k] for v in sorted_ratios),eps(Float64)) for k in eachindex(charges))
    warnings = String(take!(warning_log))
    valid = all(converged) && all(isfinite,vacuum) && all(>(0),vacuum) &&
        all(v -> all(isfinite,v),ratios) && isempty(warnings)
    return (;values,ratios,vacuum_spread,charged_spread,valid,warnings)
end

end
