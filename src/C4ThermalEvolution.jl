module C4ThermalEvolution

using LinearAlgebra, TensorKit
import TNRKit
using ..ThermalEvolution
using ..SpatialSymmetry
const SS = SpatialSymmetry

export C4ThermalState, stack_c4_layer!

"""Apply cancelling unitary virtual gauges to a WNES PEPO.

The physical indices are untouched. Permutations are undone after inserting
the gauges, retaining all fermionic braiding factors.
"""
function gauge_pepo(O,X,Y)
    M = permute(O,((3,4,1,2),(6,5)))
    M = flip(flip(M,(1,2);inv=true),(5,6))
    M = (X⊗Y⊗id(codomain(O)))*M*(inv(Y)⊗inv(X))
    M = flip(flip(M,(1,2)),(5,6);inv=true)
    return permute(M,((3,4),(1,2,6,5)))
end

function diagonal_xy_gauge(O;tol=1e-9)
    V = domain(O)[1]
    domain(O)[2] == V || throw(ArgumentError("Different horizontal and vertical spaces"))
    x1,x2 = TNRKit.R1R2(O,O,O,O,3,5)
    y1,y2 = TNRKit.R1R2(O,O,O,O,4,6)
    xs,ys = (x1'*x1,x2*x2'),(y1'*y1,y2*y2')
    basis = SS.diagonal_basis(V)
    matrices,phases,weights = Matrix{Float64}[],Vector{Float64}[],Vector{Float64}[]
    for (a,b) in zip(xs,ys)
        norm(abs.(a.data)-abs.(b.data))/norm(a) < tol ||
            throw(ArgumentError("The input requires a nondiagonal x/y bond identification"))
        inds = findall(>(1e-12*maximum(abs,a.data))∘abs,a.data)
        columns = map(basis) do D
            d = D⊗id(V)+id(V)⊗D
            real.((-d*a+a*d).data[inds]./a.data[inds])
        end
        push!(matrices,hcat(columns...))
        push!(phases,angle.(b.data[inds]./a.data[inds]))
        push!(weights,abs.(a.data[inds])./norm(a))
    end
    theta = SS.discrete_phase_solution(vcat(matrices...),-vcat(phases...);
        weights=vcat(weights...),phase_tol=tol)
    H = sum(exp(im*theta[j])*basis[j] for j in eachindex(basis))
    G = H⊗H
    residual = maximum(norm(G'*a*G-b)/norm(a) for (a,b) in zip(xs,ys))
    residual < tol || throw(ArgumentError("x/y gauge verification failed: $residual"))
    return H,residual
end

"""Uniform WNES thermal evolution with one transported x/y projector pair.

`xy` identifies the north bond basis with the west basis. It is a unitary
gauge, not an assertion that the arrays on those bonds are identical. Each
update computes one oblique projector pair and transports it to the other
direction. A verified diagonal bond gauge then makes the physical-trace
tensor explicitly C4 symmetric. No tensor is averaged with its rotation.
The requested cutoff is a cap: complete degenerate groups are retained.
The default `group_selection=:prefix` keeps the conservative prefix backoff
policy. The explicit `:optimal` control maximizes retained squared weight,
including weaker complete groups when the next large group does not fit.
Unsupported gauges or a lost C4 relation raise an error rather than silently
projecting a different physical state.
"""
mutable struct C4ThermalState{S,L,H}
    state::S
    layer::L
    source_xy::H
    xy::H
    chi::Int
    group_selection::Symbol
    group_rtol::Float64
    symmetry_tol::Float64
    last_fit::NamedTuple
end

function C4ThermalState(O;chi=16,group_selection=:prefix,group_rtol=1e-10,symmetry_tol=1e-9)
    chi > 0 || throw(ArgumentError("The thermal rank cap must be positive"))
    group_selection in (:prefix,:optimal) || throw(ArgumentError("Unknown group-selection rule"))
    isfinite(symmetry_tol) && symmetry_tol > 0 || throw(ArgumentError("Invalid symmetry tolerance"))
    H,xy_residual = diagonal_xy_gauge(O;tol=symmetry_tol)
    f = SS.diagonal_c4_gauge(TNRKit.pepo_to_2d(O);tol=symmetry_tol)
    A = gauge_pepo(O,f.X,f.Y)
    xy = inv(SS.bond_turn(f.X))*H*SS.bond_turn(f.Y)
    return C4ThermalState(TNRKit.ThermalTNR(A),TNRKit.TNO(complex(O)),H,xy,
        chi,group_selection,group_rtol,symmetry_tol,
        (;c4_residual=f.residual,xy_residual,dimension=dim(domain(A)[1]),
            group_selection=string(group_selection)))
end

function stack_c4_layer!(s::C4ThermalState;check_xy=true)
    top,bottom = s.state.T[1,1],s.layer[1,1]
    x1,x2 = TNRKit.R1R2(top,bottom,top,bottom,3,5)
    G = s.source_xy⊗s.xy # fused-bond order is bottom, top
    xy_residual = NaN
    if check_xy
        y1,y2 = TNRKit.R1R2(top,bottom,top,bottom,4,6)
        xy_residual = max(norm(G'*(x1'*x1)*G-y1'*y1)/norm(y1'*y1),
            norm(G'*(x2*x2')*G-y2*y2')/norm(y2*y2'))
        xy_residual < s.symmetry_tol ||
            throw(ArgumentError("The transported thermal environments disagree: $xy_residual"))
    end
    P,Q = ThermalEvolution.projectors_from_factors(x1,x2,truncrank(s.chi);
        group_cap=s.chi,group_rtol=s.group_rtol,group_selection=s.group_selection)
    A = ThermalEvolution.compose_wnes(top,bottom,P,G'*P,Q,Q*G)
    f = SS.diagonal_c4_gauge(TNRKit.pepo_to_2d(A);tol=s.symmetry_tol)
    fixed = gauge_pepo(A,f.X,f.Y)
    xy = inv(SS.bond_turn(f.X))*SS.bond_turn(f.Y)
    # Commit only after both the transport and the full C4 relation passed.
    s.state.T = TNRKit.TNO(fixed)
    s.xy = xy
    s.last_fit = (;c4_residual=f.residual,xy_residual,dimension=dim(domain(fixed)[1]),
        group_selection=string(s.group_selection))
    return s
end

end
