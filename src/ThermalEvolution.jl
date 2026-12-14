module ThermalEvolution

using LinearAlgebra, TensorKit
import TNRKit

export stack_thermal_layer!

include("WholeGroupTruncation.jl")

# This is the same contraction and the same oblique projectors as
# TNRKit._compose_local_tno, with its contraction tree optimized. In
# particular, it avoids forming the full uncompressed pair of PEPO layers.
function compose_local(top,bottom,Pnorth,Peast,Psouth,Pwest)
    @tensor opt=true merged[-1 -2; -3 -4 -5 -6] :=
        top[1 -2;7 8 9 10]*bottom[-1 1;3 4 5 6]*
        Pwest[-6;6 10]*Pnorth[3 7;-3]*Peast[4 8;-4]*Psouth[-5;5 9]
    return merged
end

function compose_wnes(top,bottom,Pwest,Pnorth,Peast,Psouth)
    @tensor opt=true merged[-1 -2; -3 -4 -5 -6] :=
        top[1 -2;7 8 9 10]*bottom[-1 1;3 4 5 6]*
        Pwest[3 7;-3]*Pnorth[4 8;-4]*Peast[-5;5 9]*Psouth[-6;6 10]
    return merged
end

"""Largest rank at or below `cap` which does not split a numerical degeneracy."""
function complete_group_rank(values,cap;rtol=1e-10)
    cap > 0 || throw(ArgumentError("The rank cap must be positive"))
    0 <= rtol < 1 || throw(ArgumentError("Invalid degeneracy tolerance"))
    s = sort(abs.(collect(values));rev=true)
    isempty(s) && throw(ArgumentError("Empty singular spectrum"))
    rank = min(cap,length(s))
    while 0 < rank < length(s) &&
            abs(s[rank]-s[rank+1]) <= rtol*max(s[rank],s[rank+1])
        rank -= 1
    end
    rank > 0 || throw(ArgumentError("The leading degenerate group exceeds the rank cap"))
    return rank
end

function thermal_projectors(A,B,C,D,p1,p2,trunc;group_cap=nothing,group_rtol=1e-10,
        group_selection=:prefix)
    R1,R2 = TNRKit.R1R2(A,B,C,D,p1,p2)
    return projectors_from_factors(R1,R2,trunc;group_cap,group_rtol,group_selection)
end

function projectors_from_factors(R1,R2,trunc;group_cap=nothing,group_rtol=1e-10,
        group_selection=:prefix)
    group_selection in (:prefix,:optimal) || throw(ArgumentError("Unknown group-selection rule"))
    if isnothing(group_cap)
        group_selection==:prefix || throw(ArgumentError("Optimal group selection requires group_cap"))
        return TNRKit.oblique_projector(R1,R2,trunc)
    end
    if group_selection==:optimal
        trunc isa TNRKit.MatrixAlgebraKit.TruncationByOrder && trunc.howmany==group_cap ||
            throw(ArgumentError("Optimal whole-group selection requires truncrank(group_cap)"))
        return whole_group_projectors(R1,R2,group_cap;rtol=group_rtol)
    end
    _,S,_ = svd_trunc(R1*R2;trunc=notrunc())
    # The Hubbard symmetry is Abelian. Refuse to silently miscount dimensions
    # for a different category; TensorKit's own truncation remains the default.
    all(dim(c)==1 for (c,_) in blocks(S)) ||
        throw(ArgumentError("Complete-group truncation currently supports Abelian sectors"))
    spectrum = [x for (_,b) in blocks(S) for x in diag(b)]
    rank = complete_group_rank(spectrum,group_cap;rtol=group_rtol)
    return TNRKit.oblique_projector(R1,R2,trunc & truncrank(rank))
end

function wnes_projectors(top,bottom,trunc;group_cap=nothing,group_rtol=1e-10,
        group_selection=:prefix)
    size(top) == size(bottom) || throw(ArgumentError("Mismatched unit cells"))
    nr,nc = size(top)
    west,north,east,south = (Matrix{Any}(undef,nr,nc) for _ in 1:4)
    for i in 1:nr, j in 1:nc
        iu,il = mod1(i-1,nr),mod1(j-1,nc)
        for layer in (top,bottom)
            space(layer[i,j],3) == space(layer[i,il],5)' ||
                throw(ArgumentError("East-west bond mismatch"))
            space(layer[i,j],4) == space(layer[iu,j],6)' ||
                throw(ArgumentError("North-south bond mismatch"))
        end
        space(top[i,j],2) == space(bottom[i,j],1)' ||
            throw(ArgumentError("Physical bond mismatch"))
        west[i,j],east[i,il] = thermal_projectors(
            top[i,j],bottom[i,j],top[i,il],bottom[i,il],3,5,trunc;group_cap,group_rtol,group_selection)
        north[i,j],south[iu,j] = thermal_projectors(
            top[i,j],bottom[i,j],top[iu,j],bottom[iu,j],4,6,trunc;group_cap,group_rtol,group_selection)
    end
    return west,north,east,south
end

"""
    stack_thermal_layer!(state, fixed_layer, trunc; virtual_order=:WNES)

Apply one fixed imaginary-time layer with ThermalTNR's original bond
projectors and an optimized contraction order. The approximation and
fermionic index convention are retained. WNES tensors are contracted directly:
rotating only their virtual legs through a generic permutation is not a valid
fermionic layer-composition adapter. Normalize and retain the removed factor
after this call. `fixed_layer` is a `TNRKit.TNO`. For Abelian WNES tensors,
`group_cap=16` additionally reduces the retained rank when that cap would
split singular values equal within `group_rtol`; it can retain fewer than 16
states and never raises the cap. The default uses the supplied truncation alone.
With `group_selection=:optimal`, whole singular groups are selected to maximize
retained squared weight within the cap; weaker complete groups can fill gaps.
The legacy `:prefix` rule only backs off the leading spectral prefix.
"""
function stack_thermal_layer!(state::TNRKit.ThermalTNR,layer::TNRKit.TNO,trunc;
        virtual_order=:WNES,group_cap=nothing,group_rtol=1e-10,group_selection=:prefix)
    TNRKit._check_thermal_order(virtual_order)
    top,bottom = state.T,layer
    if virtual_order == :NESW
        isnothing(group_cap) || throw(ArgumentError("Complete-group policy requires WNES order"))
        TNRKit._check_tno_compatibility(top,bottom)
    end
    projections = virtual_order == :NESW ? TNRKit._bond_projectors(top,bottom,trunc) :
        wnes_projectors(top,bottom,trunc;group_cap,group_rtol,group_selection)
    compose = virtual_order == :NESW ? compose_local : compose_wnes
    state.T = TNRKit.TNO([compose(top[i,j],bottom[i,j],
        (M[i,j] for M in projections)...) for i in axes(top,1),j in axes(top,2)])
    return state
end

end
