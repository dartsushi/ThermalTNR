module WholeGroupLoopInitialization

using LinearAlgebra, TensorKit
import TNRKit
using ..ThermalEvolution
const TE=ThermalEvolution

export whole_group_loop_parameters

"""Native LoopTNR parameters with a complete-group SVD initializer.

All native optimization updates are retained. The change prevents a rank
cap from selecting arbitrary vectors inside a degenerate singular group.
Only Abelian sectors and the native direct solver/default null-mode
tolerance are supported. Set `nuclear_norm=true` for NNR, as in the Hubbard
comparison. `on_initialize` is an optional read-only convergence observer.
"""
function whole_group_loop_parameters(;group_rtol=1e-10,on_initialize=nothing,kwargs...)
    0<=group_rtol<1 || throw(ArgumentError("Invalid singular-group tolerance"))
    any(k->haskey(kwargs,k),(:krylov,:krylovalg)) &&
        throw(ArgumentError("Complete-group initialization uses the native direct solver"))
    return TNRKit.LoopParameters(;kwargs...,krylov=false,
        krylovalg=Initializer(Float64(group_rtol),on_initialize))
end

"""Owned dispatch marker; native NNR updates and default initialization are untouched."""
struct Initializer{F}
    rtol::Float64
    callback::F
end

function split_site(T,cap;reversed=false,rtol=1e-10)
    M=transpose(T,((2,1),(3,4));copy=true)
    U,S,V=TE.whole_group_svd(M,cap;reversed,rtol)
    @plansor a[-1;-2 -3] := U[-2 -1;1]*sqrt(S)[1;-3]
    @plansor b[-1;-2 -3] := sqrt(S)[-1;1]*V[1;-2 -3]
    return a,b
end

function initialize(target,cap,settings;rtol=1e-10)
    length(target)==4 || throw(ArgumentError("A four-site target is required"))
    pre_cap=settings.one_loop_init ? 2cap : cap
    parameters=[collect(split_site(target[j],pre_cap;reversed=j<=2,rtol)) for j in 1:4]
    B=vcat(parameters...)
    if settings.one_loop_init
        settings.truncentanglement==trunctol(;rtol=1e-14) ||
            throw(ArgumentError("This initializer implements the native default null-mode tolerance"))
        criterion=TNRKit.maxiter(10) & TNRKit.convcrit(1e-12,(steps,data)->abs(data[end]))
        ins,outs=ones(Int,8),fill(2,8)
        Ls=TNRKit.find_L(B,ins,outs,criterion)
        Rs=TNRKit.find_R(B,outs,ins,criterion)
        pairs=map(1:8) do j
            R,L=Rs[mod1(j-1,8)],Ls[j]
            M=L*R
            # The native default removes numerical null modes as well as
            # imposing its rank cap. Keep that regularization here.
            U,S,V=TE.whole_group_svd(M,cap;reversed=isdual(space(B[j],ins[j])),
                rtol,cutoff=1e-14*norm(M))
            invroot=inv(sqrt(S))
            return R*V'*invroot,invroot*U'*L
        end
        TNRKit.MPO_disentangled!(B,ins,outs,first.(pairs),last.(pairs))
    end
    return B
end

function TNRKit.Ψ_B(target::Vector{<:AbstractTensorMap{E,S,1,3}},
        truncation::TNRKit.TruncationStrategy,
        settings::TNRKit.LoopParameters{<:Initializer}) where {E,S}
    truncation isa TNRKit.MatrixAlgebraKit.TruncationByOrder ||
        throw(ArgumentError("Whole-group initialization requires truncrank"))
    settings.krylov && throw(ArgumentError("Initializer marker requires the native direct solver"))
    marker=settings.krylovalg
    B=initialize(target,truncation.howmany,settings;rtol=marker.rtol)
    isnothing(marker.callback) || marker.callback(B)
    return B
end

end
