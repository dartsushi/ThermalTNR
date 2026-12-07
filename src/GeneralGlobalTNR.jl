module GeneralGlobalTNR

using LinearAlgebra
using TensorKit
import TNRKit

export GlobalTNR, global_step!

"""
    GlobalTNR(TA, TB=TA; χenv, α=10, ctm_maxiter=160, ctm_tol=1e-7,
              max_sweeps=20, loss_tol=1e-10, ridge=1e-12)

Environment-weighted optimization of eight independent Loop-TNR tensors.
Unlike the reflection-restricted `GlobalLoopTNR`, this scheme retains the
two-sublattice tensor geometry and the full TensorKit symmetry category.
The fixed CTM boundary weights the relative squared partition-function
residual in addition to the normalized local squared Frobenius residual.

The local update is a rank-one correction of the usual Loop-TNR normal
equation. CTM convergence, both residuals, and the sweep history are saved in
`last_fit`. This is an experimental generalization, with separate validation
from the published Ising/six-vertex benchmarks.
"""
mutable struct GlobalTNR{E,V,TT} <: TNRKit.TNRScheme{E,V}
    TA::TT
    TB::TT
    χenv::Int
    α::Float64
    ctm_maxiter::Int
    ctm_tol::Float64
    max_sweeps::Int
    loss_tol::Float64
    ridge::Float64
    last_fit::Union{Nothing,NamedTuple}
end

function GlobalTNR(A::AbstractTensorMap{E,V,2,2}, B=copy(A);
        χenv::Int, α::Real=10, ctm_maxiter::Int=160, ctm_tol::Real=1e-7,
        max_sweeps::Int=20, loss_tol::Real=1e-10, ridge::Real=1e-12) where {E,V}
    typeof(A) == typeof(B) || throw(ArgumentError("Use identical scalar/storage types"))
    TNRKit._check_dual(A) && TNRKit._check_dual(B) ||
        throw(ArgumentError("Expected W,S,N,E tensors with the LoopTNR bond arrows"))
    isfinite(α) && α >= 0 || throw(ArgumentError("Invalid alpha"))
    χenv > 0 && ctm_maxiter > 0 && max_sweeps > 0 ||
        throw(ArgumentError("Dimensions and iteration limits must be positive"))
    all(x -> isfinite(x) && x > 0, (ctm_tol,loss_tol,ridge)) ||
        throw(ArgumentError("Tolerances must be positive and finite"))
    return GlobalTNR{E,V,typeof(A)}(copy(A),copy(B),χenv,Float64(α),
        ctm_maxiter,ctm_tol,max_sweeps,loss_tol,ridge,nothing)
end

# Inverse of the four planar regroupings in TNRKit.Ψ_A.
const SITE_ORDER = (((2,1),(3,4)), ((1,4),(2,3)),
                    ((4,3),(1,2)), ((3,2),(4,1)))
ring_site(A, i) = transpose(A, SITE_ORDER[i])

function pair_site(left, right)
    L = transpose(left,((2,1),(3,)))
    return transpose(L*right,((2,),(1,3,4)))
end

function rotate_site(T,num)
    for _ in 1:num
        T = transpose(T,((3,1),(4,2)))
    end
    return T
end

# Planar corner contraction expressed through differentiable public matrix
# operations. A generic index permutation would insert a fermionic braid.
function block_corner(T,C,E1,E2)
    B = E1*C*transpose(E2,((1,),(3,2)))
    M = transpose(B,((3,1),(4,2)))*transpose(T,((3,1),(4,2)))
    return transpose(M,((2,4),(1,3)))
end

function grow_edge(T,E,U,V)
    @plansor X[-1 -2; -3] := T[2 -2;3 5]*E[1 3;4]*U[-1;1 2]*V[4 5;-3]
    return X
end

function planar_corners(e,which)
    if which == 1
        T = (e.TA,e.TB,e.TA,e.TB)
        C = (e.Ctl1,e.Ctr1,e.Cbr1,e.Cbl1)
        E1 = (e.ElB,e.EtA,e.ErB,e.EbA)
        E2 = (e.EtB,e.ErA,e.EbB,e.ElA)
    else
        T = (e.TB,e.TA,e.TB,e.TA)
        C = (e.Ctl2,e.Ctr2,e.Cbr2,e.Cbl2)
        E1 = (e.ElA,e.EtB,e.ErA,e.EbB)
        E2 = (e.EtA,e.ErB,e.EbA,e.ElB)
    end
    tasks = map(i -> Threads.@spawn(block_corner(rotate_site(T[i],i-1),C[i],E1[i],E2[i])),1:4)
    return Tuple(fetch.(tasks))
end

function ctm_projectors(Cs,trunc)
    Ctl,Ctr,Cbr,Cbl = Cs
    products = (Threads.@spawn(Ctl*Ctr),Threads.@spawn(Cbr*Cbl),
                Threads.@spawn(Ctr*Cbr),Threads.@spawn(Cbl*Ctl))
    rt,rb,rr,rl = fetch.(products)
    pairs = ((rb,rt),(rl,rr),(rt,rb),(rr,rl)) # left, top, right, bottom
    tasks = map(pairs) do (a,b)
        Threads.@spawn TNRKit.find_P1P2(a,b,(3,4),(1,2),trunc)
    end
    result = fetch.(tasks)
    return collect(first.(result)),collect(last.(result))
end

function ctm_step!(e,trunc)
    task1 = Threads.@spawn planar_corners(e,1)
    c2 = planar_corners(e,2)
    c1 = fetch(task1)
    task2 = Threads.@spawn ctm_projectors(c1,trunc)
    v2,u2 = ctm_projectors(c2,trunc)
    v1,u1 = fetch(task2)
    TNRKit.update_corners!(e,c1,c2,(v1,v2,u1,u2))
    jobs = ((:EtA,e.TA,e.EtB,u2[2],v1[2],0),(:EtB,e.TB,e.EtA,u1[2],v2[2],0),
            (:ErA,e.TA,e.ErB,u1[3],v2[3],1),(:ErB,e.TB,e.ErA,u2[3],v1[3],1),
            (:EbA,e.TA,e.EbB,u2[4],v1[4],2),(:EbB,e.TB,e.EbA,u1[4],v2[4],2),
            (:ElA,e.TA,e.ElB,u1[1],v2[1],3),(:ElB,e.TB,e.ElA,u2[1],v1[1],3))
    tasks = map(jobs) do (_,T,E,U,V,r)
        Threads.@spawn grow_edge(rotate_site(T,r),E,U,V)
    end
    for (job,task) in zip(jobs,tasks)
        setproperty!(e,first(job),fetch(task))
    end
    normalize!(e)
    return TNRKit.corner_spectrum(e)
end

function spectrum_distance(a,b)
    # Retained ranks can change by tiny singular values. Compare within each
    # charge sector and pad missing entries with zero, rather than reporting
    # an infinite residual or matching eigenvalues from different charges.
    distance2 = 0.0
    for charge in union(keys(a),keys(b))
        av = sort(collect(get(a,charge,Float64[]));rev=true)
        bv = sort(collect(get(b,charge,Float64[]));rev=true)
        for k in 1:max(length(av),length(bv))
            delta = (k <= length(av) ? av[k] : 0.0) -
                    (k <= length(bv) ? bv[k] : 0.0)
            distance2 += dim(charge)*abs2(delta)
        end
    end
    return sqrt(distance2)
end

function ctm_boundary(A, B, χ, maxiter, tol)
    env = TNRKit.Sublattice_CTM(A, B)
    previous = TNRKit.corner_spectrum(env)
    residual = Inf
    for sweep in 1:maxiter
        current = ctm_step!(env, truncrank(χ))
        all(isfinite,current) || error("Nonfinite CTM spectrum")
        residual = spectrum_distance(current,previous)
        previous = current
        if residual <= tol || sweep == maxiter
            return (; env, sweeps=sweep, residual)
        end
    end
end

function quadrants(env)
    return ((env.Ctl1,env.ElB,env.EtB), (env.Ctr1,env.EtA,env.ErA),
            (env.Cbr1,env.ErB,env.EbB), (env.Cbl1,env.EbA,env.ElA))
end

function quadrant(A, q, i)
    T = ring_site(A,i)
    R = rotate_site(T,i-1)
    return block_corner(R,q...)
end

function target_contraction(A, boundary)
    K = map(i -> quadrant(A[i],boundary[i],i), 1:4)
    return tr((K[1]*K[2])*(K[3]*K[4]))
end

function trial_contraction(B, boundary)
    K = map(i -> quadrant(pair_site(B[2i-1],B[2i]),boundary[i],i),1:4)
    return tr((K[1]*K[2])*(K[3]*K[4]))
end

# Build the linear functional of one loop tensor while freezing all others.
# The adjoint of this functional includes the fermionic braiding signs.
function outside_environment(B,boundary,i)
    others = ntuple(k -> mod1(i+k,4),3)
    K = map(others) do j
        quadrant(pair_site(B[2j-1],B[2j]),boundary[j],j)
    end
    return (K[1]*K[2])*K[3]
end

function environment_vector(B, boundary, pos; outside=nothing)
    i = (pos+1) ÷ 2
    R = isnothing(outside) ? outside_environment(B,boundary,i) : outside
    function contraction(psi)
        b = transpose(psi,((1,),(3,2)))
        a = isodd(pos) ? pair_site(b,B[pos+1]) : pair_site(B[pos-1],b)
        k = quadrant(a,boundary[i],i)
        # Cyclicity of the graded trace isolates the variable quadrant.
        # The Frobenius pairing avoids forming the final matrix product.
        return dot(adjoint(R),k)
    end
    psi = transpose(B[pos],((1,3),(2,)))
    v = only(TNRKit.Zygote.gradient(x -> real(contraction(x)),psi))
    return v, contraction
end

function losses(A,B,boundary,α,C,z)
    bb = tr(reduce(*,TNRKit.ΨBΨB(B)))
    ba = tr(reduce(*,TNRKit.ΨBΨA(B,A)))
    local_loss = real((C+bb-2real(ba))/C)
    global_loss = isnothing(boundary) ? 0.0 : abs2((trial_contraction(B,boundary)-z)/z)
    return (; local_loss, global_loss, loss=local_loss+α*global_loss)
end

function optimize_ring(A, trunc; boundary=nothing, α=0.0,
        max_sweeps=20, loss_tol=1e-10, ridge=1e-12)
    init = TNRKit.LoopParameters(; nuclear_norm=false)
    B = TNRKit.Ψ_B(A,trunc,init)
    C = real(tr(reduce(*,TNRKit.ΨAΨA(A))))
    isfinite(C) && C > 0 || error("Invalid local target norm: $C")
    z = isnothing(boundary) ? one(C) : target_contraction(A,boundary)
    isfinite(z) && !iszero(z) || error("Invalid environment contraction: $z")
    γ = α*C/abs2(z)
    history = [losses(A,B,boundary,α,C,z)]
    max_linear_residual = 0.0
    ridge_used = ridge
    rejected_sweeps = 0
    consecutive_rejections = 0
    stop_reason = "sweep_limit"
    while length(history)-1 < max_sweeps
        previous_B = copy.(B)
        bb = TNRKit.ΨBΨB(B)
        ba = TNRKit.ΨBΨA(B,A)
        rb = TNRKit.right_cache(bb)
        ra = TNRKit.right_cache(ba)
        lb = id(eltype(first(B)),codomain(first(bb)))
        la = id(eltype(first(B)),codomain(first(ba)))
        outside = nothing
        for pos in eachindex(B)
            i = (pos+1) ÷ 2
            N = TNRKit.tN(lb,rb[pos])
            W = TNRKit.tW(pos,A,B,la,ra[i])
            psi = transpose(B[pos],((1,3),(2,)))
            # A proximal ridge fixes null directions without biasing the
            # stationary normal equation: it acts on the update, not psi.
            metric = N + (ridge_used*norm(N))*id(eltype(N),domain(N))
            base = psi + metric \ (W-N*psi)
            updated = base
            if !isnothing(boundary) && α > 0
                if isodd(pos)
                    outside = outside_environment(B,boundary,i)
                end
                v, contract = environment_vector(B,boundary,pos;outside)
                linear_residual = abs(dot(v,psi)-contract(psi))/max(abs(z),eps())
                max_linear_residual = max(max_linear_residual,linear_residual)
                linear_residual < 1e-8 || error("Invalid environment pullback: $linear_residual")
                u = metric \ v
                denominator = 1 + γ*real(dot(v,u))
                isfinite(denominator) && denominator > 0 || error("Invalid normal equation")
                updated = base + (γ*(z-dot(v,base))/denominator)*u
            end
            B[pos] = transpose(updated,((1,),(3,2)))
            @plansor BB[-1 -2; -3 -4] := B[pos][-2; 1 -4]*conj(B[pos][-1; 1 -3])
            lb = lb*BB
            if iseven(pos)
                @plansor BA[-1 -2; -3 -4] := conj(B[pos-1][-1; 1 3]) *
                    A[i][-2; 1 2 -4]*conj(B[pos][3; 2 -3])
                la = la*BA
            end
        end
        current = losses(A,B,boundary,α,C,z)
        isfinite(current.loss) || error("Nonfinite loop loss")
        # Ill-conditioned gauge directions can spoil an otherwise exact
        # quadratic update. Never accept a degrading sweep: restore the
        # previous tensors and retry with stronger proximal stabilization.
        if current.loss > history[end].loss+1e-12
            B = previous_B
            rejected_sweeps += 1
            consecutive_rejections += 1
            ridge_used *= 10
            if consecutive_rejections >= 8
                stop_reason = "numerical_stall"
                break
            end
            continue
        end
        consecutive_rejections = 0
        push!(history,current)
        if abs(history[end-1].loss-current.loss) <= loss_tol
            stop_reason = "loss_tolerance"
            break
        end
    end
    return B, (; initial_loss=first(history).loss, last(history)...,
        sweeps=length(history)-1, max_linear_residual, history,
        ridge_initial=ridge,ridge_final=ridge_used,rejected_sweeps,stop_reason)
end

function global_step!(s::GlobalTNR,trunc)
    A,B = TNRKit._entanglement_filtering(s.TA,s.TB,
        TNRKit.default_entanglement_criterion,trunctol(rtol=1e-14))
    ring = TNRKit.Ψ_A(A,B)
    env = iszero(s.α) ? nothing : ctm_boundary(A,B,s.χenv,s.ctm_maxiter,s.ctm_tol)
    boundary = isnothing(env) ? nothing : quadrants(env.env)
    fitted, fit = optimize_ring(ring,trunc; boundary,α=s.α,
        max_sweeps=s.max_sweeps,loss_tol=s.loss_tol,ridge=s.ridge)
    s.TA,s.TB = TNRKit.ΨB_to_TATB(fitted)
    s.last_fit = (; fit..., ctm_sweeps=isnothing(env) ? 0 : env.sweeps,
        ctm_residual=isnothing(env) ? NaN : env.residual)
    return s
end

TNRKit.step!(s::GlobalTNR,trunc) = global_step!(s,trunc)
function TNRKit.finalize!(s::GlobalTNR)
    xy = TNRKit.LoopTNR(s.TA,s.TB)
    n = TNRKit.finalize!(xy)
    s.TA,s.TB = xy.TA,xy.TB
    return n
end
TNRKit.CFTData(s::GlobalTNR;kw...) = TNRKit.CFTData(s.TA,s.TB;kw...)

end
