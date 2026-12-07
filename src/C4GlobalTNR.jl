module C4GlobalTNR

using LinearAlgebra, TensorKit, OptimKit
import TNRKit
using ..GeneralGlobalTNR
using ..SpatialSymmetry
using ..WholeGroupLoopInitialization
const GG = GeneralGlobalTNR
const SS = SpatialSymmetry

export C4TNR, c4_ring, filter_c4

"""Eight graded loop tensors generated from two representatives.

The extra twists on the internal bonds of corners three and four cancel
the pivotal sign from turning those bonds. Omitting them breaks C4 for
fermions even though the same construction appears to work for bosons.
"""
function c4_ring(X,Y)
    return [X,Y,
        twist(flip(X,(2,)),(1,2)),twist(flip(Y,(3,)),(2,)),
        twist(flip(X,(1,2,3)),(1,2,3)),flip(Y,(1,2,3)),
        twist(flip(X,(1,3)),(3,)),twist(flip(Y,(1,2)),(2,))]
end

# Adjoint of the linear orbit map. Flip is not generally involutory.
function c4_pullback(g)
    x = g[1] + flip(twist(g[3],(1,2)),(2,);inv=true) +
        flip(twist(g[5],(1,2,3)),(1,2,3);inv=true) +
        flip(twist(g[7],(3,)),(1,3);inv=true)
    y = g[2] + flip(twist(g[4],(2,)),(3,);inv=true) +
        flip(g[6],(1,2,3);inv=true) + flip(twist(g[8],(2,)),(1,2);inv=true)
    return [x,y]
end

function c4_residual(A,B)
    RA,RB = SS.canonical_rotate(A),SS.canonical_rotate(B)
    space(A) == space(RB) && space(B) == space(RA) || return Inf
    return max(norm(A-RB)/norm(A),norm(B-RA)/norm(B))
end

include("C4Filtering.jl")

"""C4-constrained environment-weighted loop optimization.

The two representatives generate the entire loop at every objective and
gradient evaluation, so an optimizer step cannot leave the C4 manifold.
`alpha=0` is its matched local control. Inputs must already have the explicit
graded C4 relation; `C4ThermalState` supplies that gauge for Hubbard PEPOs.

Entanglement filtering uses one graded, rotation-related projector pair.
The joint L-BFGS fit uses the local normal matrices and the environment
Jacobian as a preconditioner. Its iteration budget counts joint iterations,
not eight-site ALS sweeps. `strict_convergence=true` prevents an unconverged
filter, CTM environment, or loop fit from being committed to the RG flow.
Rank-limited initialization retains complete singular groups by default;
`whole_groups=false` reproduces the former native SVD seed. This also avoids
roundoff changing the selected charge family at a degenerate cutoff.
"""
mutable struct C4TNR{E,V,TT} <: TNRKit.TNRScheme{E,V}
    TA::TT
    TB::TT
    chi_env::Int
    alpha::Float64
    ctm_maxiter::Int
    ctm_tol::Float64
    maxiter::Int
    gradtol::Float64
    symmetry_tol::Float64
    filtering::Bool
    filter_maxiter::Int
    filter_tol::Float64
    filter_rtol::Float64
    precondition::Bool
    metric_ridge::Float64
    strict_convergence::Bool
    whole_groups::Bool
    group_rtol::Float64
    last_fit::Union{Nothing,NamedTuple}
end

function C4TNR(A::AbstractTensorMap{E,V,2,2},B=copy(A);
        chi_env=32,alpha=10.0,ctm_maxiter=4000,ctm_tol=1e-7,
        maxiter=4000,gradtol=1e-8,symmetry_tol=1e-9,
        filtering=true,filter_maxiter=1000,filter_tol=1e-12,filter_rtol=1e-14,
        precondition=true,metric_ridge=1e-6,strict_convergence=false,
        whole_groups=true,group_rtol=1e-10) where {E,V}
    typeof(A) == typeof(B) || throw(ArgumentError("Different tensor types"))
    TNRKit._check_dual(A) && TNRKit._check_dual(B) ||
        throw(ArgumentError("Expected the LoopTNR bond arrows"))
    all(>(0),(chi_env,ctm_maxiter,maxiter,filter_maxiter)) || throw(ArgumentError("Invalid dimensions or budgets"))
    isfinite(alpha) && alpha >= 0 || throw(ArgumentError("Invalid environment weight"))
    all(x -> isfinite(x) && x > 0,(ctm_tol,gradtol,symmetry_tol,filter_tol,filter_rtol,metric_ridge)) ||
        throw(ArgumentError("Invalid tolerance"))
    0<=group_rtol<1 || throw(ArgumentError("Invalid singular-group tolerance"))
    residual = c4_residual(A,B)
    residual < symmetry_tol || throw(ArgumentError("Input is not in the explicit C4 gauge: $residual"))
    return C4TNR{E,V,typeof(A)}(copy(A),copy(B),chi_env,alpha,ctm_maxiter,
        ctm_tol,maxiter,gradtol,symmetry_tol,filtering,filter_maxiter,filter_tol,
        filter_rtol,precondition,metric_ridge,strict_convergence,whole_groups,group_rtol,nothing)
end

function objective(A,boundary,alpha;metric_cache=nothing)
    C = real(tr(reduce(*,TNRKit.ΨAΨA(A))))
    isfinite(C) && C > 0 || error("Invalid target norm")
    z = isnothing(boundary) ? one(C) : GG.target_contraction(A,boundary)
    isfinite(z) && !iszero(z) || error("Invalid CTM contraction")
    fg(x) = begin
        B = c4_ring(x[1],x[2])
        bb,ba = TNRKit.ΨBΨB(B),TNRKit.ΨBΨA(B,A)
        rb,ra = TNRKit.right_cache(bb),TNRKit.right_cache(ba)
        lb = id(eltype(first(B)),codomain(first(bb)))
        la = id(eltype(first(B)),codomain(first(ba)))
        local_loss = real((C+tr(reduce(*,bb))-2real(tr(reduce(*,ba))))/C)
        dz = isnothing(boundary) ? zero(z) : GG.trial_contraction(B,boundary)-z
        f = local_loss + alpha*abs2(dz/z)
        gradients = similar(B)
        normals = Any[]
        vectors = isnothing(metric_cache) || isnothing(boundary) || iszero(alpha) ? nothing : zero.(B)
        outside = nothing
        for pos in eachindex(B)
            i = (pos+1)÷2
            N,W = TNRKit.tN(lb,rb[pos]),TNRKit.tW(pos,A,B,la,ra[i])
            # Each representative occurs four times. The diagonal local
            # Gauss-Newton metric is therefore (2/C) * 4 * N.
            !isnothing(metric_cache) && pos<=2 && push!(normals,(8/C)*N)
            psi = transpose(B[pos],((1,3),(2,)))
            grad = 2/C*(N*psi-W)
            if !isnothing(boundary) && alpha > 0
                isodd(pos) && (outside = GG.outside_environment(B,boundary,i))
                v,_ = GG.environment_vector(B,boundary,pos;outside)
                grad += (2alpha*dz/abs2(z))*v
                isnothing(vectors) || (vectors[pos]=transpose(v,((1,),(3,2))))
            end
            gradients[pos] = transpose(grad,((1,),(3,2)))
            lb = lb*bb[pos]
            iseven(pos) && (la = la*ba[i])
        end
        if !isnothing(metric_cache)
            metric_cache[]=(;x,normals,
                v=isnothing(vectors) ? nothing : c4_pullback(vectors),
                gamma=isnothing(vectors) ? 0.0 : 2alpha/abs2(z))
        end
        # Use the analytic one-site normal-equation gradients. Differentiating
        # through @plansor's threaded kernels is unsupported by this TensorKit
        # version; the public-matrix environment pullback is differentiable.
        return f,c4_pullback(gradients)
    end
    return fg,x -> GG.losses(A,c4_ring(x[1],x[2]),boundary,alpha,C,z)
end

include("C4Preconditioner.jl")

function checked_ctm_boundary(A,B,chi,maxiter,tol;stable_sweeps=5,callback=nothing)
    env=TNRKit.Sublattice_CTM(A,B)
    spectrum2(e)=normalize!(LinearAlgebra.svdvals!(e.Ctl2*e.Ctr2*e.Cbr2*e.Cbl2),1)
    previous=(TNRKit.corner_spectrum(env),spectrum2(env))
    history=Float64[]
    consecutive=0
    for sweep in 1:maxiter
        current=(GG.ctm_step!(env,truncrank(chi)),spectrum2(env))
        residual=max(GG.spectrum_distance(current[1],previous[1]),
            GG.spectrum_distance(current[2],previous[2]))
        isfinite(residual) || error("Nonfinite CTM convergence residual")
        push!(history,residual)
        previous=current
        consecutive=residual<=tol ? consecutive+1 : 0
        if !isnothing(callback) && sweep%100==0
            callback((;stage="ctm",sweeps=sweep,residual,consecutive))
        end
        if consecutive>=stable_sweeps || sweep==maxiter
            return (;env,sweeps=sweep,residual=maximum(history[max(1,end-stable_sweeps+1):end]),
                converged=consecutive>=stable_sweeps,stable_sweeps,history)
        end
    end
end

function optimize_c4(A,trunc;boundary=nothing,alpha=0.0,maxiter=4000,gradtol=1e-8,
        precondition=true,metric_ridge=1e-6,initial=nothing,callback=nothing,
        whole_groups=true,group_rtol=1e-10)
    X,Y = if whole_groups
        trunc isa TNRKit.MatrixAlgebraKit.TruncationByOrder ||
            throw(ArgumentError("Complete-group initialization requires truncrank"))
        WholeGroupLoopInitialization.split_site(A[1],trunc.howmany;reversed=true,rtol=group_rtol)
    else
        TNRKit.SVD12(A[1],trunc;reversed=true)
    end
    if isnothing(initial)
        initial=[X,Y]
    else
        length(initial)==2 && space(initial[1])==space(X) && space(initial[2])==space(Y) ||
            throw(ArgumentError("Warm start has incompatible loop spaces"))
        initial=copy.(initial)
    end
    metric_cache=precondition ? Ref{Any}(nothing) : nothing
    fg,losses = objective(A,boundary,alpha;metric_cache)
    first_loss = losses(initial)
    # Explicit vector operations also support complex graded TensorMaps.
    inner = (_,u,v) -> real(sum(dot(a,b) for (a,b) in zip(u,v)))
    retract = (x,d,a) -> ([xi+a*di for (xi,di) in zip(x,d)],d)
    scale = (x,a) -> [a*xi for xi in x]
    add = (x,y,a) -> [xi+a*yi for (xi,yi) in zip(x,y)]
    pc=precondition ? (x,g)->c4_precondition(x,g,metric_cache,fg;ridge=metric_ridge) : (_,g)->g
    report=(x,f,g,i)->begin
        isnothing(callback) || callback((;parameters=x,loss=f,gradnorm=sqrt(inner(x,g,g)),iterations=i))
        (x,f,g)
    end
    alg = LBFGS(30;maxiter,gradtol,verbosity=0,ls_maxiter=50,ls_maxfg=100)
    fitted,loss,grad,numfg,history = optimize(fg,initial,alg;
        inner,retract,scale! = scale,add! = add,precondition=pc,finalize! = report,isometrictransport=true)
    isfinite(loss) && isfinite(norm(grad)) || error("Nonfinite C4 loop fit")
    loss <= first_loss.loss+1e-10 || error("C4 loop optimization increased the objective")
    final_loss = losses(fitted)
    iterations = size(history,1)-1
    gradnorm = sqrt(inner(fitted,grad,grad))
    return c4_ring(fitted...), (;initial_loss=first_loss.loss,final_loss...,
        iterations,gradnorm,gradtol,history,numfg,parameters=copy.(fitted),
        converged=gradnorm<=gradtol,
        stop_reason=gradnorm <= gradtol ? "gradient_tolerance" :
            iterations >= maxiter ? "iteration_limit" : "optimizer_stall",
        optimizer="c4_tied_lbfgs",
        preconditioner=precondition ? "local_normal_and_environment" : "none",metric_ridge,
        initialization=whole_groups ? "optimal_complete_singular_groups" : "native_svd",
        group_rtol,internal_dimensions=[dim(domain(t)[2]) for t in c4_ring(fitted...)])
end

function TNRKit.step!(s::C4TNR,trunc;initial=nothing,callback=nothing)
    before = c4_residual(s.TA,s.TB)
    before < s.symmetry_tol || error("Lost C4 before the update: $before")
    fa,fb,filter=if s.filtering
        filter_c4(s.TA,s.TB;maxiter=s.filter_maxiter,tol=s.filter_tol,
            rtol=s.filter_rtol,symmetry_tol=s.symmetry_tol)
    else
        s.TA,s.TB,nothing
    end
    s.last_fit=(;stage="filter",filter,c4_before=before)
    s.strict_convergence && !isnothing(filter) && !filter.converged &&
        error("C4 entanglement filter did not converge")
    A = TNRKit.Ψ_A(fa,fb)
    env = iszero(s.alpha) ? nothing : checked_ctm_boundary(fa,fb,
        s.chi_env,s.ctm_maxiter,s.ctm_tol;callback)
    s.last_fit=(;stage="ctm",filter,c4_before=before,
        ctm_sweeps=isnothing(env) ? 0 : env.sweeps,ctm_residual=isnothing(env) ? NaN : env.residual)
    s.strict_convergence && !isnothing(env) && !env.converged &&
        error("C4 CTM environment did not converge: $(env.residual)")
    boundary = isnothing(env) ? nothing : GG.quadrants(env.env)
    loop_callback=isnothing(callback) ? nothing : record->callback((;stage="loop",record...))
    ring,fit = optimize_c4(A,trunc;boundary,alpha=s.alpha,maxiter=s.maxiter,gradtol=s.gradtol,
        precondition=s.precondition,metric_ridge=s.metric_ridge,initial,callback=loop_callback,
        whole_groups=s.whole_groups,group_rtol=s.group_rtol)
    a,b = TNRKit.ΨB_to_TATB(ring)
    after = c4_residual(a,b)
    after < s.symmetry_tol || error("C4 loop contraction failed its invariant: $after")
    s.last_fit = (;fit...,stage="loop",filter,
        filtering=s.filtering ? "c4_shared_oblique" : "none",c4_before=before,c4_after=after,
        ctm_sweeps=isnothing(env) ? 0 : env.sweeps,
        ctm_residual=isnothing(env) ? NaN : env.residual,
        ctm_converged=isnothing(env) || env.converged,
        ctm_history=isnothing(env) ? Float64[] : env.history,
        ctm_stable_sweeps=isnothing(env) ? 0 : env.stable_sweeps)
    s.strict_convergence && !fit.converged &&
        error("C4 loop fit did not converge: gradient $(fit.gradnorm)")
    s.TA,s.TB = a,b
    return s
end

function TNRKit.finalize!(s::C4TNR)
    # A common normalization keeps the rotation relation explicit.
    n = sqrt(norm(s.TA)*norm(s.TB))
    isfinite(n) && n > 0 || error("Invalid C4 tensor norm")
    s.TA /= n
    s.TB /= n
    return n
end

end
