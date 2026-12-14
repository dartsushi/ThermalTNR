module HubbardCFT

using LinearAlgebra, Logging, Random, TensorKit
import TNRKit

export selected_cft

# Exactly the native two-gate transfer action, with contraction order
# optimized so that two disconnected gates are not materialized together.
function transfer_action(tm,x;pbc=true)
    A = pbc ? tm.TA : twist(tm.TA,(2,4))
    @tensor opt=true y[-1 -2 -3 -4; -5] :=
        tm.TB[-1 -2;1 2]*tm.TB[-3 -4;3 4]*x[1 2 3 4;-5]
    @tensor opt=true z[-1 -2 -3 -4; -5] :=
        tm.TA[-2 -3;2 3]*A[-4 -1;4 1]*y[1 2 3 4;-5]
    return z
end

"""Check dominant-modulus eigenpairs with independent deterministic starts.

A uniform vector can be exactly orthogonal to the leading eigenvector.
An Arnoldi residual then certifies the wrong branch. Independent Gaussian
starts must agree in modulus; the uniform branch is retained only when it
has the verified leading modulus. No global random state is changed.
"""
function checked_dominant(action,prototype;tol=1e-12,maxiter=100,krylovdim=40,
        seeds=(825741,382059),agreement_tol=1e-8)
    length(unique(seeds))>=2 || throw(ArgumentError("Use at least two independent restarts"))
    candidates=NamedTuple[]
    for seed in (nothing,seeds...)
        x=isnothing(seed) ? copy(prototype) : randn(Xoshiro(seed),eltype(prototype),space(prototype))
        normalize!(x)
        values,vectors,info=TNRKit.eigsolve(action,x,1,:LM;krylovdim,maxiter,tol,verbosity=0)
        if isempty(values)
            push!(candidates,(;value=complex(NaN,NaN),residual=Inf,converged=false))
            continue
        end
        value,vector=first(values),first(vectors)
        applied=eltype(prototype)<:Real && !(eltype(vector)<:Real) ?
            action(real(vector))+im*action(imag(vector)) : action(vector)
        residual=norm(applied-value*vector)/max(abs(value)*norm(vector),eps(Float64))
        push!(candidates,(;value,residual,converged=info.converged>0 &&
            isfinite(value) && residual<=max(1e-8,100tol)))
    end
    usable=findall(c->c.converged,candidates)
    isempty(usable) && return (;value=complex(NaN,NaN),converged=false,
        consistent=false,phase_consistent=false,uniform_missed=false,candidates)
    best=usable[argmax([abs(candidates[j].value) for j in usable])]
    radius=abs(candidates[best].value)
    consistent=all(c->c.converged && abs(abs(c.value)-radius)<=
        agreement_tol*max(radius,eps(Float64)),candidates[2:end])
    uniform_leading=candidates[1].converged &&
        abs(abs(candidates[1].value)-radius)<=agreement_tol*max(radius,eps(Float64))
    chosen=uniform_leading ? 1 : best
    value=candidates[chosen].value
    phase_consistent=all(c->abs(c.value-value)<=agreement_tol*max(radius,eps(Float64)),
        candidates[2:end])
    return (;value,converged=consistent,consistent,phase_consistent,
        uniform_missed=!uniform_leading,candidates)
end

function checked_leading(tm,charge;pbc,optimized=true,tol=1e-12,maxiter=100,krylovdim=40)
    I = sectortype(tm)
    V = I == Trivial ? field(tm.TA)^1 : Vect[I](charge=>1)
    x = ones(eltype(tm.TA),domain(tm) ← V)
    dim(x)==0 && return nothing
    two_gate=tm.shape≈[sqrt(2),2sqrt(2),0.0]
    action=optimized && two_gate ? x->transfer_action(tm,x;pbc) : x->tm(x;pbc)
    result=checked_dominant(action,x;tol,maxiter,krylovdim)
    result.converged || @warn "Dominant transfer eigenvalue did not pass independent starts" charge pbc
    return result
end

function leading_value(tm,charge;pbc,optimized=true)
    result=checked_leading(tm,charge;pbc,optimized)
    isnothing(result) && return nothing
    charge==one(sectortype(tm)) && !result.phase_consistent &&
        @warn "Vacuum eigenvalue phase is not stable across starts" pbc
    value=result.value
    return isfinite(value) && abs(value)>=1e-12 ? value : nothing
end

"""Native fast modular-fit equations with independently checked eigenvalues."""
function fitted_tau(A,B)
    I=sectortype(A)
    pbc=BraidingStyle(I)!=Fermionic()
    vacuum(a,b,shape)=begin
        value=leading_value(TNRKit.CFTTransferMatrix(a,b,shape),one(I);pbc,optimized=false)
        isnothing(value) && error("Missing modular-fit vacuum")
        real(value)
    end
    p1,p2=((3,1),(4,2)),((4,2),(3,1))
    shape1,shape2=[1.0,2.0,1.0],[sqrt(2),sqrt(2),0.0]
    lv=vacuum(A,B,shape1)
    lh=vacuum(permute(B,p1),permute(A,p1),shape1)
    la=vacuum(A,B,shape2)
    lb=vacuum(permute(B,p2),permute(A,p2),shape2)
    all(isapprox.(lv,(lh,la,lb);rtol=1e-6)) && return complex(0.0,1.0)
    ratios=(lh/lv,la/lv,lb/lv)
    all(>(0),ratios) || error("Nonpositive modular-fit vacuum ratios")
    _,v,theta=TNRKit.solve_cvtheta(log.(ratios)...;fast=true)
    return v*cis(theta)
end

"""Central charge and NS dimensions in Hubbard sectors (parity,N,Sz)=(0,0,±q).

Uses the complex square-cylinder eigenvalue for area normalization and the
native fitted modular parameter. Keeping the full area phase makes the
observables invariant under a common complex rescaling of the tensors. The
two-gate transfer matrix is evaluated only in the five required sectors.
Missing sectors remain NaN, and failed fits are marked invalid.
"""
function selected_cft(A,B)
    warning_log = IOBuffer()
    result = with_logger(SimpleLogger(warning_log,Logging.Warn)) do
        I = sectortype(A)
        pbc = BraidingStyle(I) != Fermionic()
        square=TNRKit.CFTTransferMatrix(A,B,[2,2,0])
        area=leading_value(square,one(I);pbc,optimized=false)
        !isnothing(area) && isfinite(area) && !iszero(area) || error("Invalid canonical normalization")
        area=complex(area)
        a,b = A/area^(1/4),B/area^(1/4)
        tau0 = fitted_tau(a,b)
        tm = TNRKit.CFTTransferMatrix(a,b,[sqrt(2),2sqrt(2),0.0])
        tau = TNRKit.modular_parameter(tm,tau0)
        lambda0 = leading_value(tm,one(I);pbc)
        isnothing(lambda0) && error("Missing vacuum eigenvalue")
        c = 6/pi/(imag(tau)-imag(tau0))*log(complex(lambda0))
        xs = Dict{Int,Float64}()
        for q in (-2,-1,1,2)
            charge = I((FermionParity(0),U1Irrep(0),U1Irrep(q)))
            lambda = leading_value(tm,charge;pbc)
            xs[q] = isnothing(lambda) ? NaN : -log(abs(lambda/lambda0))/(2pi*imag(tau))
        end
        (;c=real(c),c_imag=imag(c),tau0,xm=xs[-1],xp=xs[1],x2m=xs[-2],x2p=xs[2],
            area_phase=angle(area),relative_phase=angle(lambda0))
    end
    warnings = String(take!(warning_log))
    valid = isfinite(result.c) && isfinite(result.tau0) && imag(result.tau0)>0 &&
        abs(result.c_imag)<1e-8 && !occursin("did not converge",warnings)
    return (;result...,valid,warnings)
end

end
