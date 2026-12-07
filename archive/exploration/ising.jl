using LinearAlgebra
using TensorKit
import TNRKit
using TNRKit: ising_βc, f_onsager_anisotropic
isdefined(@__MODULE__, :EnvironmentTNR) || include(joinpath(@__DIR__, "..", "..", "EnvironmentTNR.jl"))
using .EnvironmentTNR

function configure_threads!()
    Threads.nthreads() == 8 || error("Start Julia with --threads=8 for this benchmark")
    BLAS.set_num_threads(1)
end

"""Write one tab-separated row per timed solve. Temperatures are in units of Tc."""
function benchmark_ising(io=stdout; chis=(4, 8, 16), temperatures=(1.0, 0.95, 1.05),
        alphas=(0.0, 1.0), env_ratio=1, steps=40, opt_maxiter=600,
        ctm_maxiter=160, ctm_tol=1e-7, gradtol=5e-8, header=true)
    configure_threads!()
    βc = Float64(ising_βc)
    # Compile the CTM and both gradient paths, including a truncated RG step.
    for α in (0.0, 1.0)
        ising_free_energy(βc; χ=2, steps=4, α, opt_maxiter=2, ctm_maxiter=3)
    end
    header && println(io, join(("T_over_Tc", "beta", "chi", "chi_env", "alpha", "steps",
        "opt_maxiter", "gradtol", "ctm_maxiter", "ctm_tol", "free_energy", "onsager",
        "abs_error", "rel_error", "last_step_change", "seconds", "opt_unconverged",
        "ctm_unconverged", "julia_threads", "blas_threads"), '\t'))
    for ratio in temperatures, χ in chis, α in alphas
        β = βc / ratio
        χenv = χ * env_ratio
        GC.gc()
        seconds = @elapsed result = ising_free_energy(β; χ, χenv, α, steps,
            opt_maxiter, gradtol, ctm_maxiter, ctm_tol)
        @assert sectortype(result.tensor) === Z2Irrep
        @assert all(h -> h.bond_dimension <= χ, result.history)
        exact = f_onsager_anisotropic(β, 1.0, 1.0)
        abs_error = abs(result.free_energy - exact)
        h = result.history
        drift = length(h) > 1 ? abs(h[end].free_energy - h[end-1].free_energy) : NaN
        opt_unconverged = count(s -> s.gradnorm > gradtol, h)
        ctm_unconverged = count(s -> s.ctm_residual > ctm_tol, h)
        println(io, join((ratio, β, χ, iszero(α) ? 0 : χenv, α, steps,
            opt_maxiter, gradtol, ctm_maxiter, ctm_tol, result.free_energy, exact,
            abs_error, abs_error / abs(exact), drift, round(seconds; digits=3),
            opt_unconverged, ctm_unconverged, Threads.nthreads(), BLAS.get_num_threads()), '\t'))
        flush(io)
    end
end

"""Benchmark TNRKit's Morita–Kawashima CTM-TRG at the critical point."""
function benchmark_ctm_trg(io=stdout)
    configure_threads!()
    β = Float64(ising_βc)
    exact = Float64(TNRKit.f_onsager)
    function solve(χ, steps, init_sweeps)
        T = TNRKit.classical_ising(Z2Irrep, β)
        s = TNRKit.ctm_TRG(T, χ; ctm_iter=init_sweeps, ctm_tol=1e-7)
        # TNRKit 0.8 iterates 0:sweep, so sweep=3 gives four CTM updates.
        lnz = TNRKit.run!(s, truncrank(χ), TNRKit.maxiter(steps); sweep=3, conv_criterion=0.0)
        return -lnz / β
    end
    solve(2, 1, 3)
    println(io, join(("chi", "chi_env", "beta", "max_rg_steps", "initial_ctm_maxiter",
        "ctm_updates_per_step", "free_energy", "onsager", "abs_error", "rel_error",
        "seconds", "julia_threads", "blas_threads"), '\t'))
    for χ in (4, 8, 16)
        GC.gc()
        seconds = @elapsed f = solve(χ, 20, 160)
        abs_error = abs(f - exact)
        println(io, join((χ, χ, β, 20, 160, 4, f, exact, abs_error, abs_error / abs(exact),
            round(seconds; digits=3), Threads.nthreads(), BLAS.get_num_threads()), '\t'))
        flush(io)
    end
end

function benchmark_convergence(io=stdout)
    benchmark_ising(io; chis=(8,), temperatures=(1.0,), alphas=(1.0,), env_ratio=2)
    benchmark_ising(io; chis=(16,), temperatures=(1.0,), alphas=(1.0,),
        ctm_maxiter=480, header=false)
    benchmark_ising(io; chis=(16,), temperatures=(1.0,),
        opt_maxiter=2400, ctm_maxiter=480, header=false)
    benchmark_ising(io; chis=(16,), alphas=(10.0,), header=false)
    benchmark_ising(io; chis=(16,), temperatures=(1.0,), alphas=(6.0, 10.0),
        ctm_maxiter=480, header=false)
end

if abspath(PROGRAM_FILE) == @__FILE__
    if ARGS == ["--convergence"]
        benchmark_convergence()
    elseif ARGS == ["--ctm-trg"]
        benchmark_ctm_trg()
    else
        chis = isempty(ARGS) ? (4, 8, 16) : parse.(Int, ARGS)
        benchmark_ising(; chis)
    end
end
