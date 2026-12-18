# Run in an otherwise idle fresh process. Warm the same kernels before timing.
include("ising.jl")
using .IsingPEPO, LinearAlgebra, TensorKit
import ThermalTNR

const chi_tau = 12
const chi_rg = 10
const chi_env = 10
const alpha = 10.0
const ctm_tol = 1e-7
const grad_tol = 5e-8
const max_ctm = 4000
const max_opt = 100_000

function final_site(A, n)
    column = Ref(A)
    logscale = Ref(0.0)
    column!(A, [n], chi_tau) do _, site, scale
        column[] = site
        logscale[] = scale
    end
    return column[], logscale[]
end

function global_flow(T, beta, steps)
    return ThermalTNR.loop_free_energy(T, beta; χ=chi_rg, χenv=chi_env, α=alpha, steps,
        ctm_maxiter=max_ctm, ctm_tol, opt_maxiter=max_opt, gradtol=grad_tol)
end

function warmed_layer(method, dt, beta)
    configure()
    n = only(check_betas([beta], dt))
    A = layer(method,dt)
    sample, _ = final_site(A,n)
    warm = global_flow(spatial_tensor(sample),beta,12)
    println("Warm-up finished at β = ",beta,", maximum gradient = ",
        maximum(h.gradnorm for h in warm.history),", maximum CTM residual = ",
        maximum(h.ctm_residual for h in warm.history))
    return A
end

function timed_profile(A, method, dt, beta)
    n = only(check_betas([beta],dt))
    GC.gc()
    thermal = @timed final_site(A, n)
    site, scale = thermal.value
    spatial = @timed global_flow(spatial_tensor(site), beta, 12)
    r = spatial.value
    peak_bytes = Sys.maxrss()
    f = r.free_energy-scale/beta
    stem = "profile_$(method)_$(dt)_$(beta)"
    rows = [(; method, dt, beta, g=g_field, layers=n, additions=n-1, chi_tau, chi_rg,
        chi_env, alpha, rg_steps=length(r.history), thermal_s=thermal.time,
        spatial_s=spatial.time, total_s=thermal.time+spatial.time, peak_rss_bytes=peak_bytes,
        thermal_compile_s=thermal.compile_time, spatial_compile_s=spatial.compile_time,
        ctm_tol, grad_tol, max_ctm, max_opt,
        ctm_sweeps=sum(h.ctm_sweeps for h in r.history),
        optimizer_iterations=sum(h.iterations for h in r.history),
        ctm_above_tol=count(h -> h.ctm_residual > ctm_tol, r.history),
        opt_above_tol=count(h -> h.gradnorm > grad_tol, r.history),
        f, julia_threads=Threads.nthreads(), blas_threads=BLAS.get_num_threads(),
        julia_version=VERSION, cpu=first(Sys.cpu_info()).model)]
    history = [merge(h,(free_energy=h.free_energy-scale/beta,)) for h in r.history]
    write_tsv(joinpath(output_dir,stem*".tsv"), rows)
    write_tsv(joinpath(output_dir,stem*"_steps.tsv"), history)
    println(only(rows))
end

if abspath(PROGRAM_FILE) == @__FILE__
    method = get(ARGS, 1, "cluster")
    dt = parse(Float64, get(ARGS, 2, "0.01"))
    beta = parse(Float64, get(ARGS, 3, "7.0"))
    A = warmed_layer(method,dt,beta)
    timed_profile(A,method,dt,beta)
end
