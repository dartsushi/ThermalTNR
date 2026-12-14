# Recreate the critical-point table and the near-critical Ising sweep.
using LinearAlgebra, TensorKit
import TNRKit
isdefined(@__MODULE__, :EnvironmentTNR) || include(joinpath(@__DIR__, "..", "EnvironmentTNR.jl"))
using .EnvironmentTNR
isdefined(@__MODULE__, :checked_rows) || include(joinpath(@__DIR__, "common.jl"))

const CHI = 16
const GRADTOL = 5e-8
const LOOP_CTM_TOL = 1e-7
const TABLE_METHODS = ("TRG", "GTRG", "CTM", "Loop-TNR", "GlobalTNR")
const SWEEP_METHODS = ("TRG", "BTRG", "HOTRG", "CTM", "Loop-TNR", "GlobalTNR")
const COLUMNS = ("model", "method", "T_over_Tc", "T", "beta", "symmetry", "chi",
    "chi_env", "alpha", "vertices_per_input", "iterations", "max_dimension",
    "free_energy", "exact", "abs_error", "rel_error", "last_change", "opt_unconverged",
    "ctm_unconverged", "seconds", "julia_threads", "blas_threads")

# Stable isotropic form of Onsager's integral. The integrand is also regular at Tc.
function onsager(β)
    s = sinh(2β)
    gap = (s - 1)^2 / (2s)
    integral, _ = TNRKit.quadgk(θ -> asinh(sqrt(gap + sin(θ/2)^2)), 0, π; rtol=2e-14)
    return -(log(2s)/2 + integral/π) / β
end

function lattice(model, ratio)
    if model == "Ising"
        β = Float64(TNRKit.ising_βc) / ratio
        T = TNRKit.classical_ising(Z2Irrep, β)
        return (; T, β, exact=onsager(β), vertices=1)
    end
    model == "Square ice" || error("Unknown model $model")
    # Two arrows have an invariant channel, so a 2×2 exact block admits the
    # symmetry-preserving free boundary required by the native CTM schemes.
    site = TNRKit.sixvertex(CU1Irrep; a=1.0, b=1.0, c=1.0)
    T = TNRKit.block_tensors(fill(site, 2, 2))
    return (; T, β=1.0, exact=-1.5log1p(1/3), vertices=4)
end

function trg_result(l, method)
    scheme, scale = if method == "TRG"
        TNRKit.TRG(l.T), 2
    elseif method == "BTRG"
        TNRKit.BTRG(l.T, -0.5), 2
    else
        TNRKit.HOTRG(l.T), 4
    end
    # Same final area, 2^40 input sites, for all three flows.
    steps = scale == 2 ? 40 : 20
    norms = [TNRKit.finalize!(scheme)]
    max_dimension = dim(space(l.T, 1))
    for _ in 1:steps
        TNRKit.step!(scheme, truncrank(CHI))
        push!(norms, TNRKit.finalize!(scheme))
        max_dimension = max(max_dimension, maximum(i -> dim(space(scheme.T, i)), 1:4))
    end
    f = TNRKit.free_energy(norms, l.β; scalefactor=scale, initial_size=l.vertices)
    change = abs(log(norms[end])) / (l.vertices*l.β*Float64(scale)^steps)
    return (; f, iterations=steps, max_dimension, change, opt=missing, ctm=missing)
end

function ctm_result(l)
    scheme = TNRKit.c4vCTM(l.T)
    previous = nothing
    residual = Inf
    iterations = 0
    max_dimension = 1
    while iterations < 10_000 && residual > 1e-12
        S = TNRKit.step!(scheme, truncrank(CHI))
        residual = isnothing(previous) ? Inf : EnvironmentTNR.spectrum_distance(previous, S)
        previous = S
        iterations += 1
        max_dimension = max(max_dimension, dim(space(scheme.C, 1)))
    end
    f = -TNRKit.lnz(scheme) / (l.β*l.vertices)
    return (; f, iterations, max_dimension, change=missing, opt=missing, ctm=Int(residual > 1e-12))
end

function gtrg_result(l)
    # The paper's GTRG reference is CTM-HOTRG in the authors' comparison data.
    s = TNRKit.ctm_HOTRG(l.T, CHI; ctm_iter=TNRKit.maxiter(10_000),
        ctm_tol=TNRKit.trivial_convcrit(1e-11))
    steps = 20
    pressure = 0.0
    change = 0.0
    max_dimension = dim(space(s.T, 1))
    for i in 1:steps
        n = TNRKit.step!(s, truncrank(CHI); sweep=30)
        change = log(n) / (4.0^i * l.vertices)
        pressure += change
        max_dimension = max(max_dimension, maximum(i -> dim(space(s.T, i)), 1:4))
    end
    return (; f=-pressure/l.β, iterations=steps, max_dimension, change=abs(change)/l.β,
        opt=missing, ctm=missing)
end

function compare_point(model, method, ratio)
    l = lattice(model, ratio)
    α = method == "GlobalTNR" ? 10.0 : method == "Loop-TNR" ? 0.0 : missing
    GC.gc()
    seconds = @elapsed begin
        res = if !ismissing(α)
            # Use the same microscopic tensor and optimizer as the existing Ising benchmark.
            T = model == "Ising" ? TNRKit.classical_ising_inv(l.β) : l.T
            r = loop_free_energy(T, l.β; χ=CHI, χenv=CHI, α, steps=40, opt_maxiter=600,
                gradtol=GRADTOL, ctm_maxiter=160, ctm_tol=LOOP_CTM_TOL)
            @assert sectortype(r.tensor) === sectortype(l.T)
            h = r.history
            (; f=r.free_energy/l.vertices, iterations=length(h),
                max_dimension=maximum(x -> x.bond_dimension, h),
                change=abs(h[end].free_energy - h[end-1].free_energy)/l.vertices,
                opt=count(x -> x.gradnorm > GRADTOL, h),
                ctm=iszero(α) ? missing : count(x -> x.ctm_residual > LOOP_CTM_TOL, h))
        elseif method == "CTM"
            ctm_result(l)
        elseif method == "GTRG"
            gtrg_result(l)
        else
            method in ("TRG", "BTRG", "HOTRG") || error("Unknown method $method")
            trg_result(l, method)
        end
    end
    @assert isfinite(res.f) && res.max_dimension <= CHI
    δ = abs(res.f - l.exact)
    χenv = method in ("CTM", "GTRG", "GlobalTNR") ? CHI : missing
    return (model, method, ratio, inv(l.β), l.β, string(sectortype(l.T)), CHI,
        χenv, α, l.vertices, res.iterations, res.max_dimension, res.f, l.exact, δ,
        δ/abs(l.exact), res.change, res.opt, res.ctm, round(seconds; digits=3),
        Threads.nthreads(), BLAS.get_num_threads())
end

function comparison_jobs(mode)
    if mode == "table"
        jobs = [(model, method, model == "Ising" ? 1.0 : missing)
            for model in ("Ising", "Square ice") for method in TABLE_METHODS]
    elseif mode == "sweep"
        jobs = [("Ising", method, i/1000) for i in 994:2:1006 for method in SWEEP_METHODS]
    elseif mode == "reference"
        jobs = [("Ising", "GlobalTNR", 1.0), ("Square ice", "GlobalTNR", missing)]
    else
        error("Expected table, sweep, or reference")
    end
    return jobs
end

function completed_comparisons(path)
    completed = Set{Tuple{String,String,String}}()
    for vals in checked_rows(path, COLUMNS)
        key = (vals[1], vals[2], vals[3])
        key in completed && error("Repeated calculation $key in $path")
        vals[1] in ("Ising", "Square ice") || error("Unknown model in $path")
        vals[2] in union(TABLE_METHODS, SWEEP_METHODS) || error("Unknown method in $path")
        parse(Int, vals[7]) == CHI && parse(Int, vals[12]) <= CHI || error("Different chi in $path")
        vals[21:22] == ["8", "1"] || error("Different thread configuration in $path")
        expected_alpha = vals[2] == "GlobalTNR" ? "10.0" : vals[2] == "Loop-TNR" ? "0.0" : "missing"
        vals[9] == expected_alpha || error("Different environment weight in $path")
        f, exact, absolute, relative = parse.(Float64, vals[13:16])
        isfinite(f) && isfinite(exact) && isapprox(absolute, abs(f-exact); atol=2e-15, rtol=1e-8) &&
            isapprox(relative, absolute/abs(exact); atol=2e-15, rtol=1e-8) || error("Inconsistent errors in $path")
        push!(completed, key)
    end
    return completed
end

function run_comparison(mode, path)
    BLAS.set_num_threads(1)
    jobs = comparison_jobs(mode)
    completed = completed_comparisons(path)
    # A read-only completed-run check does not perform a calculation.
    if any((model,method,string(ratio)) ∉ completed for (model,method,ratio) in jobs)
        Threads.nthreads() == 8 || error("Start Julia with --threads=8")
    end
    output_stream(path, COLUMNS) do io
        for (model, method, ratio) in jobs
            key = (model, method, string(ratio))
            key in completed && continue
            @info "Computing" model method T_over_Tc=ratio
            row = compare_point(model, method, ratio)
            println(io, join(row, '\t'))
            flush(io)
            push!(completed, key)
            @info "Finished" model method abs_error=row[15] seconds=row[20]
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    mode = length(ARGS) in 1:2 ? ARGS[1] : error("Usage: free_energy_comparison.jl table|sweep [output.tsv]")
    path = length(ARGS) == 2 ? ARGS[2] : joinpath(@__DIR__, "..", "results", "reproduced", "free_energy_comparison.tsv")
    run_comparison(mode, path)
end
