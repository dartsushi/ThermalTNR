# Critical Ising weight scan and transfer spectra at the paper's solver budgets.
include(joinpath(@__DIR__, "free_energy_comparison.jl"))
include(joinpath(@__DIR__, "ising_transfer_spectrum.jl"))
using JLD2

const ALPHA_GRID = (0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 16.0, 24.0, 32.0)
const ALPHA_COLUMNS = ("alpha", "beta", "chi", "chi_env", "steps", "opt_maxiter", "gradtol",
    "ctm_maxiter", "ctm_tol", "free_energy", "exact", "signed_error", "abs_error", "rel_error",
    "last_change", "opt_unconverged", "ctm_unconverged", "julia_threads", "blas_threads")
const REPRODUCED = normpath(joinpath(@__DIR__, "..", "results", "reproduced"))

function critical_flow(α; χ=CHI, χenv=χ, ctm_maxiter=160, keep_tensors=false,
        report_progress=false, steps=40, opt_maxiter=600)
    β = Float64(TNRKit.ising_βc)
    s = GlobalLoopTNR(TNRKit.classical_ising_inv(β); χenv, α, opt_maxiter,
        gradtol=GRADTOL, ctm_maxiter, ctm_tol=LOOP_CTM_TOL)
    norms = [TNRKit.finalize!(s)]
    tensors = typeof(s.T)[]
    f = TNRKit.free_energy(s, norms, β)
    change = 0.0
    misses_opt = misses_ctm = 0
    for step in 1:steps
        TNRKit.step!(s, truncrank(χ))
        push!(norms, TNRKit.finalize!(s))
        @assert sectortype(s.T) === Z2Irrep && dim(space(s.T, 1)) <= χ
        next = TNRKit.free_energy(s, norms, β)
        change, f = abs(next - f), next
        misses_opt += s.last_fit.gradnorm > GRADTOL
        misses_ctm += s.last_fit.ctm_residual > LOOP_CTM_TOL
        keep_tensors && push!(tensors, s.T)
        if report_progress && step % 2 == 0
            @info "Critical RG flow" chi=χ chi_env=χenv alpha=α step free_energy=f ctm_sweeps=s.last_fit.ctm_sweeps ctm_residual=s.last_fit.ctm_residual loop_gradnorm=s.last_fit.gradnorm
        end
    end
    exact = onsager(β)
    δ = f - exact
    row = (α, β, χ, iszero(α) ? 0 : χenv, steps, opt_maxiter, GRADTOL, ctm_maxiter, LOOP_CTM_TOL,
        f, exact, δ, abs(δ), abs(δ/exact), change, misses_opt, misses_ctm,
        Threads.nthreads(), BLAS.get_num_threads())
    return row, tensors
end

function validate_flow_row(values; χ=16, α=parse(Float64, values[1]), ctm_maxiter=160)
    length(values) == length(ALPHA_COLUMNS) || error("Incompatible critical-flow metadata")
    parse(Float64, values[1]) == α && parse(Int, values[3]) == χ &&
        parse(Int, values[4]) == (iszero(α) ? 0 : χ) && parse(Int, values[5]) == 40 &&
        parse(Int, values[6]) == 600 && parse(Float64, values[7]) == GRADTOL &&
        parse(Int, values[8]) == ctm_maxiter && parse(Float64, values[9]) == LOOP_CTM_TOL &&
        values[18:19] == ["8", "1"] || error("Critical-flow settings do not match the requested run")
    f, exact, signed, absolute, relative = parse.(Float64, values[10:14])
    isfinite(f) && isapprox(signed, f-exact; atol=2e-15, rtol=1e-8) &&
        isapprox(absolute, abs(signed); atol=2e-15, rtol=1e-8) &&
        isapprox(relative, absolute/abs(exact); atol=2e-15, rtol=1e-8) ||
        error("Inconsistent critical-flow free-energy errors")
    return nothing
end

function run_weights(path, weights=ALPHA_GRID)
    BLAS.set_num_threads(1)
    completed = Set{Float64}()
    for values in checked_rows(path, ALPHA_COLUMNS)
        validate_flow_row(values)
        α = parse(Float64, values[1])
        α in completed && error("Repeated alpha=$α in $path")
        push!(completed, α)
    end
    if any(α ∉ completed for α in weights)
        Threads.nthreads() == 8 || error("Start Julia with --threads=8")
    end
    output_stream(path, ALPHA_COLUMNS) do io
        for α in weights
            α in completed && continue
            @info "Critical Ising" alpha=α
            row, _ = critical_flow(α)
            println(io, join(row, '\t'))
            flush(io)
            push!(completed, α)
            @info "Measured" alpha=α abs_error=row[13]
        end
    end
end

function spectrum_stem(χ, α, ctm_maxiter)
    base = χ == 16 && α == 10 && ctm_maxiter == 160 ? "ising_fig2_spectrum" : "ising_fig2_chi$(χ)"
    α == 10 || (base *= "_alpha" * replace(string(α), '.' => 'p'))
    ctm_maxiter == 160 || (base *= "_sweeps$(ctm_maxiter)")
    return base
end

function save_critical_spectrum(χ, α, row, tensors; output_dir=REPRODUCED)
    mkpath(output_dir)
    stem = joinpath(output_dir, spectrum_stem(χ, α, row[8]))
    open(stem * ".tsv.partial", "w") do io
        println(io, join(SPECTRUM_COLUMNS, '\t'))
        write_ising_spectrum(io, α, tensors; χ, χenv=row[4])
    end
    mv(stem * ".tsv.partial", stem * ".tsv"; force=true)
    open(stem * "_run.tsv.partial", "w") do io
        println(io, join(ALPHA_COLUMNS, '\t'))
        println(io, join(row, '\t'))
    end
    mv(stem * "_run.tsv.partial", stem * "_run.tsv"; force=true)
    return stem * ".tsv"
end

function run_spectrum(; χ=24, α=10.0, ctm_maxiter=160, output_dir=REPRODUCED)
    BLAS.set_num_threads(1)
    stem = spectrum_stem(χ, α, ctm_maxiter)
    path = joinpath(output_dir, stem * ".tsv")
    metadata = joinpath(output_dir, stem * "_run.tsv")
    if isfile(path) && isfile(metadata)
        rows = checked_rows(metadata, ALPHA_COLUMNS)
        length(rows) == 1 || error("Expected one spectrum run in $metadata")
        validate_flow_row(only(rows); χ, α, ctm_maxiter)
        modes = checked_rows(path, SPECTRUM_COLUMNS)
        Set(parse(Int, r[2]) for r in modes) == Set(1:40) || error("Incomplete RG spectrum in $path")
        all(r -> parse(Float64, r[1]) == α && parse(Int, r[11]) == χ &&
            parse(Int, r[12]) == χ && parse(Float64, r[10]) <= 1e-9, modes) ||
            error("Incompatible spectrum in $path")
        @info "Already complete" path
        return path
    end
    Threads.nthreads() == 8 || error("Start Julia with --threads=8")
    checkpoint = joinpath(output_dir, "checkpoints", stem * ".jld2")
    if isfile(checkpoint)
        cached = JLD2.load(checkpoint)
        row, tensors = Tuple(cached["row"]), cached["tensors"]
        validate_flow_row(string.(collect(row)); χ, α, ctm_maxiter)
        length(tensors) == 40 || error("Incomplete tensor checkpoint")
        @info "Resuming transfer measurement from tensor checkpoint" checkpoint
    else
        row, tensors = critical_flow(α; χ, ctm_maxiter, keep_tensors=true, report_progress=true)
        mkpath(dirname(checkpoint))
        JLD2.jldsave(checkpoint * ".partial"; row, tensors)
        mv(checkpoint * ".partial", checkpoint; force=true)
    end
    return save_critical_spectrum(χ, α, row, tensors; output_dir)
end

if abspath(PROGRAM_FILE) == @__FILE__
    mode = isempty(ARGS) ? "both" : ARGS[1]
    if mode in ("alpha", "both")
        length(ARGS) <= 2 || error("Use alpha|both [output_directory]")
        output_dir = length(ARGS) == 2 ? abspath(ARGS[2]) : REPRODUCED
        run_weights(joinpath(output_dir, "ising_alpha.tsv"))
        mode == "both" && run_spectrum(; output_dir)
    elseif mode == "spectrum"
        length(ARGS) <= 5 || error("Use spectrum [chi] [alpha] [ctm_sweeps] [output_directory]")
        χ = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 24
        α = length(ARGS) >= 3 ? parse(Float64, ARGS[3]) : 10.0
        ctm_maxiter = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 160
        output_dir = length(ARGS) == 5 ? abspath(ARGS[5]) : REPRODUCED
        run_spectrum(; χ, α, ctm_maxiter, output_dir)
    else
        error("Expected alpha, spectrum, or both")
    end
end
