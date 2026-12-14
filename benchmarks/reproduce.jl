# Sequential paper calculations with strict resume checks and source provenance.
include(joinpath(@__DIR__, "critical_ising.jl"))
using Dates, SHA, TOML

module PaperDependency
include(joinpath(@__DIR__, "..", "scripts", "setup.jl"))
end

const PAPER_ROOT = normpath(joinpath(@__DIR__, ".."))
const PAPER_TASKS = ("table", "sweep", "alpha", "spectrum", "reference", "ctm480")

function record_provenance(output_dir)
    for protected in ("benchmarks", "src", "test", "archive", "docs", ".dependencies")
        rel = relpath(output_dir, joinpath(PAPER_ROOT, protected))
        (rel == "." || (!startswith(rel, "..") && !isabspath(rel))) &&
            error("Write fresh results outside the protected $protected directory")
    end
    output_dir == PAPER_ROOT && error("Use a dedicated results directory")
    dependency = TOML.parsefile(joinpath(pkgdir(TNRKit), "PAPER_SOURCE.toml"))
    dependency["commit"] == PaperDependency.TNRKIT_REV &&
        dependency["sha256"] == PaperDependency.source_digest(pkgdir(TNRKit)) ||
        error("TNRKit source differs from the paper setup; run reproduce.py setup")
    files = ("Project.toml", "Manifest.toml", "src/ThermalTNR.jl", "src/EnvironmentTNR.jl",
        "EnvironmentTNR.jl", "scripts/setup.jl", "benchmarks/common.jl",
        "benchmarks/free_energy_comparison.jl", "benchmarks/critical_ising.jl",
        "benchmarks/ising_transfer_spectrum.jl", "benchmarks/reproduce.jl")
    source_hashes = Dict(file => bytes2hex(sha256(read(joinpath(PAPER_ROOT, file)))) for file in files)
    current = Dict("format_version" => 1, "julia" => string(VERSION),
        "julia_threads" => Threads.nthreads(), "blas_threads" => BLAS.get_num_threads(),
        "tnrkit_commit" => dependency["commit"], "tnrkit_sha256" => dependency["sha256"],
        "source_sha256" => source_hashes)
    path = joinpath(output_dir, "run.toml")
    if isfile(path)
        previous = TOML.parsefile(path)
        for (key, value) in current
            get(previous, key, nothing) == value ||
                error("Run provenance changed ($key). Use a fresh output directory.")
        end
    else
        mkpath(output_dir)
        current["created_utc"] = string(now(UTC)) * "Z"
        open(path, "w") do io
            TOML.print(io, current; sorted=true)
        end
    end
    return path
end

function run_paper(tasks, output_dir)
    Threads.nthreads() == 8 || error("Start Julia with --threads=8")
    BLAS.set_num_threads(1)
    all(task -> task in PAPER_TASKS, tasks) || error("Unknown paper task")
    record_provenance(output_dir)
    for task in unique(tasks)
        @info "Paper reproduction stage" task output_dir
        log_event(status) = output_stream(joinpath(output_dir, "stages.tsv"),
                ("utc", "task", "status")) do io
            println(io, join((string(now(UTC)) * "Z", task, status), '\t'))
        end
        log_event("started")
        try
            if task in ("table", "sweep", "reference")
                run_comparison(task, joinpath(output_dir, "free_energy_comparison.tsv"))
            elseif task == "alpha"
                run_weights(joinpath(output_dir, "ising_alpha.tsv"))
            elseif task == "spectrum"
                run_spectrum(; output_dir)
            else
                run_spectrum(; ctm_maxiter=480, output_dir)
            end
            log_event("complete")
        catch
            log_event("failed")
            rethrow()
        end
    end
end

function main(args)
    output_dir = REPRODUCED
    tasks = ["table", "sweep", "alpha", "spectrum"]
    i = 1
    while i <= length(args)
        if args[i] == "--output-dir" && i < length(args)
            output_dir = abspath(args[i+1])
            i += 2
        elseif args[i] == "--tasks"
            tasks = String[]
            i += 1
            while i <= length(args) && !startswith(args[i], "--")
                push!(tasks, args[i])
                i += 1
            end
            isempty(tasks) && error("--tasks requires at least one stage")
        elseif args[i] == "--help"
            println("julia --project=. --threads=8 benchmarks/reproduce.jl [--output-dir DIR] [--tasks STAGE ...]")
            println("Stages: ", join(PAPER_TASKS, ", "))
            return
        else
            error("Unknown argument: $(args[i])")
        end
    end
    run_paper(tasks, output_dir)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
