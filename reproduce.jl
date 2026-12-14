#!/usr/bin/env julia
# Public entry point. Setup itself only needs Julia's standard library.
module Reproduce

const ROOT = @__DIR__
const BENCH = joinpath(ROOT, "benchmarks")
const RESULTS = joinpath(ROOT, "results", "reproduced")
const DEFAULT_STAGES = ["table", "sweep", "alpha", "spectrum"]
const STAGES = [DEFAULT_STAGES; "reference"; "ctm480"]
const USAGE = """
Usage: julia reproduce.jl COMMAND [options]

  setup      [--figures-only | --numerics-only] [--tnrkit-path CHECKOUT] [--offline]
  validate   [--data-dir DIR]                    Check the measured paper TSVs
  figures    [--data-dir DIR] [--output-dir DIR]  Export PDFs, PNGs, Table I and an executed notebook
             [--spectrum-chi N] [--spectrum-sweeps 160|480]
  calculate  [--tasks STAGE ...] [--output-dir DIR] [--dry-run]
  compare    [--data-dir DIR]                    Compare fresh solves with the stored free energies
  check      [--data-only | --numerics-only]      Run scientific-data and numerical tests

Stages: table, sweep, alpha, spectrum (default), reference, ctm480.
Calculations run sequentially with 8 Julia threads and 1 BLAS thread.
"""

# Parse the few flags each command accepts, before starting expensive Julia workers.
function options(args; flags=(), values=(), stages=false, positional=nothing)
    parsed = Dict{String,Any}()
    i = 1
    while i <= length(args)
        flag = args[i]
        haskey(parsed, flag) && throw(ArgumentError("Repeated option: $flag"))
        i += 1
        if flag in flags
            parsed[flag] = true
        elseif flag in values
            i <= length(args) && !startswith(args[i], "-") || throw(ArgumentError("$flag needs a value"))
            parsed[flag] = args[i]
            i += 1
        elseif stages && flag == "--tasks"
            start = i
            while i <= length(args) && !startswith(args[i], "-")
                args[i] in STAGES || throw(ArgumentError("Unknown stage: $(args[i])"))
                i += 1
            end
            i > start || throw(ArgumentError("--tasks needs at least one stage"))
            parsed[flag] = args[start:i-1]
        elseif !isnothing(positional) && !startswith(flag, "-") && !haskey(parsed, positional)
            parsed[positional] = flag
        else
            throw(ArgumentError("Unknown option: $flag (see --help)"))
        end
    end
    return parsed
end

julia(project) = `$(Base.julia_cmd()) --project=$project`

function setup(args)
    opts = options(args; flags=("--figures-only", "--numerics-only", "--offline"), values=("--tnrkit-path",))
    figures_only, numerics_only = haskey(opts, "--figures-only"), haskey(opts, "--numerics-only")
    figures_only && numerics_only && throw(ArgumentError("Choose one setup environment or omit both flags"))
    if !figures_only
        source_args = String[]
        haskey(opts, "--offline") && push!(source_args, "--offline")
        haskey(opts, "--tnrkit-path") && append!(source_args, ["--tnrkit-path", abspath(opts["--tnrkit-path"])])
        run(`$(julia(ROOT)) $(joinpath(ROOT, "scripts", "setup.jl")) $source_args`)
    end
    if !numerics_only
        install = haskey(opts, "--offline") ? "using Pkg; Pkg.offline(true); Pkg.instantiate()" :
                                             "using Pkg; Pkg.instantiate()"
        run(`$(julia(BENCH)) -e $install`)
    end
end

function calculate(args)
    opts = options(args; flags=("--dry-run",), values=("--output-dir",), stages=true)
    dir = abspath(get(opts, "--output-dir", RESULTS))
    stages = get(opts, "--tasks", DEFAULT_STAGES)
    cmd = `$(julia(ROOT)) --threads=8 $(joinpath(BENCH, "reproduce.jl")) --output-dir $dir --tasks $stages`
    if haskey(opts, "--dry-run")
        println(cmd)
        println("Stages run sequentially with 8 Julia threads and 1 BLAS thread.")
    else
        run(cmd)
    end
end

function figures(args)
    opts = options(args; values=("--data-dir", "--output-dir", "--spectrum-chi", "--spectrum-sweeps", "--only"))
    get(opts, "--only", "all") in ("all", "globaltnr") || throw(ArgumentError("Expected --only all or globaltnr"))
    data = abspath(get(opts, "--data-dir", get(ENV, "THERMALTNR_DATA_DIR", BENCH)))
    output = abspath(get(opts, "--output-dir", get(ENV, "THERMALTNR_OUTPUT_DIR", joinpath(ROOT, "output"))))
    chi = get(opts, "--spectrum-chi", get(ENV, "THERMALTNR_SPECTRUM_CHI", "24"))
    sweeps = get(opts, "--spectrum-sweeps", get(ENV, "THERMALTNR_SPECTRUM_SWEEPS", "160"))
    sweeps in ("160", "480") || throw(ArgumentError("Choose a CTM cap of 160 or 480"))
    cmd = `$(julia(BENCH)) $(joinpath(BENCH, "render_notebook.jl"))`
    withenv("THERMALTNR_DATA_DIR" => data, "THERMALTNR_OUTPUT_DIR" => output,
            "THERMALTNR_SPECTRUM_CHI" => chi, "THERMALTNR_SPECTRUM_SWEEPS" => sweeps) do
        run(cmd)
    end
end

function check(args)
    opts = options(args; flags=("--data-only", "--numerics-only"))
    length(opts) <= 1 || throw(ArgumentError("Choose one test suite or omit both flags"))
    haskey(opts, "--numerics-only") || run(`$(julia(BENCH)) $(joinpath(ROOT, "test", "paper_data.jl"))`)
    haskey(opts, "--data-only") || run(`$(julia(ROOT)) --threads=8 $(joinpath(ROOT, "test", "runtests.jl"))`)
end

function main(args)
    if isempty(args) || any(in(("-h", "--help")), args)
        print(USAGE)
        return
    end
    command, rest = first(args), args[2:end]
    if command == "setup"
        setup(rest)
    elseif command == "calculate"
        calculate(rest)
    elseif command == "figures"
        figures(rest)
    elseif command == "check"
        check(rest)
    elseif command in ("validate", "compare")
        opts = options(rest; values=("--data-dir",))
        dir = abspath(get(opts, "--data-dir", command == "validate" ? BENCH : RESULTS))
        run(`$(julia(BENCH)) $(joinpath(BENCH, "paper_data.jl")) $command $dir`)
    else
        throw(ArgumentError("Unknown command: $command (see --help)"))
    end
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    try
        Reproduce.main(ARGS)
    catch err
        if err isa ArgumentError
            println(stderr, err.msg, "\nSee julia reproduce.jl --help")
            exit(2)
        elseif err isa ProcessFailedException
            # The worker already printed its error, including the failing file or cell.
            exit(1)
        end
        rethrow()
    end
end
