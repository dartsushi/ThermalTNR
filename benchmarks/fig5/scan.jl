"""Native LoopTNR scan of the already evolved Hubbard PEPOs used for Fig. 5.

Run with the repository's numerical environment, for example

    julia --project=. --threads=8 benchmarks/fig5/scan.jl --measure-rgs=13

The numerical update is the supplied `cft_scan.jl` algorithm: physical trace,
WNES virtual ordering, native LoopTNR with nuclear-norm regularization and
12 sweeps. It is not the repository's GlobalTNR or corrected Hubbard scan.
"""
module Fig5Scan

using TensorKit, TNRKit, JLD2, LinearAlgebra, Logging, Printf, SHA, TOML

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const SHAPE = [sqrt(2), 2sqrt(2), 0.0]
const SUMMARY_COLUMNS = ("mu", "beta", "rg_step", "measured", "c", "valid",
    "x_plus1", "x_minus1", "x_plus2", "x_minus2", "x1", "x2")

Base.@kwdef struct Settings
    input_dir::String = joinpath(ROOT, "PEPO_hubbard")
    output_dir::String = joinpath(ROOT, "results", "fig5")
    mus::Vector{Float64} = [0.0, 0.15, 0.3]
    betas::Vector{Float64} = collect(4.0:0.1:8.0)
    D::Int = 12
    chi::Int = 32
    maxrg::Int = 13
    sweeps::Int = 12
    blas::Int = 2
    measure_rgs::Union{Nothing,Vector{Int}} = nothing
end

"""Parse a comma-separated list or a start:step:stop range without eval."""
function parse_grid(s::AbstractString)
    values = if occursin(':', s)
        parts = parse.(Float64, split(s, ':'))
        length(parts) == 3 || throw(ArgumentError("Use start:step:stop for a range"))
        start, step, stop = parts
        all(isfinite, parts) && step > 0 && start <= stop ||
            throw(ArgumentError("Range must be finite and increasing"))
        collect(start:step:stop)
    else
        parse.(Float64, split(s, ','))
    end
    !isempty(values) && all(isfinite, values) || throw(ArgumentError("Empty or nonfinite grid"))
    length(unique(values)) == length(values) || throw(ArgumentError("Duplicate grid values"))
    return sort(values)
end

function validate(s::Settings)
    s.D > 0 && s.chi > 0 && s.maxrg >= 0 && s.sweeps > 0 && s.blas > 0 ||
        throw(ArgumentError("Dimensions, sweeps and BLAS threads must be positive; maxrg must be nonnegative"))
    !isempty(s.mus) && !isempty(s.betas) || throw(ArgumentError("Empty scan"))
    all(isfinite, s.mus) && all(x -> isfinite(x) && x > 0, s.betas) ||
        throw(ArgumentError("Chemical potentials must be finite and beta positive"))
    length(unique(s.mus)) == length(s.mus) && length(unique(s.betas)) == length(s.betas) ||
        throw(ArgumentError("Duplicate scan coordinates"))
    if s.measure_rgs !== nothing
        !isempty(s.measure_rgs) && all(n -> 0 <= n <= s.maxrg, s.measure_rgs) ||
            throw(ArgumentError("Measured RG steps must lie in 0:maxrg"))
    end
    return s
end

function parse_cli(args)
    options = Dict{Symbol,Any}()
    names = Dict("input-dir"=>:input_dir, "output-dir"=>:output_dir,
        "mu"=>:mus, "betas"=>:betas, "D"=>:D, "chi"=>:chi,
        "maxrg"=>:maxrg, "sweeps"=>:sweeps, "blas"=>:blas,
        "measure-rgs"=>:measure_rgs)
    i = 1
    while i <= length(args)
        startswith(args[i], "--") || throw(ArgumentError("Expected an option, got $(args[i])"))
        parts = split(args[i][3:end], '='; limit=2)
        name = first(parts)
        haskey(names, name) || throw(ArgumentError("Unknown option --$name"))
        value = if length(parts) == 2
            parts[2]
        else
            i += 1
            i <= length(args) || throw(ArgumentError("Missing value for --$name"))
            args[i]
        end
        key = names[name]
        haskey(options, key) && throw(ArgumentError("Duplicate option --$name"))
        options[key] = if key in (:input_dir, :output_dir)
            abspath(value)
        elseif key in (:mus, :betas)
            parse_grid(value)
        elseif key == :measure_rgs
            value == "all" ? nothing : Int.(parse_grid(value))
        else
            parse(Int, value)
        end
        i += 1
    end
    return validate(Settings(; options...))
end

file_hash(path) = open(sha256, path) |> bytes2hex

function tree_hash(folder)
    io = IOBuffer()
    for (dir, subdirs, files) in walkdir(folder)
        filter!(!=(".git"), subdirs)
        sort!(subdirs)
        for name in sort(files)
            path = joinpath(dir, name)
            print(io, relpath(path, folder), '\0')
            write(io, read(path))
            write(io, UInt8(0))
        end
    end
    return bytes2hex(sha256(take!(io)))
end

function provenance(s::Settings)
    return Dict{String,Any}(
        "schema"=>1, "algorithm"=>"native_looptnr_nuclear_norm",
        "D"=>s.D, "chi"=>s.chi, "maxrg"=>s.maxrg, "sweeps"=>s.sweeps,
        "virtual_order"=>"WNES", "fast_tau_alg"=>true, "shape"=>SHAPE,
        "measure_rgs"=>something(s.measure_rgs, collect(0:s.maxrg)),
        "julia"=>string(VERSION), "julia_threads"=>Threads.nthreads(),
        "blas_threads"=>s.blas, "blas_config"=>string(BLAS.get_config()),
        "TNRKit_version"=>string(pkgversion(TNRKit)),
        "TensorKit_version"=>string(pkgversion(TensorKit)),
        "JLD2_version"=>string(pkgversion(JLD2)),
        "project_sha256"=>file_hash(joinpath(ROOT, "Project.toml")),
        "manifest_sha256"=>file_hash(joinpath(ROOT, "Manifest.toml")),
        "driver_sha256"=>file_hash(@__FILE__),
        "tnrkit_source_sha256"=>tree_hash(dirname(dirname(pathof(TNRKit)))))
end

scenario(mu) = "BKT_U_4.0_h_0.5_plus_$(mu)"
input_path(s, mu) = joinpath(s.input_dir, "$(scenario(mu))_D_$(s.D).jld2")
point_path(s, mu, beta) = joinpath(s.output_dir, "mu$(mu)_beta$(beta).jld2")

"""Resolve a beta to its existing key, rejecting missing or ambiguous samples."""
function beta_key(keys, beta)
    matches = filter(keys) do key
        startswith(key, "β_") || return false
        value = tryparse(Float64, chop(key; head=2, tail=0))
        value !== nothing && isapprox(value, beta; atol=1e-9, rtol=0)
    end
    length(matches) == 1 || throw(ArgumentError("Expected one saved PEPO at beta=$beta, found $(length(matches))"))
    return only(matches)
end

function sector_string(k)
    # TensorKit's default show includes type constructors. An explicit typeinfo
    # context makes the saved charge tuple independent of display verbosity.
    if k isa Tuple && first(k) isa Symbol
        charge = sprint(show, k[2]; context=:typeinfo=>typeof(k[2]))
        return "$(k[1]) $charge"
    end
    return sprint(show, k; context=:typeinfo=>typeof(k))
end

"""Lowest NS exciton dimension in the fermionic (parity,N,Sz)=(0,0,q) sector.

The Ramond sector is deliberately excluded. No sector or only nonfinite
entries yields NaN. Sector means in the table require both signs.
"""
function exciton_minimum(dims, q)
    wanted = "NS(0,0,$q)"
    values = Float64[]
    for (key, ds) in dims
        replace(key, r"\s"=>"") == wanted || continue
        append!(values, filter(isfinite, ds))
    end
    return isempty(values) ? NaN : minimum(values)
end

function pack_spectrum(cft)
    dims = Dict{String,Vector{Float64}}()
    spins = Dict{String,Vector{Float64}}()
    cft === nothing && return dims, spins
    for key in keys(cft.scaling_dimensions)
        vals = cft.scaling_dimensions[key]
        order = sortperm(real.(vals))
        dims[sector_string(key)] = Float64.(real.(vals[order]))
        spins[sector_string(key)] = Float64.(imag.(vals[order]))
    end
    return dims, spins
end

"""Run the supplied numerical algorithm while retaining failed CFT measurements.

Every step is normalized with finalize!, including unmeasured steps. The
CFT routine only reads the normalized tensors. Solver nonconvergence and
exceptions mark a measurement invalid, but do not modify the RG update.
"""
function analyse(O, s::Settings)
    T = TNRKit.pepo_to_2d(real(O); virtual_order=:WNES, is_fermion=nothing)
    norm(imag(T)) < 1e-14 && (T = real(T))
    state = TNRKit.LoopTNR(T)
    lp = LoopParameters(; sweeping=maxiter(s.sweeps), nuclear_norm=true)
    measurements = NamedTuple[]
    selected = Set(something(s.measure_rgs, collect(0:s.maxrg)))
    function measure!(xy)
        n = TNRKit.finalize!(xy)
        rg = length(measurements)
        measured = rg in selected
        warnings = IOBuffer()
        cft = nothing
        failure = ""
        converged = Ref(true)
        if measured
            logger = TNRKit.LoggingExtras.ActiveFilteredLogger(SimpleLogger(warnings, Logging.Warn)) do log
                message = string(log.message)
                if occursin("Solver did not converge", message) ||
                        occursin("CFTTransferMatrix eigensolver did not converge", message)
                    converged[] = false
                end
                return true
            end
            try
                cft = with_logger(logger) do
                    TNRKit.CFTData(xy; shape=SHAPE, fast_tau_alg=true)
                end
            catch err
                err isa InterruptException && rethrow()
                failure = sprint(showerror, err)
            end
        end
        valid = measured && cft !== nothing && converged[] &&
            isfinite(cft.central_charge) && isfinite(cft.modular_parameter) &&
            all(isfinite, cft.scaling_dimensions)
        dims, spins = pack_spectrum(cft)
        push!(measurements, (; rg_step=rg, measured, valid,
            c=cft === nothing ? NaN : Float64(real(cft.central_charge)),
            c_imag=cft === nothing ? NaN : Float64(imag(cft.central_charge)),
            tau=cft === nothing ? complex(NaN, NaN) : ComplexF64(cft.modular_parameter),
            dims, spins, warnings=String(take!(warnings)), failure))
        return n
    end
    first_norm = measure!(state)
    norms = [first_norm]
    if s.maxrg > 0
        append!(norms, TNRKit.run!(state, truncrank(s.chi), maxiter(s.maxrg), lp,
            TNRKit.Finalizer(measure!, typeof(first_norm)); finalize_beginning=false, verbosity=0))
    end
    length(measurements) == s.maxrg + 1 || error("Incomplete RG history")
    return (; measurements, norms, lognorm=sum(log, norms))
end

function summary_row(mu, beta, m)
    xp1, xm1, xp2, xm2 = m.valid ?
        (exciton_minimum(m.dims, q) for q in (1, -1, 2, -2)) : (NaN, NaN, NaN, NaN)
    return (mu, beta, m.rg_step, m.measured, m.c, m.valid,
        xp1, xm1, xp2, xm2, (xp1+xm1)/2, (xp2+xm2)/2)
end

function write_summary(s::Settings, expected_provenance)
    rows = Tuple[]
    input_hashes = Dict{Float64,String}()
    for path in sort(readdir(s.output_dir; join=true))
        occursin(r"^mu.*_beta.*\.jld2$", basename(path)) || continue
        jldopen(path, "r") do f
            f["provenance"] == expected_provenance || error("Incompatible point in output directory: $path")
            mu, hash = f["mu"], f["input_sha256"]
            get!(input_hashes, mu, hash) == hash || error("Mixed input hashes for mu=$mu in $path")
            append!(rows, [summary_row(f["mu"], f["beta"], m) for m in f["result"].measurements])
        end
    end
    sort!(rows; by=r->(r[1], r[2], r[3]))
    path = joinpath(s.output_dir, "summary.tsv")
    temp = path * ".partial"
    open(temp, "w") do io
        println(io, join(SUMMARY_COLUMNS, '\t'))
        foreach(r->println(io, join(r, '\t')), rows)
    end
    mv(temp, path; force=true)
    return path
end

function run_scan(s::Settings)
    validate(s)
    BLAS.set_num_threads(s.blas)
    p = provenance(s)
    # Validate all requested inputs before starting any expensive work.
    inputs = Dict{Float64,Any}()
    for mu in s.mus
        path = input_path(s, mu)
        isfile(path) || error("Missing PEPO file: $path")
        selected_keys, parameters = jldopen(path, "r") do f
            keys_ = collect(keys(f))
            ([beta_key(keys_, beta) for beta in s.betas], f["parameters"])
        end
        for (name, value) in ((:t, 1.0), (:V, 4.0), (:μ₋, 0.5), (:μ₊, mu), (:Dcut, s.D),
                (:p, 3), (:Δβ, 0.01), (:Vₑ, 0.0), (:Vₕ, 0.0), (:V₄, 0.0))
            haskey(parameters, name) && isapprox(parameters[name], value; atol=1e-12, rtol=0) ||
                error("Input $path has unexpected $name; expected $value")
        end
        inputs[mu] = (; path, selected_keys, parameters, sha256=file_hash(path))
    end
    mkpath(s.output_dir)
    run_path = joinpath(s.output_dir, "run.toml")
    if isfile(run_path)
        TOML.parsefile(run_path) == p || error("Output settings/source differ from run.toml; choose a fresh --output-dir")
    else
        open(io->TOML.print(io, p; sorted=true), run_path, "w")
    end
    # Reject incompatible existing points before beginning work or overwriting anything.
    input_hashes = Dict(mu=>input.sha256 for (mu, input) in inputs)
    for path in readdir(s.output_dir; join=true)
        occursin(r"^mu.*_beta.*\.jld2$", basename(path)) || continue
        jldopen(path, "r") do f
            mu, beta = f["mu"], f["beta"]
            input_hash = get!(input_hashes, mu) do
                file_hash(input_path(s, mu))
            end
            f["provenance"] == p && f["input_sha256"] == input_hash ||
                error("Existing result has different input/source/settings: $path")
            path == point_path(s, mu, beta) || error("Result coordinate mismatch: $path")
            length(f["result"].measurements) == s.maxrg+1 || error("Incomplete result: $path")
        end
    end
    for mu in s.mus
        input = inputs[mu]
        jldopen(input.path, "r") do f
            for (beta, key) in zip(s.betas, input.selected_keys)
                path = point_path(s, mu, beta)
                if isfile(path)
                    println("Resume: mu=$mu beta=$beta already complete")
                    continue
                end
                println("Computing mu=$mu beta=$beta, chi=$(s.chi), RG=$(s.maxrg)")
                flush(stdout)
                elapsed = @elapsed result = analyse(f[key], s)
                temp = path * ".partial"
                jldopen(temp, "w") do out
                    out["provenance"] = p
                    out["input_sha256"] = input.sha256
                    out["input_file"] = basename(input.path)
                    out["parameters"] = input.parameters
                    out["mu"] = mu
                    out["beta"] = beta
                    out["input_key"] = key
                    out["elapsed_seconds"] = elapsed
                    out["result"] = result
                end
                mv(temp, path)
                write_summary(s, p)
                last = result.measurements[end]
                @printf("Saved mu=%.3g beta=%.6g (%.1fs), RG %d c=%.10g valid=%s\n",
                    mu, beta, elapsed, last.rg_step, last.c, string(last.valid))
                flush(stdout)
            end
        end
    end
    return write_summary(s, p)
end

function main(args=ARGS)
    if "--help" in args || "-h" in args
        println("julia --project=. --threads=8 benchmarks/fig5/scan.jl [options]")
        println("  --input-dir DIR    Saved evolved PEPO directory (default PEPO_hubbard)")
        println("  --output-dir DIR   Results directory (default results/fig5)")
        println("  --mu LIST          Chemical potentials (default 0,0.15,0.3)")
        println("  --betas GRID       List or start:step:stop (default 4:0.1:8)")
        println("  --D N --chi N --maxrg N --sweeps N --blas N   Defaults 12,32,13,12,2")
        println("  --measure-rgs GRID RG measurements, or all (default all; use 13 for Fig. 5 only)")
        println("Each beta is saved atomically. Resume requires unchanged inputs, source and numerical settings.")
        return nothing
    end
    return run_scan(parse_cli(args))
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    Fig5Scan.main()
end
