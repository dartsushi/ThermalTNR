"""Merge independent Fig. 5 scan directories with the same numerical provenance.

    julia --project=. benchmarks/fig5/merge.jl --output-dir=results/fig5 \
        results/fig5-mu0 results/fig5-mu015 results/fig5-mu03

Inputs are read-only. Point files are copied byte for byte and installed
atomically. The merged directory supports the ordinary scan.jl resume path.
"""
module Fig5Merge

include(joinpath(@__DIR__, "scan.jl"))
using .Fig5Scan, JLD2, TOML

point_files(dir) = sort(filter(path -> occursin(r"^mu.*_beta.*\.jld2$", basename(path)),
    readdir(dir; join=true)))

function inspect_point(path, provenance, input_hashes)
    jldopen(path, "r") do f
        f["provenance"] == provenance || error("Point provenance differs from run.toml: $path")
        mu, beta = f["mu"], f["beta"]
        isfinite(mu) && isfinite(beta) && beta > 0 || error("Invalid point coordinates: $path")
        basename(path) == "mu$(mu)_beta$(beta).jld2" || error("Point filename/coordinate mismatch: $path")
        hash = f["input_sha256"]
        get!(input_hashes, mu, hash) == hash || error("Different PEPO input hashes for mu=$mu: $path")
        measurements = f["result"].measurements
        length(measurements) == provenance["maxrg"] + 1 || error("Incomplete RG history: $path")
        [m.rg_step for m in measurements] == collect(0:provenance["maxrg"]) ||
            error("Invalid RG history indices: $path")
        return (Float64(mu), Float64(beta))
    end
end

"""Validate every source and destination point before copying any file.

Duplicate coordinates across source directories are rejected, even when
identical. An existing destination point is accepted only when its entire
file is byte-identical to the source, allowing an interrupted merge to resume.
"""
function merge_scans(output_dir::AbstractString, source_dirs::AbstractVector{<:AbstractString})
    isempty(source_dirs) && throw(ArgumentError("Supply at least one source directory"))
    sources = realpath.(source_dirs)
    length(unique(sources)) == length(sources) || error("Duplicate source directories")
    output = abspath(output_dir)
    ispath(output) && realpath(output) in sources && error("Output must differ from each source directory")
    manifests = [joinpath(dir, "run.toml") for dir in sources]
    all(isfile, manifests) || error("Every source needs run.toml")
    provenance = TOML.parsefile(first(manifests))
    all(path -> TOML.parsefile(path) == provenance, manifests) ||
        error("Source run.toml files have different numerical settings or source provenance")
    get(provenance, "driver_sha256", nothing) == Fig5Scan.file_hash(joinpath(@__DIR__, "scan.jl")) ||
        error("Source scan.jl hash differs from the current exporter; use the matching scan source before merging")
    manifest_hashes = Fig5Scan.file_hash.(manifests)
    input_hashes = Dict{Float64,String}()
    points = Dict{Tuple{Float64,Float64},NamedTuple}()
    for source in sources
        for path in point_files(source)
            coordinate = inspect_point(path, provenance, input_hashes)
            haskey(points, coordinate) && error("Duplicate source coordinate $coordinate in $path and $(points[coordinate].path)")
            points[coordinate] = (;path, sha256=Fig5Scan.file_hash(path))
        end
    end
    isempty(points) && error("No completed point files in source directories")
    destination_manifest = joinpath(output, "run.toml")
    if isdir(output)
        if isfile(destination_manifest)
            TOML.parsefile(destination_manifest) == provenance || error("Destination run.toml has different provenance")
        elseif !isempty(point_files(output))
            error("Destination already contains point files but has no run.toml")
        end
        for path in point_files(output)
            coordinate = inspect_point(path, provenance, input_hashes)
            if haskey(points, coordinate)
                Fig5Scan.file_hash(path) == points[coordinate].sha256 ||
                    error("Refusing to overwrite a different destination point: $path")
            end
        end
    elseif ispath(output)
        error("Output exists and is not a directory: $output")
    end

    mkpath(output)
    if !isfile(destination_manifest)
        temporary = destination_manifest * ".partial"
        cp(first(manifests), temporary; force=true)
        Fig5Scan.file_hash(temporary) == first(manifest_hashes) || error("Source run.toml changed during merge")
        mv(temporary, destination_manifest)
    end
    for (coordinate, point) in sort(collect(points); by=first)
        destination = joinpath(output, basename(point.path))
        isfile(destination) && continue
        temporary = destination * ".partial"
        cp(point.path, temporary; force=true)
        Fig5Scan.file_hash(temporary) == point.sha256 || error("Source point changed during merge: $(point.path)")
        mv(temporary, destination)
        println("Merged mu=$(coordinate[1]) beta=$(coordinate[2])")
    end
    Fig5Scan.file_hash.(manifests) == manifest_hashes || error("Source run.toml changed during merge")
    summary = Fig5Scan.write_summary(Fig5Scan.Settings(;output_dir=output), provenance)
    println("Merged $(length(points)) source points into $output")
    return summary
end

function main(args=ARGS)
    if "--help" in args || "-h" in args
        println("julia --project=. benchmarks/fig5/merge.jl --output-dir DIR SOURCE_DIR...")
        println("Merge disjoint scans with identical run.toml; original input files are unchanged.")
        return nothing
    end
    output = nothing
    sources = String[]
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--output-dir" || startswith(arg, "--output-dir=")
            output === nothing || throw(ArgumentError("Duplicate --output-dir"))
            if arg == "--output-dir"
                i += 1
                i <= length(args) || throw(ArgumentError("Missing --output-dir value"))
                output = args[i]
            else
                output = split(arg, '='; limit=2)[2]
            end
        elseif startswith(arg, "--")
            throw(ArgumentError("Unknown option $arg"))
        else
            push!(sources, arg)
        end
        i += 1
    end
    output === nothing && throw(ArgumentError("Supply --output-dir"))
    return merge_scans(output, sources)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    Fig5Merge.main()
end
