# Install the exact TNRKit source used for the paper, then instantiate dependencies.
using Pkg, SHA, TOML

const ROOT = normpath(joinpath(@__DIR__, ".."))
const TNRKIT_REV = "d72b76dd51dc6d8aaae86d1519528342c51d0861"
const TNRKIT_TREE = "0c43af163cf8417fedb59789833bab16d1c099d2"
const TNRKIT_URL = "https://github.com/dartsushi/ThermalTNRKit.jl.git"
const DESTINATION = joinpath(ROOT, ".dependencies", "TNRKit")

function source_digest(folder)
    io = IOBuffer()
    files = sort([joinpath(dir, file) for (dir, _, files) in walkdir(folder) for file in files
                  if file != "PAPER_SOURCE.toml"])
    for file in files
        print(io, replace(relpath(file, folder), '\\' => '/'), '\0')
        write(io, read(file))
        write(io, UInt8(0))
    end
    return bytes2hex(sha256(take!(io)))
end

function extract_source(checkout)
    revision_tree = TNRKIT_REV * "^{tree}"
    tree = readchomp(`git -C $checkout rev-parse $revision_tree`)
    tree == TNRKIT_TREE || error("TNRKit tree does not match the paper revision")
    staging = mktempdir(dirname(DESTINATION); prefix="TNRKit-")
    try
        run(pipeline(`git -C $checkout archive $TNRKIT_REV`, `tar -x -C $staging`))
        open(joinpath(staging, "PAPER_SOURCE.toml"), "w") do io
            TOML.print(io, Dict("commit" => TNRKIT_REV, "tree" => tree,
                "repository" => TNRKIT_URL, "sha256" => source_digest(staging)))
        end
        mv(staging, DESTINATION)
    finally
        isdir(staging) && rm(staging; recursive=true)
    end
end

function main(args)
    if args == ["--help"]
        println("julia --project=. scripts/setup.jl [--tnrkit-path CHECKOUT] [--offline]")
        println("Uses only tracked files from the pinned commit; never changes the source checkout.")
        return
    end
    source = nothing
    offline = false
    i = 1
    while i <= length(args)
        if args[i] == "--tnrkit-path" && i < length(args)
            source = abspath(args[i+1])
            i += 2
        elseif args[i] == "--offline"
            offline = true
            i += 1
        else
            error("Unknown setup argument: $(args[i]); see --help")
        end
    end
    mkpath(dirname(DESTINATION))
    if !isdir(DESTINATION)
        if !isnothing(source)
            extract_source(source)
        elseif offline
            error("Offline setup needs --tnrkit-path CHECKOUT on the first run")
        else
            mktempdir() do temp
                checkout = joinpath(temp, "TNRKit")
                run(`git clone --no-checkout $TNRKIT_URL $checkout`)
                extract_source(checkout)
            end
        end
    end
    provenance = TOML.parsefile(joinpath(DESTINATION, "PAPER_SOURCE.toml"))
    provenance["commit"] == TNRKIT_REV && provenance["tree"] == TNRKIT_TREE ||
        error("Installed TNRKit has a different revision")
    provenance["sha256"] == source_digest(DESTINATION) ||
        error("Installed TNRKit source was modified; restore the pinned source before reproducing")
    offline && Pkg.offline(true)
    Pkg.activate(ROOT)
    Pkg.resolve()
    Pkg.instantiate(; allow_autoprecomp=false)
    println("Ready: Julia ", VERSION, "; TNRKit ", TNRKIT_REV)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
