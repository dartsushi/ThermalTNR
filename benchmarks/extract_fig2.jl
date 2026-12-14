# Recover the marker centers of Fig. 2 from the vector artwork in arXiv:2508.05406v2.
using EzXML, Printf, Statistics
using Poppler_jll: pdftocairo
include(joinpath(@__DIR__, "..", "reproduce.jl"))

const BLUE = "rgb(0%, 0%, 100%)"
const RED = "rgb(100%, 0%, 0%)"
const REFERENCE_LEVELS = [0, 1/8, 1, 9/8, 2, 17/8, 3, 25/8]

function segment(node)
    path = split(node["d"])
    length(path) == 6 && path[1] == "M" && path[4] == "L" || error("Unexpected path in Fig. 2")
    return parse.(Float64, path[[2, 3, 5, 6]])
end

function read_markers(pdf)
    doc = mktempdir() do dir
        svg = joinpath(dir, "page.svg")
        run(`$(pdftocairo()) -f 2 -l 2 -svg $pdf $svg`)
        readxml(svg)
    end
    paths = findall("//svg:path[@stroke]", root(doc), ["svg" => "http://www.w3.org/2000/svg"])
    dashed(p) = haskey(p, "stroke-dasharray")
    red_line = only(filter(p -> p["stroke"] == RED && dashed(p), paths))
    plot = filter(p -> haskey(p, "transform") && p["transform"] == red_line["transform"], paths)

    # Fit the vertical coordinate to all eight Ising reference lines.
    ys = sort([segment(p)[2] for p in plot if p["stroke"] == BLUE && dashed(p)])
    length(ys) == length(REFERENCE_LEVELS) || error("Unexpected number of Ising reference lines")
    levels = REFERENCE_LEVELS .- mean(REFERENCE_LEVELS)
    scale = sum(levels .* (ys .- mean(ys))) / sum(abs2, levels)
    zero = mean(ys) - scale * mean(REFERENCE_LEVELS)
    abs((segment(red_line)[2]-zero)/scale - 0.5) <= 0.0002 || error("The c=1/2 line failed calibration")

    marks = Tuple{Float64,String,Float64}[]
    for p in plot
        color = p["stroke"]
        color in (BLUE, RED) && !dashed(p) || continue
        x, y, tx, ty = segment(p)
        # Keep one arm of each cross, including coincident degenerate levels.
        if tx > x && ty > y && isapprox(tx-x, ty-y; atol=0.03)
            push!(marks, (x, color == RED ? "c" : "delta", (y-zero)/scale))
        end
    end
    centers = sort([x for (x, kind, _) in marks if kind == "c"])
    length(centers) == 40 && allunique(centers) || error("Expected one red cross per RG step")
    steps = Dict(x => i for (i, x) in enumerate(centers))
    return sort([(steps[x], kind, y) for (x, kind, y) in marks])
end

function extract(args)
    usage = "extract_fig2.jl PAPER.pdf [--output FILE.tsv]"
    "--help" in args && return println(usage)
    opts = Reproduce.options(args; values=("--output",), positional="paper")
    haskey(opts, "paper") || throw(ArgumentError(usage))
    rows = read_markers(abspath(opts["paper"]))
    target = get(opts, "--output", joinpath(Reproduce.ROOT, "results", "ising_fig2_published.tsv"))
    mkpath(dirname(abspath(target)))
    open(target, "w") do io
        println(io, "rg_step\tquantity\tvalue")
        for (step, kind, y) in rows
            @printf(io, "%d\t%s\t%.4f\n", step, kind, round(y; digits=4) + 0.0)
        end
    end
    println("Wrote $(length(rows)) markers to $target")
end

if abspath(PROGRAM_FILE) == @__FILE__
    extract(ARGS)
end
