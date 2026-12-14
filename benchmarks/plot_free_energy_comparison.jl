# Render the combined free-energy benchmark or its individual panels.
include("paper_figures.jl")
include(joinpath(@__DIR__, "..", "reproduce.jl"))
using CairoMakie

function plot_comparison(args)
    if "--help" in args
        println("plot_free_energy_comparison.jl [combined|table|figure|both] [--data FILE] [--output-dir DIR]")
        return
    end
    opts = Reproduce.options(args; values=("--data", "--output-dir"), positional="mode")
    mode = get(opts, "mode", "combined")
    mode in ("combined", "table", "figure", "both") || throw(ArgumentError("Unknown panel: $mode"))
    data_dir = get(ENV, "THERMALTNR_DATA_DIR", @__DIR__)
    file = get(opts, "--data", joinpath(data_dir, "free_energy_comparison.tsv"))
    out = get(opts, "--output-dir", get(ENV, "THERMALTNR_OUTPUT_DIR", joinpath(Reproduce.ROOT, "output")))
    paper = PaperFigures.PaperData
    points = paper.comparison_points(paper.read_tsv(file); complete=false)
    set_theme!(PaperFigures.paper_theme())
    if mode in ("combined", "both")
        fig, _ = PaperFigures.benchmark_figure(points)
        PaperFigures.save_figure(fig, "free_energy_benchmarks", out)
    end
    if mode in ("table", "both")
        PaperFigures.save_figure(PaperFigures.single_panel(points, "table"), "table1_errors", out)
        PaperFigures.write_table(points, joinpath(out, "table1.tex"))
    end
    if mode in ("figure", "both")
        PaperFigures.save_figure(PaperFigures.single_panel(points, "figure"), "ising_near_tc", out)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    plot_comparison(ARGS)
end
