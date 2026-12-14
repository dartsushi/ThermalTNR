# Render the critical Ising weight scan and/or a selected transfer spectrum.
include("paper_figures.jl")
include(joinpath(@__DIR__, "..", "reproduce.jl"))
using CairoMakie

function plot_critical(args)
    if "--help" in args
        println("plot_critical_ising.jl [alpha|spectrum|both] [--chi N] [--ctm-sweeps N] [--data-dir DIR] [--output-dir DIR]")
        return
    end
    opts = Reproduce.options(args; values=("--chi", "--ctm-sweeps", "--data-dir", "--output-dir"), positional="mode")
    mode = get(opts, "mode", "both")
    mode in ("alpha", "spectrum", "both") || throw(ArgumentError("Unknown panel: $mode"))
    dir = get(opts, "--data-dir", get(ENV, "THERMALTNR_DATA_DIR", @__DIR__))
    out = get(opts, "--output-dir", get(ENV, "THERMALTNR_OUTPUT_DIR", joinpath(Reproduce.ROOT, "output")))
    paper = PaperFigures.PaperData
    set_theme!(PaperFigures.paper_theme())
    if mode in ("alpha", "both")
        rows = paper.alpha_scan(paper.read_tsv(joinpath(dir, "ising_alpha.tsv")))
        fig, _ = PaperFigures.alpha_figure(rows; label_minimum=true)
        PaperFigures.save_figure(fig, "ising_alpha", out)
    end
    if mode in ("spectrum", "both")
        chi = parse(Int, get(opts, "--chi", "24"))
        sweeps = parse(Int, get(opts, "--ctm-sweeps", "160"))
        fig, _ = PaperFigures.spectrum_figure(paper.load_spectrum(dir; chi, sweeps))
        PaperFigures.save_figure(fig, "ising_fig2", out)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    plot_critical(ARGS)
end
