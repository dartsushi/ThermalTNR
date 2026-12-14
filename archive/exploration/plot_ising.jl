# Earlier Ising comparison at the 600-iteration, 160-sweep budget.
using CairoMakie
include(joinpath(@__DIR__, "..", "..", "benchmarks", "paper_data.jl"))

function plot_ising(output)
    rows = PaperData.read_tsv(joinpath(@__DIR__, "ising_z2.tsv"))
    extra = PaperData.read_tsv(joinpath(@__DIR__, "ising_convergence.tsv"))
    rows = vcat(rows, filter(r -> r.alpha == 10 && r.ctm_maxiter == 160 && r.opt_maxiter == 600, extra))
    fig = Figure(size=(590, 260), fontsize=10)
    axes = Axis[]
    for (col, temperature) in enumerate((0.95, 1.0, 1.05))
        ax = Axis(fig[1, col]; title=temperature == 1 ? "T = Tc" : "T = $(temperature) Tc",
                  xscale=log2, xticks=([4, 8, 16], ["4", "8", "16"]), yscale=log10, xgridvisible=false)
        push!(axes, ax)
        for (alpha, label, color, marker) in ((0, "Local (α=0)", "#884b33", :rect),
                (1, "CTM (α=1)", "#006d77", :circle), (10, "CTM (α=10)", "#593f88", :diamond))
            points = sort(filter(r -> r.T_over_Tc == temperature && r.alpha == alpha, rows); by=r -> r.chi)
            x, y = [r.chi for r in points], [r.rel_error for r in points]
            if alpha == 10
                scatter!(ax, x, y; label, color, marker, markersize=6)
            else
                scatterlines!(ax, x, y; label, color, marker, markersize=6, strokecolor=color,
                              markercolor=alpha == 0 ? :white : color, strokewidth=1,
                              linestyle=alpha == 0 ? :dash : :solid)
            end
        end
        xlims!(ax, 3.4, 18.7)
        if col == 1
            ax.ylabel = L"|f-f_{\mathrm{ex}}|/|f_{\mathrm{ex}}|"
        else
            hideydecorations!(ax; grid=false)
        end
    end
    linkyaxes!(axes...)
    Label(fig[2, :], "Loop bond dimension χ")
    Legend(fig[3, :], axes[1]; orientation=:horizontal, framevisible=false)
    mkpath(dirname(abspath(output)))
    save(output, fig; px_per_unit=2.5)
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) <= 1 || error("Use plot_ising.jl [output.png]")
    default = joinpath(PaperData.ROOT, "output", "png", "ising_z2.png")
    plot_ising(isempty(ARGS) ? default : only(ARGS))
end
