"""CairoMakie figures and LaTeX Table I for the public paper benchmarks."""
module PaperFigures

using CairoMakie, Printf
using LaTeXStrings: latexstring
include("paper_data.jl")
using .PaperData: TABLE_METHODS, SWEEP_METHODS, RATIOS

const COLUMN_WIDTH = 243    # PDF points (3 3/8 inches)
const TEXT_WIDTH = 504      # PDF points (7 inches)
const BLUE = "#245D83"
const SWEEP_STYLES = Dict(
    "TRG"       => (color="#535B60", marker=:rect,      linestyle=:dash),
    "BTRG"      => (color="#A95114", marker=:dtriangle, linestyle=:dashdot),
    "HOTRG"     => (color="#13786D", marker=:utriangle, linestyle=:solid),
    "CTM"       => (color=BLUE,      marker=:diamond,   linestyle=:dash),
    "Loop-TNR"  => (color="#775288", marker=:circle,    linestyle=:dashdot),
    "GlobalTNR" => (color="#A52E48", marker=:cross,     linestyle=:solid),
)
const TABLE_STYLES = Dict(
    "Ising"      => (color=BLUE,      marker=:circle,  linestyle=:solid),
    "Square ice" => (color="#A24E2C", marker=:diamond, linestyle=:dash),
)
const EXACT_DIMENSIONS = [0, 1/8, 1, 9/8, 2, 17/8, 3, 25/8]

function paper_theme(; fontsize=11)
    settings = Theme(; fontsize, backgroundcolor=:white,
        Axis=(xgridvisible=false, ygridvisible=false, spinewidth=0.65,
              xtickalign=1, ytickalign=1, xticksize=3, yticksize=3,
              xtickwidth=0.65, ytickwidth=0.65, xticklabelpad=2, yticklabelpad=3,
              xlabelpadding=1, ylabelpadding=2, titlealign=:left, titlegap=1),
        Legend=(framevisible=false, labelsize=8.5, patchsize=(15, 7), patchlabelgap=3,
                padding=(0, 0, 0, 0), rowgap=1, colgap=7))
    return merge(settings, theme_latexfonts())
end

function error_axis(position; decades=-10:-3, kwargs...)
    ticks = (10.0 .^ decades, [latexstring("10^{", n, "}") for n in decades])
    return Axis(position; yscale=log10, yticks=ticks, ylabel=L"|f-f_{\mathrm{ex}}|",
                ygridvisible=true, ygridcolor=(:gray, 0.22), ygridwidth=0.4,
                yminorticksvisible=true, yminorticks=IntervalsBetween(5),
                yminortickalign=1, yminorticksize=1.5, yticksmirrored=true, kwargs...)
end

function series!(ax, x, y, style; label, filled=false)
    all(>(0), y) || throw(ArgumentError("Cannot plot a nonpositive error for $label"))
    scatterlines!(ax, x, y; style..., label, linewidth=1.05, markersize=4.4,
                  markercolor=filled ? style.color : :white, strokecolor=style.color, strokewidth=0.85)
end

function draw_sweep!(ax, points, styles)
    tc = points[("Ising", "TRG", 1.0)].T
    vlines!(ax, [tc]; color="#85898C", linestyle=:dash, linewidth=0.7)
    for method in SWEEP_METHODS
        rows = [points[("Ising", method, ratio)] for ratio in RATIOS]
        label = method == "GlobalTNR" ? "GlobalTNR (α=10)" : method
        series!(ax, [r.T for r in rows], [r.abs_error for r in rows], styles[method];
                label, filled=(method == "GlobalTNR"))
    end
    xlims!(ax, tc * (first(RATIOS) - 0.0005), tc * (last(RATIOS) + 0.0005))
    ax.xticks = 2.26:0.01:2.28
    ax.xtickformat = values -> [@sprintf("%.2f", x) for x in values]
    ax.xlabel = L"T\ (J/k_{\mathrm{B}})"
end

function scientific(x; digits=2)
    mantissa, exponent = split(@sprintf("%.*e", digits-1, x), 'e')
    return mantissa * raw"\times 10^{" * string(parse(Int, exponent)) * "}"
end

function draw_table!(ax, points, styles; label_values=true)
    for (model, ratio, label) in (("Ising", 1.0, L"\mathrm{Ising\ at\ }T_c"),
                                  ("Square ice", missing, "Six-vertex ice"))
        errors = [points[(model, method, ratio)].abs_error for method in TABLE_METHODS]
        style = styles[model]
        series!(ax, eachindex(errors), errors, style; label)
        if label_values
            for (i, y) in pairs(errors)
                above = model == "Square ice" && i < length(errors)
                align = above || i == 1 ? :center : :right
                offset = above ? (1, 3) : (3, i == 1 ? -13 : -3)
                text!(ax, i, y; text=latexstring(scientific(y)), color=style.color, fontsize=8,
                      offset, align=(align, above ? :bottom : :top))
            end
        end
    end
    ax.xticks = (1:5, ["TRG", "GTRG", "CTMRG", "Loop-TNR", "GlobalTNR\nα=10"])
    ax.xticklabelsize = 8.3
    ax.xticksvisible = false
    ax.xlabel = "Algorithm"
    xlims!(ax, 0.51, 5.55)
end

"""Draw the seven-temperature scan and the two-model table on a shared error scale."""
function benchmark_figure(points; sweep_styles=SWEEP_STYLES, table_styles=TABLE_STYLES,
                          label_values=true, size=(TEXT_WIDTH, 234), ylimits=(1e-10, 8e-4))
    fig = Figure(; size, figure_padding=(5, 6, 5, 2))
    left = error_axis(fig[1, 1]; title="(a)", titlesize=14)
    right = error_axis(fig[1, 2]; title="(b)", titlesize=14)
    linkyaxes!(left, right)
    draw_sweep!(left, points, sweep_styles)
    draw_table!(right, points, table_styles; label_values)
    hideydecorations!(right; ticks=false, minorticks=false, grid=false)
    ylims!(left, ylimits...)
    Legend(fig[2, 1], left; orientation=:horizontal, nbanks=2, tellwidth=false)
    Legend(fig[2, 2], right; orientation=:horizontal, tellwidth=false, labelsize=10)
    colgap!(fig.layout, 12)
    rowgap!(fig.layout, 2)
    return fig, (left, right)
end

function single_panel(points, mode)
    fig = Figure(size=(COLUMN_WIDTH, 194), figure_padding=5)
    ax = error_axis(fig[1, 1])
    if mode == "table"
        draw_table!(ax, points, TABLE_STYLES)
    else
        draw_sweep!(ax, points, SWEEP_STYLES)
    end
    ylims!(ax, 4.8e-11, 2.1e-3)
    Legend(fig[2, 1], ax; orientation=:horizontal, nbanks=mode == "table" ? 1 : 2)
    rowgap!(fig.layout, 3)
    return fig
end

function alpha_figure(rows; color=BLUE, marker=:circle, line_color="#63737D", label_minimum=false,
                      size=(COLUMN_WIDTH, 174), ylimits=(6.6e-11, 4.2e-8))
    # Match the manuscript's base-2 symlog with a linear interval [0,1].
    ticks = [0, 0.5, 1, 2, 4, 6, 10, 16, 32]
    fig = Figure(; size, figure_padding=(4, 5, 4, 5))
    ax = error_axis(fig[1, 1]; decades=-10:-8, xlabel=L"\alpha",
        xscale=Makie.Symlog10(1; linscale=1.4log10(2)),
        xticks=(ticks, [@sprintf("%g", x) for x in ticks]), xminorticks=[0.25, 8, 12, 24],
        xminorticksvisible=true, xminortickalign=1, xminorticksize=1.5)
    x, y = [r.alpha for r in rows], [r.abs_error for r in rows]
    all(>(0), y) || throw(ArgumentError("Cannot plot nonpositive alpha-scan errors"))
    lines!(ax, x, y; color=line_color, linewidth=1)
    scatter!(ax, x, y; marker, color=:white, strokecolor=color, strokewidth=0.95, markersize=4.6)
    if label_minimum
        i = argmin(y)
        text!(ax, x[i], y[i]; text=latexstring(scientific(y[i]; digits=3)),
              offset=(-5, 5), align=(:right, :bottom), fontsize=8, color)
    end
    limits!(ax, -0.07, 36, ylimits...)
    return fig, ax
end

function spectrum_figure(rows; max_delta=4, show_exact=true, dimension_color=:black,
                         central_color=:red, marker=:xcross, size=(COLUMN_WIDTH, 174))
    isfinite(max_delta) && max_delta > 0 || throw(ArgumentError("max_delta must be positive"))
    fig = Figure(; size, figure_padding=5)
    ax = Axis(fig[1, 1]; xlabel="RG step", ylabel=L"\Delta,\ c", xticks=0:5:40,
              yticks=0:floor(Int, max_delta), xticksmirrored=true, yticksmirrored=true)
    if show_exact
        hlines!(ax, filter(<=(max_delta), EXACT_DIMENSIONS); color="#87949B", linestyle=:dash, linewidth=0.57)
        hlines!(ax, [0.5]; color="#B6787F", linestyle=:dash, linewidth=0.65)
    end
    modes = filter(r -> 0 <= r.delta <= max_delta, rows)
    scatter!(ax, [r.rg_step for r in modes], [r.delta for r in modes];
             marker, markersize=3.3, color=dimension_color)
    vacua = sort(filter(r -> r.z2_charge == 0 && r.level_in_sector == 1, rows); by=r -> r.rg_step)
    scatter!(ax, [r.rg_step for r in vacua], [r.central_charge for r in vacua];
             marker, markersize=3.6, color=central_color)
    limits!(ax, 0, 41, -0.09, max(max_delta, maximum(r.central_charge for r in vacua)) + 0.1)
    return fig, ax
end

function save_figure(fig, name, output_dir)
    pdf = joinpath(mkpath(joinpath(output_dir, "pdf")), name * ".pdf")
    png = joinpath(mkpath(joinpath(output_dir, "png")), name * ".png")
    save(pdf, fig; pt_per_unit=1)
    save(png, fig; px_per_unit=300/72)
    return (; pdf, png)
end

"""Write Table I to the requested path, using two significant figures as in the manuscript."""
function write_table(points, path)
    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        println(io, raw"""\begin{table}[tb]
\centering
\caption{Absolute bulk free-energy errors per original site at $\chi=\chi_{\mathrm{env}}=16$ where applicable. The zero-field Ising model is at $T_c$ with $J=k_B=1$. The six-vertex model is at the square-ice point $a=b=c=1$, $\beta=1$. GTRG uses CTM-HOTRG. All entries are from the present calculations.}
\label{tab:globaltnr-free-energy}
\begin{tabular}{@{}lrr@{}}
\hline
Method & Ising & Six-vertex \\
 & \texttt{Z2Irrep} & \texttt{CU1Irrep} \\
\hline""")
        for method in TABLE_METHODS
            name = method == "CTM" ? "CTMRG" : method == "GlobalTNR" ? raw"GlobalTNR ($\alpha=10$)" : method
            ising = scientific(points[("Ising", method, 1.0)].abs_error)
            ice = scientific(points[("Square ice", method, missing)].abs_error)
            println(io, name, " & ", '$', ising, '$', " & ", '$', ice, '$', " \\\\")
        end
        println(io, raw"""\hline
\end{tabular}
\end{table}""")
    end
    return path
end

end # module
