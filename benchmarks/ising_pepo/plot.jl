# Run with the repository's benchmarks project, which includes CairoMakie.
using CairoMakie, LaTeXStrings
include("comparison.jl")

function plot_difference(rows=comparison())
    fig = Figure(size=(268,185), fontsize=10, figure_padding=(5,8,4,5))
    ax = Axis(fig[1,1]; xlabel=L"\beta J", ylabel=L"|f_{\mathrm{cluster}}-f_{\mathrm{Trotter}}|/J",
        yscale=log10, xticks=0:7, yticks=([1e-5,1e-4,1e-3,1e-2],
            [L"10^{-5}",L"10^{-4}",L"10^{-3}",L"10^{-2}"]),
        xlabelsize=12, ylabelsize=12, xticklabelsize=9, yticklabelsize=9,
        xgridvisible=false, ygridcolor=(:gray,0.17), ygridwidth=0.5,
        xtickalign=1, ytickalign=1, spinewidth=0.7)
    x = getproperty.(rows,:beta)
    lines!(ax,x,getproperty.(rows,:difference_0_1); color="#A44724", linewidth=1.8,
        label=L"\Delta\beta J=0.1")
    lines!(ax,x,getproperty.(rows,:difference_0_01); color="#185B83", linewidth=1.8,
        linestyle=:dash, label=L"\Delta\beta J=0.01")
    xlims!(ax,0,7.05)
    ylims!(ax,2e-6,9e-2)
    axislegend(ax;position=:rb,framevisible=false,labelsize=9,
        patchsize=(18,6),padding=3,rowgap=0)
    out = normpath(joinpath(@__DIR__,"..","..","output","pdf"))
    mkpath(out)
    save(joinpath(out,"ising_g1_pepo_difference.pdf"),fig;pt_per_unit=1)
end

function plot_free_energy(rows=comparison())
    beta = getproperty.(rows, :beta)
    coarse, fine = "#A44724", "#185B83"
    fig = Figure(size=(264,205), fontsize=9, figure_padding=(5,6,4,5))
    ax = Axis(fig[2,1]; xlabel=L"\beta J", ylabel="Free energy per spin (f/J)",
        xscale=log10, xticks=([0.1,0.2,0.5,1,2,4,7], ["0.1","0.2","0.5","1","2","4","7"]),
        yticks=-7:-2, xlabelsize=11, ylabelsize=10, xticklabelsize=9, yticklabelsize=9,
        xgridvisible=false, ygridvisible=false, xtickalign=1, ytickalign=1, spinewidth=0.7)
    xlims!(ax,0.091,7.65)
    ylims!(ax,-7.3,-1.72)
    text!(ax,0.034,0.954; space=:relative, align=(:left,:top), text=L"g=1", fontsize=10)

    inset = Axis(fig[2,1]; width=Relative(0.51), height=Relative(0.37),
        halign=0.94, valign=0.26, tellwidth=false, tellheight=false,
        xlabel=L"\beta J", ylabel=L"|f_{\mathrm{cluster}}-f_{\mathrm{Trotter}}|/J",
        xscale=log10, yscale=log10, xticks=([0.1,1,7], ["0.1","1","7"]),
        yticks=([1e-5,1e-4,1e-3,1e-2], [L"10^{-5}",L"10^{-4}",L"10^{-3}",L"10^{-2}"]),
        xticklabelsize=7.5, yticklabelsize=7.5, xlabelsize=8, ylabelsize=8,
        xtickalign=1, ytickalign=1, xticksize=3, yticksize=3, xticklabelpad=2,
        yticklabelpad=2, xlabelpadding=1, ylabelpadding=1, spinewidth=0.55,
        xgridvisible=false, ygridvisible=false)
    xlims!(inset,0.091,7.65)
    ylims!(inset,5e-6,6e-2)

    # Each line uses every matched temperature. Stagger symbols on the log axis
    # so both Trotter curves can be followed where all four energies coincide.
    log_beta = log.(beta)
    positions = range(first(log_beta), last(log_beta); length=20)
    marks = unique([argmin(abs.(log_beta .- pos)) for pos in positions])
    for (color, cluster_key, trotter_key, difference_key, markers) in (
        (coarse, :f_cluster_0_1, :f_trotter_0_1, :difference_0_1, marks[1:2:end]),
        (fine, :f_cluster_0_01, :f_trotter_0_01, :difference_0_01, marks[2:2:end]))
        f_trotter = getproperty.(rows,trotter_key)
        lines!(ax,beta,getproperty.(rows,cluster_key); color, linewidth=1.35)
        lines!(ax,beta,f_trotter; color, linewidth=0.95, linestyle=:dash)
        symbols = scatter!(ax,beta[markers],f_trotter[markers]; marker=:circle, markersize=3.9,
            color=:white, strokecolor=color, strokewidth=0.9)
        translate!(symbols,0,0,1)
        lines!(inset,beta,getproperty.(rows,difference_key); color, linewidth=1.4)
    end
    method_line = LineElement(color=:black, linewidth=1.3)
    method_symbol = [LineElement(color=:black, linestyle=:dash, linewidth=0.9),
        MarkerElement(marker=:circle, color=:white, strokecolor=:black, strokewidth=0.8, markersize=4)]
    step_keys = [MarkerElement(marker=:rect, color=c, markersize=6) for c in (coarse,fine)]
    Legend(fig[1,1], [method_line,method_symbol,step_keys...],
        ["Cluster","Trotter",L"\Delta\beta J=0.1",L"\Delta\beta J=0.01"];
        orientation=:horizontal, framevisible=false, labelsize=8.5, patchsize=(12,7),
        patchlabelgap=3, colgap=8, padding=0)
    rowgap!(fig.layout,3)

    out = normpath(joinpath(@__DIR__,"..","..","output"))
    for format in ("pdf","png")
        mkpath(joinpath(out,format))
    end
    save(joinpath(out,"pdf","ising_g1_pepo_free_energy.pdf"),fig; pt_per_unit=1)
    save(joinpath(out,"png","ising_g1_pepo_free_energy.png"),fig; px_per_unit=4)
end

if abspath(PROGRAM_FILE) == @__FILE__
    rows = comparison()
    plot_difference(rows)
    plot_free_energy(rows)
end
