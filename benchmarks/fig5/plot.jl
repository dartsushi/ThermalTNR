"""Plot the numerical Hubbard scan for manuscript Fig. 5 using CairoMakie."""
module Fig5Plot

using CairoMakie, Printf
using LaTeXStrings: latexstring

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const MUS = (0.0, 0.15, 0.3)
const BETAS = collect(40:80) ./ 10
const COLORS = Dict(0.0 => "#2184FF", 0.15 => "#008E82", 0.3 => "#FF4043")
const COLUMNS = (:mu, :beta, :rg_step, :measured, :c, :valid, :x_plus1, :x_minus1,
                 :x_plus2, :x_minus2, :x1, :x2)
const ScanRow = NamedTuple{COLUMNS,Tuple{Float64,Float64,Int,Bool,Float64,Bool,
                                      Float64,Float64,Float64,Float64,Float64,Float64}}
key(mu, beta, rg) = (round(mu; digits=8), round(beta; digits=8), rg)

"""Read scanner TSV output, checking unique measurements and sector means."""
function load_summary(path)
    lines = filter(line -> !isempty(strip(line)) && !startswith(strip(line), "#"), readlines(path))
    isempty(lines) && throw(ArgumentError("Empty scan summary: $path"))
    header = Symbol.(split(first(lines), '\t'))
    length(unique(header)) == length(header) || throw(ArgumentError("Duplicate TSV columns in $path"))
    missing_columns = setdiff(COLUMNS, header)
    isempty(missing_columns) || throw(ArgumentError("Missing TSV columns: $(join(missing_columns, ", "))"))
    indices = [something(findfirst(==(name), header)) for name in COLUMNS]
    rows = ScanRow[]
    seen = Set{Tuple{Float64,Float64,Int}}()
    for (i, line) in enumerate(Iterators.drop(lines, 1))
        fields = split(line, '\t'; keepempty=true)
        length(fields) == length(header) || throw(ArgumentError("Malformed summary row $(i + 1)"))
        f = strip.(fields[indices])
        all(flag -> flag in ("true", "false"), f[[4, 6]]) ||
            throw(ArgumentError("Invalid measured/valid flag on row $(i + 1)"))
        row = ScanRow((parse(Float64, f[1]), parse(Float64, f[2]), parse(Int, f[3]),
                       f[4] == "true", parse(Float64, f[5]), f[6] == "true", parse.(Float64, f[7:12])...))
        isfinite(row.mu) && isfinite(row.beta) && row.rg_step >= 0 ||
            throw(ArgumentError("Invalid scan coordinates on row $(i + 1)"))
        k = key(row.mu, row.beta, row.rg_step)
        k in seen && throw(ArgumentError("Duplicate measurement for mu=$(row.mu), beta=$(row.beta), RG=$(row.rg_step)"))
        push!(seen, k)
        for (mean_value, plus, minus) in ((row.x1, row.x_plus1, row.x_minus1),
                                         (row.x2, row.x_plus2, row.x_minus2))
            if isfinite(plus) && isfinite(minus)
                isapprox(mean_value, (plus + minus) / 2; rtol=1e-9, atol=1e-11) ||
                    throw(ArgumentError("Sector mean mismatch on row $(i + 1)"))
            elseif isfinite(mean_value)
                throw(ArgumentError("Finite mean with a missing sector on row $(i + 1)"))
            end
        end
        push!(rows, row)
    end
    return sort!(rows; by=row -> (row.mu, row.beta, row.rg_step))
end

valid_c(row) = row.measured && row.valid && isfinite(row.c)
valid_x(row, q) = valid_c(row) && isfinite(q == 1 ? row.x1 : row.x2)

"""Count records and valid plotted observables on the fixed paper scan grid."""
function coverage(rows; rg=13)
    lookup = Dict(key(row.mu, row.beta, row.rg_step) => row for row in rows)
    cohorts = map(MUS) do mu
        selected = [get(lookup, key(mu, beta, rg), nothing) for beta in BETAS]
        available = filter(!isnothing, selected)
        (; mu, expected=length(BETAS), records=length(available), measured=count(row -> row.measured, available),
           central=count(valid_c, available), x1=count(row -> valid_x(row, 1), available),
           x2=count(row -> valid_x(row, 2), available))
    end
    return (; rg, expected=length(MUS) * length(BETAS), records=sum(x.records for x in cohorts),
              measured=sum(x.measured for x in cohorts), cohorts)
end

function print_coverage(io, report)
    println(io, "RG $(report.rg): $(report.measured)/$(report.expected) expected temperature measurements ($(report.records) records)")
    for cohort in report.cohorts
        @printf(io, "  mu_+ = %.2g: %d/%d measured; finite valid c=%d, x1=%d, x2=%d\n",
                cohort.mu, cohort.measured, cohort.expected, cohort.central, cohort.x1, cohort.x2)
    end
    return nothing
end

function check_coverage(report, allow_partial)
    report.measured > 0 || throw(ArgumentError("No measurements at RG $(report.rg) on the Fig. 5 scan grid"))
    if report.measured != report.expected && !allow_partial
        throw(ArgumentError("Incomplete Fig. 5 scan: $(report.measured)/$(report.expected) measurements. " *
                            "Use --allow-partial to render an explicitly labelled partial scan."))
    end
end

function paper_theme()
    return merge(Theme(fontsize=10, backgroundcolor=:white,
        Axis=(xgridvisible=false, ygridvisible=false, spinewidth=0.65,
              xtickalign=1, ytickalign=1, xticksize=3, yticksize=3,
              xtickwidth=0.65, ytickwidth=0.65, xticklabelpad=2, yticklabelpad=3,
              xticksmirrored=true, yticksmirrored=true,
              xminorticksvisible=true, yminorticksvisible=true,
              xminortickalign=1, yminortickalign=1, xminorticksize=1.5, yminorticksize=1.5,
              xlabelpadding=1, ylabelpadding=2, titlealign=:left, titlegap=2),
        Legend=(framevisible=false, labelsize=8, patchsize=(13, 7), patchlabelgap=3,
                padding=(0, 0, 0, 0), rowgap=1, colgap=6)), theme_latexfonts())
end

function series!(ax, x, y; color, marker, label=nothing)
    return scatterlines!(ax, x, y; color, marker, label, linewidth=0.75, markersize=3.8,
                         markercolor=:white, strokecolor=color, strokewidth=0.6)
end

"""Return the complete beta grid with NaNs at absent, unmeasured, or invalid points."""
function series_data(rows, mu; rg=13)
    lookup = Dict(key(row.mu, row.beta, row.rg_step) => row for row in rows)
    selected = [get(lookup, key(mu, beta, rg), nothing) for beta in BETAS]
    central = [row === nothing || !valid_c(row) ? NaN : row.c for row in selected]
    x1 = [row === nothing || !valid_x(row, 1) ? NaN : row.x1 for row in selected]
    x2 = [row === nothing || !valid_x(row, 2) ? NaN : row.x2 for row in selected]
    return (; beta=copy(BETAS), c=central, x1, x2)
end

"""Create the figure. Missing or invalid observations break lines on the 0.1 beta grid."""
function make_figure(rows; rg=13, allow_partial=false, size=(504, 194))
    report = coverage(rows; rg)
    check_coverage(report, allow_partial)
    fig, axes = with_theme(paper_theme()) do
        fig = Figure(; size, figure_padding=(5, 6, 4, 3))
        partial = report.measured != report.expected
        row_index = partial ? 2 : 1
        if partial
            Label(fig[1, 1:2], "Partial numerical scan · RG $rg · $(report.measured)/$(report.expected) measured";
                  fontsize=9, color="#7A3827", padding=(0, 0, 0, 2))
        end
        axc = Axis(fig[row_index, 1]; title="(a)", titlesize=13,
                   xlabel=L"\beta", ylabel=L"c", xlabelsize=13, ylabelsize=13,
                   xticks=4:8, yticks=0:0.2:1, xminorticks=IntervalsBetween(5),
                   yminorticks=IntervalsBetween(2))
        axx = Axis(fig[row_index, 2]; title="(b)", titlesize=13,
                   xlabel=L"\beta", ylabel=L"x_q", xlabelsize=13, ylabelsize=13,
                   xticks=6:0.5:8, yticks=([1/8, 1/2], [L"1/8", L"1/2"]),
                   xminorticks=IntervalsBetween(5), yminorticks=0.1:0.1:0.8)
        hlines!(axc, [1.0]; color="#777777", linestyle=:dash, linewidth=0.6)
        hlines!(axx, [1/8, 1/2]; color="#777777", linestyle=:dash, linewidth=0.6)
        for mu in MUS
            data = series_data(rows, mu; rg)
            series!(axc, data.beta, data.c; color=COLORS[mu], marker=:dtriangle,
                    label=latexstring("\\mu_+=", @sprintf("%g", mu)))
            for q in (1, 2)
                series!(axx, data.beta, q == 1 ? data.x1 : data.x2;
                        color=COLORS[mu], marker=q == 1 ? :dtriangle : :circle)
            end
        end
        limits!(axc, 3.8, 8.2, -0.035, 1.075)
        limits!(axx, 6.0, 8.05, 0.07, 0.82)
        axislegend(axc; position=:lt, margin=(8, 0, 0, 17), tellheight=false, tellwidth=false)
        handles = [MarkerElement(marker=:dtriangle, color=:white, strokecolor=:black,
                                 strokewidth=0.6, markersize=5),
                   MarkerElement(marker=:circle, color=:white, strokecolor=:black,
                                 strokewidth=0.6, markersize=5)]
        axislegend(axx, handles, [L"q=1", L"q=2"]; position=:rt, margin=(0, 5, 0, 4),
                   tellheight=false, tellwidth=false)
        colgap!(fig.layout, 20)
        rowgap!(fig.layout, 2)
        return fig, (axc, axx)
    end
    return fig, axes
end

function export_figure(fig; output_dir=joinpath(ROOT, "output"), name="hubbard_fig5_reproduction")
    pdf = joinpath(mkpath(joinpath(output_dir, "pdf")), "$name.pdf")
    png = joinpath(mkpath(joinpath(output_dir, "png")), "$name.png")
    save(pdf, fig; pt_per_unit=1)
    save(png, fig; px_per_unit=300/72)
    return (; pdf=abspath(pdf), png=abspath(png))
end

"""Export measured values and their differences from the BKT reference lines."""
function write_comparison(rows, path; rg=13)
    lookup = Dict(key(row.mu, row.beta, row.rg_step) => row for row in rows)
    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        println(io, "mu,beta,rg_step,present,measured,valid,c,x_plus1,x_minus1,x_plus2,x_minus2,x1,x2,c_minus_1,x1_minus_1_8,x2_minus_1_2")
        for mu in MUS, beta in BETAS
            row = get(lookup, key(mu, beta, rg), nothing)
            if row === nothing
                println(io, join((mu, beta, rg, false, false, false, fill(NaN, 10)...), ','))
            else
                println(io, join((mu, beta, rg, true, row.measured, row.valid, row.c, row.x_plus1, row.x_minus1,
                                  row.x_plus2, row.x_minus2, row.x1, row.x2,
                                  valid_c(row) ? row.c - 1 : NaN,
                                  valid_x(row, 1) ? row.x1 - 1/8 : NaN,
                                  valid_x(row, 2) ? row.x2 - 1/2 : NaN), ','))
            end
        end
    end
    return abspath(path)
end

function reproduce(summary; rg=13, allow_partial=false, output_dir=joinpath(ROOT, "output"),
                   comparison_csv=nothing)
    rows = load_summary(summary)
    report = coverage(rows; rg)
    print_coverage(stdout, report)
    fig, axes = make_figure(rows; rg, allow_partial)
    paths = export_figure(fig; output_dir)
    comparison_csv === nothing || write_comparison(rows, comparison_csv; rg)
    println("Saved ", paths.pdf)
    println("Saved ", paths.png)
    return (; fig, axes, paths, report)
end

function main(args=ARGS)
    if isempty(args) || any(arg -> arg in ("--help", "-h"), args)
        println("Usage: julia --project=benchmarks benchmarks/fig5/plot.jl SUMMARY.tsv [--allow-partial] [--rg N] [--output-dir DIR] [--comparison-csv FILE]")
        println("Requires all 123 paper-grid records by default. Invalid estimates and absent sectors remain gaps.")
        return
    end
    summary = first(args)
    rg, allow_partial = 13, false
    output_dir, comparison_csv = joinpath(ROOT, "output"), nothing
    i = 2
    while i <= length(args)
        arg = args[i]
        if arg == "--allow-partial"
            allow_partial = true
        elseif arg in ("--rg", "--output-dir", "--comparison-csv")
            i < length(args) || throw(ArgumentError("Missing value for $arg"))
            i += 1
            if arg == "--rg"
                rg = parse(Int, args[i])
                rg >= 0 || throw(ArgumentError("RG step must be nonnegative"))
            elseif arg == "--output-dir"
                output_dir = abspath(args[i])
            else
                comparison_csv = abspath(args[i])
            end
        else
            throw(ArgumentError("Unknown option: $arg"))
        end
        i += 1
    end
    return reproduce(summary; rg, allow_partial, output_dir, comparison_csv)
end

end # module Fig5Plot

abspath(PROGRAM_FILE) == abspath(@__FILE__) && Fig5Plot.main()
