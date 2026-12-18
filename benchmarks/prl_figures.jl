# # GlobalTNR manuscript figures
#
# Run these cells with a Julia 1.12 kernel. From the project root, install the
# figure environment once with `julia reproduce.jl setup --figures-only`.
# The default inputs are the measured Ising and six-vertex TSVs.
#
import Pkg
benchmark_dir = @__DIR__ #src
#nb benchmark_dir = normpath(joinpath(@__DIR__, @BENCHMARK_DIR@))
#nb if !isfile(joinpath(benchmark_dir, "paper_data.jl"))
#nb     benchmark_dir = joinpath(pwd(), "benchmarks")
#nb end
Base.active_project() == joinpath(benchmark_dir, "Project.toml") || Pkg.activate(benchmark_dir; io=devnull)
using CairoMakie
include(joinpath(benchmark_dir, "paper_figures.jl"))
using .PaperFigures
project = dirname(benchmark_dir);

# ## Optional · Calculate fresh measurements
#
# Leave `stages` empty to use the stored measurements. To run the solvers,
# first install the numerical environment with `julia reproduce.jl setup --numerics-only`.
# Choose `["reference"]` for the two critical-point GlobalTNR solves, or
# `["table", "sweep", "alpha", "spectrum"]` for the full manuscript dataset.
# Each stage resumes completed points in `results_dir` using eight Julia threads.

stages = String[]
results_dir = joinpath(project, "results", "reproduced")
if !isempty(stages)
    driver = joinpath(project, "reproduce.jl")
    run(`$(Base.julia_cmd()) $driver calculate --tasks $stages --output-dir $results_dir`)
end

# ## Measured data and shared typography
#
# The manuscript spectrum uses χ = χenv = 24, α = 10 and a CTM cap of 160.
# For the convergence controls, select `(24, 480)` or `(16, 160)`. A custom
# data directory supplies its own spectrum and solver metadata. Set `data_dir`
# to `results_dir` to plot a completed manuscript calculation.

data_dir = abspath(get(ENV, "THERMALTNR_DATA_DIR", benchmark_dir))
spectrum_chi = parse(Int, get(ENV, "THERMALTNR_SPECTRUM_CHI", "24"))
spectrum_sweeps = parse(Int, get(ENV, "THERMALTNR_SPECTRUM_SWEEPS", "160"))
data = PaperFigures.PaperData.load_paper(data_dir; chi=spectrum_chi, sweeps=spectrum_sweeps)
CairoMakie.activate!(type="png", px_per_unit=2)
set_theme!(PaperFigures.paper_theme(; fontsize=11))
data.counts

# ## Main text · Free-energy benchmarks
#
# Panel (a) shows the seven temperatures from 0.994 Tc to 1.006 Tc.
# Panel (b) shows the absolute error per original site at critical Ising and
# square ice. At the 7-inch manuscript width, sizes below are in points.
# Adjust the two legends and the numerical annotations independently of the
# axis labels. Both panels use α = 10 for GlobalTNR.

sweep_styles = copy(PaperFigures.SWEEP_STYLES)
sweep_styles["GlobalTNR"] = (color="#A52E48", marker=:cross, linestyle=:solid)
table_styles = copy(PaperFigures.TABLE_STYLES)
table_styles["Square ice"] = (color="#A24E2C", marker=:diamond, linestyle=:dash)
fig_main, (temperature_axis, method_axis) = PaperFigures.benchmark_figure(data.points;
    sweep_styles, table_styles, label_values=true, size=(504, 186), ylimits=(1e-10, 9.8e-4),
    label_size=13, tick_size=12, method_size=10, legend_size=10, value_size=10.4)
fig_main

# ## Figure 2 · Critical Ising spectrum
#
# Crosses show scaling dimensions and central charges from the measured strip
# eigenvalues at each of 40 RG steps. The dashed lines mark the exact Ising
# values. Adjust `max_delta` to change the scaling-dimension cutoff.

fig_spectrum, spectrum_axis = PaperFigures.spectrum_figure(data.spectrum;
    dimension_color=:black, central_color=:red, marker=:xcross, max_delta=4, show_exact=true)
fig_spectrum

# ## Appendix · Environment weight
#
# Open circles mark the 13 measured weights. The horizontal axis is linear up
# to α = 1 and logarithmic above it. Set `label_minimum=true` to annotate the
# smallest sampled error.

fig_alpha, alpha_axis = PaperFigures.alpha_figure(data.alpha;
    color="#245D83", marker=:circle, line_color="#63737D", label_minimum=false)
fig_alpha

# ## Export
#
# Save the three vector PDFs, 300 dpi PNG previews, and the LaTeX table derived
# from the critical-point measurements. Change `output_dir` to save a draft.

output_dir = abspath(get(ENV, "THERMALTNR_OUTPUT_DIR", joinpath(project, "output")))
for (name, fig) in (("free_energy_benchmarks", fig_main), ("ising_fig2", fig_spectrum),
                    ("ising_alpha", fig_alpha))
    println(PaperFigures.save_figure(fig, name, output_dir).pdf)
end
println(PaperFigures.write_table(data.points, joinpath(output_dir, "table1.tex")))
