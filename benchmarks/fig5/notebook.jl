# # Figure 5 · Hubbard temperature scan
#
# This notebook plots fresh calculations made with the supplied `cft_scan.jl`
# algorithm: native nuclear-norm LoopTNR, 12 sweeps, χ = 32, and RG step 13.
# It uses evolved PEPOs at D = 12, with t = 1, V = 4, μ₋ = 0.5,
# and μ₊ = 0, 0.15, 0.3 in the generator's exciton convention.
#
# The fresh μ₊ = 0 curve differs from the manuscript near the transition.
# The other two curves agree at checked manuscript markers. The new driver
# exactly reproduces the supplied script at the verified reference point.
# See `benchmarks/fig5/VALIDATION.md` for the unresolved discrepancy and checks.
# The plotted measurements are retained unchanged.
#
import Pkg
figure_dir = @__DIR__ #src
#nb figure_dir = normpath(joinpath(@__DIR__, @FIG5_DIR@))
#nb if !isfile(joinpath(figure_dir, "plot.jl"))
#nb     figure_dir = joinpath(pwd(), "benchmarks", "fig5")
#nb end
benchmark_dir = dirname(figure_dir)
project = dirname(benchmark_dir)
Base.active_project() == joinpath(benchmark_dir, "Project.toml") || Pkg.activate(benchmark_dir; io=devnull)
using CairoMakie
include(joinpath(figure_dir, "plot.jl"))
using .Fig5Plot
CairoMakie.activate!(type="png", px_per_unit=2);

# ## Optional numerical calculation
#
# Set `calculate = true` to run the scan. The numerical process uses the root
# project's pinned environment. Input files are generated separately and must
# contain the requested β checkpoints. Each completed point is saved, and
# an identical command resumes it. `measure-rgs=13` skips intermediate CFT
# measurements while preserving normalization at every RG step.

calculate = false
input_dir = joinpath(project, "PEPO_hubbard")
results_dir = joinpath(project, "results", "fig5")
if calculate
    driver = joinpath(figure_dir, "scan.jl")
    run(`$(Base.julia_cmd()) --project=$project --threads=8 $driver --input-dir=$input_dir --output-dir=$results_dir --measure-rgs=13`)
end

# ## Load measurements
#
# The plot masks invalid measurements and breaks lines at missing points.
# The ±q values are retained separately in the table. Their mean defines xq.
# Reference lines show c = 1 and xq = q²/8. A finite-RG crossing does not
# by itself determine an extrapolated BKT transition temperature.

summary_path = get(ENV, "FIG5_SUMMARY", calculate ? joinpath(results_dir, "summary.tsv") :
    joinpath(figure_dir, "data", "summary.tsv"))
rows = Fig5Plot.load_summary(summary_path)
Fig5Plot.coverage(rows; rg=13)

# ## Figure
#
# `allow_partial=false` requires all three 41-point curves. Use an explicit
# `true` only to inspect a scan that is still running.

allow_partial = false
figure, axes = Fig5Plot.make_figure(rows; rg=13, allow_partial)
figure

# ## Export

output_dir = get(ENV, "FIG5_OUTPUT", joinpath(project, "output"))
Fig5Plot.export_figure(figure; output_dir)
