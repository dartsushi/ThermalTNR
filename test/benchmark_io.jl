module BenchmarkIOTests
using Test, LinearAlgebra
include(joinpath(@__DIR__, "..", "benchmarks", "critical_ising.jl"))

@testset "Resuming calculations without changing completed data" begin
    BLAS.set_num_threads(1)
    stored = normpath(joinpath(@__DIR__, "..", "benchmarks"))
    @test length(completed_comparisons(joinpath(stored, "free_energy_comparison.tsv"))) == 48
    @test length(comparison_jobs("table")) == 10
    @test length(comparison_jobs("sweep")) == 42
    @test length(comparison_jobs("reference")) == 2
    @test_throws ErrorException comparison_jobs("unknown")
    mktempdir() do dir
        path = joinpath(dir, "new.tsv")
        @test isempty(checked_rows(path, COLUMNS))
        write(path, "wrong\theader\n")
        @test_throws ErrorException completed_comparisons(path)
        write(path, join(COLUMNS, '\t') * "\nIsing\tGlobalTNR\n")
        @test_throws ErrorException completed_comparisons(path)

        rows = checked_rows(joinpath(stored, "free_energy_comparison.tsv"), COLUMNS)
        references = filter(r -> r[2] == "GlobalTNR" && r[3] in ("1.0", "missing"), rows)
        @test length(references) == 2
        write(path, join(COLUMNS, '\t') * "\n" * join((join(r, '\t') for r in references), '\n') * "\n")
        before = read(path)
        run_comparison("reference", path)
        @test read(path) == before
        open(path, "a") do io
            println(io, join(first(references), '\t'))
        end
        before = read(path)
        @test_throws ErrorException run_comparison("reference", path)
        @test read(path) == before

        alpha = joinpath(dir, "ising_alpha.tsv")
        cp(joinpath(stored, "ising_alpha.tsv"), alpha)
        before = read(alpha)
        run_weights(alpha)
        @test read(alpha) == before
        values = checked_rows(alpha, ALPHA_COLUMNS)
        values[1][3] = "999"
        write(alpha, join(ALPHA_COLUMNS, '\t') * "\n" * join((join(r, '\t') for r in values), '\n') * "\n")
        before = read(alpha)
        @test_throws ErrorException run_weights(alpha)
        @test read(alpha) == before

        for name in ("ising_fig2_chi24.tsv", "ising_fig2_chi24_run.tsv")
            cp(joinpath(stored, name), joinpath(dir, name))
        end
        path = joinpath(dir, "ising_fig2_chi24.tsv")
        before = read(path)
        @test run_spectrum(; output_dir=dir) == path
        @test read(path) == before
    end
end
end
