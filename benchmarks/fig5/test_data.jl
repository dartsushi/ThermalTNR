using Test, SHA, TOML
include(joinpath(@__DIR__, "plot.jl"))

@testset "Stored Figure 5 measurements" begin
    data = joinpath(@__DIR__, "data")
    metadata = TOML.parsefile(joinpath(data, "provenance.toml"))
    settings = TOML.parsefile(joinpath(data, "run.toml"))
    digest(path) = open(io -> bytes2hex(sha256(io)), path)
    @test digest(joinpath(data, "summary.tsv")) == metadata["summary_sha256"]
    @test digest(joinpath(data, "run.toml")) == metadata["run_sha256"]
    @test digest(joinpath(@__DIR__, "scan.jl")) == settings["driver_sha256"]
    @test settings["algorithm"] == "native_looptnr_nuclear_norm"
    @test (settings["D"], settings["chi"], settings["maxrg"], settings["sweeps"]) == (12, 32, 13, 12)
    rows = Fig5Plot.load_summary(joinpath(data, "summary.tsv"))
    @test length(rows) == 123
    @test Fig5Plot.coverage(rows).measured == 123
    @test all(row -> row.rg_step == 13 && row.measured, rows)
    @test length(metadata["points"]) == 123
    @test Set(keys(metadata["inputs"])) == Set(["0.0", "0.15", "0.3"])
    check = metadata["original_script_check"]
    @test check["c_absolute_difference"] == 0
    @test check["lognorm_absolute_difference"] == 0
    @test check["maximum_sector_dimension_difference"] == 0
    @test check["number_of_dimensions"] == 750
end
