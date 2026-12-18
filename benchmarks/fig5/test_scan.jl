using Test, JLD2, TensorKit, TNRKit
include(joinpath(@__DIR__, "scan.jl"))
using .Fig5Scan

@testset "Fig. 5 scan coordinates and charge sectors" begin
    s = Fig5Scan.parse_cli(["--mu=0,0.3", "--betas", "6:0.1:6.2", "--measure-rgs=13"])
    @test s.mus == [0.0, 0.3]
    @test s.betas ≈ [6.0, 6.1, 6.2]
    @test s.measure_rgs == [13]
    @test_throws ArgumentError Fig5Scan.parse_grid("4:0:8")
    @test_throws ArgumentError Fig5Scan.parse_grid("6,6")
    @test_throws ArgumentError Fig5Scan.parse_cli(["--maxrg=-1"])
    @test_throws ArgumentError Fig5Scan.parse_cli(["--measure-rgs=14"])
    @test Fig5Scan.beta_key(["parameters", "β_6.80", "β_7.0"], 6.8) == "β_6.80"
    @test_throws ArgumentError Fig5Scan.beta_key(["β_6.8", "β_6.80"], 6.8)
    @test_throws ArgumentError Fig5Scan.beta_key(["β_6.8"], 7.0)
    dims = Dict("NS (0, 0, 1)" => [0.4, 0.125], "NS (0, 0, -1)" => [0.13],
        "R (0, 0, 1)" => [0.01], "NS (0, 0, 2)" => [NaN, 0.5])
    @test Fig5Scan.exciton_minimum(dims, 1) == 0.125
    @test Fig5Scan.exciton_minimum(dims, 2) == 0.5
    @test isnan(Fig5Scan.exciton_minimum(dims, -2))
    m = (;rg_step=13, measured=true, valid=true, c=0.999, dims)
    r = Fig5Scan.summary_row(0.0, 6.8, m)
    @test r[11] == (0.125+0.13)/2
    @test isnan(r[12])
    @test all(isnan, Fig5Scan.summary_row(0.0, 6.8, merge(m, (;valid=false)))[7:12])

    I = FermionParity ⊠ U1Irrep ⊠ U1Irrep
    key = (:NS, I((0, 0, 1)))
    @test replace(Fig5Scan.sector_string(key), r"\s"=>"") == "NS(0,0,1)"

    mktempdir() do dir
        settings = Fig5Scan.Settings(;output_dir=dir, mus=[0.0], betas=[6.8])
        p = Dict{String,Any}("schema"=>1)
        jldopen(joinpath(dir, "mu0.0_beta6.8.jld2"), "w") do f
            f["provenance"] = p
            f["mu"] = 0.0
            f["input_sha256"] = "test-input-hash"
            f["beta"] = 6.8
            f["result"] = (;measurements=[m])
        end
        path = Fig5Scan.write_summary(settings, p)
        lines = readlines(path)
        @test split(first(lines), '\t') == collect(Fig5Scan.SUMMARY_COLUMNS)
        @test length(lines) == 2
        @test_throws ErrorException Fig5Scan.write_summary(settings, Dict("schema"=>2))
        @test readlines(path) == lines
    end
end
