using Test, JLD2, TOML
include(joinpath(@__DIR__, "merge.jl"))
using .Fig5Merge

function fixture(dir;mu=0.0, beta=6.8, source="source-v1", input="input-v1", c=1.0,
        driver_hash=Fig5Merge.Fig5Scan.file_hash(joinpath(@__DIR__, "scan.jl")))
    mkpath(dir)
    provenance = Dict("schema"=>1, "maxrg"=>0, "source"=>source, "driver_sha256"=>driver_hash)
    open(io->TOML.print(io, provenance), joinpath(dir, "run.toml"), "w")
    m = (;rg_step=0, measured=true, valid=true, c,
        dims=Dict("NS (0, 0, 1)"=>[0.125], "NS (0, 0, -1)"=>[0.126],
            "NS (0, 0, 2)"=>[0.5], "NS (0, 0, -2)"=>[0.501]))
    path = joinpath(dir, "mu$(mu)_beta$(beta).jld2")
    jldopen(path, "w") do f
        f["provenance"] = provenance
        f["mu"] = mu
        f["beta"] = beta
        f["input_sha256"] = input
        f["result"] = (;measurements=[m])
    end
    return path
end

@testset "Merge independent Fig. 5 scans" begin
    mktempdir() do temp
        a, b, out = joinpath.(temp, ("a", "b", "out"))
        pa = fixture(a)
        pb = fixture(b;mu=0.3)
        summary = Fig5Merge.merge_scans(out, [a,b])
        @test length(readlines(summary)) == 3
        @test read(pa) == read(joinpath(out, basename(pa)))
        @test read(pb) == read(joinpath(out, basename(pb)))
        @test TOML.parsefile(joinpath(out, "run.toml")) == TOML.parsefile(joinpath(a, "run.toml"))
        @test Fig5Merge.merge_scans(out, [a,b]) == summary
        @test_throws ErrorException Fig5Merge.merge_scans(out, [a,a])

        duplicate = joinpath(temp, "duplicate")
        fixture(duplicate)
        @test_throws ErrorException Fig5Merge.merge_scans(joinpath(temp,"bad-duplicate"), [a,duplicate])
        @test !ispath(joinpath(temp,"bad-duplicate"))

        different = joinpath(temp, "different")
        fixture(different;mu=0.15, source="source-v2")
        @test_throws ErrorException Fig5Merge.merge_scans(joinpath(temp,"bad-source"), [a,different])
        @test !ispath(joinpath(temp,"bad-source"))

        stale_driver = joinpath(temp, "stale-driver")
        fixture(stale_driver;driver_hash="outdated-driver")
        @test_throws ErrorException Fig5Merge.merge_scans(joinpath(temp,"bad-driver"), [stale_driver])
        @test !ispath(joinpath(temp,"bad-driver"))

        other_input = joinpath(temp, "other-input")
        fixture(other_input;beta=7.0, input="input-v2")
        @test_throws ErrorException Fig5Merge.merge_scans(joinpath(temp,"bad-input"), [a,other_input])

        before = read(summary)
        fixture(b;mu=0.3, c=0.9)
        @test_throws ErrorException Fig5Merge.merge_scans(out, [a,b])
        @test read(summary) == before
    end
end
