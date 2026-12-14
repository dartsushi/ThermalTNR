module PaperDataTests

using Test
include(joinpath(@__DIR__, "..", "benchmarks", "paper_data.jl"))
import .PaperData as P

@testset "Paper measurements and strip normalization" begin
    data = P.load_paper()
    @test data.counts == Dict("comparison_points"=>48, "alpha_points"=>13,
                              "cft_modes"=>1926, "unchanged_inputs"=>4)
    rows = collect(values(data.points))
    @test_throws "Duplicate" P.comparison_points([rows; first(rows)])
    @test_throws "paper points" P.comparison_points(rows[2:end])
    @test_throws "absolute error" P.check_errors(merge(first(rows), (; abs_error=0.01)))
    @test_throws "eight Julia threads" P.check_errors(merge(first(rows), (; julia_threads=1)))
    @test_throws "13 weights" P.alpha_scan(data.alpha[2:end])
    @test_throws "solver budgets" P.check_flow(merge(last(data.alpha), (; ctm_maxiter=480)); chi=16, sweeps=160)

    modes = copy(data.spectrum)
    modes[1] = merge(modes[1], (; central_charge=0.1))
    @test_throws "strip normalization" P.check_spectrum(modes)
    @test_throws "CFT levels" P.check_spectrum([data.spectrum; first(data.spectrum)])
    @test_throws "both Z2 sectors" P.check_spectrum(filter(r -> r.z2_charge == 0, modes))
    @test all(r -> r.chi == 16 && r.alpha == 10, P.load_spectrum(P.DATA; chi=16))
    @test P.load_spectrum(P.DATA; sweeps=480) != data.spectrum
end

@testset "Fresh runs and input directories" begin
    mktempdir() do dir
        # A reference run contains two rows. Only the stored inputs are hash-locked.
        path = joinpath(dir, "free_energy_comparison.tsv")
        header, lines... = readlines(joinpath(P.DATA, basename(path)))
        selected = filter(lines) do line
            fields = split(line, '\t')
            fields[2] == "GlobalTNR" && fields[3] in ("1.0", "missing")
        end
        write(path, join([header; selected], '\n') * "\n")
        report = P.compare_reference(dir)
        @test length(report) == 2
        @test all(r -> iszero(r.free_energy_difference), report)
        @test Set(r.tolerance for r in report) == Set([5e-11, 5e-9])

        # An internally consistent free energy can still fail comparison with the paper.
        fields = String.(split(first(selected), '\t'))
        f, exact = parse.(Float64, fields[13:14])
        fields[13] = string(f + 1e-6)
        fields[15] = string(abs(f + 1e-6 - exact))
        fields[16] = string(parse(Float64, fields[15]) / abs(exact))
        write(path, header * "\n" * join(fields, '\t') * "\n")
        @test_throws "Fresh free energy differs" P.compare_reference(dir)
        write(path, header * "\nIsing\tGlobalTNR\n")
        @test_throws "Incomplete TSV row" P.read_tsv(path)

        # A custom folder must supply the requested spectrum, even if it is archived elsewhere.
        @test_throws "ising_fig2_chi24_sweeps480.tsv" P.load_spectrum(dir; sweeps=480)
        for file in ("free_energy_comparison.tsv", "ising_alpha.tsv", "ising_fig2_chi24.tsv",
                     "ising_fig2_chi24_run.tsv")
            cp(joinpath(P.DATA, file), joinpath(dir, file); force=true)
        end
        @test !haskey(P.load_paper(dir).counts, "unchanged_inputs")
    end
end

end # module
