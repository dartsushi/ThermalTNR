using Test
include("plot.jl")
using .Fig5Plot

# These are synthetic fixtures for validation, never paper measurements.
function fixture_row(mu, beta; rg=13, measured=true, valid=true, c=0.99,
                     x_plus1=0.12, x_minus1=0.13, x_plus2=0.49, x_minus2=0.51)
    return Fig5Plot.ScanRow((Float64(mu), Float64(beta), rg, measured, c, valid,
                            x_plus1, x_minus1, x_plus2, x_minus2,
                            (x_plus1+x_minus1)/2, (x_plus2+x_minus2)/2))
end

function write_fixture(path, rows)
    open(path, "w") do io
        println(io, "# Synthetic test input, not simulation data")
        println(io, join(string.(Fig5Plot.COLUMNS), '\t'))
        for row in rows
            println(io, join(values(row), '\t'))
        end
    end
    return path
end

@testset "Fig. 5 plotting data integrity" begin
    mktempdir() do folder
        full = [fixture_row(mu, beta) for mu in Fig5Plot.MUS for beta in Fig5Plot.BETAS]
        path = write_fixture(joinpath(folder, "summary.tsv"), full)
        loaded = Fig5Plot.load_summary(path)
        @test loaded == full
        report = Fig5Plot.coverage(loaded)
        @test report.records == report.measured == report.expected == 123
        @test all(cohort.records == cohort.measured == cohort.central == 41 for cohort in report.cohorts)
        @test Fig5Plot.check_coverage(report, false) === nothing

        # A missing middle temperature must remain a gap, not an interpolated line.
        partial = filter(row -> !(row.mu == 0.15 && row.beta == 6.4), loaded)
        @test_throws ArgumentError Fig5Plot.make_figure(partial)
        @test Fig5Plot.check_coverage(Fig5Plot.coverage(partial), true) === nothing
        data = Fig5Plot.series_data(partial, 0.15)
        @test data.beta == Fig5Plot.BETAS
        missing_index = findfirst(==(6.4), data.beta)
        @test isnan(data.c[missing_index]) && isnan(data.x1[missing_index]) && isnan(data.x2[missing_index])
        @test all(isfinite, data.c[[missing_index-1, missing_index+1]])

        # An invalid CFT record cannot contribute charged dimensions, even if raw values are finite.
        invalid = [fixture_row(0.0, 6.0; valid=false), fixture_row(0.0, 6.1; c=NaN),
                   fixture_row(0.0, 6.2; measured=false),
                   fixture_row(0.0, 6.3; x_minus1=NaN)]
        invalid = Fig5Plot.load_summary(write_fixture(joinpath(folder, "invalid.tsv"), invalid))
        series = Fig5Plot.series_data(invalid, 0.0)
        indices = [findfirst(==(beta), series.beta) for beta in (6.0, 6.1, 6.2)]
        @test all(isnan, series.c[indices])
        @test all(isnan, series.x1[indices])
        @test all(isnan, series.x2[indices])
        missing_sector_index = findfirst(==(6.3), series.beta)
        @test isfinite(series.c[missing_sector_index])
        @test isnan(series.x1[missing_sector_index])
        @test isfinite(series.x2[missing_sector_index])
        @test Fig5Plot.coverage(invalid).measured == 3
        @test Fig5Plot.coverage(invalid).cohorts[1].central == 1
        @test_throws ArgumentError Fig5Plot.make_figure([fixture_row(0.0, 6.0; measured=false)]; allow_partial=true)
        @test Fig5Plot.coverage([fixture_row(0.0, 6.0; rg=12)]).measured == 0

        duplicate = write_fixture(joinpath(folder, "duplicate.tsv"), [full[1], full[1]])
        @test_throws ArgumentError Fig5Plot.load_summary(duplicate)
        bad_mean = write_fixture(joinpath(folder, "bad_mean.tsv"), [merge(full[1], (;x1=0.8))])
        @test_throws ArgumentError Fig5Plot.load_summary(bad_mean)
        missing_sector = write_fixture(joinpath(folder, "bad_sector.tsv"), [merge(full[1], (;x_plus1=NaN))])
        @test_throws ArgumentError Fig5Plot.load_summary(missing_sector)
        missing_column = joinpath(folder, "missing_column.tsv")
        write(missing_column, "mu\tbeta\n0.0\t6.0\n")
        @test_throws ArgumentError Fig5Plot.load_summary(missing_column)

        comparison = Fig5Plot.write_comparison(partial, joinpath(folder, "reference.csv"))
        comparison_lines = readlines(comparison)
        @test length(comparison_lines) == 124
        @test all(length(split(line, ',')) == 16 for line in comparison_lines)
        missing_row = only(filter(line -> startswith(line, "0.15,6.4,13,"), comparison_lines))
        @test split(missing_row, ',')[4:6] == ["false", "false", "false"]
        @test all(==("NaN"), split(missing_row, ',')[7:end])
    end
end
