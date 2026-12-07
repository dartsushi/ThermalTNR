using Test, LinearAlgebra, TensorKit
import TNRKit
isdefined(@__MODULE__, :EnvironmentTNR) || include(joinpath(@__DIR__, "..", "EnvironmentTNR.jl"))
isdefined(@__MODULE__, :ising_strip_spectrum) || include(joinpath(@__DIR__, "..", "benchmarks", "ising_transfer_spectrum.jl"))

@testset "Critical Ising CFT strip geometry and normalization" begin
    BLAS.set_num_threads(1)
    s = EnvironmentTNR.GlobalLoopTNR(TNRKit.classical_ising_inv(Float64(TNRKit.ising_βc));
        χenv=16, α=1.0, opt_maxiter=10, ctm_maxiter=3)
    TNRKit.finalize!(s)
    # The first two Ising splits are exact at χ=16. These central charges
    # also follow from explicit dense diagonalization of the two finite strips.
    for (step, expected_c, expected_spin) in ((1, 0.420567458815, 0.12892),
                                                (2, 0.552758777102, 0.12350))
        TNRKit.step!(s, truncrank(16))
        TNRKit.finalize!(s)
        modes = ising_strip_spectrum(s.T, step)
        spin = first(r.delta for r in modes if r.charge == 1)
        @test first(modes).c ≈ expected_c atol=2e-9
        @test first(modes).delta ≈ 0.0 atol=1e-12
        @test spin ≈ expected_spin atol=8e-6
        scaled = ising_strip_spectrum(1.7 * s.T, step)
        @test first(scaled).c ≈ first(modes).c atol=2e-10
        @test first(r.delta for r in scaled if r.charge == 1) ≈ spin atol=2e-9
    end
end
