using Test, LinearAlgebra, ThermalTNR
using ThermalTNR: EnvironmentTNR, GeneralGlobalTNR

BLAS.set_num_threads(1)
using TensorKit
TensorKit.set_num_transformer_threads(Threads.nthreads())
TensorKit.set_num_manipulation_threads(Threads.nthreads())

@testset "Environment-weighted tensor renormalization" begin
    @testset "Runtime" begin
        @test Threads.nthreads() >= 1
        @test BLAS.get_num_threads() == 1
    end
    for file in ("environment_tnr.jl", "ising_transfer_spectrum.jl", "benchmark_io.jl",
            "general_global_tnr.jl", "ctm_convergence.jl")
        println("Testing ",file)
        flush(stdout)
        include(file)
    end
end
