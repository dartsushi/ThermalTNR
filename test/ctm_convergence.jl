using Test, TensorKit

@testset "CTM residual handles rank and charge changes" begin
    a = Dict(Z2Irrep(0)=>[0.8,0.1],Z2Irrep(1)=>[0.1])
    b = Dict(Z2Irrep(0)=>[0.8,0.1,0.0],Z2Irrep(1)=>[0.1,0.0])
    @test GeneralGlobalTNR.spectrum_distance(a,b) == 0.0
    c = Dict(Z2Irrep(0)=>[0.8,0.1],Z2Irrep(1)=>[0.1,1e-9])
    @test GeneralGlobalTNR.spectrum_distance(a,c) ≈ 1e-9
    d = Dict(Z2Irrep(0)=>[0.1,0.1],Z2Irrep(1)=>[0.8])
    @test GeneralGlobalTNR.spectrum_distance(a,d) ≈ sqrt(2)*0.7
    @test GeneralGlobalTNR.spectrum_distance(a,Dict(Z2Irrep(0)=>[0.8,0.1])) ≈ 0.1
end
