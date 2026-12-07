using Test, LinearAlgebra, Random, TensorKit
import TNRKit
isdefined(@__MODULE__,:GeneralGlobalTNR) ||
    include(joinpath(@__DIR__,"..","src","GeneralGlobalTNR.jl"))
const GGT = GeneralGlobalTNR
BLAS.set_num_threads(1)

function open_ring(A)
    @plansor O[-8 -7 -6 -5; -1 -2 -3 -4] := A[1][1; -1 -2 2] *
        A[2][2; -3 -4 3] * A[3][3; -5 -6 4] * A[4][4; -7 -8 1]
    return O
end

function direct_ctm_patch(A,B,e)
    @plansor z = A[21 25; 22 26]*B[26 27; 23 24]*
        B[32 29; 25 28]*A[28 30; 27 31]*
        e.Ctl1[1;2]*e.EtB[2 22;3]*e.EtA[3 23;4]*e.Ctr1[4;5]*
        e.ErA[5 24;6]*e.ErB[6 31;7]*e.Cbr1[7;8]*
        e.EbB[8 30;9]*e.EbA[9 29;10]*e.Cbl1[10;11]*
        e.ElA[11 32;12]*e.ElB[12 21;1]
    return z
end

# Independent uncompressed 4x4 network with singlet outer boundary legs.
function exact_open4(T,X=T)
    w,s,n,e = [ones(eltype(T),space(T,k)') for k in 1:4]
    @plansor z = T[1 25; 21 2] *
        T[2 26; 22 3] *
        T[3 27; 23 4] *
        T[4 28; 24 5] *
        T[6 29; 25 7] *
        X[7 30; 26 8] *
        X[8 31; 27 9] *
        T[9 32; 28 10] *
        T[11 33; 29 12] *
        X[12 34; 30 13] *
        X[13 35; 31 14] *
        T[14 36; 32 15] *
        T[16 37; 33 17] *
        T[17 38; 34 18] *
        T[18 39; 35 19] *
        T[19 40; 36 20] *
        w[1] *
        e[5] *
        w[6] *
        e[10] *
        w[11] *
        e[15] *
        w[16] *
        e[20] *
        n[21] *
        s[37] *
        n[22] *
        s[38] *
        n[23] *
        s[39] *
        n[24] *
        s[40]
    return z
end

@testset "General loop and graded CTM contractions" begin
    rng = Xoshiro(827)
    for V in (Z2Space(0=>1,1=>1),Vect[FermionParity](0=>1,1=>1),
        Vect[FermionParity ⊠ U1Irrep ⊠ U1Irrep](
            (0,0,0)=>1,(1,1,1//2)=>1,(1,-1,-1//2)=>1))
        T = randn(rng,Float64,V⊗V ← V⊗V)
        A = TNRKit.Ψ_A(T,T)
        @test all(GGT.ring_site(A[i],i) ≈ T for i in 1:4)
        full = open_ring(A)
        @test real(tr(reduce(*,TNRKit.ΨAΨA(A)))) ≈ norm(full)^2
        B = TNRKit.Ψ_B(A,truncrank(2),TNRKit.LoopParameters(;one_loop_init=false))
        approximation = open_ring([GGT.pair_site(B[2i-1],B[2i]) for i in 1:4])
        C = norm(full)^2
        loss = GGT.losses(A,B,nothing,0.0,C,1.0)
        @test loss.local_loss ≈ norm(full-approximation)^2/C atol=1e-12
        e = TNRKit.Sublattice_CTM(T,T)
        corners = GGT.planar_corners(e,1)
        serial = TNRKit.CTM_projectors(corners,truncrank(4))
        parallel = GGT.ctm_projectors(corners,truncrank(4))
        @test all(a ≈ b for (aa,bb) in zip(serial,parallel) for (a,b) in zip(aa,bb))
        for n in 0:1
            if n == 1
                GGT.ctm_step!(e,truncrank(8))
            end
            boundary = GGT.quadrants(e)
            if n == 1
                X = T + 0.1*randn(rng,Float64,space(T))
                observed = GGT.target_contraction(TNRKit.Ψ_A(X,X),boundary) /
                           GGT.target_contraction(A,boundary)
                @test observed ≈ exact_open4(T,X)/exact_open4(T) rtol=1e-9 atol=1e-10
            end
            @test GGT.target_contraction(A,boundary) ≈ direct_ctm_patch(T,T,e) atol=1e-10
            for pos in (1,2,7,8)
                v, contract = GGT.environment_vector(B,boundary,pos)
                psi = transpose(B[pos],((1,3),(2,)))
                direction = normalize(randn(rng,Float64,space(psi)))
                h = 1e-5
                @test dot(v,psi) ≈ contract(psi) atol=1e-11
                @test contract(psi) ≈ GGT.trial_contraction(B,boundary) atol=1e-11
                fd = (contract(psi+h*direction)-contract(psi-h*direction))/(2h)
                @test dot(v,direction) ≈ fd rtol=1e-7 atol=1e-9
            end
        end
    end
end

@testset "Local and global objective decrease" begin
    for T in (TNRKit.classical_ising(Z2Irrep,0.4),TNRKit.gross_neveu_start(0,0,0))
        for α in (0.0,10.0)
            s = GGT.GlobalTNR(T;χenv=4,α,ctm_maxiter=4,max_sweeps=3)
            GGT.global_step!(s,truncrank(3))
            @test s.last_fit.loss <= s.last_fit.initial_loss+1e-10
            @test s.last_fit.max_linear_residual < 1e-8
            @test sectortype(s.TA) == sectortype(T)
            @test isfinite(TNRKit.finalize!(s))
        end
    end
end
