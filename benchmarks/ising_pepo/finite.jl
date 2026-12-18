# Untruncated PEPO and exact Hamiltonian traces on the same open 3×3 square.
include("ising.jl")
using .IsingPEPO, LinearAlgebra, TensorKit

const side = 3
const nspin = side^2
const nstate = 2^nspin

function hamiltonian_diagonals(g)
    bonds = Tuple{Int,Int}[]
    for y in 0:side-1, x in 0:side-1
        i = x + side*y
        x+1 < side && push!(bonds, (i,i+1))
        y+1 < side && push!(bonds, (i,i+side))
    end
    mag = [nspin - 2count_ones(u) for u in 0:nstate-1]
    field = -g .* mag
    coupling = [sum(2Int(((u>>i) ⊻ (u>>j)) & 1)-1 for (i,j) in bonds) for u in 0:nstate-1]
    H = diagm(field)
    for u in 0:nstate-1, (i,j) in bonds
        H[1 + (u ⊻ (1<<i) ⊻ (1<<j)), 1+u] -= 1
    end
    return H, field, coupling
end

function row_operators(d)
    D = size(d,3)
    triples = collect(Iterators.product(ntuple(_ -> 1:D, 3)...))[:]
    pairs = collect(Iterators.product(1:2, 1:2))[:]
    rowstates = collect(Iterators.product(ntuple(_ -> pairs, 3)...))[:]
    rows = zeros(D^3,D^3,4^3)
    physical = Tuple{Int,Int}[]
    for (q,(a,b,c)) in enumerate(rowstates)
        push!(physical, (a[1]-1 + 2(b[1]-1) + 4(c[1]-1), a[2]-1 + 2(b[2]-1) + 4(c[2]-1)))
        for (i,n) in enumerate(triples), (j,s) in enumerate(triples)
            for h1 in 1:D, h2 in 1:D
                rows[i,j,q] += d[a...,1,n[1],h1,s[1]] * d[b...,h1,n[2],h2,s[2]] *
                    d[c...,h2,n[3],1,s[3]]
            end
        end
    end
    return rows, physical
end

function open_step(A)
    rows, physical = row_operators(convert(Array,A))
    top, bottom = transpose(rows[1,:,:]), rows[:,1,:]
    M = zeros(nstate,nstate)
    for (m,(mo,mi)) in enumerate(physical)
        sandwich = top * view(rows,:,:,m) * bottom
        for (t,(to,ti)) in enumerate(physical), (b,(bo,bi)) in enumerate(physical)
            M[1+to+8mo+64bo, 1+ti+8mi+64bi] = sandwich[t,b]
        end
    end
    return M
end

function free_energy(E, beta)
    emin = minimum(E)
    return (emin - log(sum(e -> exp(-beta*(e-emin)), E))/beta) / nspin
end

function finite_scan()
    configure()
    H, field, coupling = hamiltonian_diagonals(g_field)
    energies = eigvals(Symmetric(H))
    W = [(-1.0)^count_ones(i & j)/sqrt(nstate) for i in 0:nstate-1, j in 0:nstate-1]
    rows = NamedTuple[]
    for dt in (0.1, 0.01), method in ("cluster","trotter")
        M = open_step(layer(method,dt))
        if method == "trotter"
            # Each missing bond at the open boundary leaves one vacuum half-weight.
            M ./= sqrt(cosh(dt))^(4side)
            half_field = Diagonal(exp.(-dt/2 .* field))
            strang = half_field * W * Diagonal(exp.(-dt .* coupling)) * W' * half_field
            isapprox(M, strang; rtol=2e-13) || error("Trotter PEPO disagrees with direct gates")
        end
        asymmetry = norm(M-M') / norm(M)
        asymmetry < 1e-12 || error("Non-Hermitian open evolution: $asymmetry")
        vals = eigvals(Symmetric(M))
        all(>(0), vals) || error("Nonpositive finite-step eigenvalue")
        effective = -log.(vals) ./ dt
        for beta in beta_grid
            f = free_energy(effective,beta)
            exact = free_energy(energies,beta)
            push!(rows,(; g=g_field, beta, method, dt, f, exact, abs_error=abs(f-exact)))
        end
    end
    write_tsv(joinpath(output_dir,"open3x3.tsv"), rows)
end

if abspath(PROGRAM_FILE) == @__FILE__
    finite_scan()
end
