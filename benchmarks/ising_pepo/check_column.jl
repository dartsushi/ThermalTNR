# Compare the entire operator before and after stacking on a periodic 2×2 cell.
include("ising.jl")
using .IsingPEPO, LinearAlgebra, TensorKit

function periodic_square(A)
    d = convert(Array,A)
    D = size(d,3)
    cross = collect(Iterators.product(1:D,1:D))[:]
    physical = collect(Iterators.product(1:4,1:4))[:]
    rows = zeros(D^2,D^2,length(physical))
    for (q,(out,input)) in enumerate(physical)
        o1,o2 = 1+((out-1)&1), 1+((out-1)>>1)
        i1,i2 = 1+((input-1)&1), 1+((input-1)>>1)
        for (i,(n1,n2)) in enumerate(cross), (j,(s1,s2)) in enumerate(cross)
            for h in 1:D, k in 1:D
                rows[i,j,q] += d[o1,i1,h,n1,k,s1]*d[o2,i2,k,n2,h,s2]
            end
        end
    end
    square = zeros(16,16)
    for (q,(o,i)) in enumerate(physical), (p,(u,j)) in enumerate(physical)
        square[o+4(u-1),i+4(j-1)] = dot(view(rows,:,:,q), transpose(view(rows,:,:,p)))
    end
    return square
end

function check_column()
    configure()
    for method in ("cluster","trotter"), dt in (0.01,0.1)
        A = layer(method,dt)
        exact = periodic_square(A)^2
        column!(A, [2], dim(space(A,3))^2) do _, site, scale
            actual = exp(4scale) * periodic_square(site)
            error = norm(actual-exact)/norm(exact)
            @assert error < 1e-12
            println("Two-layer periodic operator, ",method,", Δβ = ",dt,", relative error ",error)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    check_column()
end
