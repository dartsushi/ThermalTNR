# Example: julia --project=. --threads=8 benchmarks/ising_pepo/bulk.jl
include("ising.jl")
using .IsingPEPO, TensorKit

const checks = [0.1, 0.4, 0.5, 0.6, 1.0, 2.0, 4.0, 7.0]
const methods = ("cluster", "trotter")
const stepsizes = (0.1, 0.01)

function scan(method, dt, chi_tau, A)
    betas = chi_tau in (12,24) ? collect(beta_grid) : copy(checks)
    if chi_tau == 12 && dt == 0.01
        append!(betas, (41:49) ./ 100)
        sort!(betas)
    end
    counts = check_betas(betas, dt)
    rows = NamedTuple[]
    path = joinpath(output_dir,"bulk_$(method)_$(dt)_$(chi_tau).tsv")
    column!(A, counts, chi_tau) do n, site, scale
        beta = round(n*dt; digits=8)
        T = spatial_tensor(site)
        boundaries = (beta in checks || beta == 0.46) ? (16,24) : (16,)
        for chi_env in boundaries
            r = boundary_free_energy(T, scale, beta, chi_env)
            push!(rows,(; g=g_field, beta, method, dt, layers=n, chi_tau, chi_env,
                f=r.f, ctm_sweeps=r.sweeps, ctm_residual=r.residual))
        end
        write_tsv(path, rows)
    end
    return path
end

function main()
    configure()
    caps = isempty(ARGS) ? [12,16,24] : parse.(Int, ARGS)
    jobs = vec(collect(Iterators.product(methods, stepsizes, caps)))
    layers = Dict((m,dt)=>layer(m,dt) for m in methods for dt in stepsizes)
    Threads.@threads :dynamic for i in eachindex(jobs)
        method, dt, cap = jobs[i]
        path = scan(method,dt,cap,layers[(method,dt)])
        println("Finished ",basename(path))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
