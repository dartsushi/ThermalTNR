# Optional PEPO generation from the supplied model definition.
# Run with --project=benchmarks/fig5/generation, not the numerical root environment.
module Fig5Generate

using TensorKit, TensorKitTensors, ClusterExpansions, JLD2, SHA, LinearAlgebra, Pkg

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const CLUSTER_REVISION = "5dfe0b2e150e8783d171fa6ed5818de27ecc18ce"
const CLUSTER_TREE = "190bb4e0a2ce154d63e4546049cc604a8c55a06b"

function verified_packages()
    environment = joinpath(@__DIR__, "generation", "Project.toml")
    realpath(Base.active_project()) == realpath(environment) ||
        error("Use --project=benchmarks/fig5/generation for PEPO generation")
    dependencies = Pkg.dependencies()
    versions = ((ClusterExpansions, v"0.2.0"), (TensorKit, v"0.17.1"),
        (TensorKitTensors, v"0.3.1"), (JLD2, v"0.6.7"))
    packages = Dict{String,Any}()
    for (mod, expected) in versions
        info = dependencies[Base.PkgId(mod).uuid]
        Base.pkgversion(mod) == info.version == expected ||
            error("Unexpected loaded version for $(nameof(mod))")
        realpath(pkgdir(mod)) == realpath(info.source) ||
            error("Loaded source and active environment disagree for $(nameof(mod))")
        # Hash actual package bytes instead of trusting Manifest metadata alone.
        actual_tree = bytes2hex(Pkg.GitTools.tree_hash(pkgdir(mod)))
        actual_tree == info.tree_hash || error("Modified source tree for $(nameof(mod))")
        if mod === ClusterExpansions
            info.git_revision == CLUSTER_REVISION && actual_tree == CLUSTER_TREE ||
                error("ClusterExpansions is not the pinned reconstruction revision")
        end
        packages[string(nameof(mod))] = (; version=string(info.version),
            tree_sha1=actual_tree, repository_revision=something(info.git_revision, "registry"))
    end
    return packages
end

function exciton_CFT_operators(t, V, μ₊, μ₋; Vₑ = 0.0, Vₕ = 0.0, V₄ = 0.0,
        particle_symmetry = U1Irrep, spin_symmetry = U1Irrep, T = BigFloat,
        loop_space = Vect[fℤ₂](0 => 4, 1 => 4), kwargs...)
    pspace = HubbardOperators.hubbard_space(particle_symmetry, spin_symmetry)
    σᵘ = HubbardOperators.u_num(T, particle_symmetry, spin_symmetry) - id(pspace) / 2
    σᵈ = HubbardOperators.d_num(T, particle_symmetry, spin_symmetry) - id(pspace) / 2
    P = σᵘ * σᵈ                  # on-site "polarization" σᵘσᵈ

    @tensor σσᵘ[-1 -2; -3 -4] := σᵘ[-1; -3] * σᵘ[-2; -4]
    @tensor σσᵈ[-1 -2; -3 -4] := σᵈ[-1; -3] * σᵈ[-2; -4]
    @tensor PP[-1 -2; -3 -4] := P[-1; -3] * P[-2; -4]

    u_hop = HubbardOperators.u_plus_u_min(T, particle_symmetry, spin_symmetry) - HubbardOperators.u_min_u_plus(T, particle_symmetry, spin_symmetry)
    d_hop = HubbardOperators.d_plus_d_min(T, particle_symmetry, spin_symmetry) - HubbardOperators.d_min_d_plus(T, particle_symmetry, spin_symmetry)

    twosite_op = T(-t) * u_hop + T(t) * d_hop + T(Vₑ) * σσᵘ + T(Vₕ) * σσᵈ + T(V₄) * PP

    onesite_op = T(V) * P +
                 T(-μ₊) * (HubbardOperators.e_num(T, particle_symmetry, spin_symmetry) - id(pspace)) +
                 T(-μ₋) * (HubbardOperators.u_num(T, particle_symmetry, spin_symmetry) - HubbardOperators.d_num(T, particle_symmetry, spin_symmetry))

    # Same virtual spaces as exciton_insulator_operators. spaces(1) is the full 16-dimensional
    # two-site operator space, so the extra V₄ term needs no change here.
    if particle_symmetry == Trivial && spin_symmetry == Trivial
        spaces = i -> if i == 0
            Vect[fℤ₂](0 => 1)
        elseif i > 0
            Vect[fℤ₂](0 => 2*4^(2*i-1), 1 => 2*4^(2*i-1))
        else
            loop_space
        end
        envspace = χ -> Vect[fℤ₂](0 => div(χ,2), 1 => div(χ,2))
    elseif particle_symmetry == U1Irrep && spin_symmetry == U1Irrep
        spaces = i -> if i == 0
            Vect[fℤ₂ ⊠ U1Irrep ⊠ U1Irrep]((0,0,0) => 1)
        elseif i == 1
            Vect[fℤ₂ ⊠ U1Irrep ⊠ U1Irrep]((0, 0, 0)=>4, (0, 0, 1)=>1, (0, 0, -1)=>1, (1, 1, 1/2)=>2, (1, 1, -1/2)=>2, (1, -1, 1/2)=>2, (0, 2, 0)=>1, (1, -1, -1/2)=>2, (0, -2, 0)=>1)
        else
            loop_space
        end
        envspace = χ -> Vect[fℤ₂ ⊠ U1Irrep ⊠ U1Irrep]((0,0,0) => χ - 3*div(χ,4), (1,1,1//2) => div(χ,4), (1,1,-1//2) => div(χ,4), (0,2,0) => div(χ,4))
    else
        error("Invalid symmetry")
    end
    return ClusterExpansion(twosite_op, onesite_op; T, spaces, envspace, kwargs...)
end


function options(args)
    opts = Dict("mu" => "0,0.15,0.3", "D" => "12", "beta-max" => "10.0",
        "delta-beta" => "0.01", "save-every" => "1", "precision" => "256",
        "blas" => "2", "output-dir" => joinpath(ROOT, "results", "fig5-pepos"))
    for arg in args
        arg == "--help" && return nothing
        startswith(arg, "--") && occursin('=', arg) ||
            error("Use --option=value; run --help for available options")
        key, value = split(arg[3:end], '='; limit=2)
        haskey(opts, key) || error("Unknown option --$key")
        opts[key] = value
    end
    mus = parse.(Float64, split(opts["mu"], ','))
    isempty(mus) && error("Provide at least one chemical potential")
    all(isfinite, mus) && allunique(mus) || error("Chemical potentials must be finite and unique")
    D = parse(Int, opts["D"])
    beta_max = parse(Float64, opts["beta-max"])
    delta_beta = parse(Float64, opts["delta-beta"])
    save_every = parse(Int, opts["save-every"])
    precision_bits = parse(Int, opts["precision"])
    blas = parse(Int, opts["blas"])
    D > 0 && save_every > 0 && precision_bits >= 64 && blas > 0 || error("Invalid integer setting")
    isfinite(delta_beta) && delta_beta > 0 && isfinite(beta_max) && beta_max >= delta_beta ||
        error("Require 0 < delta-beta <= beta-max")
    steps = round(Int, beta_max / delta_beta)
    isapprox(steps * delta_beta, beta_max; atol=1e-10, rtol=0) ||
        error("beta-max must be a multiple of delta-beta")
    return (; mus, D, beta_max, delta_beta, save_every, precision_bits, blas,
        output_dir=abspath(opts["output-dir"]), steps)
end

filehash(path) = open(io -> bytes2hex(sha256(io)), path)
scenario(mu) = "BKT_U_4.0_h_0.5_plus_$(Float64(mu))"
filename(mu, D) = "$(scenario(mu))_D_$(D).jld2"

function generate(mu, opts)
    path = joinpath(opts.output_dir, filename(mu, opts.D))
    partial = path * ".partial"
    !ispath(path) && !ispath(partial) || error("Refusing to overwrite an existing PEPO file: $path")
    mkpath(opts.output_dir)
    parameters = (; t=1.0, V=4.0, Vₑ=0.0, Vₕ=0.0, V₄=0.0,
        μ₊=mu, μ₋=0.5, Δβ=opts.delta_beta, p=3, Dcut=opts.D,
        particle_symmetry="U1Irrep", spin_symmetry="U1Irrep")
    expected = "Particle-hole-transformed Hubbard/exciton model V=4, mu_minus=0.5. " *
        "BKT references c=1 and NS exciton x_q=q^2/8 at the transition."
    envdir = joinpath(@__DIR__, "generation")
    provenance = (; packages=verified_packages(), clusterexpansions_revision=CLUSTER_REVISION,
        supplied_generator_sha256="fbc8c0e2b6b3ff42cb06f9477ae001ba7533ccd2a1d9e42a00929596b4224f24",
        generator_sha256=filehash(@__FILE__), project_sha256=filehash(joinpath(envdir,"Project.toml")),
        manifest_sha256=filehash(joinpath(envdir,"Manifest.toml")), julia_version=string(VERSION),
        precision_bits=opts.precision_bits, julia_threads=Threads.nthreads(), blas_threads=opts.blas,
        note="Pinned reconstruction environment; the supplied attachments do not identify their original ClusterExpansions revision.")
    ce_alg = exciton_CFT_operators(1.0, 4.0, mu, 0.5;
        T=BigFloat, p=3, particle_symmetry=U1Irrep, spin_symmetry=U1Irrep)
    jldopen(partial, "w") do file
        file["parameters"] = parameters
        file["expected"] = expected
        file["provenance"] = provenance
    end
    saved_betas = Float64[]
    save_step = function (A, i)
        # time_evolve calls the observable once at i=0, including the initial CE layer.
        if i % opts.save_every == 0 || i == opts.steps - 1
            beta = round((i+1) * opts.delta_beta; digits=12)
            jldopen(partial, "a+") do file
                file["β_$(beta)"] = copy(A)
            end
            push!(saved_betas, beta)
            println("Saved mu_plus=$mu beta=$beta"); flush(stdout)
        end
        nothing
    end
    time_alg = UniformTimeEvolution(opts.delta_beta, opts.delta_beta, opts.steps-1; verbosity=1)
    trunc_alg = NoEnvTruncation(truncrank(opts.D))
    _, _, _, errors = time_evolve(ce_alg, time_alg, trunc_alg, save_step; saving=false)
    jldopen(partial, "a+") do file
        file["βs"] = saved_betas
        file["errors"] = errors
        file["complete"] = true
    end
    mv(partial, path)
    println("Completed $path")
    return path
end

function main(args=ARGS)
    opts = options(args)
    if isnothing(opts)
        println("""
Generate Fig. 5 PEPO inputs from the supplied p=3 BigFloat cluster-expansion model.

julia --project=benchmarks/fig5/generation benchmarks/fig5/generate.jl [options]

--mu=0,0.15,0.3        Chemical potentials in the exciton convention
--D=12                PEPO truncation rank cap
--beta-max=10.0        Last inverse temperature
--delta-beta=0.01      Uniform time step
--save-every=1         Checkpoint stride in time steps
--precision=256       BigFloat precision in bits
--blas=2              BLAS threads
--output-dir=PATH     Default results/fig5-pepos

Existing final or partial files are never overwritten. Interrupted outputs remain
as .jld2.partial files. Use a new output directory to restart generation.
The pinned ClusterExpansions revision is a reconstruction environment, not a
verified identification of the original manuscript's generating environment.
""")
        return
    end
    # Check every destination before beginning the first expensive scenario.
    for mu in opts.mus, suffix in ("", ".partial")
        path = joinpath(opts.output_dir, filename(mu, opts.D)) * suffix
        !ispath(path) || error("Refusing to overwrite $path")
    end
    BLAS.set_num_threads(opts.blas)
    setprecision(BigFloat, opts.precision_bits) do
        for mu in opts.mus
            generate(mu, opts)
        end
    end
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    Fig5Generate.main()
end
