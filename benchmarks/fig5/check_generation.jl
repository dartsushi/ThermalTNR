# Verify saved elementary layers and their native NoEnvTruncation continuation.
# Run in the isolated generation environment. This never launches a CFT scan.
module Fig5GenerationCheck

include(joinpath(@__DIR__, "generate.jl"))
using .Fig5Generate
using ClusterExpansions, TensorKit, JLD2, LinearAlgebra, SHA

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))

# WNES physical trace, including the fermionic supertrace cancellation and
# outgoing/outgoing/incoming/incoming convention used by TNRKit.pepo_to_2d.
function traced_tensor(O)
    A = BraidingStyle(sectortype(O)) == Fermionic() ? twist(O, 2) : O
    m = id(eltype(A), space(A, 1))
    @tensor T[-1 -2; -4 -3] := A[1 2; -1 -2 -3 -4] * m[2; 1]
    outgoing = Tuple(i for i in 1:2 if isdual(space(T, i)))
    incoming = Tuple(i for i in 3:4 if !isdual(space(T, i)))
    isempty(outgoing) || (T = flip(T, outgoing; inv=true))
    isempty(incoming) || (T = flip(T, incoming; inv=false))
    return T
end

function compare(A, B, beta)
    same_space = space(A) == space(B)
    relative_tensor_difference = same_space ? norm(A-B)/norm(B) : NaN
    relative_traced_difference = if same_space
        X, Y = traced_tensor(A), traced_tensor(B)
        norm(X-Y)/norm(Y)
    else
        NaN
    end
    return (; beta, same_space, norm_fresh=norm(A), norm_reference=norm(B),
        relative_tensor_difference, relative_traced_difference)
end

function options(args)
    opts = Dict("generated"=>"", "reference"=>"", "betas"=>"1,4,6.8", "blas"=>"2",
        "output-dir"=>joinpath(ROOT,"results","fig5-generator-check"))
    for arg in args
        arg == "--help" && return nothing
        startswith(arg,"--") && occursin('=',arg) || error("Use --option=value; see --help")
        key,value=split(arg[3:end],'=';limit=2)
        haskey(opts,key) || error("Unknown option --$key")
        opts[key]=value
    end
    all(!isempty(opts[k]) for k in ("generated","reference")) ||
        error("Provide --generated=PATH and --reference=PATH")
    generated,reference=abspath(opts["generated"]),abspath(opts["reference"])
    isfile(generated) && isfile(reference) || error("Both input files must exist")
    generated != reference || error("Generated and reference inputs must be different files")
    betas=sort(unique(parse.(Float64,split(opts["betas"],','))))
    !isempty(betas) && all(x->isfinite(x) && x>=0.02,betas) || error("Require finite beta >= 0.02")
    blas=parse(Int,opts["blas"])
    blas>0 || error("BLAS thread count must be positive")
    return (;generated,reference,betas,blas,output_dir=abspath(opts["output-dir"]))
end

function run_check(opts)
    packages=Fig5Generate.verified_packages()
    BLAS.set_num_threads(opts.blas)
    path=joinpath(opts.output_dir,"comparison.jld2")
    partial=path*".partial"
    table=joinpath(opts.output_dir,"comparison.tsv")
    all(!ispath(p) for p in (path,partial,table)) || error("Use a fresh output directory")
    parameters,layer,A=jldopen(opts.generated,"r") do f
        f["parameters"],f["β_0.01"],f["β_0.02"]
    end
    parameters.Δβ==0.01 || error("This check expects elementary delta-beta=0.01 layers")
    depths=round.(Int,100 .* opts.betas)
    all(isapprox.(depths ./ 100,opts.betas;atol=1e-10,rtol=0)) || error("Requested beta is off-grid")
    meta=(;packages,parameters,generated_sha256=Fig5Generate.filehash(opts.generated),
        reference_sha256=Fig5Generate.filehash(opts.reference),
        script_sha256=Fig5Generate.filehash(@__FILE__),julia_version=string(VERSION),
        julia_threads=Threads.nthreads(),blas_threads=opts.blas,
        note="Native fixed-layer NoEnvTruncation continuation from separately generated beta=0.01 and 0.02.")
    mkpath(opts.output_dir)
    jldopen(partial,"w") do f
        f["provenance"]=meta
    end
    rows=NamedTuple[]
    trunc=NoEnvTruncation(truncrank(parameters.Dcut))
    start=time()
    jldopen(opts.reference,"r") do reference
        reference["parameters"]==parameters || error("Generated/reference model parameters differ")
        for beta in union([0.01,0.02],opts.betas)
            haskey(reference,"β_$(beta)") || error("Reference has no beta=$beta")
        end
        function measure!(state,beta)
            row=compare(state,reference["β_$(beta)"],beta)
            push!(rows,row)
            jldopen(partial,"a+") do f
                f["β_$(beta)"]=copy(state)
                f["comparison_$(beta)"]=row
            end
            println(row);flush(stdout)
        end
        measure!(layer,0.01)
        measure!(A,0.02)
        for depth in 3:maximum(depths)
            # Exact body of time_evolve with the default canoc_alg=nothing:
            # fixed helper layer, native oblique truncation, Frobenius normalization.
            A,_=ClusterExpansions.approximate_state((A,layer),trunc;
                rot_invariance=trunc.rot_invariance)
            A/=norm(A)
            if depth%100==0 || depth in depths
                println("beta=",depth/100," elapsed_seconds=",time()-start);flush(stdout)
            end
            depth in depths && measure!(A,depth/100)
        end
    end
    jldopen(partial,"a+") do f
        f["complete"]=true
    end
    mv(partial,path)
    open(table,"w") do io
        println(io,join(string.(keys(first(rows))),'\t'))
        for row in rows
            println(io,join(string.(values(row)),'\t'))
        end
    end
    println("Saved $table")
    return rows
end

function main(args=ARGS)
    opts=options(args)
    if isnothing(opts)
        println("""
Check generated elementary PEPOs and continue their native thermal evolution.

julia --project=benchmarks/fig5/generation benchmarks/fig5/check_generation.jl \\
  --generated=PATH --reference=PATH [--betas=1,4,6.8] [--blas=2] [--output-dir=PATH]

The generated file must contain beta=0.01 and 0.02 from generate.jl. The
reference must contain those entries and every requested beta. Results retain
both tensors and numerical differences. A nonzero tensor difference can also
reflect a virtual gauge change; it is not by itself a physical discrepancy.
""")
        return
    end
    run_check(opts)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    Fig5GenerationCheck.main()
end
