# Assemble the matched bulk runs. Only common integer-layer temperatures enter.
function bulk_table(method, dt, cap)
    path = joinpath(@__DIR__, "data", "bulk_$(method)_$(dt)_$(cap).tsv")
    header, records = Iterators.peel(readlines(path))
    fields = Symbol.(split(header,'\t'))
    rows = (NamedTuple{Tuple(fields)}(Tuple(split(line,'\t'))) for line in records)
    return Dict((parse(Float64,r.beta),parse(Int,r.chi_env))=>parse(Float64,r.f) for r in rows)
end

function comparison(; cap=24, env=16, betas=(1:70)./10)
    tables = Dict((m,dt)=>bulk_table(m,dt,cap) for m in ("cluster","trotter") for dt in (0.1,0.01))
    return map(betas) do beta
        readf(m,dt) = tables[(m,dt)][(beta,env)]
        c1,t1 = readf("cluster",0.1),readf("trotter",0.1)
        c2,t2 = readf("cluster",0.01),readf("trotter",0.01)
        (; g=1.0, beta, chi_tau=cap, chi_env=env, f_cluster_0_1=c1, f_trotter_0_1=t1,
            difference_0_1=abs(c1-t1), f_cluster_0_01=c2, f_trotter_0_01=t2,
            difference_0_01=abs(c2-t2))
    end
end

function export_rows(name,rows)
    open(joinpath(@__DIR__,"data",name),"w") do io
        println(io,join(keys(first(rows)),'\t'))
        foreach(r -> println(io,join(values(r),'\t')),rows)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    export_rows("comparison.tsv",comparison())
    if "--cutoffs" in ARGS
        betas = [0.1,0.4,0.5,0.6,1.0,2.0,4.0,7.0]
        checks = [comparison(; cap,env,betas) for cap in (12,16,24,32) for env in (16,24)]
        export_rows("cutoffs.tsv",reduce(vcat,checks))
    end
end
