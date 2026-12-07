# Included inside ThermalEvolution.
"""Select complete degenerate groups with maximal retained squared weight.

The leading group must fit and is always retained. Other groups are selected
by a 0/1 rank-budget optimization, rather than requiring a prefix of the
singular spectrum. Indices refer to the original input order. Exact zero
groups and groups straddling `atol` are excluded. This is currently used for
Abelian singular spectra, where each entry consumes one bond state.
"""
function whole_group_selection(values,cap;rtol=1e-10,atol=0.0)
    cap>0 || throw(ArgumentError("The rank cap must be positive"))
    0<=rtol<1 && isfinite(atol) && atol>=0 || throw(ArgumentError("Invalid singular-value tolerance"))
    s=Float64.(abs.(collect(values)))
    !isempty(s) && all(isfinite,s) || throw(ArgumentError("Invalid singular spectrum"))
    order=sortperm(s;rev=true,alg=MergeSort)
    groups=Vector{Int}[]
    for index in order
        if isempty(groups) || abs(s[index]-s[last(last(groups))])>
                rtol*max(s[index],s[last(last(groups))])
            push!(groups,[index])
        else
            push!(last(groups),index)
        end
    end
    filter!(g->minimum(s[g])>atol,groups)
    isempty(groups) && throw(ArgumentError("No nonzero singular group survives the cutoff"))
    first_group=first(groups)
    length(first_group)<=cap || throw(ArgumentError("The leading degenerate group exceeds the rank cap"))
    # Extended precision keeps weak singlet weights from disappearing when
    # added to an O(1) leading weight. Tensor arithmetic remains Float64.
    scores=fill(BigFloat(-Inf),cap+1)
    choices=Union{Nothing,Vector{Int}}[nothing for _ in 0:cap]
    leading=length(first_group)
    scores[leading+1]=sum(x->BigFloat(x)^2,s[first_group])
    choices[leading+1]=copy(first_group)
    for group in Iterators.drop(groups,1)
        weight=length(group)
        weight>cap && continue
        benefit=sum(x->BigFloat(x)^2,s[group])
        for used in cap-weight:-1:0
            isnothing(choices[used+1]) && continue
            candidate=scores[used+1]+benefit
            if candidate>scores[used+weight+1]
                scores[used+weight+1]=candidate
                choices[used+weight+1]=vcat(choices[used+1],group)
            end
        end
    end
    best=argmax(i->(scores[i],i),eachindex(scores))
    return sort!(choices[best]::Vector{Int})
end

"""SVD with an Abelian rank cap that never cuts a degenerate singular group.

Supports the reversed bond orientation used by native LoopTNR. Selection
depends only on singular values, so unitary changes of virtual basis cannot
choose a different vector inside an incomplete degenerate subspace.
"""
function whole_group_svd(T,cap;rtol=1e-10,cutoff=0.0,reversed=false)
    # LAPACK's explicit driver requires strided matrix blocks.
    T isa DiagonalTensorMap && (T=convert(TensorMap,T))
    U,S,Vt,_=reversed ? TNRKit.svd_reversed(T;trunc=notrunc(),
        alg=TNRKit.MatrixAlgebraKit.LAPACK_QRIteration()) :
        svd_trunc(T;trunc=notrunc(),alg=TNRKit.MatrixAlgebraKit.LAPACK_QRIteration())
    all(dim(c)==1 for (c,_) in blocks(S)) ||
        throw(ArgumentError("Whole-group rank budgets currently require Abelian sectors"))
    entries=[(;sector=c,index=j,value=b[j,j]) for (c,b) in blocks(S) for j in axes(b,1)]
    selected=whole_group_selection(getproperty.(entries,:value),cap;rtol,atol=cutoff)
    old=domain(S)[1]
    counts=Dict(c=>count(i->entries[i].sector==c,selected) for c in sectors(old))
    dims=[(isdual(old) ? dual(c) : c)=>n for (c,n) in counts if n>0]
    retained=typeof(old)(dims;dual=isdual(old))
    embedding=zeros(eltype(U),old←retained)
    singulars=DiagonalTensorMap(zeros(scalartype(S),dim(retained)),retained)
    positions=Dict(c=>0 for c in sectors(retained))
    for i in selected
        entry=entries[i]
        j=positions[entry.sector]+=1
        block(embedding,entry.sector)[entry.index,j]=1
        block(singulars,entry.sector)[j,j]=entry.value
    end
    return U*embedding,singulars,embedding'*Vt
end

function whole_group_projectors(R1,R2,cap;rtol=1e-10,cutoff=1e-16)
    left,singulars,right=whole_group_svd(R1*R2,cap;rtol,cutoff)
    root=sqrt(singulars)
    P=R2*right'/root
    Q=left'*R1
    Q=adjoint(adjoint(Q)/adjoint(root))
    return P,Q
end
