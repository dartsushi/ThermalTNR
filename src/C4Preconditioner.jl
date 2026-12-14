# Included in C4GlobalTNR. The ridge stabilizes the search metric only;
# it does not change either the objective or its convergence criterion.
function c4_inverse_metric(N;ridge=1e-6)
    M=(N+N')/2
    scale=norm(M)
    isfinite(scale) && scale>0 || error("Invalid C4 normal matrix")
    return inv(M+(ridge*scale)*id(eltype(M),domain(M)))
end

function c4_precondition(x,g,cache,fg;ridge=1e-6)
    if isnothing(cache[]) || cache[].x !== x
        fg(x)
    end
    current=cache[]
    inverses=map(N->c4_inverse_metric(N;ridge),current.normals)
    apply(v)=[transpose(M*transpose(t,((1,3),(2,))),((1,),(3,2)))
        for (M,t) in zip(inverses,v)]
    result=apply(g)
    if !isnothing(current.v)
        # The tied environment Jacobian has contributions from all eight
        # loop sites. Its Gauss-Newton term couples the representatives;
        # include the complete rank-one term with Sherman-Morrison.
        u=apply(current.v)
        denominator=1+current.gamma*real(sum(dot(v,ui) for (v,ui) in zip(current.v,u)))
        isfinite(denominator) && denominator>0 || error("Invalid environment preconditioner")
        correction=current.gamma*sum(dot(v,p) for (v,p) in zip(current.v,result))/denominator
        result=result-correction*u
    end
    return result
end
