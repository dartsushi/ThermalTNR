using Pkg; Pkg.activate(@__DIR__)
using TensorKit, TNRKit, Plots, JLD2, ProgressMeter
using LinearAlgebra, Logging, Printf

# Return the in-plane normalization AND CFT data at each LoopTNR step.
function finalize_cft!(scheme::LoopTNR)
    n = finalize!(scheme)
    messages = IOBuffer()
    cft = with_logger(SimpleLogger(messages, Logging.Warn)) do
        CFTData(scheme; shape=[√2, 2√2, 0])
    end
    warnings = String(take!(messages))
    # TNRKit currently returns a CFTData even after its nonlinear fit fails.
    valid = isfinite(cft.central_charge) && isfinite(cft.modular_parameter) &&
            !occursin("Solver did not converge", warnings)
    isempty(warnings) || print(stderr, warnings)
    return n, cft, valid
end

function to_2d(O;is_fermion::Bool = BraidingStyle(sectortype(O)) == Fermionic(), m = id(space(O)[1]),)
    # Cancel the automatic fermionic supertrace to take the ordinary trace.
    Otr = is_fermion ? twist(O, 2) : O
    @tensor opt = true O2d[-1 -2; -4 -3] := Otr[1 2; -1 -2 -3 -4] * m[2; 1]

    # Use the standard outgoing arrows [false,false,true,true]. Flip the
    # two ends of each affected bond inversely, preserving its contraction.
    output_flips = Tuple(i for i in 1:2 if isdual(space(O2d, i)))
    input_flips = Tuple(i for i in 3:4 if !isdual(space(O2d, i)))
    isempty(output_flips) || (O2d = flip(O2d, output_flips; inv=true))
    isempty(input_flips) || (O2d = flip(O2d, input_flips; inv=false))
    return O2d
end


function reorder_virtuals(tno, axes)
    return TNRKit.TNO([
        permute(tno[i, j], ((1, 2), axes))
        for i in Base.axes(tno, 1), j in Base.axes(tno, 2)
    ])
end

function step_pepo!(scheme::ThermalTNR, fixed_layer::ThermalTNR, trunc;
                    virtual_order=:WNES)
    if virtual_order == :NESW
        return TNRKit.step!(scheme, fixed_layer.T, trunc)
    elseif virtual_order == :WNES
        # W,N,E,S -> N,E,S,W. Use TensorKit permute to retain fermionic signs.
        canonical = ThermalTNR(reorder_virtuals(scheme.T, (4, 5, 6, 3)))
        canonical_layer = reorder_virtuals(fixed_layer.T, (4, 5, 6, 3))
        TNRKit.step!(canonical, canonical_layer, trunc)
        # Restore W,N,E,S for the original to_2d trace convention.
        scheme.T = reorder_virtuals(canonical.T, (6, 3, 4, 5))
        return scheme
    end
    throw(ArgumentError("virtual_order must be :WNES or :NESW"))
end


# A local graded trace can cancel in a fermionic network. A positive tensor
# norm is a stable scale; recording it still reconstructs the free energy.
function normalize_pepo!(scheme::ThermalTNR)
    log_norm_sum = 0.0
    for i in axes(scheme.T, 1), j in axes(scheme.T, 2)
        n = norm(scheme.T[i, j])
        isfinite(n) && n > 0 || error("Invalid PEPO tensor norm")
        scheme.T[i, j] /= n
        log_norm_sum += log(n)
    end
    return exp(log_norm_sum / length(scheme.T))
end

function observation_indices(β_list, β_obs; atol=1e-12, rtol=1e-10)
    atol >= 0 && rtol >= 0 || throw(ArgumentError("Matching tolerances must be nonnegative."))
    indices = Set{Int}()
    for target in β_obs
        matches = findall(β -> isapprox(β, target; atol, rtol), β_list)
        isempty(matches) && throw(ArgumentError("Observation β=$target has no matching label in β_list."))
        length(matches) == 1 || throw(ArgumentError(
            "Observation β=$target matches several labels; reduce beta_atol/beta_rtol."))
        push!(indices, only(matches))
    end
    return indices
end

function finalize_depth!(scheme::ThermalTNR; χ_xy=16, step_xy=12,
                         loop_sweeps=5, virtual_order=:WNES)
    n = normalize_pepo!(scheme)
    O = scheme.T[1, 1]
    virtual_order == :NESW && (O = permute(O, ((1, 2), (6, 3, 4, 5))))
    xy = to_2d(O)
    # Match the original contraction code's real-storage convention.
    norm(imag(xy)) < 1e-14 && (xy = real(xy))
    scheme_xy = LoopTNR(xy)
    xy_finalizer = Finalizer(finalize_cft!, Tuple{Float64, CFTData, Bool})
    history = TNRKit.run!(
        scheme_xy, truncrank(χ_xy), maxiter(step_xy),
        LoopParameters(; sweeping=maxiter(loop_sweeps), nuclear_norm=false), xy_finalizer;
        verbosity=0,
    )
    return (norm_z=n, norms_xy=first.(history),
            cft_history=getindex.(history, 2), cft_valid=getindex.(history, 3))
end

# Keep this driver separate from TNRKit.run!, which is used by LoopTNR above.
function run_thermal!(
        scheme::ThermalTNR, β_list::AbstractVector{<:Real}, β_obs;
        χ_τ=12, χ_xy=16, step_xy=12, loop_sweeps=5, virtual_order=:WNES,
        beta_atol=1e-12, beta_rtol=1e-10,
    )
    isempty(β_list) && throw(ArgumentError("β_list must include the initial-layer label."))
    all(isfinite, β_list) || throw(ArgumentError("β_list must contain finite labels."))
    all(>(0), diff(β_list)) || throw(ArgumentError("β_list must be strictly increasing."))
    virtual_order in (:WNES, :NESW) || throw(ArgumentError("Unknown virtual-leg order."))
    loop_sweeps >= 1 || throw(ArgumentError("loop_sweeps must be positive."))
    step_xy >= 1 || throw(ArgumentError("step_xy must be at least 1."))
    χ_τ >= 1 && χ_xy >= 1 || throw(ArgumentError("Bond dimensions must be positive."))

    # Validate all observations BEFORE mutating the tensor. No exact-float `in`.
    observed = observation_indices(β_list, β_obs; atol=beta_atol, rtol=beta_rtol)
    result = NamedTuple[]
    norms_z = Float64[]
    scheme_original = copy(scheme) # Preserve the original unnormalized layer.
    @showprogress for (i, β) in enumerate(β_list)
        # The incoming scheme already contains the first layer.
        if i > 1
            step_pepo!(scheme, scheme_original, truncrank(χ_τ); virtual_order)
        end
        if i in observed
            measurement = finalize_depth!(scheme; χ_xy, step_xy, loop_sweeps, virtual_order)
            push!(norms_z, measurement.norm_z)
            log_partition_per_column = sum(log, norms_z) - free_energy(measurement.norms_xy, 1.0)
            push!(result, (beta_label=β, depth=i, norms_z=copy(norms_z),
                           norms_xy=measurement.norms_xy,
                           cft_history=measurement.cft_history, cft_valid=measurement.cft_valid,
                           log_partition_per_column=log_partition_per_column))
        else
            push!(norms_z, normalize_pepo!(scheme))
        end
    end
    return result
end
