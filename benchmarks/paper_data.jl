"""Read and check the measured Ising and six-vertex paper data, independently of the solvers."""
module PaperData

using SHA
import JSON

const DATA = @__DIR__
const ROOT = dirname(DATA)
const TABLE_METHODS = ("TRG", "GTRG", "CTM", "Loop-TNR", "GlobalTNR")
const SWEEP_METHODS = ("TRG", "BTRG", "HOTRG", "CTM", "Loop-TNR", "GlobalTNR")
const RATIOS = (994:2:1006) ./ 1000
const ALPHAS = [0, 0.25, 0.5, 1, 2, 4, 6, 8, 10, 12, 16, 24, 32]
const BETA_C = log1p(sqrt(2)) / 2
const INTEGER_COLUMNS = (:chi, :chi_env, :vertices_per_input, :iterations, :max_dimension,
    :steps, :opt_maxiter, :ctm_maxiter, :opt_unconverged, :ctm_unconverged,
    :julia_threads, :blas_threads, :rg_step, :z2_charge, :level_in_sector)

require(ok, message) = ok === true || throw(ArgumentError(message))

"""Read a benchmark TSV as named tuples with numbers and Julia's `missing` value."""
function read_tsv(path)
    open(path) do io
        columns = Tuple(Symbol.(split(readline(io), '\t')))
        require(!isempty(columns) && allunique(columns) && Symbol("") ∉ columns,
                "Invalid TSV header in $path")
        types = map(columns) do name
            name in (:model, :method, :symmetry) && return String
            return name in INTEGER_COLUMNS ? Int : Float64
        end
        return map(enumerate(eachline(io))) do (i, line)
            fields = split(line, '\t'; keepempty=true)
            require(length(fields) == length(columns) && all(!isempty, fields),
                    "Incomplete TSV row $(i+1) in $path")
            values = ntuple(length(columns)) do j
                field, T = fields[j], types[j]
                field == "missing" && return missing
                T === String && return String(field)
                value = tryparse(T, field)
                isnothing(value) && throw(ArgumentError("Invalid $(columns[j]) at $path:$(i+1)"))
                return value
            end
            return NamedTuple{columns}(values)
        end
    end
end

function check_errors(r)
    require(all(x -> x isa Real && isfinite(x), (r.free_energy, r.exact, r.abs_error, r.rel_error)),
            "Nonfinite free-energy record")
    signed = r.free_energy - r.exact
    require(isapprox(r.abs_error, abs(signed); rtol=1e-8, atol=2e-15),
            "Stored absolute error disagrees with the free energy")
    require(isapprox(r.rel_error, r.abs_error / abs(r.exact); rtol=1e-8, atol=2e-15),
            "Stored relative error disagrees with the free energy")
    if hasproperty(r, :signed_error)
        require(isapprox(r.signed_error, signed; rtol=1e-8, atol=2e-15),
                "Stored signed error disagrees with the free energy")
    end
    require((r.julia_threads, r.blas_threads) == (8, 1), "Expected eight Julia threads and one BLAS thread")
end

comparison_key(r) = (r.model, r.method, r.T_over_Tc)

"""Index paper solves by (model, method, T/Tc). A fresh reference run can be partial."""
function comparison_points(rows; complete=true)
    expected = Set{Tuple{String,String,Union{Float64,Missing}}}(
        ("Ising", method, ratio) for method in SWEEP_METHODS for ratio in RATIOS)
    for method in TABLE_METHODS
        push!(expected, ("Ising", method, 1.0), ("Square ice", method, missing))
    end
    points = Dict(comparison_key(r) => r for r in rows)
    require(length(points) == length(rows), "Duplicate model/method/temperature record")
    require(issubset(keys(points), expected) && (!complete || length(points) == length(expected)),
            "The benchmark does not contain the requested paper points")
    for (key, r) in points
        check_errors(r)
        ising = r.model == "Ising"
        require(r.chi == 16 && 0 < r.max_dimension <= 16, "Incorrect bond dimension at $key")
        require(r.symmetry == (ising ? "Z2Irrep" : "CU1Irrep"), "Unexpected symmetry at $key")
        beta = ising ? BETA_C / r.T_over_Tc : 1.0
        require(isapprox(r.beta, beta; rtol=1e-13) && isapprox(r.T, inv(beta); rtol=1e-13),
                "Incorrect temperature at $key")
        if r.method in ("GlobalTNR", "Loop-TNR")
            require(r.alpha == (r.method == "GlobalTNR" ? 10 : 0), "Incorrect environment weight at $key")
        end
        require(r.vertices_per_input == (ising ? 1 : 4), "Incorrect number of vertices at $key")
        if !ising
            require(isapprox(r.exact, -1.5log(4/3); atol=1e-14), "Incorrect Lieb reference free energy")
        end
    end
    return points
end

function check_flow(r; chi, sweeps)
    check_errors(r)
    require(isapprox(r.beta, BETA_C; rtol=1e-13), "Incorrect critical Ising temperature")
    require((r.chi, r.chi_env) == (chi, iszero(r.alpha) ? 0 : chi), "Incorrect flow bond dimensions")
    require((r.steps, r.opt_maxiter, r.ctm_maxiter) == (40, 600, sweeps), "Incorrect flow solver budgets")
    require((r.gradtol, r.ctm_tol) == (5e-8, 1e-7), "Incorrect flow solver tolerances")
end

function alpha_scan(rows)
    ordered = sort(rows; by=r -> r.alpha)
    require([r.alpha for r in ordered] == ALPHAS, "Expected exactly one measurement at each of the 13 weights")
    foreach(r -> check_flow(r; chi=16, sweeps=160), ordered)
    return ordered
end

strip_ratio(r) = hypot(r.lambda4_over_lambda2_re, r.lambda4_over_lambda2_im)

function check_spectrum(rows; chi=24)
    groups = Dict{Tuple{Int,Int},Vector{eltype(rows)}}()
    for r in rows
        require(r.alpha == 10 && r.chi == r.chi_env == chi, "Incorrect manuscript CFT settings")
        require(1 <= r.rg_step <= 40 && r.z2_charge in (0, 1), "Unexpected RG step or Z2 sector")
        require(0 <= r.eigen_residual <= 1e-9, "Unresolved CFT eigenvalue")
        push!(get!(Vector{eltype(rows)}, groups, (r.rg_step, r.z2_charge)), r)
    end
    require(length(groups) == 80, "Expected both Z2 sectors at each of 40 RG steps")
    for step in 1:40
        even = groups[(step, 0)]
        vacuum = strip_ratio(argmin(r -> r.level_in_sector, even))
        require(isfinite(vacuum) && vacuum > 0, "Missing CFT vacuum at step $step")
        central = -12/π * log(vacuum)
        for charge in (0, 1)
            modes = sort(groups[(step, charge)]; by=r -> r.level_in_sector)
            require(length(modes) <= 25 && [r.level_in_sector for r in modes] == 1:length(modes),
                    "Repeated or missing CFT levels at step $step")
            previous = -Inf
            for r in modes
                ratio = strip_ratio(r) / vacuum
                require(isfinite(ratio) && ratio > 0, "Invalid CFT eigenvalue at step $step")
                delta = -log(ratio) / π
                require(isapprox(r.central_charge, central; atol=2e-11, rtol=1e-9),
                        "CFT central charge disagrees with strip normalization at step $step")
                require(isapprox(r.delta, delta; atol=2e-11, rtol=1e-9) && delta >= previous-1e-11,
                        "CFT dimension disagrees with the ordered transfer spectrum at step $step")
                previous = delta
            end
        end
    end
    return rows
end

function check_hashes()
    hashes = JSON.parsefile(joinpath(DATA, "paper_data_sha256.json"))
    inputs = ("free_energy_comparison.tsv", "ising_alpha.tsv", "ising_fig2_chi24.tsv", "ising_fig2_chi24_run.tsv")
    require(Set(keys(hashes)) == Set("benchmarks/" * file for file in inputs),
            "The paper hash record must cover all four manuscript inputs")
    for (name, expected) in hashes
        require(bytes2hex(open(sha256, joinpath(ROOT, name))) == expected, "Scientific input changed: $name")
    end
    return length(hashes)
end

function load_spectrum(dir; chi=24, sweeps=160)
    stem = chi == 16 && sweeps == 160 ? "ising_fig2_spectrum" : "ising_fig2_chi$chi"
    sweeps == 160 || (stem *= "_sweeps$sweeps")
    path = joinpath(dir, stem * ".tsv")
    archive = joinpath(ROOT, "archive", "convergence", stem * ".tsv")
    archived = realpath(dir) == realpath(DATA) && !isfile(path) && isfile(archive)
    archived && (path = archive)
    rows = read_tsv(path)
    # The archived chi=16 file contains both the alpha=1 and alpha=10 flows.
    if archived && chi == 16
        rows = filter(r -> r.alpha == 10, rows)
    else
        metadata = read_tsv(joinpath(dirname(path), stem * "_run.tsv"))
        require(length(metadata) == 1 && only(metadata).alpha == 10, "Expected one alpha=10 CFT run")
        check_flow(only(metadata); chi, sweeps)
    end
    return check_spectrum(rows; chi)
end

function load_paper(dir=DATA; chi=24, sweeps=160)
    points = comparison_points(read_tsv(joinpath(dir, "free_energy_comparison.tsv")))
    alpha = alpha_scan(read_tsv(joinpath(dir, "ising_alpha.tsv")))
    spectrum = load_spectrum(dir; chi, sweeps)
    counts = Dict("comparison_points" => length(points), "alpha_points" => length(alpha),
                  "cft_modes" => length(spectrum))
    realpath(dir) == realpath(DATA) && (counts["unchanged_inputs"] = check_hashes())
    return (; points, alpha, spectrum, counts)
end

function compare_reference(dir)
    check_hashes()
    reference = comparison_points(read_tsv(joinpath(DATA, "free_energy_comparison.tsv")))
    rows = read_tsv(joinpath(dir, "free_energy_comparison.tsv"))
    require(!isempty(rows), "There are no fresh calculations to compare")
    comparison_points(rows; complete=false)
    return map(rows) do r
        key = comparison_key(r)
        difference = abs(r.free_energy - reference[key].free_energy)
        tolerance = r.model == "Ising" ? 5e-11 : 5e-9
        require(difference <= tolerance, "Fresh free energy differs at $key: $difference > $tolerance")
        (; r.model, r.method, ratio=r.T_over_Tc, free_energy_difference=difference, tolerance)
    end
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    command, directory = ARGS
    result = if command == "validate"
        PaperData.load_paper(directory).counts
    elseif command == "compare"
        PaperData.compare_reference(directory)
    else
        error("Use validate or compare followed by a data directory")
    end
    println(PaperData.JSON.json(result; pretty=2))
end
