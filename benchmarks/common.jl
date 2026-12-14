# Strict TSV input checks shared by the resumable numerical drivers.
function checked_rows(path, columns)
    if !isfile(path) || iszero(filesize(path))
        return Vector{Vector{String}}()
    end
    open(path) do io
        readline(io) == join(columns, '\t') || error("Incompatible header in $path")
        rows = Vector{Vector{String}}()
        for (i, line) in enumerate(eachline(io))
            values = String.(split(line, '\t'))
            length(values) == length(columns) || error("Incomplete TSV row $(i+1) in $path")
            push!(rows, values)
        end
        return rows
    end
end

function output_stream(f, path, columns)
    mkpath(dirname(abspath(path)))
    open(path, "a") do io
        iszero(filesize(path)) && println(io, join(columns, '\t'))
        f(io)
    end
end
