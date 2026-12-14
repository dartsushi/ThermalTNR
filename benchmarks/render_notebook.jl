# Build the IJulia notebook from the editable Julia source. Literate also
# executes the cells and captures their inline figures without starting Jupyter.
using Literate

function render_notebook(directory; execute=true)
    destination = abspath(directory)
    source = joinpath(@__DIR__, "prl_figures.jl")
    # Keep exported notebooks runnable when the output is outside the checkout.
    location = repr(relpath(@__DIR__, destination))
    return Literate.notebook(source, destination; execute, credit=false,
        preprocess=text -> replace(text, "@BENCHMARK_DIR@" => location))
end

if abspath(PROGRAM_FILE) == @__FILE__
    if ARGS == ["--source"]
        render_notebook(@__DIR__; execute=false)
    elseif isempty(ARGS)
        output = get(ENV, "THERMALTNR_OUTPUT_DIR", joinpath(dirname(@__DIR__), "output"))
        render_notebook(joinpath(output, "notebooks"))
    else
        error("Use render_notebook.jl [--source]")
    end
end
