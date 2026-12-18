using Literate

function render_notebook(destination; execute=true)
    destination = abspath(destination)
    return Literate.notebook(joinpath(@__DIR__, "notebook.jl"), destination;
        name="hubbard_fig5", execute, credit=false,
        preprocess=text -> replace(text, "@FIG5_DIR@" => repr(relpath(@__DIR__, destination))))
end

if abspath(PROGRAM_FILE) == @__FILE__
    if ARGS == ["--source"]
        render_notebook(@__DIR__; execute=false)
    elseif isempty(ARGS)
        render_notebook(joinpath(@__DIR__, "..", "..", "output", "notebooks"))
    else
        error("Use render_notebook.jl [--source]")
    end
end
