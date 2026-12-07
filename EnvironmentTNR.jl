# Compatibility entry point for earlier notebooks and scripts.
isdefined(@__MODULE__, :EnvironmentTNR) || include(joinpath(@__DIR__, "src", "EnvironmentTNR.jl"))
