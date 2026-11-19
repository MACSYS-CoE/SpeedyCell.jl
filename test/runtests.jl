# The whole suite: the ODE step against the reference's lsoda, the CME (rate updates and
# restartable segments), the coupled cell, the parameterised path and early endings.
#
#   julia -t 8 --project -e 'using Pkg; Pkg.test()'      # from the package root
#
# Use -t 8: the concurrent jac! test and the threaded-ensemble test need threads to have
# power. Each file runs in its own module, because they define top-level constants of the
# same names.

using Test

@testset "SpeedyCell" begin
    for file in ("ode.jl", "cme.jl", "cell.jl", "params.jl", "early_stop.jl")
        Base.include(Module(Symbol(file)), joinpath(@__DIR__, file))
    end
end
