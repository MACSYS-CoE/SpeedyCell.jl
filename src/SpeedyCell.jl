"""
    SpeedyCell

The syn3A hybrid CME-ODE whole-cell model, in memory. Four submodules, in dependency
order: `SSA` (the exact stochastic simulation algorithm), `CME` (gene expression, on
`SSA`), `ODE` (metabolism, generated from `data/model/`) and `Cell` (one coupled cell).
Nothing is re-exported here: use `using SpeedyCell.Cell`, and so on.
"""
module SpeedyCell

include("Nodes.jl")
include("SSA/SSA.jl")
include("CME/CME.jl")
include("ODE/ODE.jl")
include("Cell/Cell.jl")

end
