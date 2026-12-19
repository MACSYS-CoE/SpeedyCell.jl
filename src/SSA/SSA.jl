"""
    SpeedyCell.SSA

The exact stochastic simulation algorithm (SSA) that the CME runs on: mass-action
reaction networks, the counter-based Philox stream, the Lattice Microbes export reader,
and the blocked direct method on one trajectory.
"""
module SSA

export Reaction, Network, nreactions, nspecies, with_precision, propensity, dependents
export Model, load_lm_export, rng_key
export BlockedMethod, simulate_blocked

include("rng.jl")
include("network.jl")
include("model.jl")
include("blocked.jl")
include("io.jl")

end
