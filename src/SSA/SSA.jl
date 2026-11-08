"""
    SpeedyCell.SSA

The exact stochastic simulation algorithm (SSA) that the CME runs on: reaction
networks, the counter-based Philox stream, the Lattice Microbes export reader and the
blocked direct method on one trajectory.

Copied from LowPrecSSA (Tom Kimpson, at commit cb0abb6), keeping only what SpeedyCell
uses. The arithmetic is LowPrecSSA's unchanged, so a trajectory is bit-identical to
that package's `BlockedMethod` trajectory with the same key and precisions.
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
