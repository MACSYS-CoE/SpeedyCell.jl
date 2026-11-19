"""
The syn3A CME (gene expression), in memory: the minute-boundary
rate-constant update (`RateRules`), and restartable SSA segments on `SSA`.
"""
module CME

using ..SSA

export RateRules, nrules, evaluate_rates!, evaluate_rates
export CMECell, counts, rates, update_rates!, run_segment!, run_to_hook!, restart_clock!

include("rates.jl")
include("segment.jl")
include("params.jl")

end
