"""
    SpeedyCell.CME

The syn3A CME (gene expression), in memory: the minute-boundary rate-constant update
(`RateRules`, `RateTemplate`), and restartable SSA segments on `SSA`.
"""
module CME

using ..Nodes: Op, Num, OPS, CONST, COUNT, MIN, MAX, SELECT_GT, parse_literal, gt, nary, unary, binary
using ..SSA

export RateRules, nrules, evaluate_rates!, evaluate_rates, RateTemplate, cme_constants
export CMECell, counts, rates, update_rates!, run_segment!, run_to_hook!, restart_clock!

include("rates.jl")
include("segment.jl")
include("params.jl")

end
