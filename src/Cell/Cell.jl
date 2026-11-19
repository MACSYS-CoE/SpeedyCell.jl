"""
    SpeedyCell.Cell

One syn3A cell of the hybrid CME–ODE model, in memory: the CME on
`CME` (exact SSA, rates updated each minute), the metabolism on `ODE`, and
the reference's coupling between them: the 1 s hook at LM's event times, the ODE span,
the count↔concentration write-back with its cost counters and surface-area update, and
the discarded first minute.
"""
module Cell

using Printf: @sprintf
using ..SSA: SSA, load_lm_export, rng_key
using ..CME
using ..ODE
using ..ODE: ODE_IDS, make_problem
using OrdinaryDiffEqBDF: FBDF, solve
using LinearSolve: KLUFactorization
import SciMLBase

export WriteBack, writeback!, lipid_sa!, cell_volume, ode_span, ode_step, ode_solve
export CellModel, initial_counts, CellRun, Timings, measured, run_cell, PRECISIONS
export Params, param_names, param_defaults, collapse_stop
export CellStat, run_cells, model_copies, same_output, output_digest, current_cpu, numa_node, pin_threads, allowed_cpus

include("writeback.jl")
include("hook.jl")
include("run.jl")
include("params.jl")

end
