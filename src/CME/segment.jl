# Restartable CME segments on the blocked exact SSA (`SSA`), in fp64 by default or in a
# lower precision.
#
# `SSA.trajectory!` runs each trajectory from t = 0 with its Philox event counter at 0,
# and keeps neither the final state nor the counter, so it cannot resume. `CMECell`
# therefore holds one trajectory's state itself and runs the event loop of
# `SSA.trajectory!(::BlockedMethod, ...)` on it, reusing its helpers unchanged:
# `propensity`, `fire!`, `block_sum`, `affected_blocks`, `next_time` and the Philox
# stream. A segment from the initial state is bit-identical to the continuous
# `BlockedMethod` trajectory with the same key and precisions (tested).
#
# Precision, as `SSA`'s `Tprop` and `Tacc`: the rate constants and the
# propensities are held in `Tprop`; the block sums, a₀, the uniforms and the selection
# scan run in `Tacc`. Time is Float64 in every arm. The default is Float64 for both.
#
# Restarts. Event k of a cell draws its uniforms from Philox counter k under the cell's
# key, so a draw is a pure function of (key, k, t, propensities). A segment ends at the
# first draw whose event falls after its end time; that event is not fired, and the
# counter and the time of the last fired event are kept. At the next segment:
# - if neither the counts nor the rate constants changed in between, the same counter
#   is drawn again from the same time with the same propensities, giving the same
#   event: a run cut into segments is bit-identical to one continuous run;
# - if either changed (a rate update, or counts written back by the ODE hook), the
#   pending draw is discarded: its waiting time was conditioned on the old propensities.
#   The counter moves on and the next event is drawn afresh from the boundary. This is
#   exact SSA by memorylessness, and the discarded uniforms never influence the future.

# The CPU-tuned block size for syn3A (≈ √M). It changes the speed, not the law.
const DEFAULT_BLOCKSIZE = 48

const Row{T} = SSA.OneRow{T,Vector{T}}

"""
    CMECell(model, key; blocksize=48, Tprop=Float64, Tacc=Tprop)

One cell's CME: the network of `model` (a `SSA.Model`, e.g. from
`load_lm_export`) with its own copy of the rate constants (rounded to `Tprop`), the
counts starting from `model.x0`, time 0, and the Philox stream `key`
(`rng_key(seed, cell)`). Propensities are held in `Tprop`, and summed and selected in
`Tacc`, as `SSA.trajectory!(::BlockedMethod, ...)` does.

Between segments, `counts(cell)` and `rates(cell)` may be modified in place; the next
[`run_segment!`](@ref) sees the change.
"""
mutable struct CMECell{Tprop<:AbstractFloat,Tacc<:AbstractFloat,N<:Network{Tprop}}
    const net::N
    const X::Row{Int32}             # counts
    const A::Row{Tprop}             # propensities
    const S::Row{Tacc}              # block sums
    const bptr::Vector{Int32}       # affected blocks of each reaction
    const blist::Vector{Int32}
    const B::Int32
    const key::NTuple{2,UInt32}
    t::Float64                      # time of the last fired event (or of the last redraw)
    ctr::UInt64                     # Philox counter of the next draw
    nevents::UInt64                 # events fired
    t_end::Float64                  # end of the last segment
    const X_end::Vector{Int32}      # counts and rates at the end of the last segment
    const rate_end::Vector{Tprop}
end

function CMECell(model::SSA.Model, key::NTuple{2,UInt32}; blocksize::Integer=DEFAULT_BLOCKSIZE,
                 Tprop::Type{<:AbstractFloat}=Float64, Tacc::Type{<:AbstractFloat}=Tprop)
    net = with_precision(Tprop, model.net)         # copies the rate constants, rounded to Tprop
    bptr, blist = SSA.affected_blocks(net, blocksize)
    M = nreactions(net)
    return CMECell{Tprop,Tacc,typeof(net)}(net, SSA.OneRow(copy(model.x0)), SSA.OneRow(zeros(Tprop, M)),
                                         SSA.OneRow(zeros(Tacc, cld(M, blocksize))), bptr, blist,
                                         Int32(blocksize), key, 0.0, UInt64(0), UInt64(0), 0.0, copy(model.x0),
                                         copy(net.rate))
end

"""The cell's counts (`Int32`, species order), live: writes are seen by the next segment."""
counts(c::CMECell) = c.X.v

"""The cell's rate constants (reaction order), live: writes are seen by the next segment."""
rates(c::CMECell) = c.net.rate

"""
    update_rates!(cell, rules) -> cell

The minute-boundary update: every rate constant recomputed by `rules` from the cell's
current counts, in place.
"""
update_rates!(c::CMECell, rules::RateRules) = (evaluate_rates!(rates(c), rules, counts(c)); c)

"""
    run_segment!(cell, t_end) -> cell

Advance `cell` by exact SSA to time `t_end` (absolute, ≥ the previous segment's end),
firing every event at or before `t_end`. See the restart rule at the top of this file.
"""
run_segment!(c::CMECell, t_end::Float64) = (advance!(c, t_end, Inf); c)

"""
    run_to_hook!(cell, t_hook, t_max) -> Union{Float64,Nothing}

Advance `cell` the way Lattice Microbes' `GillespieDSolver` reaches a hook: fire events
until the first one at or after `t_hook − 1e-9` (LM's test, `nextHookTime <= time+1e-9`),
fire it, and return its time. The segment then ends at that event, with no pending
draw. If no event fires before `t_max` (LM's `maxTime`), the cell runs to `t_max` and
`nothing` is returned.
"""
function run_to_hook!(c::CMECell, t_hook::Float64, t_max::Float64)
    advance!(c, t_max, t_hook - LM_HOOK_SLACK) ? c.t : nothing
end

# LM fires the hook once the event time is within this of the hook time.
const LM_HOOK_SLACK = 1e-9

"""
    restart_clock!(cell) -> cell

Start a new clock at t = 0, as each restart minute of the reference does (its LM run
starts at time 0). The pending draw is discarded: its waiting time was conditioned on
the old clock.
"""
function restart_clock!(c::CMECell)
    c.ctr += 1
    c.t = c.t_end = 0.0
    copyto!(c.X_end, c.X.v)
    copyto!(c.rate_end, c.net.rate)
    return c
end

# The event loop. Fires every event at or before `t_end`, stopping early, just after
# firing, at the first event at or after `t_stop`. Returns whether it stopped early.
function advance!(c::CMECell{Tprop,Tacc}, t_end::Float64, t_stop::Float64) where {Tprop,Tacc}
    t_end >= c.t_end || throw(ArgumentError("segment end $t_end is before the previous one, $(c.t_end)"))
    X, A, S, net, B = c.X, c.A, c.S, c.net, c.B
    if X.v != c.X_end || net.rate != c.rate_end
        c.ctr += 1                                 # discard the pending draw
        c.t = c.t_end
    end
    t, ev, nev = c.t, c.ctr, c.nevents
    stopped = false
    @inbounds begin
        M = length(net.kind)
        nb = size(S, 2)
        for j in 1:M
            A[1, j] = SSA.propensity(net, X, 1, j)
        end
        for b in 1:nb
            S[1, b] = SSA.block_sum(A, 1, b, B, M, Tacc)
        end
        while true
            a0 = zero(Tacc)
            for b in 1:nb
                a0 += S[1, b]
            end
            isfinite(a0) || error("non-finite total propensity at t = $t")
            t_next, u2 = SSA.next_time(t, a0, c.key, ev, 1.0)
            t_next > t_end && break
            # The two-level selection of `SSA.trajectory!`, with its rounding-shortfall rule.
            threshold = u2 * a0
            cum = zero(Tacc)
            base = zero(Tacc)
            bsel = 0
            for b in 1:nb
                s = S[1, b]
                if s > zero(Tacc)
                    bsel = b
                    base = cum
                    cum += s
                    cum > threshold && break
                end
            end
            cum = base
            jsel = 0
            for j in ((bsel - 1) * B + 1):min(bsel * B, M)
                a = Tacc(A[1, j])
                if a > zero(Tacc)
                    jsel = j
                    cum += a
                    cum > threshold && break
                end
            end
            SSA.fire!(X, A, net, 1, jsel)
            for p in c.bptr[jsel]:(c.bptr[jsel+1]-Int32(1))
                b = c.blist[p]
                S[1, b] = SSA.block_sum(A, 1, b, B, M, Tacc)
            end
            t = t_next
            ev += 1
            nev += 1
            if t >= t_stop
                stopped = true
                break
            end
        end
    end
    c.t, c.ctr, c.nevents, c.t_end = t, ev, nev, stopped ? t : t_end
    copyto!(c.X_end, X.v)
    copyto!(c.rate_end, net.rate)
    return stopped
end
