# The blocked exact SSA on one trajectory, as contiguous vectors.
#
# Precision: propensities are stored as `Tprop` (the network's rate type); a₀, partial
# sums, the selection threshold and τ are `Tacc`; time is Float64; counts are Int32.
# Uniforms are 32-bit or wider, from `event_uniforms`. Helpers run without bounds
# checks: every index comes from the network's own CSR arrays or from loop ranges over
# the arrays' sizes.

"""
    BlockedMethod(blocksize)

The direct method with two-level selection: the propensities are summed in blocks of
`blocksize`, a block is selected from the block sums, then a reaction within it. After
each event only the fired reaction's dependents' propensities are recomputed, then each
affected block's sum from scratch (no running updates, so no drift).
"""
struct BlockedMethod
    blocksize::Int
    BlockedMethod(b::Integer) = b >= 1 ? new(b) : throw(ArgumentError("blocksize must be ≥ 1"))
end

# Fire reaction j, then recompute its dependents' propensities.
Base.@propagate_inbounds function fire!(X, A, net, j)
    for p in net.nptr[j]:(net.nptr[j+1]-Int32(1))
        X[net.nspec[p]] += net.ndelta[p]
    end
    for p in net.dptr[j]:(net.dptr[j+1]-Int32(1))
        k = net.dlist[p]
        A[k] = propensity(net, X, k)
    end
end

# Sum of block b's propensities, in order.
Base.@propagate_inbounds function block_sum(A, b, B, M, ::Type{Tacc}) where {Tacc}
    s = zero(Tacc)
    for j in ((b - 1) * B + 1):min(b * B, M)
        s += Tacc(A[j])
    end
    return s
end

"""
    affected_blocks(net, blocksize) -> (bptr, blist)

CSR lists of the blocks holding each reaction's dependents.
"""
function affected_blocks(net::Network, blocksize::Integer)
    lists = [sort!(unique((Int.(dependents(net, j)) .- 1) .÷ blocksize .+ 1)) for j in 1:nreactions(net)]
    return csr_ptr(length.(lists)), Int32.(reduce(vcat, lists; init=Int[]))
end

# The waiting time and the channel-choice uniform. Returns (t_next, u2).
@inline function next_time(t::Float64, a0::Tacc, key, ev::UInt64) where {Tacc}
    if a0 > zero(Tacc)
        u1, u2 = event_uniforms(Tacc, key, ev)
        return t + Float64(-log(u1) / a0), u2
    end
    return Inf, zero(Tacc)
end

# Two-level reaction selection, firing, and affected block-sum refresh (with the
# rounding-shortfall rule: tracking the last positive block/reaction guarantees a valid
# selection even if floating-point rounding leaves `cum <= threshold`).
Base.@propagate_inbounds function step_blocked!(X, A, S, net, bptr, blist, a0::Tacc, u2::Tacc,
                                                B::Int32, M::Int, nb::Int) where {Tacc}
    threshold = u2 * a0
    cum = zero(Tacc)
    base = zero(Tacc)
    bsel = 0
    for b in 1:nb
        s = S[b]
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
        a = Tacc(A[j])
        if a > zero(Tacc)
            jsel = j
            cum += a
            cum > threshold && break
        end
    end
    fire!(X, A, net, jsel)
    for p in bptr[jsel]:(bptr[jsel+1]-Int32(1))
        b = blist[p]
        S[b] = block_sum(A, b, B, M, Tacc)
    end
    return nothing
end

# Write the observed species at every observation time before `t_next` into `Y`.
# Returns the next observation index.
Base.@propagate_inbounds function record_cols!(Y, X, obs, tobs, iobs, t_next)
    while iobs <= length(tobs) && tobs[iobs] < t_next
        for q in eachindex(obs)
            Y[q, iobs] = X[obs[q]]
        end
        iobs += 1
    end
    return iobs
end

# One continuous trajectory from t = 0 with the Philox event counter at 0, observed at
# `tobs`. Returns (events, nonfinite). `CMECell`'s restartable loop (CME/segment.jl) is
# this loop with its state kept between segments; this one is the continuous run it is
# tested against.
function trajectory!(m::BlockedMethod, ws, Y, net, tobs, obs, key, ::Type{Tacc}) where {Tacc}
    X, A, S, bptr, blist = ws.X, ws.A, ws.S, ws.bptr, ws.blist
    B = Int32(m.blocksize)
    @inbounds begin
        M = nreactions(net)
        nb = length(S)
        for j in 1:M
            A[j] = propensity(net, X, j)
        end
        for b in 1:nb
            S[b] = block_sum(A, b, B, M, Tacc)
        end
        t = 0.0
        iobs = 1
        ev = UInt64(0)
        while iobs <= length(tobs)
            a0 = zero(Tacc)
            for b in 1:nb
                a0 += S[b]
            end
            isfinite(a0) || return ev, true
            t_next, u2 = next_time(t, a0, key, ev)
            iobs = record_cols!(Y, X, obs, tobs, iobs, t_next)
            iobs > length(tobs) && break
            step_blocked!(X, A, S, net, bptr, blist, a0, u2, B, M, nb)
            t = t_next
            ev += 1
        end
        return ev, false
    end
end

"""
    simulate_blocked(model, blocksize; tobs, seed=1, trajectory=0, Tprop=Float64, Tacc=Tprop)
        -> (Y, nevents)

One continuous [`BlockedMethod`](@ref) trajectory of `model` from its initial counts,
with Philox key `rng_key(seed, trajectory)`, rate constants rounded to `Tprop` and sums
in `Tacc`. `Y[s, k]` is species `s`'s count at `tobs[k]` (sorted, finite, non-negative).
"""
function simulate_blocked(model::Model, blocksize::Integer; tobs, seed::Integer=1, trajectory::Integer=0,
                          Tprop::Type=Float64, Tacc::Type=Tprop)
    issorted(tobs) && all(t -> isfinite(t) && t >= 0, tobs) ||
        throw(ArgumentError("tobs must be sorted, finite and non-negative"))
    method = BlockedMethod(blocksize)
    net = with_precision(Tprop, model.net)
    bptr, blist = affected_blocks(net, blocksize)
    M = nreactions(net)
    ws = (; X=copy(model.x0), A=zeros(Tprop, M), S=zeros(Tacc, cld(M, blocksize)), bptr, blist)
    obs = Int32.(1:length(model.x0))
    Y = zeros(Int32, length(obs), length(tobs))
    nev, bad = trajectory!(method, ws, Y, net, Float64.(collect(tobs)), obs, rng_key(seed, trajectory), Tacc)
    bad && error("the trajectory stopped on a non-finite a₀ (an overflowed propensity)")
    return Y, nev
end
