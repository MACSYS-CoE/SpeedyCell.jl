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

# One trajectory's state seen as a 1 × n matrix, so the helpers (`propensity`, `fire!`,
# `block_sum`) index it as trajectory 1.
struct OneRow{T,V<:AbstractVector{T}} <: AbstractMatrix{T}
    v::V
end
Base.size(r::OneRow) = (1, length(r.v))
Base.@propagate_inbounds Base.getindex(r::OneRow, i::Integer, j::Integer) = r.v[j]
Base.@propagate_inbounds Base.setindex!(r::OneRow, x, i::Integer, j::Integer) = (r.v[j] = x; r)

# Fire reaction j in trajectory i, then recompute its dependents' propensities.
Base.@propagate_inbounds function fire!(X, A, net, i, j)
    for p in net.nptr[j]:(net.nptr[j+1]-Int32(1))
        X[i, net.nspec[p]] += net.ndelta[p]
    end
    for p in net.dptr[j]:(net.dptr[j+1]-Int32(1))
        k = net.dlist[p]
        A[i, k] = propensity(net, X, i, k)
    end
end

# Sum of block b's propensities, in order.
Base.@propagate_inbounds function block_sum(A, i, b, B, M, ::Type{Tacc}) where {Tacc}
    s = zero(Tacc)
    for j in ((b - 1) * B + 1):min(b * B, M)
        s += Tacc(A[i, j])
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

# The waiting time and the uniforms. Returns (t_next, u2).
@inline function next_time(t, a0::Tacc, key, ev, tscale) where {Tacc}
    if a0 > zero(Tacc)
        u1, u2 = event_uniforms(Tacc, key, ev)
        return t + tscale * Float64(-log(u1) / a0), u2
    end
    return Inf, zero(Tacc)
end

# Write the observed species at every observation time before `t_next` into row `gi`
# of Y. Returns the next observation index.
Base.@propagate_inbounds function record_row!(Y, gi, X, obs, tobs, iobs, t_next)
    while iobs <= length(tobs) && tobs[iobs] < t_next
        for q in eachindex(obs)
            Y[gi, q, iobs] = X[1, obs[q]]
        end
        iobs += 1
    end
    return iobs
end

# One continuous trajectory from t = 0 with the Philox event counter at 0, observed at
# `tobs`. Returns (events, nonfinite). `CMECell`'s restartable loop (CME/segment.jl) is
# this loop with its state kept between segments; this one is the continuous run it is
# tested against.
function trajectory!(m::BlockedMethod, ws, Y, gi, net, tobs, obs, key, tscale, ::Type{Tacc}) where {Tacc}
    X, A, S, bptr, blist = ws.X, ws.A, ws.S, ws.bptr, ws.blist
    B = Int32(m.blocksize)
    @inbounds begin
        M = length(net.kind)
        nb = size(S, 2)
        for j in 1:M
            A[1, j] = propensity(net, X, 1, j)
        end
        for b in 1:nb
            S[1, b] = block_sum(A, 1, b, B, M, Tacc)
        end
        t = 0.0
        iobs = 1
        ev = UInt64(0)
        while iobs <= length(tobs)
            a0 = zero(Tacc)
            for b in 1:nb
                a0 += S[1, b]
            end
            isfinite(a0) || return ev, true
            t_next, u2 = next_time(t, a0, key, ev, tscale)
            iobs = record_row!(Y, gi, X, obs, tobs, iobs, t_next)
            iobs > length(tobs) && break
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
            fire!(X, A, net, 1, jsel)
            for p in bptr[jsel]:(bptr[jsel+1]-Int32(1))
                b = blist[p]
                S[1, b] = block_sum(A, 1, b, B, M, Tacc)
            end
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
in `Tacc`. `Y[s, k]` is species `s`'s count at `tobs[k]` (sorted, non-negative).
"""
function simulate_blocked(model::Model, blocksize::Integer; tobs, seed::Integer=1, trajectory::Integer=0,
                          Tprop::Type=Float64, Tacc::Type=Tprop)
    issorted(tobs) && all(>=(0), tobs) || throw(ArgumentError("tobs must be sorted and non-negative"))
    method = BlockedMethod(blocksize)
    net = with_precision(Tprop, model.net)
    bptr, blist = affected_blocks(net, blocksize)
    M = nreactions(net)
    ws = (; X=OneRow(copy(model.x0)), A=OneRow(zeros(Tprop, M)), S=OneRow(zeros(Tacc, cld(M, blocksize))), bptr, blist)
    obs = Int32.(1:length(model.x0))
    Y = zeros(Int32, 1, length(obs), length(tobs))
    nev, bad = trajectory!(method, ws, Y, 1, net, Float64.(collect(tobs)), obs, rng_key(seed, trajectory), 1.0, Tacc)
    bad && error("the trajectory stopped on a non-finite a₀ (an overflowed propensity)")
    return Y[1, :, :], nev
end
