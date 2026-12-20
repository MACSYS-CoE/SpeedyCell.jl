# Counter-based Philox4x32-10 (Salmon et al. 2011, Random123). A pure function of
# (counter, key), so there is no per-thread RNG state.
#
# Stream layout: key = (seed, trajectory); counter = (event_lo, event_hi, 0, 0). One
# call per SSA event gives four words: (w1, w2) build the waiting-time uniform and
# (w3, w4) the channel-choice uniform. Float32 uses only w1 and w3, Float64 adds w2
# and w4 as low bits, so arms of different precision draw paired uniforms.

const PHILOX_M0 = 0xD2511F53
const PHILOX_M1 = 0xCD9E8D57
const PHILOX_W0 = 0x9E3779B9
const PHILOX_W1 = 0xBB67AE85

@inline function mulhilo(a::UInt32, b::UInt32)
    p = UInt64(a) * UInt64(b)
    return (p >> 32) % UInt32, p % UInt32
end

@inline function philox_round(c::NTuple{4,UInt32}, k0::UInt32, k1::UInt32)
    hi0, lo0 = mulhilo(PHILOX_M0, c[1])
    hi1, lo1 = mulhilo(PHILOX_M1, c[3])
    return (hi1 ⊻ c[2] ⊻ k0, lo1, hi0 ⊻ c[4] ⊻ k1, lo0)
end

"""
    philox4x32(ctr::NTuple{4,UInt32}, key::NTuple{2,UInt32})

Philox4x32 with 10 rounds: four pseudo-random `UInt32` words from a counter and key.
"""
@inline function philox4x32(ctr::NTuple{4,UInt32}, key::NTuple{2,UInt32})
    k0, k1 = key
    c = philox_round(ctr, k0, k1)
    for _ in 2:10
        k0 += PHILOX_W0
        k1 += PHILOX_W1
        c = philox_round(c, k0, k1)
    end
    return c
end

"""
    uniform(T, w1, w2)

A uniform variate on `[0, 1)` in `T` from raw Philox words (never a 16-bit
uniform):
- `Float32`: `w1·2⁻³²` exactly when `w1 < 2²⁴`, otherwise the top 24 bits of `w1`
  times 2⁻²⁴. Small `u` keep the full 2⁻³² resolution.
- `Float64`: 53 bits, the top 32 from `w1` and the next 21 from `w2`, times 2⁻⁵³.
"""
@inline uniform(::Type{Float32}, w1::UInt32, w2::UInt32) =
    ifelse(w1 < 0x01000000, Float32(w1) * Float32(2.0^-32), Float32(w1 >> 8) * Float32(2.0^-24))
@inline uniform(::Type{Float64}, w1::UInt32, w2::UInt32) =
    Float64((UInt64(w1) << 21) ⊻ UInt64(w2 >> 11)) * 2.0^-53

# The smallest positive value `uniform(T, …)` can return, halved: the guard for u = 0
# in τ = −ln(u)/a₀.
@inline uniform_floor(::Type{Float32}) = Float32(2.0^-33)
@inline uniform_floor(::Type{Float64}) = 2.0^-54

"""
    event_uniforms(T, key, event)

The waiting-time and channel-choice uniforms in `T` for SSA event `event` (0-based) of
the trajectory keyed by `key`. The waiting-time uniform is never zero.
"""
@inline function event_uniforms(::Type{T}, key::NTuple{2,UInt32}, event::UInt64) where {T}
    w = philox4x32((event % UInt32, (event >> 32) % UInt32, 0x00000000, 0x00000000), key)
    u1 = max(uniform(T, w[1], w[2]), uniform_floor(T))
    u2 = uniform(T, w[3], w[4])
    return u1, u2
end

"""
    rng_key(seed, trajectory) -> NTuple{2,UInt32}

Build a Philox key from a non-negative 32-bit `seed` and `trajectory` identifier.
"""
rng_key(seed::Integer, trajectory::Integer) = (UInt32(seed), UInt32(trajectory))
