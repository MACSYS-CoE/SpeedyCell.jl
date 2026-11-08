# Reaction networks as flat CSR arrays.

const MASS_ACTION = UInt8(0)
const HILL_REPRESSION = UInt8(1)

"""
    Reaction(; reactants=[], products=[], rate, regulator=0, hill=0, basal=0.0)

One reaction for building a [`Network`](@ref). `reactants` and `products` are
`species => coefficient` pairs (1-based species). Mass action by default, with
propensity `rate · Π binomial(x_s, coefficient)`. With `regulator > 0` the propensity is
the Hill repression `basal + rate / (1 + x_regulator^hill)`, a non-mass-action law
kept from LowPrecSSA; the syn3A network is all mass action.
"""
Base.@kwdef struct Reaction
    reactants::Vector{Pair{Int,Int}} = Pair{Int,Int}[]
    products::Vector{Pair{Int,Int}} = Pair{Int,Int}[]
    rate::Float64
    regulator::Int = 0
    hill::Int = 0
    basal::Float64 = 0.0
end

"""
    Network{T}

A reaction network with rate constants in `T`, held as CSR arrays:
- `kind[j]`: `MASS_ACTION` or `HILL_REPRESSION`.
- `rate[j]`, `basal[j]`: the rate constant, and the basal rate (Hill only, else 0).
- Propensity inputs `rspec[rptr[j]:rptr[j+1]-1]` with orders `rorder`: the reactants and
  their coefficients for mass action, or the regulator and Hill coefficient.
- Net change `nspec[nptr[j]:nptr[j+1]-1]` by `ndelta`, zero entries dropped.
- Dependents `dlist[dptr[j]:dptr[j+1]-1]`: every reaction whose propensity reads a species
  that reaction `j` changes, in increasing order.
"""
struct Network{T,VI<:AbstractVector{Int32},VT<:AbstractVector{T},VK<:AbstractVector{UInt8}}
    nspecies::Int32
    kind::VK
    rate::VT
    basal::VT
    rptr::VI
    rspec::VI
    rorder::VI
    nptr::VI
    nspec::VI
    ndelta::VI
    dptr::VI
    dlist::VI
end

nreactions(net::Network) = length(net.kind)
nspecies(net::Network) = Int(net.nspecies)

# CSR pointer array from per-row lengths.
csr_ptr(lengths) = Int32.(cumsum([1; lengths]))

function Network(reactions::AbstractVector{Reaction}, nspecies::Integer)
    inputs = map(reactions) do r
        if r.regulator > 0
            r.hill >= 1 || throw(ArgumentError("Hill repression needs hill ≥ 1"))
            [r.regulator => r.hill]
        else
            merged = Dict{Int,Int}()
            for (s, c) in r.reactants
                merged[s] = get(merged, s, 0) + c
            end
            all(c -> 1 <= c <= 3, values(merged)) ||
                throw(ArgumentError("mass-action reactant orders must be 1–3"))
            sort!(collect(merged))
        end
    end
    changes = map(reactions) do r
        delta = Dict{Int,Int}()
        for (s, c) in r.reactants
            delta[s] = get(delta, s, 0) - c
        end
        for (s, c) in r.products
            delta[s] = get(delta, s, 0) + c
        end
        sort!([s => d for (s, d) in delta if d != 0])
    end
    all(1 <= s <= nspecies for v in (inputs..., changes...) for (s, _) in v) ||
        throw(ArgumentError("species index out of range"))

    readers = [Int[] for _ in 1:nspecies]
    for (k, v) in enumerate(inputs), (s, _) in v
        push!(readers[s], k)
    end
    deps = [sort!(unique(reduce(vcat, (readers[s] for (s, _) in v); init=Int[]))) for v in changes]

    kind = [r.regulator > 0 ? HILL_REPRESSION : MASS_ACTION for r in reactions]
    return Network{Float64,Vector{Int32},Vector{Float64},Vector{UInt8}}(
        Int32(nspecies), kind, [r.rate for r in reactions], [r.basal for r in reactions],
        csr_ptr(length.(inputs)), Int32[s for v in inputs for (s, _) in v], Int32[o for v in inputs for (_, o) in v],
        csr_ptr(length.(changes)), Int32[s for v in changes for (s, _) in v], Int32[d for v in changes for (_, d) in v],
        csr_ptr(length.(deps)), Int32.(reduce(vcat, deps; init=Int[])))
end

"""
    with_precision(T, net; scale=1.0)

The same network with its rate constants multiplied by `scale` (in Float64) and
rounded to `T`.
"""
with_precision(::Type{T}, net::Network; scale::Real=1.0) where {T} =
    Network{T,typeof(net.rptr),Vector{T},typeof(net.kind)}(
        net.nspecies, net.kind, T.(scale .* net.rate), T.(scale .* net.basal), net.rptr, net.rspec, net.rorder,
        net.nptr, net.nspec, net.ndelta, net.dptr, net.dlist)

inputs(net::Network, j) = net.rspec[net.rptr[j]:(net.rptr[j+1]-1)]
dependents(net::Network, j) = net.dlist[net.dptr[j]:(net.dptr[j+1]-1)]
net_change(net::Network, j) = Dict(zip(net.nspec[net.nptr[j]:(net.nptr[j+1]-1)], net.ndelta[net.nptr[j]:(net.nptr[j+1]-1)]))

# binomial(x, r) for r ∈ 1:3, exact in integers (zero when x < r).
@inline function binomial_count(x::Int32, r::Int32)
    xi = Int64(x)
    r == Int32(1) && return xi
    r == Int32(2) && return xi * (xi - 1) ÷ 2
    return xi * (xi - 1) * (xi - 2) ÷ 6
end

"""
    propensity(net::Network{T}, X, i, j) -> T

Propensity of reaction `j` for trajectory `i`, with counts `X[i, s]`. The combinatorial
count is exact in integers. The arithmetic runs in at least Float32 and rounds once to
`T`, so a 16-bit `T` overflows only when the propensity itself exceeds its range, not
when an intermediate count does.
"""
Base.@propagate_inbounds function propensity(net::Network{T}, X, i, j) where {T}
    Tc = promote_type(T, Float32)
    p = net.rptr[j]
    if net.kind[j] == HILL_REPRESSION
        x = Tc(X[i, net.rspec[p]])
        xh = one(Tc)
        for _ in 1:net.rorder[p]
            xh *= x
        end
        return T(Tc(net.basal[j]) + Tc(net.rate[j]) / (one(Tc) + xh))
    end
    h = Int64(1)
    for q in p:(net.rptr[j+1]-Int32(1))
        h *= binomial_count(X[i, net.rspec[q]], net.rorder[q])
    end
    return T(Tc(net.rate[j]) * Tc(h))
end
