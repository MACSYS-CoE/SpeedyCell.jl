# Mass-action reaction networks as flat CSR arrays.

"""
    Reaction(; reactants=[], products=[], rate)

One mass-action reaction for building a [`Network`](@ref). `reactants` and `products` are
`species => coefficient` pairs (1-based species). Propensity is
`rate · Π binomial(x_s, coefficient)`.
"""
Base.@kwdef struct Reaction
    reactants::Vector{Pair{Int,Int}} = Pair{Int,Int}[]
    products::Vector{Pair{Int,Int}} = Pair{Int,Int}[]
    rate::Float64
end

"""
    Network{T}

A mass-action reaction network with rate constants in `T`, held as CSR arrays:
- `rate[j]`: the rate constant of reaction `j`.
- Reactants `rspec[rptr[j]:rptr[j+1]-1]` with orders `rorder`.
- Net change `nspec[nptr[j]:nptr[j+1]-1]` by `ndelta`, zero entries dropped.
- Dependents `dlist[dptr[j]:dptr[j+1]-1]`: every reaction whose propensity reads a species
  that reaction `j` changes, in increasing order.
"""
struct Network{T,VI<:AbstractVector{Int32},VT<:AbstractVector{T}}
    nspecies::Int32
    rate::VT
    rptr::VI
    rspec::VI
    rorder::VI
    nptr::VI
    nspec::VI
    ndelta::VI
    dptr::VI
    dlist::VI
end

"""Number of reactions in `net`."""
nreactions(net::Network) = length(net.rate)

"""Number of species in `net`."""
nspecies(net::Network) = Int(net.nspecies)

# CSR pointer array from per-row lengths.
csr_ptr(lengths) = Int32.(cumsum([1; lengths]))

function Network(reactions::AbstractVector{Reaction}, nspecies::Integer)
    nspecies >= 0 || throw(ArgumentError("nspecies must be ≥ 0, not $nspecies"))
    inputs = map(reactions) do r
        merged = Dict{Int,Int}()
        for (s, c) in r.reactants
            merged[s] = get(merged, s, 0) + c
        end
        all(c -> 1 <= c <= 3, values(merged)) ||
            throw(ArgumentError("mass-action reactant orders must be 1–3"))
        sort!(collect(merged))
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

    return Network{Float64,Vector{Int32},Vector{Float64}}(
        Int32(nspecies), [r.rate for r in reactions],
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
    Network{T,typeof(net.rptr),Vector{T}}(
        net.nspecies, T.(scale .* net.rate), net.rptr, net.rspec, net.rorder,
        net.nptr, net.nspec, net.ndelta, net.dptr, net.dlist)

"""Reaction indices whose propensity depends on a species changed by reaction `j`."""
dependents(net::Network, j) = net.dlist[net.dptr[j]:(net.dptr[j+1]-1)]

# binomial(x, r) for r ∈ 1:3, exact in integers (zero when x < r, including x < 0).
@inline function binomial_count(x::Int32, r::Int32)
    x < r && return Int64(0)
    xi = Int64(x)
    r == Int32(1) && return xi
    r == Int32(2) && return xi * (xi - 1) ÷ 2
    return xi * (xi - 1) * (xi - 2) ÷ 6
end

"""
    propensity(net::Network{T}, X, j) -> T

Propensity of reaction `j` for species counts `X`. The combinatorial count is exact in
integers. The arithmetic runs in at least `Float32` and rounds once to `T`.
"""
Base.@propagate_inbounds function propensity(net::Network{T}, X::AbstractVector{Int32}, j::Integer) where {T}
    Tc = promote_type(T, Float32)
    h = Int64(1)
    for q in net.rptr[j]:(net.rptr[j+1]-Int32(1))
        h *= binomial_count(X[net.rspec[q]], net.rorder[q])
    end
    return T(Tc(net.rate[j]) * Tc(h))
end
