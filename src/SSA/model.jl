"""
    Model

A reaction network paired with initial species counts (`Int32`) and species names.
"""
struct Model{N<:Network}
    name::String
    net::N
    x0::Vector{Int32}
    species::Vector{String}
    function Model(name::AbstractString, net::N, x0::AbstractVector{<:Integer},
                   species::AbstractVector{<:AbstractString}) where {N<:Network}
        ns = nspecies(net)
        length(species) == ns || throw(ArgumentError("species length $(length(species)) ≠ network nspecies $ns"))
        length(x0) == ns || throw(ArgumentError("x0 length $(length(x0)) ≠ nspecies $ns"))
        new{N}(String(name), net, Int32.(x0), String.(species))
    end
end

Model(name::AbstractString, reactions::AbstractVector{Reaction},
      x0::AbstractVector{<:Integer}, species::AbstractVector{<:AbstractString}) =
    Model(name, Network(reactions, length(species)), x0, species)
