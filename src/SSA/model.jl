"""
    Model

A network with initial counts and species names.
"""
struct Model{N<:Network}
    name::String
    net::N
    x0::Vector{Int32}
    species::Vector{String}
end

Model(name, reactions, x0, species) = Model(name, Network(reactions, length(species)), Int32.(x0), species)
