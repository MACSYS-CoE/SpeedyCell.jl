# Load a CME network exported from Lattice Microbes (the format of data/model/cme/).

"""
    load_lm_export(dir; name=basename(dir)) -> Model

Read `species.csv` and `reactions.csv` from `dir`. LM types 0–3 map to mass action of
order 0, 1, 1 + 1 and 2 (self), with LM's propensities k, k·x, k·x·y and k·x(x−1)/2,
which are this package's binomial convention. Each reaction's products are its net
change plus its reactants, so the network's net change is LM's exactly.
"""
function load_lm_export(dir::AbstractString; name::AbstractString=basename(normpath(dir)))
    species = String[]
    x0 = Int32[]
    for (k, line) in enumerate(Iterators.drop(eachline(joinpath(dir, "species.csv")), 1))
        idx, nm, count = split(line, ',')
        parse(Int, idx) == k || error("species.csv is not in index order at line $(k + 1)")
        push!(species, nm)
        push!(x0, parse(Int32, count))
    end
    reactions = Reaction[]
    for (k, line) in enumerate(Iterators.drop(eachline(joinpath(dir, "reactions.csv")), 1))
        idx, lm_type, rate, reac, stoich = split(line, ','; limit=5)
        parse(Int, idx) == k || error("reactions.csv is not in index order at line $(k + 1)")
        reactants = Dict{Int,Int}()
        if lm_type == "3"
            s, two = split(reac, '*')
            two == "2" || error("bad second-order self reactant $reac")
            reactants[parse(Int, s)] = 2
        elseif lm_type in ("1", "2")
            for s in split(reac, ';')
                reactants[parse(Int, s)] = get(reactants, parse(Int, s), 0) + 1
            end
            length(reactants) == parse(Int, lm_type) || error("reaction $k: type $lm_type with reactants $reac")
        else
            lm_type == "0" && isempty(reac) || error("reaction $k: unsupported LM type $lm_type")
        end
        products = copy(reactants)
        for pair in split(stoich, ';'; keepempty=false)
            s, d = parse.(Int, split(pair, ':'))
            products[s] = get(products, s, 0) + d
        end
        all(>=(0), values(products)) || error("reaction $k: negative product coefficient")
        push!(reactions, Reaction(reactants=collect(reactants),
                                  products=[s => c for (s, c) in products if c > 0],
                                  rate=parse(Float64, rate)))
    end
    return Model(name, reactions, x0, species)
end
