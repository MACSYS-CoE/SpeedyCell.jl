# The parameterised CME rate rules: the program of `data/model/params/nodes.csv`, in
# which each named kinetic constant is a leaf (op `param`) rather than a literal folded
# into its neighbours.
#
# `RateTemplate` compiles the program once, with each param leaf as a CONST instruction,
# and records the instruction slots of each name. `RateRules(template, values)` then
# copies the literals and writes each name's value into its slots, sharing the program,
# so that rules differing only in their constants are cheap to make. Evaluation is then
# exactly `evaluate_rates!`. At the published values every rate constant equals the
# published rules' bit for bit (test/params.jl).

export RateTemplate, cme_constants

"""
    cme_constants(dir) -> Dict{String,Float64}

Each named CME constant's published value, from `dir/cme_constants.csv`
(`data/model/params/`)."""
function cme_constants(dir::AbstractString)
    out = Dict{String,Float64}()
    for line in Iterators.drop(eachline(joinpath(dir, "cme_constants.csv")), 1)
        name, value, _ = split(line, ',')
        out[name] = parse(Float64, value)
    end
    return out
end

"""
    RateTemplate(dir, species, values)

The rate program of `dir` (`data/model/params/`: `nodes.csv` and `rate_rules.csv`),
compiled once for counts indexed like `species`, with each param leaf set from `values`
(a value for every name). `RateRules(template, values)` makes rules with other values.
"""
struct RateTemplate
    rules::RateRules
    pslots::Dict{String,Vector{Int32}}       # name => the CONST slots that hold its value
end

function RateTemplate(dir::AbstractString, species::AbstractVector{<:AbstractString},
                      values::AbstractDict{<:AbstractString,<:Real})
    nodes = Tuple{String,String}[]
    for (k, line) in enumerate(Iterators.drop(eachline(joinpath(dir, "nodes.csv")), 1))
        id, op, args = split(line, ','; limit=3)
        parse(Int, id) == k || error("nodes.csv is not in id order at line $(k + 1)")
        op == "param" || haskey(OPS, op) || error("unknown op $op in nodes.csv")
        push!(nodes, (String(op), String(args)))
    end
    roots = Int[]
    for (k, line) in enumerate(Iterators.drop(eachline(joinpath(dir, "rate_rules.csv")), 1))
        idx, node = split(line, ',')
        parse(Int, idx) == k || error("rate_rules.csv is not in index order at line $(k + 1)")
        push!(roots, parse(Int, node))
    end
    operands(i) = nodes[i][1] in ("const", "count", "param") ? Int[] : parse.(Int, split(nodes[i][2], ';'))

    # As `RateRules(model_dir, species)`: keep the nodes reachable from the roots (ids
    # are topological, so one descending sweep), in their topological order.
    keep = falses(length(nodes))
    keep[roots] .= true
    for i in length(nodes):-1:1
        keep[i] && (keep[operands(i)] .= true)
    end
    slot = cumsum(keep)
    sidx = Dict(s => k for (k, s) in enumerate(species))

    op, lit, args = Op[], Num[], Vector{Int}[]
    pslots = Dict{String,Vector{Int32}}()
    for i in findall(keep)
        o, a = nodes[i]
        if o == "param"
            haskey(values, a) || error("no value for named constant $a")
            push!(op, CONST)
            push!(lit, Float64(values[a]))
            push!(get!(pslots, a, Int32[]), Int32(length(op)))
        else
            push!(op, OPS[o])
            push!(lit, o == "const" ? parse_literal(a) : o == "count" ? sidx[a] : 0)
        end
        push!(args, slot[operands(i)])
    end
    keys(pslots) == keys(values) || error("named constants with no param node: $(setdiff(keys(values), keys(pslots)))")
    rules = RateRules(op, Int32.(cumsum([1; length.(args)])), Int32.(reduce(vcat, args; init=Int[])), lit,
                      Int32.(slot[roots]), Vector{Num}(undef, length(op)))
    return RateTemplate(rules, pslots)
end

"""
    RateRules(template, values)

`template`'s program with each named constant set to `values[name]` (every name), and
a workspace of its own."""
function RateRules(t::RateTemplate, values::AbstractDict{<:AbstractString,<:Real})
    r = t.rules
    lit = copy(r.lit)
    for (name, slots) in t.pslots
        lit[slots] .= Float64(values[name])
    end
    return RateRules(r.op, r.aptr, r.arg, lit, r.roots, similar(r.vals))
end
