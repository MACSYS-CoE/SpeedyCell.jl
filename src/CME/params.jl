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

"""
    cme_constants(dir) -> Dict{String,Float64}

Each named CME constant's published value, from `dir/cme_constants.csv`
(`data/model/params/`).
"""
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
    rules, pslots = compile_rate_rules(joinpath(dir, "nodes.csv"), joinpath(dir, "rate_rules.csv"),
                                       species; param_values=values)
    return RateTemplate(rules, pslots)
end

"""
    RateRules(template, values)

`template`'s program with each named constant set to `values[name]` (every name), and
a workspace of its own.
"""
function RateRules(t::RateTemplate, values::AbstractDict{<:AbstractString,<:Real})
    r = t.rules
    lit = copy(r.lit)
    for (name, slots) in t.pslots
        lit[slots] .= Float64(values[name])
    end
    return RateRules(r.op, r.aptr, r.arg, lit, r.roots, similar(r.vals), r.nspecies)
end
