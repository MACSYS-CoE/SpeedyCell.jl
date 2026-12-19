# The minute-boundary rate-constant update.
#
# `data/model/cme/rate_rules.csv` names, for each CME reaction, the node of
# `data/model/nodes.csv` that gives its rate constant from minute 2 on. `RateRules`
# compiles the nodes reachable from those roots into a flat program, once, and
# `evaluate_rates!` runs it on the counts at a minute boundary using the Python
# semantics in `Nodes`.

"""
    RateRules(model_dir, species)

The rate rules of `model_dir` (`data/model`), compiled for counts indexed like `species`
(the CME species names, in LM order). Only the nodes reachable from the rate roots are
kept, renumbered in their topological order; each instruction's arguments are slots of
earlier instructions.
"""
struct RateRules
    op::Vector{Op}
    aptr::Vector{Int32}      # arguments of instruction k: arg[aptr[k]:aptr[k+1]-1]
    arg::Vector{Int32}
    lit::Vector{Num}         # CONST: the literal; COUNT: the species index; else unused
    roots::Vector{Int32}     # the slot of each reaction's rate constant
    vals::Vector{Num}        # workspace, one value per instruction: not thread-safe, use one RateRules per task
    nspecies::Int            # minimum length of `counts` required by `evaluate_rates!`
end

# Shared DAG compiler for `RateRules` (published export) and `RateTemplate` (parameterised
# export, where `param_values` maps every named CME constant to its value).
function compile_rate_rules(nodes_path::AbstractString, rules_path::AbstractString,
                            species::AbstractVector{<:AbstractString};
                            param_values::Union{Nothing,AbstractDict{<:AbstractString,<:Real}}=nothing)
    nodes = Tuple{String,String}[]
    for (k, line) in enumerate(Iterators.drop(eachline(nodes_path), 1))
        id, op, args = split(line, ','; limit=3)
        parse(Int, id) == k || error("$nodes_path is not in id order at line $(k + 1)")
        (param_values !== nothing && op == "param") || haskey(OPS, op) ||
            error("unknown op $op in $nodes_path")
        push!(nodes, (String(op), String(args)))
    end
    roots = Int[]
    for (k, line) in enumerate(Iterators.drop(eachline(rules_path), 1))
        idx, node = split(line, ',')
        parse(Int, idx) == k || error("$rules_path is not in index order at line $(k + 1)")
        push!(roots, parse(Int, node))
    end
    operands(i) = nodes[i][1] in ("const", "count", "param") ? Int[] : parse.(Int, split(nodes[i][2], ';'))

    # Keep only nodes reachable from the roots. Ids are topological (arguments have
    # smaller ids), so one descending sweep reaches everything.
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
            haskey(param_values, a) || error("no value for named constant $a")
            push!(op, CONST)
            push!(lit, Float64(param_values[a]))
            push!(get!(pslots, a, Int32[]), Int32(length(op)))
        else
            push!(op, OPS[o])
            push!(lit, o == "const" ? parse_literal(a) : o == "count" ? sidx[a] : 0)
        end
        push!(args, slot[operands(i)])
    end
    if param_values !== nothing && keys(pslots) != keys(param_values)
        error("named constants with no param node: $(setdiff(keys(param_values), keys(pslots)))")
    end
    rules = RateRules(op, Int32.(cumsum([1; length.(args)])), Int32.(reduce(vcat, args; init=Int[])), lit,
                      Int32.(slot[roots]), Vector{Num}(undef, length(op)), length(species))
    return rules, pslots
end

RateRules(model_dir::AbstractString, species::AbstractVector{<:AbstractString}) =
    compile_rate_rules(joinpath(model_dir, "nodes.csv"), joinpath(model_dir, "cme", "rate_rules.csv"), species)[1]

"""Number of reactions whose rate constants `r` evaluates."""
nrules(r::RateRules) = length(r.roots)

"""
    evaluate_rates!(rates, rules, counts) -> rates

Fill `rates[j]` with reaction `j`'s rate constant at `counts` (the CME counts at a minute
boundary, indexed like the species `rules` was compiled for). The rules are evaluated
with their Python semantics (integers exact, everything else Float64) whatever the
element type `T` of `rates`; each rate constant is rounded to `T` once, at the end
(the reduced-precision arms; a no-op for Float64).
"""
function evaluate_rates!(rates::AbstractVector{T}, r::RateRules, counts::AbstractVector{<:Integer}) where {T<:AbstractFloat}
    length(rates) == nrules(r) ||
        throw(DimensionMismatch("rates length $(length(rates)) ≠ nrules $(nrules(r))"))
    length(counts) >= r.nspecies ||
        throw(DimensionMismatch("counts length $(length(counts)) < required $(r.nspecies)"))
    v = r.vals
    @inbounds for k in eachindex(r.op)
        o = r.op[k]
        p, q = r.aptr[k], r.aptr[k+1] - Int32(1)
        v[k] = if o == CONST
            r.lit[k]
        elseif o == COUNT
            Int(counts[r.lit[k]::Int])
        elseif o == MIN || o == MAX
            nary(o, v, r.arg, p, q)
        elseif o == SELECT_GT
            gt(v[r.arg[p]], v[r.arg[p+1]]) ? v[r.arg[p+2]] : v[r.arg[p+3]]
        elseif p == q
            unary(o, v[r.arg[p]])
        else
            binary(o, v[r.arg[p]], v[r.arg[p+1]])
        end
    end
    @inbounds for j in eachindex(rates, r.roots)
        rates[j] = T(Float64(v[r.roots[j]]))
    end
    return rates
end

"""
    evaluate_rates(rules, counts) -> Vector{Float64}

Out-of-place version of [`evaluate_rates!`](@ref), returning a new `Vector{Float64}`.
"""
evaluate_rates(r::RateRules, counts) = evaluate_rates!(Vector{Float64}(undef, nrules(r)), r, counts)
