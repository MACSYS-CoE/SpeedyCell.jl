# Runtime kinetic constants: a multiplier on each named constant of the ODE and the CME
# (`data/model/params/`), for `run_cell`'s `params`. The published values are the
# default, and with every multiplier at 1 a cell gives the published path's output bit
# for bit (test/params.jl).

const PARAMS_DIR = joinpath(MODEL_DIR, "params")
const TEMPLATE_LOCK = ReentrantLock()
const TEMPLATES = Dict{Vector{String},Tuple{RateTemplate,Dict{String,Float64}}}()

# The parameterised CME program for `m`'s species, compiled on first use and cached,
# with the CME constants' published values.
cme_template(m::CellModel) = lock(TEMPLATE_LOCK) do
    get!(TEMPLATES, copy(m.cme.species)) do   # a copy: the key must not change under the Dict
        values = cme_constants(PARAMS_DIR)
        (RateTemplate(PARAMS_DIR, m.cme.species, values), values)
    end
end

"""
    param_names() -> Vector{String}

Every named kinetic constant that `Params` can scale: the ODE's as `<reaction>.<key>`
(e.g. `"PGI.kcatF"`, in `ODE.K_NAMES` order), then the CME's by source (e.g.
`"MinCell_restart.py:rnaPolKcat"`, or `file:line:col` for an inline literal, two of them
`file:line:label`; sorted; `data/model/params/README.md`).
"""
param_names() = vcat(K_NAMES, sort!(collect(keys(cme_constants(PARAMS_DIR)))))

"""
    param_defaults() -> Dict{String,Float64}

The published value of every named constant."""
param_defaults() = merge(Dict(zip(K_NAMES, K_DEFAULT)), cme_constants(PARAMS_DIR))

"""
    Params(model; multipliers=Dict())

A variant of the published model for `run_cell`'s `params`: each named constant (see
[`param_names`](@ref)) in `multipliers` is multiplied by its value, which must be finite
and ≥ 0, as must the scaled constant; the rest keep their published values. An unknown
name is an error. A multiplier of 0 on a constant the model divides by (a Km, say)
gives non-finite rates, so the run fails (`run_cell`'s `ode_failure` can record it).
`Params(model)` is the published model on the parameterised path.
"""
struct Params
    multipliers::Dict{String,Float64}
    k::Vector{Float64}                       # the ODE's named constants (ODE.K_NAMES order)
    rules::RateRules                         # the CME's rate rules with its named constants set
end

function Params(m::CellModel; multipliers::AbstractDict{<:AbstractString,<:Real}=Dict{String,Float64}())
    template, cme = cme_template(m)
    k = copy(K_DEFAULT)
    values = copy(cme)
    for (n, s) in multipliers
        isfinite(s) && s >= 0 ||
            throw(ArgumentError("multiplier for $n must be finite and ≥ 0, not $s"))   # rates are ≥ 0
        if haskey(K_SLOT, n)
            v = k[K_SLOT[n]] *= Float64(s)
        elseif haskey(values, n)
            v = values[n] *= Float64(s)
        else
            throw(ArgumentError("unknown named constant $n (see param_names())"))
        end
        isfinite(v) || throw(ArgumentError("multiplier $s for $n overflows its constant to $v"))
    end
    return Params(Dict{String,Float64}(multipliers), k, RateRules(template, values))
end
