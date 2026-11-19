# The parameterised ODE: the same generated right-hand side as `rhs!`, with every named
# kinetic constant read from a runtime vector `k` instead of a literal.
#
# `data/model/params/ode_reactions.csv` holds the published rates with each named
# odecell parameter written as a token `K__<i>` (`ode_constants.csv` row i), and its
# `N__<id>` refer to the published `nodes.csv`, so the hook's `p` and `y0` are
# `hook_inputs`'s, unchanged. With `k` at the published values, every flux is the
# published expression with a runtime Float64 in place of each literal, in the same
# position and order, which gives the same bits (an integer literal such as `650`
# promotes to `650.0` in `650 * x`). The published `rhs!`, `flux!` and `jac!` are
# untouched; media stay literals, as there.

export RateParams, K_NAMES, K_SLOT, K_DEFAULT, rhs_params!, flux_params!, jac_params!, make_problem_params

const PARAMS_DIR = joinpath(MODEL_DIR, "params")
const P_REACTIONS = sort(read_csv(joinpath(PARAMS_DIR, "ode_reactions.csv")); by=r -> parse(Int, r["number"]))
const K_ROWS = read_csv(joinpath(PARAMS_DIR, "ode_constants.csv"))
@assert [r["token"] for r in K_ROWS] == ["K__$i" for i in 1:length(K_ROWS)]
@assert [r["id"] for r in P_REACTIONS] == [r["id"] for r in REACTIONS]

"Each named ODE constant, `reaction.key` (e.g. `PGI.kcatF`), in `k` order."
const K_NAMES = ["$(r["reaction"]).$(r["key"])" for r in K_ROWS]
const K_SLOT = Dict(n => i for (i, n) in enumerate(K_NAMES))
"The published value of each named ODE constant."
const K_DEFAULT = [parse(Float64, r["text"]) for r in K_ROWS]

"""
    RateParams(p, k)

The parameterised ODE's parameters: `p` the enzyme concentrations (`hook_inputs`), `k`
the named kinetic constants (`K_NAMES`)."""
struct RateParams
    p::Vector{Float64}
    k::Vector{Float64}
end

const K_TOKEN = r"^K__(\d+)$"

"`bind` for the parameterised rates: species to `u`, `N__` to `P.p`, `K__` to `P.k`."
function bind_params(ex)
    if ex isa Symbol
        s = String(ex)
        haskey(SPECIES_SLOT, s) && return :(u[$(SPECIES_SLOT[s])])
        haskey(PARAM_VALUE, s) && return PARAM_VALUE[s]
        m = match(NODE_TOKEN, s)
        m === nothing || return :(P.p[$(ENZYME_SLOT[parse(Int, m.captures[1])])])
        m = match(K_TOKEN, s)
        m === nothing || return :(P.k[$(parse(Int, m.captures[1]))])
        error("unknown identifier $s in a rate")
    elseif ex isa Expr
        ex.head == :call || error("unexpected expression $(ex) in a rate")
        f = ex.args[1]
        f in (:+, :-, :*, :/, :^) || error("unexpected operator $f in a rate")
        f == :^ && error("an exponent in a parameterised rate: $ex")    # the export has none
        args = map(bind_params, ex.args[2:end])
        out = Expr(:call, f, args[1], args[2:min(2, end)]...)
        for x in args[3:end]
            out = Expr(:call, f, out, x)
        end
        return out
    else
        ex isa Real || error("unexpected literal $(ex) in a rate")
        return ex
    end
end

# The parameterised rates reference exactly the published enzyme nodes.
@assert sort(unique(parse(Int, m.captures[1]) for r in P_REACTIONS for m in eachmatch(r"N__(\d+)", r["rate"]))) ==
        ENZYME_NODES

const P_FLUX_EXPRS = [bind_params(Meta.parse(r["rate"])) for r in P_REACTIONS]

@eval function flux_params!(V, u, P)
    @inbounds begin
        $([:(V[$j] = $(P_FLUX_EXPRS[j])) for j in 1:N_REACTIONS]...)
    end
    nothing
end

@eval function rhs_params!(du, u, P, t)
    @inbounds begin
        $(rhs_body(P_FLUX_EXPRS)...)
    end
    nothing
end

# The published Jacobian pattern serves the parameterised fluxes: k is a constant to AD,
# and the rates read the same species as the published ones (asserted).
const P_FLUX_JAC_PREP = prepare_jacobian(flux_params!, zeros(N_REACTIONS), AD_BACKEND, ones(N_SPECIES),
                                         Constant(RateParams(ones(N_ENZYMES), K_DEFAULT)))
@assert sparsity_pattern(P_FLUX_JAC_PREP) == sparsity_pattern(FLUX_JAC_PREP)

flux_jac_work_params() =
    get!(task_local_storage(), :SpeedyCell_ODE_flux_jac_params) do
        FluxJacWork(deepcopy(P_FLUX_JAC_PREP), copy(FLUX_JAC), Vector{Float64}(undef, N_REACTIONS))
    end::FluxJacWork{typeof(P_FLUX_JAC_PREP),typeof(FLUX_JAC)}

"`jac!` for `rhs_params!`, with the same pattern (`JAC_PROTOTYPE`)."
function jac_params!(J, u, P, t)
    w = flux_jac_work_params()
    jacobian!(flux_params!, w.v, w.Jv, w.prep, AD_BACKEND, u, Constant(P))
    nz, nzv = nonzeros(J), nonzeros(w.Jv)
    fill!(nz, 0.0)
    @inbounds for t in eachindex(JAC_DEST)
        nz[JAC_DEST[t]] += JAC_COEF[t] * nzv[JAC_SRC[t]]
    end
    nothing
end

"""
    make_problem_params(counts, tend, k) -> ODEProblem

`make_problem` with the parameterised right-hand side and named constants `k`."""
function make_problem_params(counts::AbstractVector{<:Integer}, tend::Real, k::Vector{Float64})
    p, y0 = hook_inputs(counts)
    f = ODEFunction(rhs_params!; jac=jac_params!, jac_prototype=copy(JAC_PROTOTYPE), tgrad=tgrad!)
    ODEProblem(f, y0, (0.0, Float64(tend)), RateParams(p, k))
end
