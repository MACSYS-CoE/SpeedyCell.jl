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

const PARAMS_DIR = joinpath(MODEL_DIR, "params")
const P_REACTIONS = sort(read_csv(joinpath(PARAMS_DIR, "ode_reactions.csv")); by=r -> parse(Int, r["number"]))
const K_ROWS = read_csv(joinpath(PARAMS_DIR, "ode_constants.csv"))
@assert [r["token"] for r in K_ROWS] == ["K__$i" for i in 1:length(K_ROWS)]
@assert [r["id"] for r in P_REACTIONS] == [r["id"] for r in REACTIONS]

"""Each named ODE constant, `reaction.key` (e.g. `PGI.kcatF`), in `k` order."""
const K_NAMES = ["$(r["reaction"]).$(r["key"])" for r in K_ROWS]
"""Map from named ODE constant (`K_NAMES`) to its 1-based index in `k`."""
const K_SLOT = Dict(n => i for (i, n) in enumerate(K_NAMES))
"""The published value of each named ODE constant."""
const K_DEFAULT = [parse(Float64, r["text"]) for r in K_ROWS]

"""
    RateParams(p, k)

The parameterised ODE's parameters: `p` the enzyme concentrations (`hook_inputs`), `k`
the named kinetic constants (`K_NAMES`).
"""
struct RateParams
    p::Vector{Float64}
    k::Vector{Float64}
    function RateParams(p::Vector{Float64}, k::Vector{Float64})
        length(p) == N_ENZYMES ||
            throw(DimensionMismatch("enzyme params length $(length(p)) ≠ N_ENZYMES ($N_ENZYMES)"))
        length(k) == length(K_DEFAULT) ||
            throw(DimensionMismatch("kinetic constants length $(length(k)) ≠ $(length(K_DEFAULT))"))
        new(p, k)
    end
end

# The parameterised rates reference exactly the published enzyme nodes.
@assert sort(unique(parse(Int, m.captures[1]) for r in P_REACTIONS for m in eachmatch(r"N__(\d+)", r["rate"]))) ==
        ENZYME_NODES

const P_FLUX_EXPRS = [
    bind_expr(Meta.parse(r["rate"]); enzyme_expr=i -> :(P.p[$i]), k_expr=i -> :(P.k[$i]), allow_pow=false)
    for r in P_REACTIONS
]

@eval function flux_params!(V, u, P)
    @inbounds begin
        $([:(V[$j] = $(P_FLUX_EXPRS[j])) for j in 1:N_REACTIONS]...)
    end
    nothing
end
@doc """
    flux_params!(V, u, P::RateParams)

In-place metabolic reaction fluxes `V` (mM/s) with runtime kinetic constants `P.k`.
""" flux_params!

@eval function rhs_params!(du, u, P, t)
    @inbounds begin
        $(rhs_body(P_FLUX_EXPRS)...)
    end
    nothing
end
@doc """
    rhs_params!(du, u, P::RateParams, t)

In-place parameterised metabolism ODE right-hand side `du = S * V(u, P)`.
""" rhs_params!

# The published Jacobian pattern serves the parameterised fluxes: k is a constant to AD,
# and the rates read the same species as the published ones (asserted).
const P_FLUX_JAC_PREP = prepare_jacobian(flux_params!, zeros(N_REACTIONS), AD_BACKEND, ones(N_SPECIES),
                                         Constant(RateParams(ones(N_ENZYMES), K_DEFAULT)))
@assert sparsity_pattern(P_FLUX_JAC_PREP) == sparsity_pattern(FLUX_JAC_PREP)

flux_jac_work_params() =
    get!(task_local_storage(), :SpeedyCell_ODE_flux_jac_params) do
        FluxJacWork(deepcopy(P_FLUX_JAC_PREP), copy(FLUX_JAC), Vector{Float64}(undef, N_REACTIONS))
    end::FluxJacWork{typeof(P_FLUX_JAC_PREP),typeof(FLUX_JAC)}

"""
    jac_params!(J, u, P::RateParams, t)

In-place sparse Jacobian of [`rhs_params!`](@ref) with [`JAC_PROTOTYPE`](@ref)'s pattern.
"""
jac_params!(J, u, P, t) = eval_jac!(J, flux_params!, flux_jac_work_params(), u, P)

"""
    make_problem_params(counts, tend, k) -> ODEProblem

[`make_problem`](@ref) with the parameterised right-hand side and named constants `k`.
"""
function make_problem_params(counts::AbstractVector{<:Integer}, tend::Real, k::Vector{Float64})
    p, y0 = hook_inputs(counts)
    f = ODEFunction(rhs_params!; jac=jac_params!, jac_prototype=copy(JAC_PROTOTYPE), tgrad=tgrad!)
    ODEProblem(f, y0, (0.0, Float64(tend)), RateParams(p, k))
end
