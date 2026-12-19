"""
    SpeedyCell.ODE

The syn3A metabolism ODE (the reference hook's 1 s model), generated from the frozen
export in `data/model/` (format in `data/model/README.md`).

- `rhs!(du, u, p, t)` is generated at precompile time from `ode/reactions.csv`,
  `ode/stoichiometry.csv`, `ode/species.csv` and `ode/parameters.csv`. Nothing in it is
  hand-written: each rate string is parsed as an expression and its identifiers are
  bound to `u` (species, mM), `p` (the `N__<id>` enzyme concentrations) or a literal
  (the media parameters).
- The node DAG (`nodes.csv`) is evaluated with the reference's Python semantics
  (`evaluate_nodes`, using `Nodes`) once per hook, at the hook's counts, to give `p` and
  `y0`.
- The Jacobian's sparsity pattern is detected by SparseConnectivityTracer, and the
  Jacobian is computed by colored forward-mode AD (DifferentiationInterface,
  SparseMatrixColorings, ForwardDiff).
"""
module ODE

using ..Nodes: Op, Num, OPS, CONST, COUNT, MIN, MAX, SELECT_GT, parse_literal, c_pow, gt, nary, unary, binary
using ADTypes: AutoForwardDiff, AutoSparse
using DifferentiationInterface: Constant, prepare_jacobian, jacobian!
using SparseArrays: sparse, nonzeros, rowvals, nzrange
using SparseConnectivityTracer: TracerSparsityDetector
using SparseMatrixColorings: GreedyColoringAlgorithm, sparsity_pattern
using SciMLBase: ODEFunction, ODEProblem
import ForwardDiff

export N_SPECIES, N_REACTIONS, N_ENZYMES, ODE_IDS, CME_NAMES,
       evaluate_nodes, enzyme_params, initial_state, hook_inputs,
       rhs!, flux!, jac!, JAC_PROTOTYPE, make_problem,
       RateParams, K_NAMES, K_SLOT, K_DEFAULT,
       rhs_params!, flux_params!, jac_params!, make_problem_params

const MODEL_DIR = normpath(joinpath(@__DIR__, "..", "..", "data", "model"))

# ------------------------------------------------------------------ reading the export

function read_csv(path)
    include_dependency(path)                 # regenerate if the export changes
    lines = readlines(path)
    header = split(lines[1], ',')
    rows = Dict{String,String}[]
    for l in lines[2:end]
        isempty(l) && continue
        # limit: a free-text last column (name) may contain commas; no field is quoted
        f = split(l, ','; limit=length(header))
        length(f) == length(header) || error("bad row in $path: $l")
        push!(rows, Dict(String(k) => String(v) for (k, v) in zip(header, f)))
    end
    rows
end

const CME_ROWS = read_csv(joinpath(MODEL_DIR, "cme", "species.csv"))
@assert [parse(Int, r["index"]) for r in CME_ROWS] == 1:length(CME_ROWS)
"""CME species names in Lattice Microbes index order."""
const CME_NAMES = [r["name"] for r in CME_ROWS]
const CME_INDEX = Dict(n => i for (i, n) in enumerate(CME_NAMES))

const SPECIES = sort(read_csv(joinpath(MODEL_DIR, "ode", "species.csv")); by=r -> parse(Int, r["index"]))
const REACTIONS = sort(read_csv(joinpath(MODEL_DIR, "ode", "reactions.csv")); by=r -> parse(Int, r["number"]))
const STOICH = read_csv(joinpath(MODEL_DIR, "ode", "stoichiometry.csv"))       # file order matters
const PARAMS = read_csv(joinpath(MODEL_DIR, "ode", "parameters.csv"))

"""Number of ODE metabolite species."""
const N_SPECIES = length(SPECIES)
"""Number of ODE metabolic reactions."""
const N_REACTIONS = length(REACTIONS)
"""ODE species identifiers in state-vector order."""
const ODE_IDS = [r["id"] for r in SPECIES]
const INIT_NODES = [parse(Int, r["init_node"]) for r in SPECIES]
@assert [parse(Int, r["index"]) for r in SPECIES] == 1:N_SPECIES
@assert [parse(Int, r["number"]) for r in REACTIONS] == 1:N_REACTIONS

# ------------------------------------------------------------------ the node DAG

function read_nodes()
    rows = read_csv(joinpath(MODEL_DIR, "nodes.csv"))
    ops = Vector{Op}(undef, length(rows))
    args = Vector{Vector{Int}}(undef, length(rows))
    consts = Vector{Num}(undef, length(rows))     # const value, or CME index for count
    for (i, r) in enumerate(rows)
        parse(Int, r["id"]) == i || error("node ids not 1..n")
        op = OPS[r["op"]]
        ops[i] = op
        args[i] = Int[]
        consts[i] = 0
        if op == CONST
            consts[i] = parse_literal(r["args"])
        elseif op == COUNT
            consts[i] = CME_INDEX[r["args"]]
        else
            args[i] = parse.(Int, split(r["args"], ';'))
            all(<(i), args[i]) || error("node $i is not in topological order")
        end
    end
    ops, args, consts
end
const NODE_OPS, NODE_ARGS, NODE_CONSTS = read_nodes()

"Node ids reachable from `roots`, ascending (which is topological)."
function reachable(roots)
    seen = falses(length(NODE_OPS))
    stack = collect(roots)
    while !isempty(stack)
        i = pop!(stack)
        seen[i] && continue
        seen[i] = true
        append!(stack, NODE_ARGS[i])
    end
    findall(seen)
end

"""
    evaluate_nodes(counts, ids=1:length(NODE_OPS)) -> Vector{Union{Int,Float64}}

Evaluate the node DAG with each `count` node bound to `counts` (all CME species, in
`CME_NAMES` order), returning a vector indexed by node id. Only `ids` (ascending, closed
under arguments, e.g. from `reachable`) are evaluated.
"""
function evaluate_nodes(counts::AbstractVector{<:Integer}, ids=1:length(NODE_OPS))
    length(counts) == length(CME_NAMES) ||
        throw(DimensionMismatch("expected $(length(CME_NAMES)) counts, got $(length(counts))"))
    v = Vector{Num}(undef, length(NODE_OPS))
    for i in ids
        op, a = NODE_OPS[i], NODE_ARGS[i]
        v[i] = if op == CONST
            NODE_CONSTS[i]
        elseif op == COUNT
            Int(counts[NODE_CONSTS[i]::Int])
        elseif op == MIN || op == MAX
            nary(op, v, a)
        elseif op == SELECT_GT
            gt(v[a[1]], v[a[2]]) ? v[a[3]] : v[a[4]]
        elseif length(a) == 1
            unary(op, v[a[1]])
        else
            binary(op, v[a[1]], v[a[2]])
        end
    end
    return v
end

# ------------------------------------------------------------------ generated RHS

const NODE_TOKEN = r"^N__(\d+)$"
const K_TOKEN = r"^K__(\d+)$"
const SPECIES_SLOT = Dict(id => i for (i, id) in enumerate(ODE_IDS))
const PARAM_VALUE = Dict(r["key"] => parse(Float64, r["value"]) for r in PARAMS)

"Enzyme-concentration node ids used by the rates, ascending; `p[k]` is node ENZYME_NODES[k]."
const ENZYME_NODES = sort(unique(parse(Int, m.captures[1])
                                 for r in REACTIONS for m in eachmatch(r"N__(\d+)", r["rate"])))
"""Number of enzyme-concentration parameters in the ODE."""
const N_ENZYMES = length(ENZYME_NODES)
const ENZYME_SLOT = Dict(id => k for (k, id) in enumerate(ENZYME_NODES))
const HOOK_NODES = reachable(vcat(ENZYME_NODES, INIT_NODES))

# Bind identifiers to u, enzyme_expr, optional k_expr, or media literals, and make n-ary
# + and * left-nested binary calls (Python evaluates `a*b*c` as `(a*b)*c`).
function bind_expr(ex; enzyme_expr, k_expr=nothing, allow_pow::Bool=true)
    if ex isa Symbol
        s = String(ex)
        haskey(SPECIES_SLOT, s) && return :(u[$(SPECIES_SLOT[s])])
        haskey(PARAM_VALUE, s) && return PARAM_VALUE[s]
        m = match(NODE_TOKEN, s)
        m === nothing || return enzyme_expr(ENZYME_SLOT[parse(Int, m.captures[1])])
        if k_expr !== nothing
            m = match(K_TOKEN, s)
            m === nothing || return k_expr(parse(Int, m.captures[1]))
        end
        error("unknown identifier $s in a rate")
    elseif ex isa Expr
        ex.head == :call || error("unexpected expression $(ex) in a rate")
        f = ex.args[1]
        f in (:+, :-, :*, :/, :^) || error("unexpected operator $f in a rate")
        allow_pow || f != :^ || error("an exponent in a parameterised rate: $ex")
        args = map(a -> bind_expr(a; enzyme_expr, k_expr, allow_pow), ex.args[2:end])
        return length(args) == 1 ? Expr(:call, f, args[1]) : foldl((a, b) -> Expr(:call, f, a, b), args)
    else
        ex isa Real || error("unexpected literal $(ex) in a rate")
        return ex
    end
end

parse_rate(s) = bind_expr(Meta.parse(replace(s, "**" => "^")); enzyme_expr=i -> :(p[$i]))

const FLUX_EXPRS = [parse_rate(r["rate"]) for r in REACTIONS]
const FLUX_VARS = [Symbol("V", j) for j in 1:N_REACTIONS]

function rhs_body(exprs=FLUX_EXPRS)
    body = Expr[:($(FLUX_VARS[j]) = $(exprs[j])) for j in 1:N_REACTIONS]
    terms = [Any[] for _ in 1:N_SPECIES]
    for s in STOICH                                  # summed in file order
        push!(terms[SPECIES_SLOT[s["species"]]],
              :($(parse(Float64, s["coefficient"])) * $(FLUX_VARS[parse(Int, s["reaction"])])))
    end
    for i in 1:N_SPECIES
        ex = isempty(terms[i]) ? 0.0 : foldl((a, b) -> :($a + $b), terms[i])
        push!(body, :(du[$i] = $ex))
    end
    body
end

@eval function flux!(V, u, p)
    @inbounds begin
        $([:(V[$j] = $(FLUX_EXPRS[j])) for j in 1:N_REACTIONS]...)
    end
    nothing
end
@doc """
    flux!(V, u, p)

In-place metabolic reaction fluxes `V` (mM/s) at metabolite concentrations `u` (mM) and
enzyme concentrations `p`.
""" flux!

@eval function rhs!(du, u, p, t)
    @inbounds begin
        $(rhs_body()...)
    end
    nothing
end
@doc """
    rhs!(du, u, p, t)

In-place metabolism ODE right-hand side `du = S * V(u, p)` (autonomous; `t` is unused).
""" rhs!

# ------------------------------------------------------------------ hook inputs

"""
    hook_inputs(counts) -> (p, y0)

The enzyme concentrations `p` (Float64, in `ENZYME_NODES` order) and the initial state
`y0` (mM), from one evaluation of the node DAG at the hook's counts (all CME species,
in `CME_NAMES` order).
"""
function hook_inputs(counts::AbstractVector{<:Integer})
    v = evaluate_nodes(counts, HOOK_NODES)
    Float64[v[i] for i in ENZYME_NODES], Float64[v[i] for i in INIT_NODES]
end

"""Enzyme concentration vector `p` from CME `counts` (see [`hook_inputs`](@ref))."""
enzyme_params(counts) = hook_inputs(counts)[1]

"""Initial ODE state `y0` (mM) from CME `counts` (see [`hook_inputs`](@ref))."""
initial_state(counts) = hook_inputs(counts)[2]

# ------------------------------------------------------------------ sparse Jacobian

# J = S * dV/du. Each flux reads only a few species, so dV/du needs far fewer colors
# (forward-mode passes) than the RHS itself, whose ATP-like rows read most species.
const AD_BACKEND = AutoSparse(AutoForwardDiff(); sparsity_detector=TracerSparsityDetector(),
                              coloring_algorithm=GreedyColoringAlgorithm())

# Prepared once. The pattern is detected globally (independent of u and p values), so
# the same preparation serves every hook.
const FLUX_JAC_PREP = prepare_jacobian(flux!, zeros(N_REACTIONS), AD_BACKEND,
                                       ones(N_SPECIES), Constant(ones(N_ENZYMES)))
const FLUX_JAC = let J = similar(sparsity_pattern(FLUX_JAC_PREP), Float64)
    fill!(nonzeros(J), 0.0)
    J
end

"The stoichiometry matrix S (species x reactions)."
const STOICH_MATRIX = sparse([SPECIES_SLOT[s["species"]] for s in STOICH],
                             [parse(Int, s["reaction"]) for s in STOICH],
                             [parse(Float64, s["coefficient"]) for s in STOICH],
                             N_SPECIES, N_REACTIONS)

# The prototype given to the solvers is the pattern of S * dV/du plus the diagonal,
# which the stiff solver's W = I - gamma*J needs: a prototype without the diagonal
# cannot hold W. Term t of the product adds JAC_COEF[t] * (stored entry
# JAC_SRC[t] of dV/du) to stored entry JAC_DEST[t] of J.
const JAC_PROTOTYPE, JAC_DEST, JAC_SRC, JAC_COEF = let
    rows, cols, src, coef = Int[], Int[], Int[], Float64[]
    for c in 1:N_SPECIES, k in nzrange(FLUX_JAC, c)
        j = rowvals(FLUX_JAC)[k]
        for m in nzrange(STOICH_MATRIX, j)
            push!(rows, rowvals(STOICH_MATRIX)[m]); push!(cols, c)
            push!(src, k); push!(coef, nonzeros(STOICH_MATRIX)[m])
        end
    end
    P = sparse(vcat(rows, 1:N_SPECIES), vcat(cols, 1:N_SPECIES),
               zeros(length(rows) + N_SPECIES), N_SPECIES, N_SPECIES)
    dest = [let r = nzrange(P, c)
                r[findfirst(==(i), view(rowvals(P), r))]
            end for (i, c) in zip(rows, cols)]
    P, dest, src, coef
end
@doc "Sparse Jacobian prototype (`S * dV/du` sparsity plus diagonal) for [`jac!`](@ref)." JAC_PROTOTYPE

# jacobian! writes into its preparation (seeds, dual caches, the compressed matrix), so
# concurrent calls must not share one. Each task gets its own copy of FLUX_JAC_PREP and
# the buffers on its first jac! call (about 0.14 ms), and reuses them afterwards.
struct FluxJacWork{P,M}
    prep::P
    Jv::M                       # dV/du, FLUX_JAC's pattern
    v::Vector{Float64}          # fluxes (unused output of jacobian!)
end

flux_jac_work() =
    get!(task_local_storage(), :SpeedyCell_ODE_flux_jac) do
        FluxJacWork(deepcopy(FLUX_JAC_PREP), copy(FLUX_JAC), Vector{Float64}(undef, N_REACTIONS))
    end::FluxJacWork{typeof(FLUX_JAC_PREP),typeof(FLUX_JAC)}

function eval_jac!(J, f!, w::FluxJacWork, u, p)
    jacobian!(f!, w.v, w.Jv, w.prep, AD_BACKEND, u, Constant(p))
    nz, nzv = nonzeros(J), nonzeros(w.Jv)
    fill!(nz, 0.0)
    @inbounds for t in eachindex(JAC_DEST)
        nz[JAC_DEST[t]] += JAC_COEF[t] * nzv[JAC_SRC[t]]
    end
    return nothing
end

"""
    jac!(J, u, p, t)

In-place sparse Jacobian of [`rhs!`](@ref) into `J`, which has [`JAC_PROTOTYPE`](@ref)'s
pattern (the problem is autonomous, so `t` is unused). Safe to call from concurrent
tasks: the AD work buffers are per task.
"""
jac!(J, u, p, t) = eval_jac!(J, flux!, flux_jac_work(), u, p)

tgrad!(dT, u, p, t) = fill!(dT, 0.0)

"""
    make_problem(counts, tend) -> ODEProblem

The hook's ODE step: from the counts, evaluate `p` and `y0`, and integrate on `(0, tend)`
with the generated RHS and sparse AD Jacobian.
"""
function make_problem(counts::AbstractVector{<:Integer}, tend::Real)
    p, y0 = hook_inputs(counts)
    f = ODEFunction(rhs!; jac=jac!, jac_prototype=copy(JAC_PROTOTYPE), tgrad=tgrad!)
    ODEProblem(f, y0, (0.0, Float64(tend)), p)
end

include("params.jl")

end # module
