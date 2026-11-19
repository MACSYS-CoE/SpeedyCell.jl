# Tests for the parameterised path (runtime multipliers on the named kinetic constants,
# data/model/params/).
#
#   julia -t 8 --project -e 'using Pkg; Pkg.test()'      # from the package root
#
# Runs offline from committed files (data/model/, test/fixtures/).
# - The Julia ODE fluxes and CME rates at multipliers ≠ 1 equal the exported model's, as
#   evaluated when the constants were exported (fixtures/params_rates.json), to 1e-12
#   relative, per flux and per rate.
# - At multiplier 1 the parameterised path is the published one, bit for bit: every flux,
#   right-hand side, Jacobian and CME rate at the hook and minute-boundary fixtures, and a
#   whole cell run both ways in this process.
# - Params' validation: unknown names and bad multipliers are errors.

using Test
Base.include(@__MODULE__, joinpath(@__DIR__, "fixture_json.jl"))   # parsefile_json
using SparseArrays: nonzeros
using SpeedyCell.Cell
using SpeedyCell.CME
using SpeedyCell.ODE
using SpeedyCell.ODE: CME_NAMES, hook_inputs, RateParams, rhs_params!, flux_params!, jac_params!, rhs!, flux!,
                      jac!, JAC_PROTOTYPE, K_NAMES, K_DEFAULT, N_REACTIONS

const FIXTURES = joinpath(@__DIR__, "fixtures")
const FIX = parsefile_json(joinpath(FIXTURES, "params_rates.json"))
const HOOKS = parsefile_json(joinpath(FIXTURES, "hooks.json"))
const MINUTES = parsefile_json(joinpath(FIXTURES, "minutes.json"))
const RTOL = FIX["rtol"]
const WHOLE_CELL_MINUTES = 6
const model = CellModel()

# Largest relative error; a value that is 0 in either must be 0 in both, and a non-finite
# value fails.
function relerr(got, want)
    all(isfinite, got) && all(isfinite, want) || return Inf
    e = 0.0
    for (g, w) in zip(got, want)
        (g == 0 || w == 0) ? (g == w || return Inf) : (e = max(e, abs(g - w) / abs(w)))
    end
    return e
end

multipliers(c) = Dict{String,Float64}(String(n) => Float64(s) for (n, s) in c["multipliers"])

@testset "the parameterised path" begin

@testset "ODE fluxes match the export at multipliers ≠ 1" begin
    @test String.(HOOKS["species"]) == CME_NAMES
    worst = 0.0
    for c in FIX["ode"]
        h = HOOKS["hooks"][c["hook"] + 1]
        P = Params(model; multipliers=multipliers(c))
        p, _ = hook_inputs(Int.(h["counts"]))
        V = zeros(N_REACTIONS)
        flux_params!(V, Float64.(h["y0"]), RateParams(p, P.k))
        e = relerr(V, Float64.(c["fluxes"]))
        worst = max(worst, e)
        @test e <= RTOL
    end
    println("ODE: $(length(FIX["ode"])) cases × $N_REACTIONS fluxes, max relative error $worst")
end

@testset "CME rates match the export at multipliers ≠ 1" begin
    @test String.(MINUTES["species"]) == model.cme.species
    worst = 0.0
    for c in FIX["cme"]
        b = MINUTES["boundaries"][c["boundary"] + 1]
        P = Params(model; multipliers=multipliers(c))
        e = relerr(evaluate_rates(P.rules, Int.(b["counts"])), Float64.(c["rates"]))
        worst = max(worst, e)
        @test e <= RTOL
    end
    println("CME: $(length(FIX["cme"])) cases, max relative error $worst")
end

@testset "multiplier 1 is the published model, bit for bit" begin
    P = Params(model)
    @test P.k == K_DEFAULT && all(isequal.(P.k, K_DEFAULT))
    for b in MINUTES["boundaries"]
        x = Int.(b["counts"])
        @test evaluate_rates(P.rules, x) == evaluate_rates(model.rules, x)
    end
    J1, J2 = copy(JAC_PROTOTYPE), copy(JAC_PROTOTYPE)
    for h in HOOKS["hooks"]
        p, _ = hook_inputs(Int.(h["counts"]))
        y, R = Float64.(h["y0"]), RateParams(p, P.k)
        a, b = zeros(N_REACTIONS), zeros(N_REACTIONS)
        flux_params!(a, y, R); flux!(b, y, p)
        @test a == b
        a, b = zeros(length(y)), zeros(length(y))
        rhs_params!(a, y, R, 0.0); rhs!(b, y, p, 0.0)
        @test a == b
        jac_params!(J1, y, R, 0.0); jac!(J2, y, p, 0.0)
        @test nonzeros(J1) == nonzeros(J2)
    end
    # A whole cell, both ways in this process: the same trajectory on any CPU.
    published = run_cell(model, 1; seed=1, minutes=WHOLE_CELL_MINUTES)
    parameterised = run_cell(model, 1; seed=1, minutes=WHOLE_CELL_MINUTES, params=P)
    @test same_output(published, parameterised)
    @test output_digest(published) == output_digest(parameterised)
    println("multiplier 1: procid 1, seed 1, $WHOLE_CELL_MINUTES min on the parameterised path equals " *
            "the published path ($(parameterised.nevents) events)")
end

@testset "a multiplier acts where it should, and nowhere else" begin
    i = findfirst(==("PGI.kcatF"), K_NAMES)
    P = Params(model; multipliers=Dict("PGI.kcatF" => 2.0))
    others = setdiff(eachindex(K_DEFAULT), i)
    @test P.k[i] == 2 * K_DEFAULT[i] && P.k[others] == K_DEFAULT[others]
    x = Int.(MINUTES["boundaries"][1]["counts"])
    @test evaluate_rates(P.rules, x) == evaluate_rates(model.rules, x)       # an ODE constant leaves the CME alone
    Q = Params(model; multipliers=Dict("MinCell_restart.py:rnaPolKcat" => 2.0))
    @test Q.k == K_DEFAULT
    @test evaluate_rates(Q.rules, x) != evaluate_rates(model.rules, x)
    @test length(param_names()) == 838 == length(param_defaults())
    @test param_names()[1:length(K_NAMES)] == K_NAMES
end

@testset "Params validation" begin
    @test_throws ErrorException Params(model; multipliers=Dict("no.such" => 2.0))
    @test_throws ErrorException Params(model; multipliers=Dict("PGI.kcatF" => -1.0))
    @test_throws ErrorException Params(model; multipliers=Dict("MinCell_restart.py:rnaPolKcat" => NaN))
    @test_throws ErrorException Params(model; multipliers=Dict("PGI.kcatF" => Inf))
    @test_throws ErrorException Params(model; multipliers=Dict("PGI.kcatF" => 1e308))   # finite, but the scaled constant is not
    @test_throws ArgumentError run_cell(model, 1; seed=1, minutes=2, params=Dict("PGI.kcatF" => 2.0))
end

end
