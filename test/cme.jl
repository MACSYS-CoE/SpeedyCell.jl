# Tests for the CME: the minute-boundary rate constants and the restartable segments.
#
#   julia -t 8 --project -e 'using Pkg; Pkg.test()'      # from the package root
#
# Runs offline from committed files (data/model/, test/fixtures/).

using Test
Base.include(@__MODULE__, joinpath(@__DIR__, "fixture_json.jl"))   # parsefile_json
using SpeedyCell: Nodes
using SpeedyCell.SSA
using SpeedyCell.CME

const MODEL = normpath(joinpath(@__DIR__, "..", "data", "model"))
const CME_DIR = joinpath(MODEL, "cme")
const RATE_RTOL = 1e-12                  # minute-boundary rate constants against the reference

const minutes = parsefile_json(joinpath(@__DIR__, "fixtures", "minutes.json"))
const model = load_lm_export(CME_DIR)
const rules = RateRules(MODEL, model.species)

csv_rates() = [parse(Float64, split(l, ',')[3]) for l in Iterators.drop(eachline(joinpath(CME_DIR, "reactions.csv")), 1)]

@testset "minute-boundary rate constants" begin
    @test String.(minutes["species"]) == model.species
    bounds = minutes["boundaries"]
    @test length(bounds) == 20
    worst, nexact = 0.0, 0
    for b in bounds
        got = evaluate_rates(rules, Int.(b["counts"]))
        ref = Float64.(b["rates"])
        rel = maximum(abs(g - r) / abs(r) for (g, r) in zip(got, ref) if r != 0)
        @test all(got[ref .== 0] .== 0)
        @test rel <= RATE_RTOL
        worst = max(worst, rel)
        nexact += got == ref
    end
    println("rate rules: $(length(bounds)) minute boundaries, $(nrules(rules)) rate constants each; max relative " *
            "error $worst (tolerance $RATE_RTOL); bit-identical at $nexact of $(length(bounds))")
end

@testset "minute 1 rates are reactions.csv's" begin
    @test model.net.rate == csv_rates()
end

# Restartable segments. The identity check uses minute 1's rates, held fixed.
const SEED = 2025                        # any seed; the identity holds for every key
const SEGMENT_S = 60.0                   # one minute: the span between rate updates
const STEP_S = 1.0                       # the CME-ODE communication step

@testset "60 one-second restarts == one 60 s run (bitwise)" begin
    nsteps = round(Int, SEGMENT_S / STEP_S)
    tobs = STEP_S .* (1:nsteps)
    # The continuous blocked trajectory with key (SEED, 0), observed each second.
    Y, nev = simulate_blocked(model, CME.DEFAULT_BLOCKSIZE; tobs, seed=SEED)
    restarted = CMECell(model, rng_key(SEED, 0))
    for k in 1:nsteps
        run_segment!(restarted, tobs[k])
        @test counts(restarted) == Y[:, k]
    end
    continuous = run_segment!(CMECell(model, rng_key(SEED, 0)), SEGMENT_S)
    @test counts(continuous) == counts(restarted)
    @test continuous.nevents == restarted.nevents == nev
    @test continuous.t == restarted.t
    println("segments: $nsteps restarts and one $(SEGMENT_S) s run identical at every second, " *
            "$(Int(nev)) events, as the continuous BlockedMethod run")
end

@testset "rate update and external counts force a fresh draw" begin
    function run(c)
        run_segment!(c, SEGMENT_S)
        boundary = copy(counts(c))
        update_rates!(c, rules)                        # the minute-boundary update, in place
        counts(c)[1] += 1                              # as the ODE hook will write counts back
        run_segment!(c, 2SEGMENT_S)
        return c, boundary
    end
    (a, boundary), (b, _) = run(CMECell(model, rng_key(SEED, 1))), run(CMECell(model, rng_key(SEED, 1)))
    @test counts(a) == counts(b)                       # deterministic given the key
    @test rates(a) == evaluate_rates(rules, boundary)
    @test rates(a) != model.net.rate                   # the model's own rates are untouched
    @test a.ctr == a.nevents + 1                       # one pending draw discarded
end

@testset "fresh draws at every boundary keep the exact law (Poisson process)" begin
    # ∅ → X at rate k: X(T) ~ Poisson(kT). Reusing a pending draw's conditioned uniform
    # after a boundary would delay each step's first event and bias the mean low.
    k, T, n = 10.0, 20, 4000
    birth = Model("birth", [Reaction(products=[1 => 1], rate=k)], [0, 0], ["X", "inert"])
    x = map(1:n) do i
        c = CMECell(birth, rng_key(SEED, i); blocksize=1)
        for s in 1:T
            run_segment!(c, Float64(s))
            counts(c)[2] += 1                          # touch an inert species: forces a fresh draw
        end
        @assert c.ctr == c.nevents + T - 1             # a discard at each restart
        Float64(counts(c)[1])
    end
    λ = k * T
    m, v = sum(x) / n, sum(abs2, x .- sum(x) / n) / (n - 1)
    @test abs(m - λ) < 4sqrt(λ / n)
    @test abs(v - λ) < 4sqrt((λ + 2λ^2) / n)
    println("Poisson process with $(T - 1) fresh redraws: mean $m, variance $v (exact $λ, n = $n)")
end

# LM's hook timing (run_to_hook!) and the per-minute clock (restart_clock!).
@testset "hook stops, untouched, == one 60 s run (bitwise)" begin
    continuous = run_segment!(CMECell(model, rng_key(SEED, 2)), SEGMENT_S)
    hooked = CMECell(model, rng_key(SEED, 2))
    times = Float64[]
    for s in 1:59
        t = run_to_hook!(hooked, Float64(s), SEGMENT_S)
        @test t !== nothing
        push!(times, t)
    end
    run_segment!(hooked, SEGMENT_S)
    @test counts(hooked) == counts(continuous)
    @test hooked.nevents == continuous.nevents
    @test hooked.t == continuous.t
    @test all(times .>= (1:59) .- 1e-9)               # LM's hook test
    @test all(diff(times) .> 0)
    println("hooks: 59 stops at the first event after each second (latest $(maximum(times .- (1:59))) s late); " *
            "the trajectory equals one continuous run")
end

@testset "no event before t_max: run_to_hook! runs to t_max" begin
    c = CMECell(model, rng_key(SEED, 3))
    @test run_to_hook!(c, 2.0, 1.0) === nothing
    @test c.t_end == 1.0
end

@testset "hook writes and clock restarts keep the exact law (Poisson process)" begin
    # ∅ → X at rate k, in 4 "minutes" of 5 s, each on a fresh clock, with a hook after
    # each second that touches an inert species. X(total time) ~ Poisson(k·20).
    k, nmin, len, n = 10.0, 4, 5.0, 4000
    birth = Model("birth", [Reaction(products=[1 => 1], rate=k)], [0, 0], ["X", "inert"])
    x = map(1:n) do i
        c = CMECell(birth, rng_key(SEED, i); blocksize=1)
        for m in 1:nmin
            m > 1 && restart_clock!(c)
            for s in 1:(len - 1)
                run_to_hook!(c, s, len) === nothing && break
                counts(c)[2] += 1
            end
            run_segment!(c, len)
        end
        Float64(counts(c)[1])
    end
    λ = k * nmin * len
    m, v = sum(x) / n, sum(abs2, x .- sum(x) / n) / (n - 1)
    @test abs(m - λ) < 4sqrt(λ / n)
    @test abs(v - λ) < 4sqrt((λ + 2λ^2) / n)
    println("Poisson process with hook writes and $(nmin - 1) clock restarts: mean $m, variance $v (exact $λ, n = $n)")
end

# The precision arms. In each, the restartable
# loop must be the continuous BlockedMethod trajectory at the same (Tprop, Tacc), bit for
# bit; and the rate rules are evaluated in Float64, then rounded to Tprop once.
const ARMS = [(Float32, Float64), (Float32, Float32)]    # mixed, fp32

@testset "precision arm Tprop=$Tprop, Tacc=$Tacc: 60 restarts == one continuous run (bitwise)" for (Tprop, Tacc) in ARMS
    nsteps = round(Int, SEGMENT_S / STEP_S)
    tobs = STEP_S .* (1:nsteps)
    Y, nev = simulate_blocked(model, CME.DEFAULT_BLOCKSIZE; tobs, seed=SEED, Tprop, Tacc)
    restarted = CMECell(model, rng_key(SEED, 0); Tprop, Tacc)
    @test restarted isa CMECell{Tprop,Tacc}
    @test eltype(rates(restarted)) == Tprop
    @test rates(restarted) == Tprop.(model.net.rate)
    for k in 1:nsteps
        run_segment!(restarted, tobs[k])
        @test counts(restarted) == Y[:, k]
    end
    @test restarted.nevents == nev
    # The arm really runs in Tprop/Tacc: the same key in fp64 gives other event times. (The
    # counts may agree: a rounded propensity changes the selected reaction only when the
    # threshold falls within its rounding error of a boundary, about 1e-7 of a₀.)
    fp64 = run_segment!(CMECell(model, rng_key(SEED, 0)), SEGMENT_S)
    @test fp64.t != restarted.t
    println("precision arm ($Tprop, $Tacc): $nsteps restarts identical to the continuous BlockedMethod run at every second, " *
            "$(Int(nev)) events; against fp64 with the same key: $(Int(fp64.nevents)) events, last event at " *
            "$(restarted.t) s (fp64 $(fp64.t) s), counts at 60 s $(counts(fp64) == counts(restarted) ? "equal" : "differ")")
end

@testset "precision arm rate update: Float64 rules, rounded once to Tprop" for (Tprop, Tacc) in ARMS
    b = minutes["boundaries"][2]
    x = Int.(b["counts"])
    @test evaluate_rates!(Vector{Tprop}(undef, nrules(rules)), rules, x) == Tprop.(evaluate_rates(rules, x))
    c = CMECell(model, rng_key(SEED, 1); Tprop, Tacc)
    copyto!(counts(c), x)
    update_rates!(c, rules)
    @test rates(c) == Tprop.(evaluate_rates(rules, x))
end

# The SSA was copied from LowPrecSSA (at cb0abb6), the package the paper's ensembles ran
# on. Its 60 s trajectory with key (SEED, 0) in each arm, as that package gave it:
# events fired and the time of the last one, bit for bit.
const LOWPRECSSA_60S = Dict(
    (Float64, Float64) => (363337, 59.98516691244573),
    (Float32, Float64) => (363337, 59.98516721091272),
    (Float32, Float32) => (363337, 59.98517832025485))

@testset "Tprop=$Tprop, Tacc=$Tacc: the 60 s trajectory is LowPrecSSA's (cb0abb6)" for ((Tprop, Tacc), (nev, t)) in LOWPRECSSA_60S
    c = run_segment!(CMECell(model, rng_key(SEED, 0); Tprop, Tacc), SEGMENT_S)
    @test c.nevents == nev
    @test c.t === t
end

@testset "SSA and CME input validation and edge cases" begin
    # Negative counts give zero propensity for orders 1, 2 and 3.
    net = Network([Reaction(reactants=[1 => 1], rate=2.0),
                   Reaction(reactants=[1 => 2], rate=2.0),
                   Reaction(reactants=[1 => 3], rate=2.0)], 1)
    for x in (Int32[-5], Int32[-1], Int32[0])
        @test all(propensity(net, x, j) == 0.0 for j in 1:3)
    end
    # Model constructors accept Int vectors and validate lengths.
    m = Model("ok", net, [3], ["A"])
    @test m.x0 == Int32[3]
    @test_throws ArgumentError Model("bad", net, [1, 2], ["A"])
    @test_throws ArgumentError Model("bad", net, [1], ["A", "B"])
    # Non-finite end times and invalid blocksize are rejected.
    @test_throws ArgumentError simulate_blocked(m, 1; tobs=[1.0, Inf])
    @test_throws ArgumentError CMECell(m, rng_key(1, 1); blocksize=0)
    c = CMECell(m, rng_key(1, 1); blocksize=1)
    @test_throws ArgumentError run_segment!(c, Inf)
    # Rate evaluation validates lengths before @inbounds.
    @test_throws DimensionMismatch evaluate_rates!(zeros(nrules(rules) - 1), rules, model.x0)
    @test_throws DimensionMismatch evaluate_rates!(zeros(nrules(rules)), rules, Int32[])
    # Case-insensitive float literal parsing in Nodes.
    @test Nodes.parse_literal("1E-3") === 1e-3
    @test isnan(Nodes.parse_literal("NaN"))
    @test isinf(Nodes.parse_literal("Inf"))
end
