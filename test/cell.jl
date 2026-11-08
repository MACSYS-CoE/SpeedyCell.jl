# Tests for the coupled cell.
#
#   julia -t 8 --project -e 'using Pkg; Pkg.test()'      # from the package root
#
# Runs offline from committed files (data/model/, test/fixtures/): the reference
# ensemble's observables and the four recorded minutes of the paper ensemble's procid 1.
# The one-cell test simulates one 20-minute cell (about 20 s on one core). The
# threaded-ensemble test runs cells serially and threaded, so it needs the threads above.

using Test
Base.include(@__MODULE__, joinpath(@__DIR__, "fixture_json.jl"))   # parsefile_json
using Statistics
using SpeedyCell.Cell
using SpeedyCell.ODE: CME_NAMES

const FIXTURES = joinpath(@__DIR__, "fixtures")
const hooks = parsefile_json(joinpath(FIXTURES, "hooks.json"))
const model = CellModel()
const sp = model.cme.species

# One cell against the reference ensemble: each observable within its mean ± 3σ.
const ONE_CELL_PROCID = 1
const ONE_CELL_SEED = 1
const ONE_CELL_MINUTES = 20              # records blocks 0–19, as a MINUTES = 20 reference run
const ONE_CELL_TIMES = [5, 10, 19]       # minutes, as the ensemble comparison
const ONE_CELL_NSIGMA = 3.0
const TIMING_SUM_TOL = 0.05         # timing components against wall time
const THREADED_JOBS = [(p, s) for s in 1:2 for p in 1:8]   # (procid, seed): 16 cells
const THREADED_MINUTES = 4
const ONE_CELL_SPECIES = ["CellSA", "CellSA_Lip", "CellSA_Prot", "CellV",
                          "M_atp_c", "M_ctp_c", "M_gtp_c", "M_utp_c"]
const ONE_CELL_AGGREGATES = Dict("agg_NTP" => ["M_atp_c", "M_utp_c", "M_ctp_c", "M_gtp_c"],
                                 "agg_dNTP" => ["M_datp_c", "M_dttp_c", "M_dctp_c", "M_dgtp_c"])

# Bit-for-bit agreement with the paper ensemble holds in the environment it ran in: Julia
# 1.11 with the committed Manifest. On Julia 1.13 the CME is still bit-identical, but the
# ODE step differs in the last bits (newer ODE-solver and sparse linear-algebra versions),
# so a cell's trajectory diverges from the paper's after enough hooks. That
# comparison is therefore asserted only with SPEEDYCELL_PAPER_ENV=1, and reported otherwise.
const PAPER_ENV = get(ENV, "SPEEDYCELL_PAPER_ENV", "0") == "1"
const ONE_CELL_RUN = Ref{CellRun}()                 # the default-precision run, for the fp64 testset

"Check `record` against the paper ensemble's recorded minutes of `ONE_CELL_PROCID`."
function check_paper_minutes(record, label)
    lines = collect(eachline(joinpath(FIXTURES, "paper_ensemble_procid1.csv")))
    pheader = split(lines[1], ',')
    pcols = [findfirst(==(s), pheader) for s in sp]
    nrows, nequal = 0, 0
    for l in lines[2:end]
        f = split(l, ',')
        parse(Int, f[1]) == ONE_CELL_PROCID || continue
        nrows += 1
        nequal += record[:, parse(Int, f[2]) + 1] == parse.(Int32, f[pcols])
    end
    @test nrows == 4
    PAPER_ENV && @test nequal == nrows
    println("$label: equals the paper ensemble's output at $nequal of its $nrows recorded minutes",
            PAPER_ENV ? "" : " (asserted only with SPEEDYCELL_PAPER_ENV=1)")
end

"`test/fixtures/reference_observables.csv` as (header, rows of Float64)."
function reference_observables()
    lines = collect(eachline(joinpath(FIXTURES, "reference_observables.csv")))
    header = split(lines[1], ',')
    return header, [parse.(Float64, split(l, ',')) for l in lines[2:end]]
end

@testset "species order" begin
    @test sp == CME_NAMES
    @test String.(hooks["species"]) == sp
end

@testset "write-back reproduces the reference hook bit for bit" begin
    # The hook's input counts plus the run's own lsoda result must give the counts the
    # reference wrote back: the conversion, CellV, the cost counters and the surface areas.
    for h in hooks["hooks"]
        X = Int32.(h["counts"])
        writeback!(X, model.wb, Float64.(h["lsoda_reference"]["y"][end]))
        @test X == Int32.(h["counts_after"])
    end
    println("write-back: counts_after reproduced exactly at all $(length(hooks["hooks"])) fixture hooks")
end

@testset "ODE span: the reference's runODE" begin
    for h in hooks["hooks"]
        @test ode_span(h["time"], h["old_time"]) == h["ode_end_s"]
    end
    # inventory.md, coupling rule 5
    for (gap, span) in [(1.004, 1.0), (1.01, 1.1), (1.17, 1.2), (0.83, 0.9), (0.97, 1.0)]
        @test isapprox(ode_span(10.0 + gap, 10.0), span; atol=1e-12)
    end
    @test ode_span(1.000983, 0.0) == sum(fill(0.1, 10))     # 0.1 summed ten times
    @test ode_span(0.004, 0.0) ≈ 0.1                         # max(gap, 0.1)
end

@testset "whole hook with our ODE step against the reference" begin
    # Not bitwise: FBDF at rtol 1e-8 against lsoda at 1e-6. Each count may differ by a
    # unit of rounding plus the integrators' difference, which the ODE test bounds (~1e-6).
    worst, ndiff = 0.0, 0
    for h in hooks["hooks"]
        X = Int32.(h["counts"])
        writeback!(X, model.wb, ode_step(X, h["ode_end_s"]))
        ref = Int32.(h["counts_after"])
        excess = maximum(abs(Int(a) - Int(b)) - 1e-5 * abs(Int(b)) for (a, b) in zip(X, ref))
        @test excess <= 1
        worst = max(worst, maximum(abs.(Int.(X) .- Int.(ref))))
        ndiff += count(X .!= ref)
    end
    println("whole hook: $ndiff count differences over $(length(hooks["hooks"])) hooks × $(length(sp)) species; " *
            "largest $worst")
end

@testset "initial counts are the reference's minute 0" begin
    header, rows = reference_observables()
    cols = [findfirst(==(s), header) for s in sp]
    @test all(!isnothing, cols)
    for r in rows
        r[2] == 0 || continue
        @test initial_counts(model, Int(r[1])) == Int32.(r[cols])
    end
end

@testset "one cell, 20 min, within the reference ensemble" begin
    t0 = time()
    run = run_cell(model, ONE_CELL_PROCID; seed=ONE_CELL_SEED, minutes=ONE_CELL_MINUTES)
    wall = time() - t0
    rec = run.record
    @test size(rec, 2) == ONE_CELL_MINUTES
    @test rec[:, 1] == initial_counts(model, ONE_CELL_PROCID)       # block 0: the discarded first minute

    # Non-negative counts after every hook and at every minute's end.
    @test run.min_count >= 0

    # The hook schedule: 59 hooks per restart minute, spans of 0.9–1.2 s as the reference's.
    @test all(==(59), run.hooks_per_minute)
    @test all(s -> 0.85 < s < 1.25, run.spans)

    # The surface-area rule holds at every block.
    ix(s) = findfirst(==(s), sp)
    @test all(rec[ix("CellSA"), :] .== rec[ix("CellSA_Lip"), :] .+ rec[ix("CellSA_Prot"), :])

    # ATP, the nucleotide pools, the surface areas and the volume against the reference.
    header, rows = reference_observables()
    value(name, k) = haskey(ONE_CELL_AGGREGATES, name) ? sum(Int(rec[ix(s), k + 1]) for s in ONE_CELL_AGGREGATES[name]) :
                     Int(rec[ix(name), k + 1])
    println("one cell: procid $ONE_CELL_PROCID, seed $ONE_CELL_SEED, $ONE_CELL_MINUTES min in $(round(wall; digits=1)) s, " *
            "$(sum(run.hooks_per_minute)) hooks, $(run.nevents) SSA events, min count $(run.min_count)")
    println("    spans: ", join(["$(count(==(s), run.spans)) × $(round(s; digits=2)) s" for s in sort(unique(run.spans))], ", "))
    println("    ", rpad("observable", 12), join([lpad("t=$k: ours, ref mean ± σ, z", 36) for k in ONE_CELL_TIMES]))
    worst = 0.0
    for name in vcat(ONE_CELL_SPECIES, sort(collect(keys(ONE_CELL_AGGREGATES))))
        c = findfirst(==(name), header)
        line = rpad(name, 12)
        for k in ONE_CELL_TIMES
            ref = [r[c] for r in rows if r[2] == k]
            μ, σ = mean(ref), std(ref)
            z = (value(name, k) - μ) / σ
            @test abs(z) <= ONE_CELL_NSIGMA
            worst = max(worst, abs(z))
            line *= lpad("$(value(name, k)), $(round(μ; digits=0)) ± $(round(σ; digits=0)), $(round(z; digits=2))", 36)
        end
        println("    ", line)
    end
    println("    largest |z| = $(round(worst; digits=2)) (tolerance $ONE_CELL_NSIGMA)")

    # The same cell as the paper ensemble's (procid 1, seed 1, threaded): in the paper's
    # environment, its recorded minutes equal that ensemble's output exactly.
    check_paper_minutes(rec, "    procid $ONE_CELL_PROCID")
    ONE_CELL_RUN[] = run

    # The per-component timings account for the wall time within 5%.
    t = run.timings
    @test abs(t.total - measured(t)) <= TIMING_SUM_TOL * t.total
    println("timings: components sum to $(round(100 * measured(t) / t.total; digits=2))% of $(round(t.total; digits=2)) s wall; " *
            "s per sim min: ", join(["$c $(round(getfield(t, c) / (ONE_CELL_MINUTES - 1); digits=3))" for c in Cell.COMPONENTS], ", "))
end

@testset "precision=:fp64 is the default cell, bit for bit" begin
    # The precision keyword, passed explicitly, must leave the fp64 model unchanged:
    # procid 1, seed 1, 20 min, equal to the default run above, and (in the paper's
    # environment) to the rows that the paper ensemble wrote for it.
    run = run_cell(model, ONE_CELL_PROCID; seed=ONE_CELL_SEED, minutes=ONE_CELL_MINUTES, precision=:fp64)
    @test same_output(run, ONE_CELL_RUN[])
    @test_throws ArgumentError run_cell(model, 1; seed=1, minutes=2, precision=:fp16)
    check_paper_minutes(run.record, "precision=:fp64, procid $ONE_CELL_PROCID seed $ONE_CELL_SEED, " *
                                    "$ONE_CELL_MINUTES min ($(run.nevents) events)")
end

@testset "the mixed and fp32 arms run" begin
    # A short run in each arm, with the ensemble driver's per-cell checks (non-negative
    # counts, 59 or 60 hooks). That the arms run in their precisions is tested in
    # cme.jl (they may still give fp64's counts over a few minutes: see there).
    fp64 = run_cell(model, 2; seed=1, minutes=3)
    for arm in (:mixed, :fp32)
        r = run_cell(model, 2; seed=1, minutes=3, precision=arm)
        @test r.record[:, 1] == fp64.record[:, 1]
        @test r.min_count >= 0
        @test all(in(59:60), r.hooks_per_minute)
        @test same_output(r, run_cell(model, 2; seed=1, minutes=3, precision=arm))   # deterministic
        println("precision arm $arm, procid 2, 3 min: $(r.nevents) events (fp64 $(fp64.nevents)), min count $(r.min_count), " *
                "record $(r.record == fp64.record ? "equal to" : "differs from") fp64's")
    end
end

@testset "the same output serially and threaded" begin
    # A cell's output depends on its key only,
    # not on the schedule. Run the same cells serially, then threaded, with each model
    # placement; every run must match the serial one exactly.
    serial, _ = run_cells(model, THREADED_JOBS; minutes=THREADED_MINUTES, threaded=false)
    nt = Threads.nthreads()
    nt > 1 || @warn "this test compares serial with threaded runs: run the tests with threads (julia -t 8)"
    for copies in (:shared, :thread, :numa)
        runs, stats = run_cells(model, THREADED_JOBS; minutes=THREADED_MINUTES, threaded=true, copies=copies)
        @test all(same_output.(serial, runs))
        @test output_digest.(serial) == output_digest.(runs)
        nthr = length(unique(s.thread for s in stats))
        println("threaded ($copies): $(count(same_output.(serial, runs))) of $(length(THREADED_JOBS)) cells × " *
                "$THREADED_MINUTES min identical to serial, on $nthr of $nt threads")
    end
    # The digest tells different cells apart.
    @test length(unique(output_digest.(serial))) == length(THREADED_JOBS)
end

@testset "tracked per-hook minima are recorded only" begin
    # Tracking changes nothing simulated,
    # and each minute's minimum is at most the minute's end value.
    ix = Dict(s => i for (i, s) in enumerate(sp))
    track = [[ix["M_atp_c"]], [ix[s] for s in ("M_atp_c", "M_utp_c", "M_ctp_c", "M_gtp_c")], [ix["M_pep_c"]]]
    plain = run_cell(model, 2; seed=1, minutes=4)
    r = run_cell(model, 2; seed=1, minutes=4, track=track)
    @test same_output(r, plain) && output_digest(r) == output_digest(plain)
    @test size(r.track_min) == (3, 3) && size(plain.track_min) == (0, 3)
    for k in 1:3, (q, t) in enumerate(track)
        @test r.track_min[q, k] <= sum(Int, r.record[t, k + 1])
    end
    @test any(r.track_min[1, :] .< r.record[ix["M_atp_c"], 2:end])   # hooks see below the minute's end
    @test all(r.track_min[2, :] .>= r.track_min[1, :])
end
