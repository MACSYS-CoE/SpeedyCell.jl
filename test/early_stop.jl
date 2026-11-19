# Tests for run_cell's early endings: the `stop` callback and `ode_failure=:record`.
#
#   julia -t 8 --project -e 'using Pkg; Pkg.test()'      # from the package root
#
# Runs offline from committed files. A stopped or failed run must be a prefix of the full
# run, bit for bit, and the default path must be unchanged (its `stopped` is 0, its
# `failure` nothing, and its digest as before).

using Test
using Logging
using SpeedyCell.Cell
using SpeedyCell.ODE: K_NAMES

const model = CellModel()

# Multipliers whose ODE step fails in minute 1 for procid 46, seed 1: amino-acid ABC
# transport ×9.2 (forward kcats), glycolysis ×0.113 and ATP synthase ×0.114 (forward and
# reverse kcats).
const FAIL_MULT = let s = Dict{String,Float64}()
    for n in K_NAMES
        occursin(r"^R_[A-Z]+4abc\.kcatF$", n) && (s[n] = 9.2)
        occursin(r"^(PGI|PFK|FBA|TPI|GAPDP?|PGK\d*|PGM|ENO|PYK\d*)\.kcat[FR]$", n) && (s[n] = 0.113)
        occursin(r"^ATPase\.kcat[FR]$", n) && (s[n] = 0.114)
    end
    s
end

# A milder version of the same groups (×3, ×0.3, ×0.3), whose ODE step fails after
# minute 1. The minute is not asserted: it is near a threshold, and the trajectory
# differs by CPU type.
const LATE_FAIL_MULT = Dict(n => (v > 1 ? 3.0 : 0.3) for (n, v) in FAIL_MULT)

# `output_digest` as it was before `stopped` and `failure` existed.
function legacy_digest(r::CellRun)
    h = 0xcbf29ce484222325
    for v in (Int64[r.procid, r.seed, r.minutes, r.jitter, r.min_count], UInt64[r.nevents], r.record, r.spans,
              Int64.(r.hooks_per_minute))
        for b in reinterpret(UInt8, vec(v))
            h = (h ⊻ b) * 0x00000100000001b3
        end
    end
    return h
end

@testset "early endings" begin

@testset "stop: a prefix of the full run, bit for bit" begin
    full = run_cell(model, 1; seed=1, minutes=6)
    @test full.stopped == 0 && full.failure === nothing
    seen = Tuple{Int,Int,Vector{Int32}}[]
    r = run_cell(model, 1; seed=1, minutes=6, stop=(k, X, n) -> (push!(seen, (k, n, copy(X))); k == 3))
    @test r.stopped == 3 && r.failure === nothing && r.minutes == 6
    @test r.record == full.record[:, 1:4]
    @test r.hooks_per_minute == full.hooks_per_minute[1:3]
    @test r.minute_events == full.minute_events[1:3]
    @test r.spans == full.spans[1:length(r.spans)] && length(r.spans) == sum(r.hooks_per_minute)
    @test [s[1] for s in seen] == 1:3
    @test all(s[2] == full.hooks_per_minute[s[1]] && s[3] == full.record[:, s[1] + 1] for s in seen)
    never = run_cell(model, 1; seed=1, minutes=6, stop=(k, X, n) -> false)
    @test never.stopped == 0 && same_output(never, full)
    last = run_cell(model, 1; seed=1, minutes=6, stop=(k, X, n) -> k == 5)   # the same record, but a stop
    @test last.stopped == 5 && last.record == full.record
    @test !same_output(last, full) && output_digest(last) != output_digest(full)
    @test output_digest(never) == output_digest(full)
    kept = Vector{Int32}[]
    poke = run_cell(model, 1; seed=1, minutes=6, stop=(k, X, n) -> (push!(kept, X); X[1] += 1000; false))
    @test same_output(poke, full)                       # the callback's X is a copy
    @test all(kept[k][2:end] == full.record[2:end, k + 1] for k in 1:5)   # each its own minute
    rec = run_cell(model, 1; seed=1, minutes=6, ode_failure=:record)        # no failure: the default run
    @test rec.failure === nothing && same_output(rec, full)
    trk = [[1, 2], [3]]
    tfull = run_cell(model, 1; seed=1, minutes=6, track=trk)
    tstop = run_cell(model, 1; seed=1, minutes=6, track=trk, stop=(k, X, n) -> k == 3)
    @test size(tstop.track_min) == (2, 3) && tstop.track_min == tfull.track_min[:, 1:3]
    # A healthy cell never trips collapse_stop.
    @test same_output(run_cell(model, 1; seed=1, minutes=6, stop=collapse_stop), full)
    @test collapse_stop(1, Int32[], Cell.MIN_HEALTHY_HOOKS - 1) && !collapse_stop(1, Int32[], Cell.MIN_HEALTHY_HOOKS)
end

@testset "digests of full runs are unchanged" begin
    # A full run hashes exactly as before `stopped` and `failure` existed, so digests
    # recorded earlier stay valid. The trajectory differs between platforms and package
    # versions, so this compares with the earlier formula, not with a stored value.
    r = run_cell(model, 2; seed=1, minutes=6)
    @test output_digest(r) == legacy_digest(r)
    @test output_digest(run_cell(model, 2; seed=1, minutes=6, params=Params(model))) == legacy_digest(r)
    @test output_digest(run_cell(model, 2; seed=1, minutes=6, stop=(k, X, n) -> false)) == legacy_digest(r)
    s = run_cell(model, 2; seed=1, minutes=6, stop=(k, X, n) -> k == 5)   # the same record, but a stop
    @test s.record == r.record && output_digest(s) != legacy_digest(s)
end

@testset "ode_failure=:record: the failing minute is recorded" begin
    @test length(FAIL_MULT) == 63
    P = Params(model; multipliers=FAIL_MULT)
    r = with_logger(NullLogger()) do
        run_cell(model, 46; seed=1, minutes=3, params=P, ode_failure=:record)
    end
    @test r.failure == (1, "Unstable") && r.stopped == 0
    @test size(r.record, 2) == 1 && isempty(r.hooks_per_minute)
    @test r.record[:, 1] == run_cell(model, 46; seed=1, minutes=1).record[:, 1]
    @test !isempty(r.spans)                  # the hooks before the failing one ran
    late = Params(model; multipliers=LATE_FAIL_MULT)
    rl = with_logger(NullLogger()) do
        run_cell(model, 46; seed=1, minutes=6, params=late, ode_failure=:record)
    end
    # Near a threshold, so on some CPUs it may not fail within 6 minutes, or may fail with
    # another reason: only the prefix property is asserted, when it does fail.
    kf = rl.failure === nothing ? 0 : rl.failure[1]
    if kf < 2
        @test_skip "LATE_FAIL_MULT did not fail after minute 1 on this CPU: $(rl.failure)"
    else
        pre = run_cell(model, 46; seed=1, minutes=kf, params=late)         # blocks 0 … kf-1 only
        @test rl.record == pre.record
        @test rl.hooks_per_minute == pre.hooks_per_minute && rl.minute_events == pre.minute_events
        @test rl.min_count == pre.min_count && rl.negatives == pre.negatives   # the failed minute dropped
        @test rl.spans[1:length(pre.spans)] == pre.spans && length(rl.spans) > length(pre.spans)
    end
    err = try
        with_logger(NullLogger()) do
            run_cell(model, 46; seed=1, minutes=3, params=P)
        end
        nothing
    catch e
        e
    end
    @test err isa ErrorException && startswith(err.msg, "ODE step failed: Unstable")
    @test_throws ArgumentError run_cell(model, 1; seed=1, minutes=2, ode_failure=:ignore)
    println("ode_failure=:record: procid 46 fails in minute 1 under FAIL_MULT, under LATE_FAIL_MULT: $(rl.failure)")
end

@testset "ode_failure=:record: non-finite CME rates are recorded" begin
    # A finite constant whose rates overflow to Inf; checked before any hook, so the record
    # is block 0 alone.
    n = "MinCell_restart.py:rnaPolKcat"
    P = Params(model; multipliers=Dict(n => floatmax(Float64) / param_defaults()[n] / 2))
    r = run_cell(model, 1; seed=1, minutes=3, params=P, ode_failure=:record)
    @test r.failure == (1, "NonFiniteRates") && size(r.record, 2) == 1 && isempty(r.spans)
    @test_throws ErrorException run_cell(model, 1; seed=1, minutes=3, params=P)   # :throw
end

@testset "ode_failure=:record: a zero Km and a write-back overflow" begin
    P = Params(model; multipliers=Dict("PGI.KmSub1" => 0.0))   # a divisor at 0: NaN fluxes
    r = with_logger(NullLogger()) do
        run_cell(model, 1; seed=1, minutes=3, params=P, ode_failure=:record)
    end
    @test r.failure !== nothing && r.failure[1] == 1 && size(r.record, 2) == 1
    # The "Overflow" branch relies on writeback! throwing InexactError for a count that
    # does not fit.
    @test_throws InexactError writeback!(copy(initial_counts(model, 1)), model.wb,
                                         fill(1e30, length(model.wb.ode_cme)))
end

@testset "run_cells forwards run_cell's keywords" begin
    jobs = [(1, 1), (2, 1)]
    runs, _ = run_cells(model, jobs; minutes=6, threaded=false, stop=(k, X, n) -> k == 2)
    @test all(r.stopped == 2 && size(r.record, 2) == 3 for r in runs)
    @test same_output(runs[1], run_cell(model, 1; seed=1, minutes=6, stop=(k, X, n) -> k == 2))
end

end
