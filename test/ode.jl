# The ODE step generated from data/model/ matches the reference's
# lsoda step on the 20 hook fixtures in test/fixtures/hooks.json. Also checks that the
# node-DAG evaluation reproduces each hook's y0 exactly, and the generated RHS at y0
# matches the reference RHS (at 1e-12, the tolerance the Python export is held to).
#
#   julia -t 8 --project -e 'using Pkg; Pkg.test()'   # -t 8 so the concurrent jac! test has power

using SpeedyCell.ODE
using Test, Printf, SparseArrays
Base.include(@__MODULE__, joinpath(@__DIR__, "fixture_json.jl"))   # parsefile_json
import ForwardDiff
using OrdinaryDiffEqBDF: FBDF
using LinearSolve: KLUFactorization
using SciMLBase: solve, successful_retcode

const FIXTURES = joinpath(@__DIR__, "fixtures", "hooks.json")
const N_HOOKS = 20                   # 20 reference hook inputs
const RHS_RTOL = 1e-12               # for the RHS at y0
const JAC_RTOL = 1e-12               # sparse Jacobian vs dense ForwardDiff, relative to max |J|
const SOLVER_RTOL = 1e-8             # both integrators at rtol 1e-8
const SOLVER_ATOL = 1e-12            # mM; the reference lsoda's atol (scipy default)
const AGREE_RTOL = 1e-6              # agreement required
const AGREE_FLOOR_MM = 1e-6          # only species above 1 nM = 1e-6 mM
const SOLVER = FBDF(linsolve=KLUFactorization())   # the chosen solver: the fastest that passes
const N_TASKS = 8                    # concurrent jac! test: tasks, and rounds per task
const JAC_TASK_ROUNDS = 200

# Relative error of `got` against the reference `ref`, over entries with ref > floor;
# returns (max, index of the max).
function max_rel(got, ref, floor)
    worst, at = 0.0, 0
    for i in eachindex(ref)
        ref[i] > floor || continue
        e = abs(got[i] - ref[i]) / abs(ref[i])
        e > worst && ((worst, at) = (e, i))
    end
    worst, at
end

doc = parsefile_json(FIXTURES)
hooks = doc["hooks"]

@testset "ODE" begin
    @test length(hooks) == N_HOOKS
    @test doc["species"] == CME_NAMES                    # counts are in CME order

    @testset "y0 and RHS at y0" begin
        worst = 0.0
        for h in hooks
            counts = Int.(h["counts"])
            p, y0 = hook_inputs(counts)
            @test y0 == Float64.(h["y0"])                # bit for bit
            ref = Float64.(h["dydt"])
            du = similar(y0)
            rhs!(du, y0, p, 0.0)
            nz = ref .!= 0
            @test all(du[.!nz] .== 0)
            rel = maximum(abs.(du[nz] .- ref[nz]) ./ abs.(ref[nz]))
            worst = max(worst, rel)
            @test rel <= RHS_RTOL
        end
        @printf("RHS at y0: %d hooks, max relative error %.3g (tolerance %g)\n", length(hooks), worst, RHS_RTOL)
    end

    @testset "sparse Jacobian at y0" begin
        worst = 0.0
        for h in hooks
            p, y0 = hook_inputs(Int.(h["counts"]))
            J = copy(JAC_PROTOTYPE)
            jac!(J, y0, p, 0.0)
            dense = ForwardDiff.jacobian((du, u) -> rhs!(du, u, p, 0.0), similar(y0), y0)
            rel = maximum(abs.(Matrix(J) .- dense)) / maximum(abs.(dense))
            worst = max(worst, rel)
            @test rel <= JAC_RTOL
        end
        @printf("Jacobian at y0: %d hooks, max error %.3g relative to max |J| (tolerance %g)\n",
                length(hooks), worst, JAC_RTOL)
    end

    @testset "jac! from concurrent tasks" begin
        # Each task must get its own AD work buffers (jacobian! writes into them). Run with
        # julia -t 8 for real parallelism; on one thread this checks only the bookkeeping.
        ins = [hook_inputs(Int.(h["counts"])) for h in hooks]
        serial = map(ins) do (p, y0)
            J = copy(JAC_PROTOTYPE); jac!(J, y0, p, 0.0); J
        end
        works = Vector{Any}(undef, N_TASKS)
        ok = fetch.([Threads.@spawn begin
            works[k] = ODE.flux_jac_work()
            J = copy(JAC_PROTOTYPE)
            all(1:JAC_TASK_ROUNDS) do r
                i = mod1(k + r, length(ins))
                jac!(J, ins[i][2], ins[i][1], 0.0)
                nonzeros(J) == nonzeros(serial[i])
            end
        end for k in 1:N_TASKS])
        @test all(ok)
        @test allunique(objectid.(works))
        @test all(w.prep !== ODE.FLUX_JAC_PREP for w in works)
        println("jac! from $N_TASKS concurrent tasks on $(Threads.nthreads()) threads: ",
                all(ok) ? "all match the serial Jacobians" : "MISMATCH")
    end

    @testset "1 s step vs lsoda (rtol 1e-8)" begin
        println("ODE step: FBDF (KLU) at rtol $SOLVER_RTOL, atol $SOLVER_ATOL mM; ",
                "tolerance $AGREE_RTOL on species > $AGREE_FLOOR_MM mM")
        @printf("  %-22s %6s %10s  %s\n", "hook", "end_s", "max_rel", "worst species (t)")
        overall = 0.0
        for h in hooks
            ref = h["lsoda_rtol_1e-8"]
            @test ref["rtol"] == SOLVER_RTOL && ref["atol"] == SOLVER_ATOL   # matched tolerance
            ts = Float64.(ref["t"])
            @test ts[end] == h["ode_end_s"]
            prob = make_problem(Int.(h["counts"]), h["ode_end_s"])
            sol = solve(prob, SOLVER; reltol=SOLVER_RTOL, abstol=SOLVER_ATOL, saveat=ts)
            @test successful_retcode(sol)
            @test sol.t == ts
            worst, wsp, wt = 0.0, 0, 0.0
            for (k, yref) in enumerate(ref["y"])
                e, i = max_rel(sol.u[k], Float64.(yref), AGREE_FLOOR_MM)
                e > worst && ((worst, wsp, wt) = (e, i, ts[k]))
            end
            overall = max(overall, worst)
            @printf("  %-22s %6.2f %10.3g  %s (%.1f s)\n", h["label"], h["ode_end_s"], worst,
                    wsp == 0 ? "-" : ODE_IDS[wsp], wt)
            @test worst <= AGREE_RTOL
        end
        @printf("ODE step: max relative error over all hooks %.3g (tolerance %g)\n", overall, AGREE_RTOL)
    end

    @testset "input validation" begin
        @test_throws DimensionMismatch evaluate_nodes(Int32[])
        @test_throws DimensionMismatch RateParams(Float64[], copy(K_DEFAULT))
        @test_throws DimensionMismatch RateParams(ones(N_ENZYMES), Float64[])
    end
end
