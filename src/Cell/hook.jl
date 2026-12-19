# The 1 s hook: CME counts → ODE step → counts written back (`hook_restart.py`'s
# `hookSimulation` at Minimal_Cell db048ac).

const ODE_OUTPUT_STEP = 0.1                  # s: runODE's lsoda output step (odestep = delt/10)
const ODE_SOLVER = FBDF(linsolve=KLUFactorization())   # chosen for speed at the validated tolerances below
const ODE_RTOL = 1e-8                        # validated against the reference lsoda step
const ODE_ATOL = 1e-12                       # mM: the reference lsoda's (scipy's default)

# Python's round(x, 2): the double nearest the correctly rounded 2-decimal value.
# Printf's %.2f rounds the exact binary value correctly, as CPython's dtoa does.
py_round2(x::Float64) = parse(Float64, @sprintf("%.2f", x))

# np.isclose(a, b) at its defaults.
np_isclose(a, b) = abs(a - b) <= 1e-8 + 1e-5 * abs(b)

"""
    ode_span(time, old_time) -> Float64

The ODE time the reference integrates at a hook at `time` whose previous hook was at
`old_time` (`integrate.runODE`): the target `max(round(time − old_time, 2), 0.1)`,
reached by lsoda outputs every 0.1 s, so the span is the first accumulated multiple of
0.1 s at or past the target (np.isclose counts as reached). For example, a gap of
1.004 s integrates 0.1 summed ten times (0.9999999999999999), and 1.01 s integrates 1.1.
"""
function ode_span(time::Float64, old_time::Float64)
    isfinite(time - old_time) || throw(ArgumentError("hook times must be finite, got ($time, $old_time)"))
    target = max(py_round2(time - old_time), ODE_OUTPUT_STEP)
    t = 0.0
    while t < target && !np_isclose(t, target)
        t += ODE_OUTPUT_STEP
    end
    return t
end

"""
    ode_step(counts, span) -> Vector{Float64}

The hook's ODE step: `p` and `y0` from the counts (ODE's node DAG), integrated for
`span` seconds by FBDF with KLU at rtol 1e-8; returns the final state in mM.
"""
ode_step(X::AbstractVector{<:Integer}, span::Float64) = ode_solve(make_problem(X, span))

"""`ode_step`'s integration of an `ODEProblem` from `make_problem`: the final state in mM."""
function ode_solve(prob)
    sol = ode_integrate(prob)
    SciMLBase.successful_retcode(sol) || error("ODE step failed: $(sol.retcode)")
    y = sol.u[end]
    all(isfinite, y) || error("ODE step produced a non-finite state")
    return y
end

"""`ode_solve`'s integration, returning the solution whatever its retcode."""
ode_integrate(prob) = solve(prob, ODE_SOLVER; reltol=ODE_RTOL, abstol=ODE_ATOL, save_everystep=false, save_start=false)
