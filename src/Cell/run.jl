# One cell of the hybrid model for M minutes.
#
# The reference's recorded trajectory: block 0 of
# `rep-P.csv` is the procid's initial counts; each later block is one restart minute
# (`MinCell_restart.py`) on from the last. The first minute (`MinCell_CMEODE.py`) is
# discarded, so it is not simulated here. Each restart minute:
#   1. the CME rate constants are recomputed from the counts (`rate_rules`);
#   2. LM runs the SSA on a clock from 0 to 60 s, calling the hook at the first event at
#      or after each whole second (59 hooks; the clock reaches 60 before a 60th);
#   3. at each hook, the ODE integrates `ode_span(time, old_time)` from the hook's
#      counts and the result is written back (`writeback!`); `old_time` starts at 0;
#   4. the counts at 60 s are the next block.
# A run of M minutes records blocks 0 … M−1, so it simulates M − 1 restart minutes.

const MODEL_DIR = ODE.MODEL_DIR
const MINUTE_S = 60.0                        # s: each restart's LM simulation time
const HOOK_INTERVAL_S = 1.0                  # s: delt, the communication step

"""
    CellModel()

The shared, read-only model: the CME network (`SSA.Model`, procid 1's initial
counts), the compiled rate rules, the write-back rules, and every procid's
initial-count overrides. Each cell runs on its own copy of the rate rules (`cell_rules`),
whose workspace is not thread-safe.
"""
struct CellModel{M<:SSA.Model}
    cme::M
    rules::RateRules
    wb::WriteBack
    overrides::Dict{Int,Vector{Tuple{Int,Int32}}}   # procid => [(species index, count)]
end

function CellModel(dir::AbstractString=MODEL_DIR)
    cme = load_lm_export(joinpath(dir, "cme"))
    overrides = Dict{Int,Vector{Tuple{Int,Int32}}}()
    for line in Iterators.drop(eachline(joinpath(dir, "cme", "initial_counts.csv")), 1)
        p, i, c = parse.(Int, split(line, ','))
        push!(get!(overrides, p, Tuple{Int,Int32}[]), (i, Int32(c)))   # index is 1-based, as species.csv
    end
    CellModel(cme, RateRules(dir, cme.species), WriteBack(cme.species), overrides)
end

# Rate rules with a workspace of the cell's own; the program is shared.
cell_rules(r::RateRules) = RateRules(r.op, r.aptr, r.arg, r.lit, r.roots, similar(r.vals), r.nspecies)
cell_rules(m::CellModel) = cell_rules(m.rules)

"""
    initial_counts(model, procid) -> Vector{Int32}

The procid's initial counts: procid 1's (`cme/species.csv`) with the procid's Poisson
mRNA draws (`cme/initial_counts.csv`) in place.
"""
function initial_counts(m::CellModel, procid::Integer)
    x = copy(m.cme.x0)
    procid == 1 || haskey(m.overrides, procid) || throw(ArgumentError("no initial counts for procid $procid"))
    for (i, c) in get(m.overrides, procid, Tuple{Int,Int32}[])
        x[i] = c
    end
    return x
end

"""
    Timings

Wall time per component of one run, in seconds, in the reference breakdown's categories
(as the reference's own timing summary):
- `cme`: the SSA event loop (`run_to_hook!`, `run_segment!`);
- `ode`: the hook's ODE integration (lsoda in the reference);
- `ode_setup`: `make_problem`, i.e. `p` and `y0` from the counts (the reference's per-second
  model rebuild);
- `hook_other`: the rest of the hook (the span and the write-back);
- `rebuild`: the per-minute CME update (new clock and rate constants), plus the cell's
  setup (the reference counts its start phase's model build here too);
- `io`: recording each minute's counts (the reference's `.lm` and CSV I/O);
- `total`: the whole run, from `run_cell`'s entry to its return.
"""
mutable struct Timings
    cme::Float64
    ode::Float64
    ode_setup::Float64
    hook_other::Float64
    rebuild::Float64
    io::Float64
    total::Float64
end
Timings() = Timings(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)

const COMPONENTS = (:cme, :ode, :ode_setup, :hook_other, :rebuild, :io)

"""The components' sum: `total` less this is time outside every component ("other")."""
measured(t::Timings) = sum(getfield(t, c) for c in COMPONENTS)

# Seconds since `tic` (a time_ns() reading).
lap(tic::UInt64) = (time_ns() - tic) / 1e9

"""
    CellRun

One cell's run: `record[:, k+1]` is the counts after k minutes (block k); diagnostics
(the ODE span of every hook, and the smallest count seen after any hook or at any
minute's end); the per-component `Timings`; and, per simulated minute k (blocks k-1 to
k), its wall time and CME event count, to show cost against minute of the cycle; and
`negatives`, each (minute, species index, count) of a count below 0 after a hook (at
most `MAX_NEGATIVES`). The reference writes counts through a uint32 view
(`species_counts.py`), where -1 wraps to 2^32 - 1; here the signed count is kept, and
`negatives` records where it happens. These fields are recorded only: nothing in the
simulation reads them.

`track_min[q, k]` is the smallest value, in simulated minute k, of tracked
quantity q (`run_cell`'s `track`: a sum of counts over a species list), over the states
after each of the minute's hooks and the minute's end (block k). It sees the pools at
every hook, not only at whole minutes. It is recorded only, and empty without `track`.

`stopped` and `failure` record a run that ended before `minutes`. `stopped` is the
minute k after which `run_cell`'s `stop` returned true, or 0. `failure` is `(k, reason)`
when simulated minute k failed and `run_cell` had `ode_failure=:record`, or `nothing`:
`reason` is the ODE step's retcode (e.g. `"Unstable"`), `"NonFinite"` for a step that
succeeded with a non-finite state, `"Overflow"` for a count the write-back cannot hold,
or `"NonFiniteRates"` for a non-finite CME rate. Either way `record` holds only the
minutes that completed (blocks 0 … k for a stop, 0 … k−1 for a failure), and the
per-minute fields, `track_min`, `min_count` and `negatives` cover the same minutes;
`spans` and `nevents` include the hooks and SSA events that ran up to the failing step;
`minutes` stays the number asked for.
"""
struct CellRun
    procid::Int
    seed::Int
    minutes::Int
    jitter::Bool
    record::Matrix{Int32}                    # species × minutes
    spans::Vector{Float64}                   # ODE span of each hook, in order
    hooks_per_minute::Vector{Int}
    min_count::Int                           # smallest count after any hook or minute end
    nevents::UInt64
    timings::Timings
    minute_wall_s::Vector{Float64}           # wall time of each simulated minute
    minute_events::Vector{UInt64}            # CME events fired in each simulated minute
    negatives::Vector{NTuple{3,Int}}         # (minute, species index, count) of each count < 0 after a hook
    track_min::Matrix{Int64}                 # tracked quantity × simulated minute: smallest per-hook value
    stopped::Int                             # the minute after which `stop` ended the run, or 0
    failure::Union{Nothing,Tuple{Int,String}} # (simulated minute, retcode) of a recorded ODE failure
end

const MAX_NEGATIVES = 1000

"""
The CME's precision arms: `precision => (Tprop, Tacc)`, SSA's
propensity and accumulation types. The ODE, time and the rate rules stay Float64 in
every arm; each rate constant is rounded to `Tprop` after its rule is evaluated.
"""
const PRECISIONS = (fp64=(Float64, Float64), mixed=(Float32, Float64), fp32=(Float32, Float32))

"""
    run_cell(model, procid; seed, minutes=20, jitter=true, precision=:fp64, track=[], params=nothing,
             stop=nothing, ode_failure=:throw) -> CellRun

Simulate one cell from procid's initial counts for `minutes` recorded minutes (blocks
0 … minutes−1), with Philox key `rng_key(seed, procid)`. With `jitter=false` every hook
integrates exactly 1 s instead of the reference's span (an ablation). `precision` is
the CME's arm, a key of [`PRECISIONS`](@ref): `:fp64` (the default), `:mixed` or
`:fp32`. `track` is a list of species-index
lists, each a quantity (the sum of their counts) whose per-hook minimum is recorded in
`track_min`; it does not change the simulation. `params`, a [`Params`](@ref), runs the
model with its named kinetic constants scaled, on the parameterised path (`nothing`:
the published path).

`stop` and `ode_failure` end a run early. `stop(k, X, n)` is called after each simulated
minute k with a copy of that minute's end counts `X` and its hook count `n`; returning
true ends the run there ([`collapse_stop`](@ref) ends it at collapse). With
`ode_failure=:record`, a hook whose ODE step fails (a dead cell: `Unstable`), or gives a
non-finite state or a count that overflows, or a minute whose CME rates are not finite,
ends the run and is recorded in `failure`, instead of throwing (`:throw`, the default).
A rate rule that raises (as Python's would: a division by zero, an integer overflow) or a
propensity that overflows within a minute's SSA still throws. Neither
changes the minutes that do run: an ended run's `record` is a prefix of the full run's,
bit for bit.
"""
function run_cell(m::CellModel, procid::Integer; seed::Integer, minutes::Integer=20, jitter::Bool=true,
                  precision::Symbol=:fp64, track::AbstractVector=Vector{Int}[],
                  params=nothing, stop=nothing, ode_failure::Symbol=:throw)
    start = time_ns()
    minutes >= 1 || throw(ArgumentError("minutes must be ≥ 1, not $minutes"))
    ode_failure in (:throw, :record) ||
        throw(ArgumentError("ode_failure must be :throw or :record, not $ode_failure"))
    params === nothing || params isa Params || throw(ArgumentError("params must be a Params or nothing"))
    hasproperty(PRECISIONS, precision) ||
        throw(ArgumentError("precision must be one of $(keys(PRECISIONS)), not $precision"))
    Tprop, Tacc = getproperty(PRECISIONS, precision)
    x0 = initial_counts(m, procid)
    cme = SSA.Model(m.cme.name, m.cme.net, x0, m.cme.species)
    cell = CMECell(cme, rng_key(seed, procid); Tprop, Tacc)
    trk = Vector{Vector{Int}}(collect.(Int, track))
    ns = length(m.cme.species)
    for g in trk, i in g
        1 <= i <= ns || throw(ArgumentError("tracked species index $i out of range 1:$ns"))
    end
    return run_cell!(cell, m, procid, seed, minutes, jitter, start, trk, params, stop,   # a function barrier: the
                     ode_failure === :record)                                   # types of cell, params and stop are known inside
end

# The value of each tracked quantity in counts X, folded into the running minima `col`.
function track_fold!(col::AbstractVector{Int64}, track::Vector{Vector{Int}}, X)
    for q in eachindex(track)
        v = Int64(0)
        for i in track[q]
            v += X[i]
        end
        v < col[q] && (col[q] = v)
    end
    return col
end

function run_cell!(cell::CMECell, m::CellModel, procid, seed, minutes, jitter, start::UInt64,
                   track::Vector{Vector{Int}}=Vector{Int}[], params=nothing, stop=nothing,
                   record_failure::Bool=false)
    tm = Timings()
    rules = params === nothing ? cell_rules(m) : cell_rules(params.rules)
    X = counts(cell)
    record = Matrix{Int32}(undef, length(X), minutes)
    record[:, 1] = X
    spans = Float64[]
    nhooks = Int[]
    min_count = Int(minimum(X))
    minute_wall_s = Float64[]
    minute_events = UInt64[]
    negatives = NTuple{3,Int}[]
    track_min = fill(typemax(Int64), length(track), max(minutes - 1, 0))
    stopped, failure, done = 0, nothing, 0   # done: the last minute that completed
    tm.rebuild += lap(start)
    for k in 1:(minutes - 1)
        minute_start, events_start = time_ns(), cell.nevents
        tic = time_ns()
        k > 1 && restart_clock!(cell)
        update_rates!(cell, rules)
        tm.rebuild += lap(tic)
        if record_failure && !all(isfinite, rates(cell))
            failure = (k, "NonFiniteRates")
            break
        end
        min_count0, nneg0 = min_count, length(negatives)   # restored if the minute fails
        old_time = 0.0
        next_hook = HOOK_INTERVAL_S
        n = 0
        while true
            tic = time_ns()
            t_hook = run_to_hook!(cell, next_hook, MINUTE_S)
            tm.cme += lap(tic)
            t_hook === nothing && break
            tic = time_ns()
            span = jitter ? ode_span(t_hook, old_time) : HOOK_INTERVAL_S
            prob = params === nothing ? make_problem(X, span) : make_problem_params(X, span, params.k)
            tm.ode_setup += lap(tic)
            tic = time_ns()
            if record_failure
                sol = ode_integrate(prob)
                if !SciMLBase.successful_retcode(sol)
                    failure = (k, string(sol.retcode))
                    tm.ode += lap(tic)
                    break
                end
                y = sol.u[end]
                if !all(isfinite, y)
                    failure = (k, "NonFinite")
                    tm.ode += lap(tic)
                    break
                end
            else
                y = ode_solve(prob)
            end
            tm.ode += lap(tic)
            tic = time_ns()
            if record_failure
                try
                    writeback!(X, m.wb, y)
                catch e
                    e isa InexactError || rethrow()
                    failure = (k, "Overflow")    # X is left part-written; the minute is dropped
                    tm.hook_other += lap(tic)
                    break
                end
            else
                writeback!(X, m.wb, y)
            end
            push!(spans, span)
            xmin = Int(minimum(X))
            min_count = min(min_count, xmin)
            if xmin < 0
                for i in eachindex(X)
                    X[i] < 0 && length(negatives) < MAX_NEGATIVES && push!(negatives, (k, i, Int(X[i])))
                end
            end
            isempty(track) || track_fold!(view(track_min, :, k), track, X)
            old_time = t_hook
            next_hook += HOOK_INTERVAL_S
            n += 1
            tm.hook_other += lap(tic)
        end
        if failure !== nothing                # drop the failed minute's hooks from the minima
            min_count = min_count0
            resize!(negatives, nneg0)
            break
        end
        tic = time_ns()
        run_segment!(cell, MINUTE_S)
        tm.cme += lap(tic)
        tic = time_ns()
        push!(nhooks, n)
        record[:, k + 1] = X
        isempty(track) || track_fold!(view(track_min, :, k), track, X)
        min_count = min(min_count, Int(minimum(X)))
        tm.io += lap(tic)
        push!(minute_wall_s, lap(minute_start))
        push!(minute_events, cell.nevents - events_start)
        done = k
        if stop !== nothing && stop(k, copy(X), n)
            stopped = k
            break
        end
    end
    tm.total = lap(start)
    if done < minutes - 1                    # ended early: keep the minutes that completed
        record = record[:, 1:(done + 1)]
        track_min = track_min[:, 1:done]
    end
    return CellRun(procid, seed, minutes, jitter, record, spans, nhooks, min_count, cell.nevents, tm,
                   minute_wall_s, minute_events, negatives, track_min, stopped, failure)
end

# ---------------------------------------------------------------------------------------
# Ensembles on threads. A cell's output depends only on its model, procid, seed and
# minutes, never on the thread or process that runs it: every cell
# owns its CME state, Philox stream and rate-rule workspace, and reads the model only.

"""The CPU the calling thread is running on (`sched_getcpu`; -1 where unavailable)."""
current_cpu() = Sys.islinux() ? Int(ccall(:sched_getcpu, Cint, ())) : -1

"""The NUMA node of `cpu`, from sysfs (0 where unknown)."""
function numa_node(cpu::Integer)
    dir = "/sys/devices/system/cpu/cpu$cpu"
    isdir(dir) || return 0
    for f in readdir(dir)
        m = match(r"^node(\d+)$", f)
        m === nothing || return parse(Int, m.captures[1])
    end
    return 0
end

"""
    pin_threads(cpus=the CPUs this process may use) -> Vector{Int}

Pin Julia thread `i` to `cpus[i]` (`sched_setaffinity` on each thread itself; Linux).
Returns the CPU each thread then runs on. GC threads are not pinned.
"""
function pin_threads(cpus::AbstractVector{<:Integer}=allowed_cpus())
    Sys.islinux() || error("pin_threads is only supported on Linux")
    nt = Threads.nthreads()
    length(cpus) >= nt || throw(ArgumentError("$nt threads but $(length(cpus)) CPUs"))
    all(c -> 0 <= c < 1024, @view cpus[1:nt]) || throw(ArgumentError("CPU indices must be in 0:1023"))
    on = zeros(Int, nt)
    Threads.@threads :static for i in 1:nt
        mask = zeros(UInt64, 16)                       # a cpu_set_t of 1024 CPUs
        mask[cpus[i] ÷ 64 + 1] |= UInt64(1) << (cpus[i] % 64)
        ccall(:sched_setaffinity, Cint, (Cint, Csize_t, Ptr{UInt64}), 0, sizeof(mask), mask) == 0 ||
            error("sched_setaffinity to CPU $(cpus[i]) failed")
        yield()
        on[i] = current_cpu()
    end
    return on
end

"""The CPUs this process may run on (`Cpus_allowed_list` in /proc/self/status), in order."""
function allowed_cpus()
    Sys.islinux() || error("allowed_cpus is only supported on Linux")
    line = only(filter(startswith("Cpus_allowed_list"), readlines("/proc/self/status")))
    cpus = Int[]
    for r in split(strip(split(line, ':')[2]), ',')
        a = parse.(Int, split(r, '-'))
        append!(cpus, first(a):last(a))
    end
    return cpus
end

"""
    model_copies(model, copies) -> (copies, key)

The models an ensemble's cells read, and `key()`, which picks the calling thread's.
`copies` is
- `:shared`: every cell reads `model`;
- `:thread`: one `deepcopy` per thread, made on that thread, picked by `threadid()`;
- `:numa`: one `deepcopy` per NUMA node, made on a thread then running on that node, so
  that first touch puts its memory there, picked by the node of the current CPU. It
  means something only with threads pinned to cores ([`pin_threads`](@ref)).

`deepcopy` copies the network's topology arrays too, which every cell otherwise reads
from `model` (`with_precision` copies only the rate constants).
"""
function model_copies(m::CellModel, copies::Symbol)
    copies === :shared && return Dict(0 => m), () -> 0
    copies in (:thread, :numa) || throw(ArgumentError("copies must be :shared, :thread or :numa, not $copies"))
    key = copies === :thread ? () -> Threads.threadid() : () -> numa_node(current_cpu())
    out = Dict{Int,typeof(m)}()
    lk = ReentrantLock()
    Threads.@threads :static for _ in 1:Threads.nthreads()
        k = key()
        claimed = lock(lk) do
            haskey(out, k) ? false : (out[k] = m; true)        # placeholder until copied
        end
        if claimed
            c = deepcopy(m)
            lock(() -> (out[k] = c), lk)
        end
    end
    return out, key
end

"""
    CellStat

Where and how one cell of an ensemble ran: the thread, the CPU at its start and end,
the wall-clock (`time()`) at its start and end, and the deltas of the process's GC time
(ns; `Base.gc_time_ns`, the collections' pauses, without the wait for every thread to
reach a safepoint) and allocated bytes over it. GC stops every thread, so the GC time is
time this cell lost; the bytes are the whole process's, so they are this cell's only on
one thread.
"""
struct CellStat
    thread::Int
    cpu_start::Int
    cpu_end::Int
    t_start::Float64
    t_end::Float64
    gc_ns::UInt64
    bytes::Int64
end

"""
    run_cells(model, jobs; minutes=20, threaded=true, copies=:shared, kwargs...) -> (runs, stats)

Run one cell per `(procid, seed)` in `jobs`: serially on the calling thread, or with
`Threads.@threads :dynamic`. `copies` is as
[`model_copies`](@ref). Any other keyword (`params`, `stop`, `ode_failure`, `track`,
`jitter`, `precision`) is passed to every [`run_cell`](@ref). Returns each job's
`CellRun` and `CellStat`, in job order.
"""
function run_cells(m::CellModel, jobs::AbstractVector; minutes::Integer=20, threaded::Bool=true,
                   copies::Symbol=:shared, kwargs...)
    models, key = model_copies(m, copies)
    runs = Vector{CellRun}(undef, length(jobs))
    stats = Vector{CellStat}(undef, length(jobs))
    function one(j)
        mj = get(models, key(), first(values(models)))   # chosen once, at the cell's start;
                                             # an unpinned thread may be on a node without a copy
        cpu0, t0, gc0, b0 = current_cpu(), time(), Base.gc_time_ns(), Base.gc_bytes()
        runs[j] = run_cell(mj, jobs[j][1]; seed=jobs[j][2], minutes=minutes, kwargs...)
        stats[j] = CellStat(Threads.threadid(), cpu0, current_cpu(), t0, time(),
                            Base.gc_time_ns() - gc0, Base.gc_bytes() - b0)
    end
    if threaded
        Threads.@threads :dynamic for j in eachindex(jobs)
            one(j)
        end
    else
        foreach(one, eachindex(jobs))
    end
    return runs, stats
end

"""
    same_output(a, b) -> Bool

Whether two runs of one cell gave the same output: the same event count, the same counts at every
recorded minute, the same hook schedule and smallest count, and the same early ending
(`stopped`, `failure`). Exact equality.
"""
same_output(a::CellRun, b::CellRun) =
    (a.procid, a.seed, a.minutes, a.jitter, a.nevents, a.min_count, a.stopped, a.failure) ==
    (b.procid, b.seed, b.minutes, b.jitter, b.nevents, b.min_count, b.stopped, b.failure) &&
    a.record == b.record && a.spans == b.spans && a.hooks_per_minute == b.hooks_per_minute

"""
    output_digest(run) -> UInt64

A 64-bit FNV-1a digest of everything [`same_output`](@ref) compares, over every byte
(Base's `hash` samples large arrays), so that runs can be compared across processes. A
run that ended early (`stopped` or `failure`) also mixes those in; a run that did not
hashes exactly as before they existed, so digests recorded earlier stay valid.
"""
function output_digest(r::CellRun)
    h = 0xcbf29ce484222325
    for v in (Int64[r.procid, r.seed, r.minutes, r.jitter, r.min_count], UInt64[r.nevents], r.record, r.spans,
              Int64.(r.hooks_per_minute))
        h = fnv1a(h, reinterpret(UInt8, vec(v)))
    end
    if r.stopped != 0 || r.failure !== nothing
        fk, fr = r.failure === nothing ? (0, "") : r.failure
        h = fnv1a(h, reinterpret(UInt8, Int64[r.stopped, fk]))
        h = fnv1a(h, codeunits(fr))
    end
    return h
end

# FNV-1a over `bytes`, continuing from digest `h`.
function fnv1a(h::UInt64, bytes)
    for b in bytes
        h = (h ⊻ b) * 0x00000100000001b3
    end
    return h
end

"""
    MIN_HEALTHY_HOOKS

A healthy minute has at least this many hooks (59 or 60). Fewer means seconds with no
CME event, which a collapsed cell reaches; the first such minute is its collapse time,
`t_short`. Not exported, so that it cannot clash with a name in a caller's script."""
const MIN_HEALTHY_HOOKS = 59

"""
    collapse_stop(k, X, n) -> Bool

A `stop` for [`run_cell`](@ref) that ends a cell at collapse: after the first simulated
minute with fewer than [`MIN_HEALTHY_HOOKS`](@ref) hooks. The cell's record then ends at
its collapse minute, `t_short`."""
collapse_stop(k, X, n) = n < MIN_HEALTHY_HOOKS
