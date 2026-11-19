# SpeedyCell

[![CI](https://github.com/MACSYS-CoE/SpeedyCell.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/MACSYS-CoE/SpeedyCell.jl/actions/workflows/CI.yml)

SpeedyCell simulates a whole living cell in seconds. It is a fast Julia implementation of
the hybrid CME–ODE model of the minimal bacterium JCVI-syn3A
([Thornburg et al., *Cell* 2022](https://doi.org/10.1016/j.cell.2021.12.025)): stochastic
gene expression coupled to deterministic metabolism. A 20-minute cell runs in about 15 s on
one core, and an ensemble runs across threads.

## Install

Julia 1.11 or later.

```julia
using Pkg
Pkg.add(url="https://github.com/MACSYS-CoE/SpeedyCell.jl")
```

Or clone it to work on the code:

```bash
git clone https://github.com/MACSYS-CoE/SpeedyCell.jl
cd SpeedyCell.jl
julia --project -e 'using Pkg; Pkg.instantiate()'
```

The first install precompiles the dependencies, which takes a few minutes.

## Run a cell

```julia
using SpeedyCell.Cell

model = CellModel()                                # load the model
run = run_cell(model, 1; seed=1, minutes=20)       # simulate 20 minutes
run.record                                         # counts: species × minute
model.cme.species                                  # species names, in record order
```

The second argument picks one of 1000 initial states. A run is deterministic given that
state and `seed`. The first call also compiles the code, so expect it to take longer.

## Change the kinetic constants

Any of the model's 838 named kinetic constants (805 in the metabolism, 33 in gene
expression) can be scaled at run time, without regenerating the model:

```julia
param_names()                                      # every name, e.g. "PGI.kcatF"
params = Params(model; multipliers=Dict("PGI.kcatF" => 2.0,
                                        "MinCell_restart.py:rnaPolKcat" => 0.5))
run = run_cell(model, 1; seed=1, minutes=20, params=params)
```

Constants left out keep their published values. With every multiplier at 1 the run is
identical to the default one. `data/model/params/README.md` explains the names.

## Stop a cell early

`stop` ends a run after any minute: it is called with the minute, the counts and the
number of 1 s hooks in that minute. `collapse_stop` ends a cell when it collapses. With
`ode_failure=:record`, a failed metabolism step ends the run instead of throwing:

```julia
run = run_cell(model, 1; seed=1, minutes=120, params=params,
               stop=collapse_stop, ode_failure=:record)
run.stopped, run.failure                           # 0 and nothing if it ran to the end
```

An ended run's record is the first part of the full run's, unchanged.

## Run many cells

Start Julia with threads (`julia -t 8`), then:

```julia
jobs = [(procid, 1) for procid in 1:16]            # (initial state, seed)
runs, stats = run_cells(model, jobs; minutes=20)
```

`run_cells` passes `params`, `stop`, `ode_failure` and `run_cell`'s other keywords to every cell.

## Test

```bash
julia --project -e 'using Pkg; Pkg.test(julia_args=["-t", "8"])'
```

The suite runs offline in a few minutes. It needs more than one thread.

## Cite

A paper describing SpeedyCell is in preparation. Until then, cite the software using
[`CITATION.cff`](CITATION.cff).
