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

## Run many cells

Start Julia with threads (`julia -t 8`), then:

```julia
jobs = [(procid, 1) for procid in 1:16]            # (initial state, seed)
runs, stats = run_cells(model, jobs; minutes=20)
```

## Test

```bash
julia --project -e 'using Pkg; Pkg.test(julia_args=["-t", "8"])'
```

The suite runs offline in a few minutes. It needs more than one thread.

## Cite

A paper describing SpeedyCell is in preparation. Until then, cite the software using
[`CITATION.cff`](CITATION.cff).
