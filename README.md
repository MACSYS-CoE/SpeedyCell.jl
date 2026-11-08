# SpeedyCell

A fast Julia implementation of the hybrid CME–ODE whole-cell model of the minimal
bacterium JCVI-syn3A (Thornburg et al., *Cell* 2022). It runs one cell, or a threaded
ensemble of cells, in memory: the gene-expression CME by exact SSA, the metabolism ODE
by a sparse stiff solver, and the reference model's coupling between them, the 1 s hook.

The model data in `data/model/` was exported from the reference implementation,
[`Luthey-Schulten-Lab/Minimal_Cell`](https://github.com/Luthey-Schulten-Lab/Minimal_Cell)
at commit `db048ac`. SpeedyCell reproduces that reference's coupling rules exactly:
- the minute-boundary CME rate constants and the hook's count↔concentration write-back
  match the reference bit for bit;
- the ODE step agrees with its lsoda step to within 1e-6;
- simulated cells fall within the reference ensemble.

## Install

Julia 1.11 or later (tested on 1.11 and 1.13).

```julia
using Pkg
Pkg.add(url="https://github.com/MACSYS-CoE/SpeedyCell.jl")
```

To reproduce the environment behind the paper's results exactly, use Julia 1.11, clone
the repository and instantiate the committed `Manifest.toml`:

```bash
git clone https://github.com/MACSYS-CoE/SpeedyCell.jl
cd SpeedyCell.jl
julia --project -e 'using Pkg; Pkg.instantiate()'
```

## Quick start

```julia
using SpeedyCell.Cell

model = CellModel()                                  # loads data/model/
run = run_cell(model, 1; seed=1, minutes=20)         # procid 1's initial state
run.record                                           # counts (species × minute), block 0 = t₀
model.cme.species                                    # the species names, in record order
```

`procid` selects one of the 1000 exported initial states, which differ in their Poisson
initial mRNA counts. `seed` and `procid` together key the cell's random stream, so a
run is deterministic.

To run many cells across threads (start Julia with `-t N`):

```julia
jobs = [(procid, 1) for procid in 1:16]              # (procid, seed)
runs, stats = run_cells(model, jobs; minutes=20)
```

The CME can also run in lower precision: `run_cell(...; precision=:mixed)` (Float32
propensities, Float64 sums) or `precision=:fp32`.

## Package layout

| Module | Contents |
|---|---|
| `SpeedyCell.SSA` | The exact SSA: reaction networks, a counter-based Philox stream, the blocked direct method |
| `SpeedyCell.CME` | Gene expression: the minute-boundary rate-constant update and restartable SSA segments |
| `SpeedyCell.ODE` | Metabolism: the ODE right-hand side, generated at precompile time from `data/model/ode/`, with a sparse AD Jacobian |
| `SpeedyCell.Cell` | One coupled cell: the 1 s hook, the write-back, the minute loop, and threaded ensembles |

`data/model/README.md` describes the model files and `data/model/inventory.md` what they
contain.

## Tests

```bash
julia --project -e 'using Pkg; Pkg.test(julia_args=["-t", "8", "--check-bounds=auto"])'
```

`--check-bounds=auto` overrides `Pkg.test`'s default of forced bounds checks, which
compile the code differently and can change the ODE step's last bits. The suite takes
about 3 minutes and runs offline from committed files. It needs threads: the
serial-versus-threaded ensemble test compares runs across them. It checks:
- the ODE step and the hook against fixtures captured from the reference;
- the CME rate update against the reference, bit for bit;
- that a cell cut into restartable segments is bit-identical to one continuous run;
- that one 20-minute cell is bit-identical to the same cell in the ensemble behind the
  paper, in the paper's environment (see below).

`test/fixtures/README.md` gives the provenance of each fixture.

**Bit-for-bit reproduction** of the paper ensemble holds in its environment: Julia 1.11
with the committed Manifest. Set `SPEEDYCELL_PAPER_ENV=1` to assert it:

```bash
SPEEDYCELL_PAPER_ENV=1 julia --project -e 'using Pkg; Pkg.test(julia_args=["-t", "8", "--check-bounds=auto"])'
```

On Julia 1.13 the CME is still bit-identical, but the ODE step differs in the last bits
(newer ODE-solver and sparse linear-algebra versions). After enough hooks, a
cell's trajectory then diverges from the paper's, while staying statistically consistent
with the reference ensemble, which the tests check on every version. Without the
variable, the suite reports the comparison but does not assert it.

## Provenance

The SSA in `src/SSA/` is copied from LowPrecSSA (Tom Kimpson, at commit `cb0abb6`), with
its arithmetic unchanged. The tests pin a trajectory in each precision to that
package's output.

To match the reference's Python arithmetic, `x ** y` calls glibc's `pow`, named
explicitly: on Julia 1.13 an unnamed `pow` resolves to a different libm, which differs
from glibc's in the last bit. Bit-exactness with the reference therefore assumes
Linux with glibc, the reference's platform.
