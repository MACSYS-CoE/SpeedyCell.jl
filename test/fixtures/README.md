# Test fixtures

Captured from the reference model (`Luthey-Schulten-Lab/Minimal_Cell` at `db048ac`, run
in Lattice Microbes). Do not edit by hand.

| File | Contents | Read by |
|---|---|---|
| `hooks.json` | 20 reference hooks (procids 1–5): each hook's input counts, its lsoda step, and the counts it wrote back | `ode.jl`, `cell.jl` |
| `minutes.json` | 20 reference minute boundaries: the counts and the CME rate constants computed from them | `cme.jl` |
| `params_rates.json` | The parameterised model's ODE fluxes (9 cases, at hooks of `hooks.json`) and CME rates (6 cases, at boundaries of `minutes.json`) under random multipliers on the named constants, evaluated from `data/model/params/` when it was exported; `rtol` is the tolerance | `params.jl` |
| `reference_observables.csv` | The reference ensemble (100 cells, procids 1–100): every species' count at minutes 0, 5, 10 and 19 | `cell.jl` |

The JSON files are read by `test/fixture_json.jl`, a minimal reader for their structure,
so the tests need no JSON package.
