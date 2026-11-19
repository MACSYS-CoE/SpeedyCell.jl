# `data/model/`: the reference model in neutral files

**Generated from** the reference model, `Luthey-Schulten-Lab/Minimal_Cell` at `db048ac`
(`CME_ODE/program`), by an export pipeline that runs the reference's own model builds
and is not part of this package. `export_meta.json` records the provenance. Do not edit
these files by hand: SpeedyCell's tests check them against fixtures captured from the
reference (`test/fixtures/`).

`inventory.md` describes what is in the model. This file describes the format.

## How the model is captured

The reference rebuilds its ODE model every 1 s (`Simp.initModel`, in the hook) and its
CME model every minute (`MinCell_restart.py`). Both builds read the current CME counts.
The export runs both builds unchanged on *traced* counts: numbers that carry their
value and an expression of the counts. So every
count-dependent quantity is exported as an expression of the counts, not as a number.
That covers every ODE enzyme concentration, every ODE initial value, and every CME
rate constant from minute 2 on.

The expressions are a DAG in `nodes.csv`. The other files refer to its node ids.

## Files

### `nodes.csv`: `id,op,args`

Ids are 1-based and in topological order: a node's arguments always have smaller ids.

| op | args | value |
|---|---|---|
| `const` | a literal | An integer, if it has no `.`, `e` or `inf`; otherwise a float, written by Python `repr`, which round-trips exactly. |
| `count` | a CME species name | The current count of that species. It is an integer. |
| `add`, `sub`, `mul`, `div`, `pow` | `a;b` | `a+b`, `a−b`, `a·b`, `a/b` (true division), `a^b` |
| `neg`, `abs` | `a` | `−a`, `|a|` |
| `round` | `a` | Round half to even, to an integer. This is Python's `round(x)` and Julia's `round(x)`. |
| `trunc`, `floor` | `a` | Toward zero; down. |
| `floordiv`, `mod` | `a;b` | Python `//` and `%`. |
| `min`, `max` | `a;b;…` | Over any number of arguments. |
| `select_gt` | `a;b;x;y` | `x` if `a > b`, else `y` |

Integer arithmetic (int with int, for `add`, `sub`, `mul`, `pow`, `floordiv` and `mod`)
stays exact. Every other combination is Float64. Evaluated with these semantics at the
traced state, every node reproduces the reference's value bit for bit.

### `ode/` — the metabolism ODE (the hook's model)

- **`species.csv`**: `index,id,cme_index,init_node,name`.
  - The state vector `y` is in mM, in `index` order, which is odecell's order.
  - `id` is also a CME species name, at `cme_index`. Every ODE species is a CME species,
    and the counts are exchanged every 1 s.
  - `init_node` is `y`'s value at the start of each 1 s step: the count converted to mM
    at the current cell volume.
- **`parameters.csv`**: `key,value,name`. Constants that the rate expressions refer to
  by `key`. These are the media concentrations, which are odecell's explicit parameters.
- **`reactions.csv`**: `number,id,rate_form,rate`.
  - `rate` is the flux `V<number>` in mM/s, as an arithmetic expression in Python
    syntax. It uses `+ - * / **`, parentheses, numeric literals, and three kinds of
    identifier: ODE species ids (from `y`), `parameters.csv` keys, and `N__<id>` (the
    value of node `<id>`: enzyme concentrations, which depend on the counts).
  - It is odecell's own rate string, with the count-dependent numbers replaced by node
    references.
- **`stoichiometry.csv`**: `species,reaction,coefficient`.
  - `dy[species]/dt = Σ coefficient · V[reaction]`, summed in file order.
  - There is no dilution term, no unit factor, and no connection flux. The export
    asserts all three.

### `cme/` — gene expression (the LM model)

- **`species.csv`**: `index,name,initial_count`.
  - The species are in LM's order.
  - `initial_count` is procid 1's initial state. That is the state the export traced.
- **`reactions.csv`**: `index,lm_type,rate,reactants,stoichiometry`.
  - Read by `SpeedyCell.SSA.load_lm_export`.
  - `rate` is the **first minute's** rate constant, from `MinCell_CMEODE.py`. It is the
    same for every procid; the export asserts this.
  - `lm_type` is 0–3, with LM's propensities k, k·x, k·x·y and k·x(x−1)/2.
  - `stoichiometry` gives the net changes as `s:d` pairs.
- **`rate_rules.csv`**: `index,rate_node`. The rate constant of each reaction **from
  minute 2 on**. At each minute boundary it is recomputed as node `rate_node`, evaluated
  at the counts at that boundary.
  - The reference does this by rebuilding the whole CME model (`MinCell_restart.py`).
  - Reactions with constant rates point at a `const` node.
  - The network topology is the same in both builds; the export asserts this.
- **`initial_counts.csv`**: `procid,index,count`. Initial counts for the other procids,
  listed only where they differ from `species.csv`. These are the Poisson mRNA draws
  seeded by `procid·429496`.

### `export_meta.json`

Provenance (the Minimal_Cell commit, procids), sizes, the node-op histogram, and
the guards that were logged.

A **guard** is control flow on a traced value. The only one allowed is pyLM's
`rate <= 0` log line in `CMESimulation.addReaction`. It cannot change what is built. Any
other guard aborts the export.

## What is *not* data

The hook's rules for exchanging counts and concentrations are code, implemented in
`SpeedyCell.Cell` and listed in `inventory.md`: the count↔mM conversion, rounding, the cost
counters, and the surface-area and volume update.

## `params/`: the named kinetic constants

`params/` holds the same model with each named kinetic constant (805 in the ODE, 33 in
the CME) written as a symbol rather than a number, so that `SpeedyCell.Cell.Params` can
scale it at run time. The files above are unchanged by it. `params/README.md` describes
its format and which constants are named.
