# `data/model/params/`: the named kinetic constants

**Generated from** the same reference build as `../` (`Minimal_Cell` at `db048ac`), by an
export pipeline that is not part of this package. `params_meta.json` records the
provenance. Do not edit these files by hand.

The published export one directory up inlines every kinetic constant as a number: an ODE
rate reads `804.3384 * ( M_g6p_c / 0.28 )`, and the CME rate graph folds and shares equal
constants. Here each named constant is a symbol instead, so it can take a multiplier at
run time (`SpeedyCell.Cell.Params`). Everything else is the published model. With every
multiplier at 1, every ODE flux and CME rate constant is bit-identical to the published
one (`test/params.jl`).

## Which constants are named

838 constants: 805 in the ODE, 33 in the CME. `classification.csv` says, for every
constant of the reference build, whether it is named (`lift=yes`). Columns:
`kind,source,class,lift,lifted_name,note`.

- `ode_key`: an odecell parameter key, named in every reaction whose rate form reads it,
  as `<reaction>.<key>` (e.g. `PGI.kcatF`). 19 keys are named (kcats, Kms and the
  transporters' constants), giving 805 constants. A key is skipped in a reaction where
  its value is 0, where the rate form does not read it, or where every catalytic
  constant is 0 (GHMT2): there a multiplier could not act.
- `cme_name`: a named assignment in a reference script, named `file:variable` (e.g.
  `MinCell_restart.py:rnaPolKcat`). 14 are named.
- `cme_site`: an inline literal, named by its `file:line:col` in the pinned source. 20
  sites give 19 constants, 17 of them named by their site. Two carry a label instead of
  a column: the `2*90` transcription cap, one constant over two sites
  (`MinCell_restart.py:538:kcat_cap`), and the literal at `MinCell_restart.py:769:21`
  (`MinCell_restart.py:769:transloc`).

Not named (`lift=no`, by `class`): physical constants and geometry, unit conversions,
odecell's debug switch (`onoff`, always 1), structural numbers (count floors, the 1s and
exponents of rate-law forms, accumulators, sequence-derived counts), fixed concentrations
written into ODE rate laws, enzyme levels (copy numbers, the fixed 0.001 mM), and
literals that only rescale a named constant (e.g. ribosome loading 0.25, which
multiplies `riboKcat`). Media stay as in `../ode/parameters.csv`.

## Files

| File | Columns | What |
|---|---|---|
| `ode_reactions.csv` | `number,id,rate_form,rate` | `../ode/reactions.csv` with each named constant written as a token `K__<i>`. Its `N__<id>` refer to the published `../nodes.csv`. |
| `ode_constants.csv` | `token,reaction,key,text,type` | Token `K__<i>` is row i: its reaction, key, and published value as odecell substitutes it. |
| `nodes.csv` | `id,op,args` | The CME rate program, in `../nodes.csv`'s format, plus op `param` (args: the constant's name). Only the nodes reachable from the rate roots. |
| `rate_rules.csv` | `index,rate_node` | Each CME reaction's rate root in `nodes.csv`, as `../cme/rate_rules.csv`. |
| `cme_constants.csv` | `name,value,source` | Each named CME constant, its published value (Python `repr`), and the `file:line` it was read from. |
| `classification.csv` | `kind,source,class,lift,lifted_name,note` | Every constant of the reference build, and whether it is named. |
| `params_meta.json` | | Provenance (the Minimal_Cell commit) and counts. |

A named constant's value is always a float. An integer literal in the reference (e.g.
`650`) becomes `650.0`, which gives the same bits in every operation it enters.

## Checks

When these files were exported, each named constant at multipliers 0.5 and 2 was checked
against the reference's own model builders with that one constant patched, to 1e-12
relative, and every constant was checked to act somewhere. `test/params.jl` checks that
SpeedyCell's parameterised path gives the exported rates to 1e-12 at such multipliers
(`test/fixtures/params_rates.json`), and the published model bit for bit at multiplier 1.
