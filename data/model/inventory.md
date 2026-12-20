# Model inventory

What the export found in the reference model (Minimal_Cell `db048ac`).
The format is in `README.md`. The numbers below are from `export_meta.json` and the
exported tables.

**Every rate law exports.** They are all plain arithmetic (`+ - * / **`). No rate law
needs special handling.

## ODE (metabolism, rebuilt by the hook every 1 s)

| | |
|---|---|
| Species (state variables, mM) | 146, every one also a CME species |
| Reactions (fluxes) | 175 |
| Distinct rate forms | 168 (bespoke reversible Michaelis–Menten forms, plus `zeroOrderOnOff`, `FAFBA` constant uptakes, `RateForm0–5`, …) |
| Explicit parameters | 50, the media concentrations (e.g. glucose, 40 mM) |
| Count-dependent enzyme concentrations | 79, used by 158 of the 175 reactions |
| Dilution, unit factor, connection fluxes, dependent species | none (asserted) |

**What the ODE reads from the CME counts** (every 1 s):

- **Initial values.** All 146 species: count × 1000 / (N_A · V). V is the volume derived
  from `CellSA`, capped at 6.70 × 10⁻¹⁷ L.
- **Enzyme concentrations.** 94 protein counts, plus `CellSA` for the volume. Single
  proteins are used directly. Complexes use the **min** of their subunit counts (AND
  rules), and isozymes the **sum** (OR rules). Some transporters use min or sum
  combinations written by hand in `defMetRxns.py`.
- The ODE structure does not depend on the state: the traced build logged no guards.

## CME (gene expression, rebuilt every minute)

| | |
|---|---|
| Species | 2,661 |
| Reactions | 2,365: 2,002 first-order (LM type 1) and 363 second-order (type 2) |
| Rates that change at each minute boundary | 1,434 |
| Constant rates | 931 |

**Rate families** (classified by the cost counter each reaction produces):

| Family | Reactions | Depends on counts | Inputs |
|---|---|---|---|
| Transcription | 486 | yes | NTP pools (`M_atp_c`, `M_utp_c`, `M_ctp_c`, `M_gtp_c`) at volume `CellV`·10⁻¹⁹ L; for genes without proteomics, their protein count via `kcat_mod` |
| Translation | 455 | yes | the 20 charged-tRNA pools and `M_fmettrna_c`, at the volume derived from `CellSA` |
| DNA replication | 493 | yes | the dNTP pools (`M_datp_c`, `M_dttp_c`, `M_dctp_c`, `M_dgtp_c`) at volume `CellV`·10⁻¹⁹ L |
| mRNA degradation | 455 | no | — |
| Translocation | 93 | no | — |
| Other: tRNA charging, replication initiation, etc. | 383 | no | — |

In total the rate rules read 60 count species: `CellSA`, `CellV`, 29 protein counts,
the NTP and dNTP pools, and the 21 charged tRNAs.

**First minute vs later minutes.** Minute 1's rates come from `MinCell_CMEODE.py` and
are the same for every procid (`reactions.csv`, `rate`). From minute 2 on, the rates are
`rate_rules.csv` evaluated at the minute boundary's counts. The topology is identical
in both builds.

**Initial state.** Across procids 1–1000, the initial counts differ in 444 species, all
from the Poisson initial mRNA draws (`initial_counts.csv`).

## Reference behaviour reproduced deliberately

The export reproduces these exactly, because it runs the reference code. They are listed
so that nobody "fixes" them in SpeedyCell, which reproduces the reference as it is:

- **Swapped base counts in transcription.** `NMono_U = baseCount["C"]`,
  `NMono_C = baseCount["G"]`, `NMono_G = baseCount["U"]` in every transcription rate
  (`MinCell_restart.py`).
- **Two cell volumes.** Transcription and replication use `CellV`·10⁻¹⁹ L. `CellV` is an
  integer count, rounded half to even. Translation and the ODE use the unrounded volume
  from `CellSA`.
- **`partTomM` overwrites `CellV`.** Every concentration conversion also writes
  `CellV = round(V·10¹⁹)` (or 670 at the cap) back into the count map. Within one
  restart build, the transcription rates read the `CellV` from the `.lm` file. The
  replication rates, computed after the translation rates, read the overwritten
  `CellV`. The expression graph records this order.
- **`max(1, count)`** guards every pool before division.

## Coupling rules that are code, not data

These are in `in_out.writeResults` and the hook, and are reimplemented in `SpeedyCell.Cell`:

1. **ODE → counts.** Each ODE species except `CellSA*` gets
   `int(round(conc/1000 · N_A · V))`. The rounding is Python's half to even. The volume V
   is computed from `CellSA` before the update.
2. **Cost counters.** CME reactions accumulate costs: `ATP_translat`, `ATP_trsc`,
   `ATP_mRNAdeg`, `ATP_DNArep`, `ATP_transloc`, the NTP and dNTP costs for mRNA, tRNA,
   rRNA and DNA, the NMP recycling counters, and `FMET_cost`. At each 1 s hook these
   are charged against the pools, in the order in `writeResults`, and are capped at the
   pool. The unpaid remainder carries over.
3. **Surface area.** `calcLipidToSA` recomputes `CellSA_Lip`, `CellSA_Prot` and
   `CellSA` from the lipid counts and 93 membrane-protein counts (`in_out.memProtList`). It does this at
   every hook, after the counts are written back.
4. **`CellV` side effect.** As above: every `partTomM` in the hook's ODE build also
   rewrites `CellV`.
5. **Hook timing and ODE span.** LM calls the hook at the first SSA event *after* each
   whole second, not exactly on it: times like 1.000983 or 2.000005 s.
   - `integrate.runODE` sets a target of `round(time − old_time, 2)` seconds and steps
     lsoda in 0.1 s outputs until it reaches the target. So the span actually
     integrated is the target **rounded up to a multiple of 0.1 s**:
     - a gap of 1.004 integrates 1.0 s;
     - gaps of 1.01 and 1.17 integrate 1.1 s and 1.2 s;
     - a gap of 0.83 integrates 0.9 s;
     - a gap of 0.97 integrates 1.0 s.
   - In 8 reference runs (2,360 hooks), the spans were 2,289 × 1.0 s, 67 × 1.1 s,
     2 × 1.2 s and 2 × 0.9 s. Each 0.9 s span directly follows a 1.2 s one: a late
     hook leaves a short gap to the next. The net extra ODE time is 6.9 s over 40
     simulated minutes, or 0.17 s per minute (0.3%).
   - `old_time` resets to 0 at each minute's restart.
   - The hook fixtures (`test/fixtures/hooks.json`) record each hook's `time`, `old_time`, the target (`ode_target_s`)
     and the end actually integrated (`ode_end_s`, lsoda's accumulated time, e.g.
     1.0999999999999999).
   - SpeedyCell reproduces this jitter (`SpeedyCell.Cell.ode_span`). `jitter=false`
     integrates exactly 1 s, for an ablation.

## Named kinetic constants

`params/` names 838 kinetic constants so that each can take a multiplier at run time:
805 in the ODE (19 odecell parameter keys, such as kcats and Kms, named per reaction as
`<reaction>.<key>`) and 33 in the CME (14 named assignments and 19 inline literals in the
reference scripts). With every multiplier at 1 the model is the published one, bit for
bit. `params/README.md` lists what is named and what is not.
