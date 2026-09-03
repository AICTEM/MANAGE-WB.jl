# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

`MANAGE` is a Julia package (module in `src/MANAGE.jl`) translating the essential World Bank
MANAGE-WB CGE model from GAMS (`../MANAGE-WB`, see its `CLAUDE.md` and `paper/`). PLAN.md is the
authoritative description of scope, equations, design decisions and what is deliberately excluded.
Keep PLAN.md's roadmap and decisions current when the model changes.

## Commands

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. test/runtests.jl                    # full test suite, ~3 min (PATH + Ipopt solves)
julia --project=. examples/00_load_data.jl            # bridge file → sets (seconds)
julia --project=. examples/01_calibrate.jl            # benchmark checks
julia --project=. examples/02_static.jl               # replication + tariff shock
julia --project=. examples/03_baseline_dynamic.jl     # baseline + scenario 2018-2030, writes results/
```

Examples activate the project themselves. `results/` and `tools/bin/` are git-ignored.

## Architecture

Pipeline: `read_bridge` → `aggregate_sam`/`model_sets` → `calibrate` (returns `Calib`) →
`build_model` (returns `MModel` wrapping a JuMP model) → `solve!` → `level`/`snapshot`;
`run_dynamic!` loops `update_period!` + `solve!` over years.

- All labels are canonicalised to lower case (`canon`) because GAMS labels are case-insensitive;
  the bridge file mixes cases (`f-Capital` vs `f-capital`).
- `Calib` holds benchmark quantities/prices and calibrated parameters. Nest trees (`Tree`) are
  pruned to nonzero SAM flows; for a normal CES nest the aggregate quantity is the benchmark value
  (price 1), for an additive nest it is the volume sum; the production top node is measured at unit
  cost `px = 1/(1+tprd+tpsb)` so that the make matrix is at market prices `pp = 1`.
- Variables live in `M.v[:group][key]` (Dict per group, keys are strings or tuples); create with
  `var!`, read with `V`/`level`, fix drivers with `setfix!` (which also updates the start value —
  `JuMP.fix` alone does not, and `update_period!` reads levels from start values).
- Equations are registered with `eq!(M, name, F, x)` = `F ⟂ x`. The pairing decides which
  equation disappears when `x` is fixed; closure swaps (`Closure`, `apply_closure!`) only fix/unfix.
  In `:nlp` mode equations paired with fixed variables are skipped at build time, so rebuild after
  changing a closure there.
- Never call `JuMP.value` after modifying the model; `solve!` copies the solution into start values
  (`warmstart!`) and everything reads `start_value`. `M.lastsol` keeps the last solved point.
- `solve!` falls back to a continuation on the fixed variables (2, 4, ... 32 steps from the last
  solved point) when PATH fails; large shocks (e.g. −60% oil and gas export prices) need it.
- Homogeneity: doubling `er` doubles nominal variables only if the nominal debt flows (`debtpay`,
  `debtservice`) are doubled too, as in the GAMS `numtest.inc`.
- The SAM helper names are `pay(s, rows, col)` (column pays rows) and `recv(s, row, cols)` (row
  receives from columns); rows receive, columns pay.

## Known properties of the DZA dataset

- Benchmark residuals are ~1e-14; PATH solves the tariff shock in <1 s; the 13-year baseline takes ~25 s.
- The data imply ~11% capital growth per year (investment 39% of GDP, GTAP depreciation 10% of GDP,
  K/Y = 2.6), so the baseline labour-productivity shifter `chil` becomes strongly negative. This is
  inherent in the MANAGE calibration (`capoutRate0 = vdep/0.04/GDP`), not a bug.
- Under the default closure the government deficit is endogenous and widens over the baseline as
  debt service accumulates.
