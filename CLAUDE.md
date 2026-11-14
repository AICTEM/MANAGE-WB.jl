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
julia --project=. examples/06_carbon_tax.jl           # emissions, carbon tax, ceiling, dynamic tax path (~2 min)
julia --project=. examples/07_power_link.jl           # power-link options on Ghana 2023: split, baseline, dry spell (~30 s)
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
  Sign convention for lower-bounded variables (Rutherford): an equation paired with a price is
  written supply − demand, one paired with an activity/quantity as cost − revenue, so that a variable
  at its bound is a legitimate regime. Writing demand − supply ⟂ price lets PATH stop at spurious
  corners (zero land prices, shut-down activities with huge prices) — this happened before the fix.
  In `:nlp` mode equations paired with fixed variables are skipped at build time, so rebuild after
  changing a closure there.
- Never call `JuMP.value` after modifying the model; `solve!` copies the solution into start values
  (`warmstart!`) and everything reads `start_value`. `M.lastsol` keeps the last solved point.
- `solve!` falls back to a continuation on the fixed variables (2, 4, ... 32 steps from the last
  solved point) when PATH fails; large shocks (e.g. −60% oil and gas export prices) need it. It
  also moves any bound of a free variable that the last solution violates — the carbon-price
  floor under an emission cap (`set_ghg_ceiling!`) when it rose since last year.
  `time_limit` is the budget of the whole call (each PATH call gets what is left; `TIME_LIMIT` when
  it runs out). `run_dynamic!` accepts what `solve!` accepts (`_ok`: LOCALLY_SOLVED, OPTIMAL,
  ALMOST_LOCALLY_SOLVED — the last from Ipopt only) and records each year's status in `summary.status`.
- Homogeneity: doubling `er` doubles nominal variables only if the nominal debt flows (`debtpay`,
  `debtservice`) are doubled too, as in the GAMS `numtest.inc`.
- Power link (`src/powerlink.jl`, `docs/power-link.md`): `build_model(C; power = PowerLink(trade,
  investment, coef, mix))` adds options for a power-system model; the default `PowerLink()` adds no
  variable or equation, and every hook in the equation files is guarded (`hasv`, `haspowerinv`), so
  the model without options is master's (test "power link off = master" against
  `test/data/master_reference.csv`, written by `test/master_reference.jl` on master's code). Trade
  fixing makes the commodity homogeneous (border prices = domestic price); the mix and price targets
  free `lama` of the producers by fix/unfix (MCP only); `split_activity` splits `a-ely` at load time.
- The SAM helper names are `pay(s, rows, col)` (column pays rows) and `recv(s, row, cols)` (row
  receives from columns); rows receive, columns pay.
- An activity that uses a factor not listed in `fmNest` is attached to that factor's root nest
  (with a warning); under an immobile root it gets the mean activity-specific supply elasticity.
- Emissions (`src/emissions.jl`) are optional: `calibrate_emissions!(C, b; data, inventory)` fills
  `C.em`, `C.rhoemi*`, `C.emiflag`; `hasemi(C)` gates the variables, equations and the tax terms in
  `paf`, `P_pp` and `P_pxfac_pretax`. Emissions are Mt CO2e; the carbon tax `temid0` is in model
  currency per Mt, i.e. USD/t × SAM scale for the shipped datasets (`carbon_tax_rate`). The ceiling
  closure (`Closure(ghg_ceiling = true)`, `set_ghg_ceiling!`) frees `temid0` against
  `E_ghgceiling` (`(ghgtarget − emighg) / ghg0`, the gap as a share of benchmark emissions) with `ghgtarget` fixed: by default a cap, `temid0 ≥ 0`
  (lower bound = price floor), so the tax is 0 when the cap is slack; `ceiling_mode = :equality`
  drops the bound (emissions = target, tax free). `fix(v, x; force = true)` (`setfix!`) deletes
  bounds and `unfix` does not restore them, so `set_ghg_ceiling!` sets the bound whenever it frees the tax.

## Datasets

`data/DZA` (Algeria 2017, from the MANAGE-WB POW template, the reference dataset) and `data/GHA`
(Ghana 2011, generated by `tools/gtap_to_bridge.jl` from GTAP 9; regenerate with
`julia --project=. tools/gtap_to_bridge.jl GHA`, which needs `tools/bin/gdxdump` from
`tools/build_gdx.sh` and caches CSV extracts in the git-ignored `data/gtap9_csv/`).
Emission data (`emissions_<REG>.csv`, `ghg_inventory_<REG>.csv`) come from `tools/gtap_emissions.jl`;
Algeria is not a GTAP 9 region, so its file is the XNF ("Rest of North Africa") structure scaled to
the CAIT inventory of DZA (`julia --project=. tools/gtap_emissions.jl DZA XNF`).

2023 country databases (`data/<iso3>_2023_<family>/`, `data/registry.csv`, git-ignored; Ghana's
copy in `test/data/`) are exported by the CGE-SAMs pipeline (`~/Documents/Data/CGE`,
`R/11_export_manage.R`; never edit them by hand, rerun the exporter). `read_database` reads the
bridge template in `data/templates/` and replaces its SAM and Algeria-specific settings
(`params.csv`: base year, capital-output ratio, depreciation, no debt; `like:` rows for accounts
the template lacks, such as GTAP's single `a-ely`; `elasticities.csv`: CDE income/price
elasticity targets via `cde_targets` and Armington elasticities); `load_database` also calibrates
and adds emissions with an empty GTAP alias table; `database_drivers` reads MFMod growth and UN
population. Batch check: `~/Documents/Data/CGE/validation/manage_export_check/check_manage.jl`.

## Known properties of the DZA dataset

- Benchmark residuals are ~1e-14; PATH solves the tariff shock in <1 s; the 13-year baseline takes ~25 s.
- The data imply ~11% capital growth per year (investment 39% of GDP, GTAP depreciation 10% of GDP,
  K/Y = 2.6), so the baseline labour-productivity shifter `chil` becomes strongly negative. This is
  inherent in the MANAGE calibration (`capoutRate0 = vdep/0.04/GDP`), not a bug.
- Under the default closure the government deficit is endogenous and widens over the baseline as
  debt service accumulates.
- In the 2018 baseline wages rise ~45% and the export-only sugar refinery `a-sgr` shrinks to 0.2% of
  its benchmark output; with the correct complementarity signs this stays an interior solution.
- A 30 USD/t carbon tax cuts DZA GHG emissions by ~16% and solves in <1 s. On GHA the same shock
  makes PATH stop with SLOW_PROGRESS at a residual of 4e-8; the continuation in `solve!` then
  finishes it (about 100 s in total with the default limits; with `time_limit = 10` it stops at
  10 s with TIME_LIMIT, which `test/solve_and_ceiling.jl` uses).
