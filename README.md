# MANAGE.jl

A Julia translation of the essential **World Bank MANAGE-WB** recursive-dynamic CGE model
(GAMS original: [worldbank/MANAGE-WB](https://github.com/worldbank/MANAGE-WB), documentation:
Beyene, Britz, Christensen, Dudu and Galindev (2025), *The MANAGE-WB Applied General Equilibrium
Model of the World Bank*, PRWP 11258).

The model reads the same Excel **bridge file** as the GAMS model (SAM, sets, maps, flexible
production / demand / factor-market nesting, elasticities), calibrates the benchmark, builds a
square mixed complementarity problem in JuMP and solves it with PATH (or as a feasibility problem
with Ipopt), and runs recursive-dynamic baselines and scenarios. It ships with the Algeria (DZA,
2017, GTAP 11c POWER) dataset from the MANAGE-WB repository and a Ghana (GHA, 2011) dataset built
from GTAP 9, and reads the 2023 country databases (167 economies) that the CGE-SAMs pipeline
exports for it.

Greenhouse-gas emissions (by commodity use, factor use and output, from the GTAP 9 satellite
accounts for the bridge datasets and GTAP 12 / GTAP 11.1 for the 2023 databases, scaled to the
CAIT inventory, EDGAR where CAIT lacks the country) and a carbon tax or emission ceiling are available as an
add-on (`calibrate_emissions!`, `examples/06_carbon_tax.jl`).

Options for linking the model to a power-system model (contracted electricity trade, power
investment, input coefficients by year, the technology mix of MANAGE-WB's `fixPowerMix`) are off by
default and described in [docs/power-link.md](docs/power-link.md).

See [PLAN.md](PLAN.md) for scope, equations, design decisions and the list of features that are
deliberately left out (vintages, endogenous technical change, land-use change, MACC, damages, margins, ...).

## Quick start

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. examples/02_static.jl            # benchmark replication + tariff shock (seconds)
julia --project=. examples/03_baseline_dynamic.jl  # baseline 2018-2030 + scenario (~1 min)
julia --project=. examples/06_carbon_tax.jl        # emissions, carbon tax, emission ceiling, dynamic tax path (~2 min)
julia --project=. examples/07_power_link.jl        # options for linking to a power-system model (~30 s)
julia --project=. test/runtests.jl
```

```julia
using MANAGE, CSV, DataFrames
b  = read_bridge("data/DZA/BridgeFile_DZA.xlsx")
un = CSV.read("data/DZA/unpop_DZA.csv", DataFrame)
C  = calibrate(b; pop = 41_136_546)          # benchmark database
M  = build_model(C)                           # JuMP MCP, 10,650 equations
D  = drivers_from_bridge(b, C, un; lastyear = 2030)
bau = run_dynamic!(M, D)                      # GDP-targeted baseline, endogenous labour productivity
M2  = build_model(C)
sim = run_dynamic!(M2, D; scenario = "tariff", baseline = bau,
                   shock! = (M, y) -> y >= 2020 && foreach(i -> setfix!(M, :timp, i, 0.5 * C.timp[i]), C.iimp))
sim.summary                                   # macro table and solve status by year; sim.results is long format
```

Emissions and a carbon tax (data from `tools/gtap_emissions.jl`, already in `data/DZA` and `data/GHA`):

```julia
calibrate_emissions!(C, b; data = "data/DZA/emissions_DZA.csv", inventory = "data/DZA/ghg_inventory_DZA.csv")
M = build_model(C)
setfix!(M, :temid0, carbon_tax_rate(C, 30.0))     # 30 USD/tCO2e on all gases and emitters
solve!(M); level(M, :emighg); emissions_table(M)
apply_closure!(M, Closure(ghg_ceiling = true))    # or: cap emissions, tax endogenous (0 while the cap is slack)
setfix!(M, :ghgtarget, 0.8 * C.ghg0); solve!(M); level(M, :temid0)
# dynamic: tax path rising to 60 USD/t, or a cap at 80% of the baseline from 2020 (tax endogenous)
ctax = run_dynamic!(build_model(C), D; scenario = "ctax", baseline = bau,
                    shock! = (M, y) -> setfix!(M, :temid0, carbon_tax_rate(C, 60.0 * (y - 2017) / 13)))
cap  = run_dynamic!(build_model(C), D; scenario = "cap", baseline = bau, ghg_ceiling = true,
                    shock! = (M, y) -> setfix!(M, :ghgtarget, (y < 2020 ? 1.0 : 0.8) * bau.summary.ghg[y - 2016]))
ctax.summary.ghg, cap.summary.ctax             # emissions (Mt CO2e) and carbon tax by year
```

Emissions are in Mt CO2e (CO2, CH4, N2O, F-gases). `temid0` is the tax in model currency per Mt,
i.e. USD/tCO2e × SAM scale for the shipped datasets (`carbon_tax_rate` does the conversion).
Algeria is not a GTAP 9 region, so its emissions use the "Rest of North Africa" structure scaled to
Algeria's CAIT inventory; Ghana's are native. Land-use change, MACC abatement and revenue-recycling
rules are not implemented.

The emission cap is a ceiling, written as a complementarity pair: `ghgtarget − emighg ≥ 0 ⟂
temid0 ≥ 0`. The carbon tax is zero while emissions are below the cap (other shocks, or a given
price in `temi0`, already cut them that far) and positive when the cap binds, so emissions never
exceed the cap and the price is never negative. `set_ghg_ceiling!(M, true; floor =
carbon_tax_rate(C, 20.0))` switches the cap on in place with a price floor under it (the tax stays
at the floor while the cap is slack); `Closure(ghg_ceiling = true, ceiling_mode = :equality)` holds
emissions exactly at the target with a free tax, as the GAMS model's `emiGHG.fx` does, which turns
negative when other shocks over-deliver. The cap needs the MCP (PATH) formulation.

## Solving

`solve!(M; time_limit, max_steps)` runs PATH and, when it fails, a continuation on the fixed
variables (the shock phased in over 2, 4, ... `max_steps` steps from the last solution).
`time_limit` is the budget of the whole call, continuation included: each PATH call gets the time
that is left, and when it runs out `solve!` returns `TIME_LIMIT`. `LOCALLY_SOLVED`, `OPTIMAL` and
`ALMOST_LOCALLY_SOLVED` (Ipopt only; PATH does not return it) count as solved, in `solve!` and in
`run_dynamic!`, whose `summary.status` records each year's status (`"BENCHMARK"` for the base year);
a year that fails raises an error. `solve_opts = (time_limit = 60, max_steps = 8)` passes the
limits to every year of a dynamic run.

## Country databases (2023)

**Getting the country databases.** The databases in `data/` (one folder per `<iso3>_<year>_<family>`, listed in `data/registry.csv`) are not in git. The AEI Labs pipeline `AEILabs/CGE-SAMs` builds them (`R/11_export_manage.R`), and they are shared as `MANAGE-WB.jl-data.zip` in `1-model-databases/` of the AEI Labs Drive folder [`CGE-Stack`](https://drive.google.com/drive/folders/1bJ7Btiz4w0Tjd6_7Yc7BHUeTwWZHw5S3): unzip it in this repository's root. The Economic Policy Simulator (`AEILabs/NationalPolicyPlatform`) finds this repository at `<root>/Julia/MANAGE-WB.jl` next to `<root>/web-projects/CGE-intelligence`, or at `$EPS_MANAGE_DIR`.

The CGE-SAMs pipeline (`~/Documents/Data/CGE`, `R/11_export_manage.R`) exports a database for
142 GTAP 12 countries (all but Haiti, Kyrgyzstan and Afghanistan, whose GTAP 12 data are wrong
for them; `excluded_iso3` in the pipeline) and for 25 economies GTAP 12 has only inside composite regions
(EMERGING 2023 levels × GTAP 12 structure), all with base year 2023, into
`data/<iso3>_2023_<family>/` and lists them in `data/registry.csv` (both git-ignored; Ghana ships
in `test/data/`). A database is the proto SAM in the account labels of the GTAP-Power bridge
template (`data/templates/`), plus the country's settings, GTAP 12 demand and Armington
elasticities, emissions (GTAP 12 combustion CO2, GTAP 11.1 non-CO2 structure, scaled to the CAIT
2021 inventory), World Bank MFMod GDP growth and UN population:

```julia
db = load_database("data/ken_2023_gtap12")       # read_database + calibrate + calibrate_emissions!
M  = build_model(db.C)
D  = database_drivers(db.dir, db.C; lastyear = 2035)
bau = run_dynamic!(M, D)
```

Differences from the Algeria template: GTAP 12 has one electricity sector (`a-ely`, which copies
the template's transmission row in `fmNest`/`actPar`) instead of the GTAP-Power technologies;
capital calibrated as a steady state (depreciation = investment / capital − MFMod growth, within
3–8 %, the stock reset where that binds; DATA.md §2.2); no government debt; the GAMS GTAP converter's saving rules (positive government saving becomes a
transfer to households; household dissaving is partly rebooked against foreign saving); the MFMod
projections are the 2022 vintage shipped with the GAMS model. Each database's `summary.json`
lists its caveats.
The input data contract (files, account grammar, calibration, requirements) is [DATA.md](DATA.md).

## Other GTAP 9 regions

`tools/gtap_to_bridge.jl REG` builds a bridge file for any GTAP 9 region from the database shipped
with the GAMS model (needs the GDX tools from `tools/build_gdx.sh`):

```bash
julia --project=. tools/gtap_to_bridge.jl GHA      # → data/GHA/BridgeFile_GHA.xlsx + population/GDP CSVs
julia --project=. examples/05_ghana.jl              # benchmark, tariff shock, 2012-2020 baseline
julia --project=. tools/gtap_emissions.jl GHA       # → data/GHA/emissions_GHA.csv + ghg_inventory_GHA.csv
julia --project=. tools/gtap_emissions.jl DZA XNF   # Algeria: GTAP 9 proxy region, scaled to the DZA inventory
```

## Layout

| Path | Content |
|---|---|
| `src/bridge.jl` | Generic reader of the bridge workbook driven by its `Layout` sheet |
| `src/sam.jl` | Proto→model SAM aggregation, model sets |
| `src/nests.jl` | Production (`pnest`), final-demand (`mapK`) and factor-market (`fmNest`) nest specs |
| `src/calibration.jl`, `src/cde.jl` | Benchmark database `Calib`, pruned nest trees, CDE calibration |
| `src/model.jl`, `src/variables.jl` | Model container, equation registry (`F ⟂ x`), closures, solve, diagnostics |
| `src/eq_*.jl` | Equation blocks (production, trade, demand, income, factors, macro) with paper equation numbers |
| `src/emissions.jl` | Emission data mapping and calibration, emission equations, carbon tax and ceiling closure |
| `src/dynamics.jl`, `src/results.jl` | Recursive dynamics, drivers, long-format results |
| `src/database.jl` | Country databases from the CGE-SAMs pipeline (`read_database`, `load_database`, `database_drivers`) |
| `data/DZA/`, `data/GHA/` | Bridge file plus GDP-growth and population series (Algeria's `debt_DZA.csv` is not read), GTAP 9 emissions and CAIT inventory extracted from the GDX files |
| `data/templates/`, `data/<iso3>_2023_<family>/` | GTAP-Power bridge template; 2023 country databases exported by the CGE-SAMs pipeline (git-ignored, listed in `data/registry.csv`) |
| `tools/` | GDX library build/convert scripts, `gtap_to_bridge.jl` (GTAP 9 → bridge file), `gtap_emissions.jl` (GTAP 9 emissions + CAIT inventory) |
| `docs/equations.md` | Equation-by-equation map between the GAMS model and this code |

## Conventions

- GAMS variable names are kept (`xfac`, `pxfac`, `xa`, `paf`, `xd`, `xm`, `xe`, `pd`, `pe`, `ps`,
  `yh`, `ygov`, `savf`, `walras`, ...); labels are lower-case because GAMS labels are case-insensitive.
- Every equation is registered with the variable it determines; fixing that variable deactivates
  the equation (GAMS `.fx` semantics). Exogenous drivers and policy instruments are fixed variables
  changed with `setfix!`, so the model is built once and re-solved in place.
- Levels are read with `level(M, :name, key)`; solutions are copied into the start values after
  each solve.

## Licence

[GNU General Public License v3.0](LICENSE). The model is a translation of the World Bank's [MANAGE-WB](https://github.com/worldbank/MANAGE-WB), which is under the MIT licence; its copyright notice is in [THIRD-PARTY-NOTICES.md](THIRD-PARTY-NOTICES.md). The licence does not cover third-party data: the datasets derived from GTAP and other sources remain subject to the terms of those sources.
