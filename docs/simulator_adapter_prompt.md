# Prompt: add MANAGE-WB as a fourth model to the National Policy Simulator

*For an agent working in `~/Documents/web-projects/CGE-intelligence`. Written 2026-10-04. Done: the adapter is `src/models/ManageCGE.jl` there; the text below is kept as the record of the task, so its "still" and "today" refer to 2026-10-04.*

---

Add the World Bank MANAGE model (Julia package `MANAGE`, repo `~/Documents/Julia/MANAGE-WB.jl`,
branch `master`) to the National Policy Simulator as a fourth model, model id
`manage`, next to `static` (CGE), `dynamic` (SDCGE) and `climate` (CDCGE). Follow
`docs/adding-a-model.md` and the contract in `src/models/Common.jl`; use `src/models/ClimateCGE.jl`
and `src/models/DynamicCGE.jl` as worked examples. Do not modify `MANAGE-WB.jl` or the data pipeline
(`~/Documents/Data/CGE`); if you need something upstream, stop and write down exactly what.

## Why this model

Read `~/Documents/Data/CGE/docs/manage_wb_model_comparison.md` first. MANAGE adds what the other
three lack: greenhouse gases by gas (CO2, CH4, N2O, F-gases) from GTAP data scaled to each country's
national inventory; a carbon tax on every emitter including imported fuels; an emission cap solved
inside the model (the tax is then endogenous); a baseline that hits World Bank GDP projections with
labour productivity endogenous; separate tax instruments, government debt across years and a
fiscal-balance closure; CDE household demand; per-country trade elasticities. It has no climate
damages, adaptation or human-development module (CDCGE keeps those).

## Databases

`~/Documents/Julia/MANAGE-WB.jl/data/registry.csv`: 167 databases, base year 2023, families
`gtap12` (142 countries) and `hybrid` (25 economies GTAP 12 has only inside composites: EMERGING 2023
levels × GTAP 12 structure). Columns: `id` (`<iso3>_2023_<family>`), `model` (`manage`), `family`,
`label`, `country`, `base_year`, `currency` (the model unit: "billion USD", or "100 million USD" etc.
for small economies), `inscale`, `path` (a directory, `data/<id>`), `loader` (`manage_db`),
`n_sectors`, `gdp_mp`, `emissions`, `inventory`, `inventory_year`, `gdp_growth`, `caveats`. Each
database folder has a `summary.json` (serve it in the Database ⓘ). The registry and folders are
git-ignored in the model repo and rebuilt by `Rscript R/11_export_manage.R gtap12 2023` and
`... hybrid 2023` in the pipeline. `test/data/gha_2023_gtap12/` in the model repo is a committed copy
of Ghana for tests.

Note: `DEFAULT_FAMILIES` in `src/Registry.jl` still lists retired 2017 families; the 2023 update of
the platform (`gtap12`, `hybrid`, `hybrid133`) is a separate task — coordinate, and make sure
`gtap12` and `hybrid` are offered for `manage` (MANAGE has no `hybrid133`).

Validation: `~/Documents/Data/CGE/validation/manage_export_check/manage_results_2023.csv`
(one row per database: load, square build, benchmark residual, PATH benchmark solve and
replication — `bench_rgdp_dev` is the real-GDP deviation —, a 50 % tariff cut, a 30 USD/t carbon tax
and a two-year baseline). Result of the 2026-10-04 run (169 databases then; Afghanistan's and Kyrgyzstan's GTAP 12 databases have since been dropped): all 169 solve the benchmark with real GDP
reproduced to ≤ 1e-6, the tariff cut and the baseline; the carbon tax solves for 168 (Cape Verde
hits the iteration limit). Extend `scripts/import_validation.jl` to write `data/validation/manage.csv`
(`converged` = `bench_status == LOCALLY_SOLVED` and `bench_rgdp_dev < 1e-4`; `dyn_ok` =
`dyn_status == ok`; `note` = the carbon-tax status when it did not solve, and `error` if any).

## The model API (all exported by `MANAGE`)

Load it like the other models: the package's dependencies (XLSX, DataFrames, CSV, JuMP, PATHSolver,
Ipopt) are already the app's, so `include(joinpath(dir, "src", "MANAGE.jl"))` inside a wrapper
module works; source dir from `EPS_MANAGE_DIR`, default the sibling `../../Julia/MANAGE-WB.jl`
(add `"manage" => "EPS_MANAGE_DIR"` / `"MANAGE-WB.jl"` to `MODEL_SOURCE_ENV`/`MODEL_SOURCE_REPO`).

- `db = load_database(dir; emissions = true)` → `(b, C, dir)`: reads the database, calibrates
  (`C::Calib`) and adds emission coefficients. `C.year0 == 2023`; sets in `C.S`: activities `C.S.a`
  (`"a-pdr"`, …), commodities `C.S.i` (`"c-pdr"`, …), factors `C.S.fp`, household `C.S.h`,
  government `C.S.gov`; `hasemi(C)`; `C.gdp0`, `C.ghg0` (Mt CO2e). Load once per dataset and
  cache `db`; `C` is not mutated by solving.
- `M = build_model(C)` (≈1–2 s; the first build compiles for ~20–40 s): a JuMP MCP whose fixed
  variables are the instruments. **Build a fresh `M` for every run**: solving mutates it.
- `setfix!(M, :name, key, value)` sets an instrument (key omitted for scalars); `level(M, :name, key)`
  reads a level; `solve!(M; time_limit = 60, max_steps = 8)` returns a MOI status
  (`LOCALLY_SOLVED` = success) and falls back to a continuation on failure.
- Static results: `snapshot(M, scenario, year)` (long: `scenario, year, variable, idx1, idx2, idx3,
  value`, every variable), `macro_summary(M)` (NamedTuple: `gdpmp, rgdpmp, pgdpmp, consumption,
  government, investment, exports, imports, govbal, savf, kstock, chil, walras, utility, ghg,
  ctax`), `sector_table(M)` (activity output `xp`, prices, factor use), `trade_table(M)`,
  `emissions_table(M)` (emitter × gas, Mt CO2e, and the tax per Mt).
- Dynamic: `D = database_drivers(dir, C; lastyear)` (MFMod GDP growth and UN population; missing
  years default to 2 %). Baseline: `bau = run_dynamic!(build_model(C), D; verbose = false)` — GDP
  follows the projection and labour productivity `chil` is solved for. Scenario:
  `run_dynamic!(build_model(C), D; scenario = "x", baseline = bau_or_chil, shock! = (M, y) -> …)` —
  `chil` is fixed to the baseline path and GDP responds. `baseline` may be the `DynResult` or just
  its `chil` path (`Dict{Int, Float64}`), so store `bau.chil` with the cached baseline (e.g. in
  `RunResult.meta`, or as `chil` rows in the tidy table) and pass it back. Hooks:
  `on_period = (year, summary) -> …` after each solved year (progress), `abort = Ref(false)` checked
  before each year (the run returns the years solved so far), `solve_opts = (time_limit = 60,
  max_steps = 8)`. Closures: `govbal_target = true` holds the government balance / GDP at
  `:govbaltarget` with the income-tax multiplier `:tdr` adjusting; `ghg_ceiling = true` holds
  emissions at `:ghgtarget` with the carbon tax `:temid0` adjusting. A failed year raises an error
  (catch it and report the partial result). Result: `DynResult` with `.results` (long, as
  `snapshot`), `.summary` (one `macro_summary` row per year, 2023 first), `.chil`.
- Static closures: `apply_closure!(M, Closure(govbal_target = true))`,
  `Closure(ghg_ceiling = true)`.

Instruments (fixed variables; rates are ad valorem shares unless stated):

| Lever | Variable | Key |
|---|---|---|
| Import tariff | `:timp` | commodity in `C.iimp` |
| Export tax | `:texp` | commodity in `C.iexp` |
| Production tax | `:tprd` | activity |
| Sales tax (Armington) | `:tpaf` | commodity in `C.iarm` |
| Factor-use tax | `:tfac` | `(activity, factor)` |
| Income tax rate / multiplier | `:tpit` (household), `:tdr` (scalar) | |
| Government real spending share of GDP | `:rshrgdp` | `C.S.gov` |
| Foreign saving / GDP | `:savfgdp` | |
| World import / export price | `:pwmrow`, `:pwerow` | commodity |
| Activity TFP (Hicks-neutral, top nest: 1.05 = unit cost / 1.05 at given input prices) | `:lama` | activity |
| Factor-augmenting productivity | `:lamf` | production nest node |
| Factor supply shifter | `:atfmsup` | factor |
| Transfers from abroad | `:rowtransfers` | institution |
| Carbon tax (all gases, all emitters) | `:temid0` | scalar, model currency per Mt CO2e: `carbon_tax_rate(C, usd_per_tonne)` |
| Emitter- and gas-specific extra tax | `:temi0` | `(gas, agent)` |
| Emission cap (with `ghg_ceiling`) | `:ghgtarget` | scalar, Mt CO2e |
| Fiscal-balance target (with `govbal_target`) | `:govbaltarget` | scalar, share of GDP |

Units: model values are USD × 1e6 / `inscale` (the registry's `currency`), prices are 1 in 2023,
emissions Mt CO2e (AR4 GWPs). Sector codes are GTAP-65 after stripping the `a-` / `c-` prefix
(`a-ely` = GTAP `ely`), so `Catalog.sector_scheme` recognises them as GTAP-65 and `sgroup:` tokens
work; hybrids have 61 active sectors. PATH prints its banner to stdout (the app's fd capture already
handles that); MANAGE logs `@warn`/`@info` lines (factor-market fallbacks, emissions dropped at
calibration) — route them through the console or a `Logging` sink, do not print yourself.

Timing (Apple M-series, after compilation): load 0.1–0.5 s, build 1–2 s, static solve 0.1–1 s,
dynamic about 0.3–1 s per year; a hard case (small hybrid economies, large carbon taxes) can take a
minute in the continuation — cap with `solve_opts`.

## What to build

1. `src/models/ManageCGE.jl`: the adapter (`model_id = "manage"`, `catalog`, `load_dataset` for
   loader `manage_db`, `baseline_scenario`, `run_model` with console/progress/abort,
   `validate_shock`, `validate_config`, `estimate_seconds`, `run_years`, `cache_fingerprint`
   including the MANAGE git revision). Static runs (one year) and dynamic runs (2023 to a horizon
   the user picks, default 2035) as a config setting. Return levels in the tidy schema
   (`scenario, year, region, variable, index, value`; region = the ISO3).
2. Shock kinds (map each to the instruments above, with time paths for dynamic runs): tariff, export
   tax, production tax, sales tax, income tax, government spending, foreign saving, world
   import/export price, sector TFP, **carbon price** (USD/t, path; offer a coverage option — all
   gases and emitters, CO2 only, or agriculture exempt — implemented with `:temi0[(gas, agent)] =
   -carbon_tax_rate(C, p)` for the exempt pairs `(gas, agent)` in `C.emiflag` — this works for a
   given price only; under the emission cap the price is endogenous and every emitter is covered,
   so say so in the catalog caveats; at 30 USD/t on all
   gases, livestock methane makes the cut 70–95 % in a few small agrarian economies, e.g. the
   Central African Republic and Lesotho, against a median of 14 %), **emission cap** (% below the
   baseline from a start year: `ghg_ceiling = true` and `:ghgtarget` = (1 − cut) × baseline
   emissions of that year — the baseline run gives them), and a fiscal rule (`govbal_target`) as a
   setting.
3. Figures and KPIs: real GDP, consumption, investment, exports, imports, government balance;
   GHG emissions in total, by gas and by emitter (`emiseca`), the carbon price and carbon-tax
   revenue; sector output (`xp`) and prices; factor prices. Report deviations from the baseline the
   way the other models do.
4. Registration: `BaselineStore.jl` model order and adapter map, `Registry.jl` source maps, the
   `app.jl` include chain, settings (`SETTING_KEYS`, defaults, conversions, `@in` fields) for
   horizon, fiscal closure and solve time limit, the model prose and ⓘ help in `public/js/app.js`,
   the Dockerfile COPY and env var.
5. Presets in `data/presets/manage/`: carbon tax rising to 50 USD/t by 2030; emissions 20 % below
   baseline from 2026; 50 % tariff cut; fiscal consolidation (balance target) with a carbon tax
   whose revenue cuts the deficit.
6. Assistant: `guides.py`, `system_prompt.py`, `resolve.py` synonyms (MANAGE, World Bank model,
   carbon cap / emission ceiling / NDC target, all-gas emissions).
7. Validation import (above) and tests: an adapter test file using
   `MANAGE-WB.jl/test/data/gha_2023_gtap12` plus two or three registry databases when present
   (static and dynamic smoke runs, abort mid-run, tidy-schema assertions, carbon price lowers
   emissions, the emission cap is met in every year, the baseline hits the GDP path).
8. Docs: README model table, `docs/adding-a-model.md` if the contract needed anything new,
   `docs/integration-notes.md` (known limitations: no climate damages; electricity is one sector;
   MFMod projections are the 2022 vintage; emissions exclude land-use change; hybrids book input and
   factor taxes as output tax), PLAN.md.

Run the existing test suites before and after; nothing in the other three adapters should change.
