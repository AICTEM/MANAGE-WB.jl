# MANAGE-WB.jl input data specification

What data this model needs, and in exactly what shape.

This document is the contract, not a tutorial. It is derived from the source at commit `f1e8563`
and from the CGE-SAMs exporter `~/Documents/Data/CGE/R/11_export_manage.R` at `5d0b358`
(cited as `export:<line>`); other citations are `src/<file>:<line>`. Where the code and the prose
(README, PLAN.md, the exporter's header) disagree, the code wins and the difference is flagged.
**(unverified)** marks what could not be checked in code.

**On paths.** `read_bridge(path)`, `read_database(dir; templates)`, `load_database(dir)` and
`database_drivers(dir, C; lastyear)` all take their location as an argument. Only the bridge
template has a default, `TEMPLATE_DIR = data/templates/` relative to `src/` (`database.jl:16`).
The 2023 databases sit in the git-ignored `data/<iso3>_2023_<family>/`; the exporter writes to
`$MANAGE_DATA` instead when it is set (`export:53`).

---

## 1. The two entry points

| | (A) bridge workbook | (B) CSV database folder |
|---|---|---|
| you supply | one Excel bridge file in the GAMS MANAGE-WB layout | a folder of CSVs exported by the CGE-SAMs pipeline |
| first call | `read_bridge(path)` → `calibrate(b; pop)` | `load_database(dir)` (= `read_database` + `calibrate` + emissions) |
| drivers | `drivers_from_bridge(b, C, unpop; lastyear)` | `database_drivers(dir, C; lastyear)` |
| emissions | `calibrate_emissions!(C, b; data, inventory)`, GTAP 9 alias table | inside `load_database`, empty alias table (`database.jl:204-206`) |
| shipped | `data/DZA/` (Algeria 2017, GTAP 11c Power, the reference), `data/GHA/` (Ghana 2011, GTAP 9) | `data/<iso3>_2023_<family>/` (167), `test/data/gha_2023_gtap12/` |
| called by | `test/runtests.jl`, `examples/00`–`06` | the tests, the pipeline's `check_manage.jl`, the EPS app (`CGE-intelligence/src/models/ManageCGE.jl`) |

Both converge on `Bridge → aggregate_sam → model_sets → calibrate → Calib → build_model →
solve! / run_dynamic!`. (B) *is* (A): `read_database` reads the template bridge named in
`params.csv` for its sets, maps, nests and defaults, then swaps in the country's SAM and settings
(`database.jl:101-174`). Everything in §3–§5 about the SAM therefore holds for both.

### 1.1 The bridge workbook (A)

`read_bridge` reads exactly the symbols its `Layout` sheet lists: a header row with `Name` in
column C, then per symbol its type (B: `dset`, `set`, `par`), name (C), anchor `Sheet!Cell` (D),
`rdim` (E) and `cdim` (F), with GDXXRW conventions (`bridge.jl:88-107`). A `par` without dimensions
gets `rdim = cdim = 1` (`:103`); a symbol on a missing sheet is skipped with a warning (`:170-173`).
Labels are lower-cased (`canon`, `:17-20`); `eps` reads as 0 and `inf` as `Inf` (`:28-38`).

| symbol | used for | required |
|---|---|---|
| `SAM0` | proto SAM, accounts suffixed `_0`, rows receive and columns pay | yes |
| `mapis` | proto → model account; an unmapped SAM account is an error (`sam.jl:37`) | yes |
| sets `l cap lnd natres e inv ginv row debt`; `baseyear` | roles of accounts (§3.1); `C.year0`, default 2017 (`calibration.jl:223-224`) | `cap` with one member |
| `maptax` | tax type → account: `dtx ptx stx mtx etx` (+ `vat ctx psb ssb`, `na` in the template) | for non-factor taxes |
| `pnest`, `subselas` | production nests: rows (`all` or an activity, child), columns parent nests; σ and `additive` (`nests.jl:24-45`) | yes |
| `actPar` | per-activity σ of `va`, `cap_labsk_ener`, `ener`, …, `depr`, `omegap0` | no |
| `comPar` | per-commodity `sigmam0 omegax0 sigmas0 etae0 omegam0` (`nests.jl:75-80`) | no |
| `defPar` | scalars (§7) | no |
| `mapKNestShr`, `sigmacNest0` | final-demand bundles and their σ (`nests.jl:91-107`) | yes |
| `hohPar`, `othPar` | household `incElas0`/`prcElas0` per top bundle, `hpop0`; `sigmaf0` of government and investment | no |
| `fmNest`, `fmNestPar` | factor-market trees: members, `omegaCET`, `additive`, `factSupElas` (`nests.jl:127-144`) | yes |
| `GDPComposition` | baseline growth, row (`bas`, `gdp`), a column per year | no (2 %) |
| `mapcGTAP`, `mapaGTAP`, `mapaagr` | GTAP code → proto account (emissions); activity aggregates | for emissions |

Every other sheet (Energy, MACC, Labor0, …) is loaded and ignored, except `PowerMix`, which
`power_mix(b)` reads for the power-mix targets (§11.2). Population comes
from a table `cohort, year, pop_thousands` (`data/DZA/unpop_DZA.csv`): total persons go to
`calibrate(b; pop)`, the table to `drivers_from_bridge`, which takes growth from
`GDPComposition` or 2 % (`dynamics.jl:26-42`; `examples/05_ghana.jl` substitutes the MFMod CSV).
`data/DZA/debt_DZA.csv` is read by no code. The GHA bridge comes from `tools/gtap_to_bridge.jl`
(GTAP 9; gtapSamV6.gms without its two saving corrections; AEZ land folded into `f-land`).

## 2. The CSV database folder, file by file

| file | needed | read by | becomes |
|---|---|---|---|
| `sam.csv` | yes | `read_database` | the template's `SAM0` |
| `params.csv` | yes (`template` row) | `read_database` | template, base year, `defPar` overrides, `like:` rows |
| `elasticities.csv` | no | `read_database` | `comPar` Armington/CET, `hohPar` CDE targets |
| `emissions.csv`, `ghg_inventory.csv` | no | `load_database` | emission coefficients, scaled by gas |
| `gdp_growth.csv` | no | `database_drivers` | baseline real GDP targets |
| `population.csv` | no | `load_database`, `database_drivers` | household population, labour supply growth |
| `summary.json` | no | nothing in MANAGE.jl | provenance and caveats |

### 2.1 `sam.csv`

Columns `row, col, value`, one line per cell with |value| > 1e-12 (`export:267`); `value` is the
payment **from the column account to the row account**, in **million USD** at base-year prices.
Labels are canonicalised and duplicates summed (`database.jl:106-114`). Negative values are
legal and in the 167 databases occur only in tax cells (subsidies in `t-stx×c`, `t-prodtax×a`,
`t-exp×c`, `t-<factor>×a`, and the matching `g×t`) and in savings (`i×w`, `i×g`, `i×h`). Every
quantity cell (make, intermediate and final use, factors, trade) is non-negative (§5).

### 2.2 `params.csv`

`name,value`, all read as strings, names lower-cased (`database.jl:102-103`). The exporter writes
(`export:277-279`):

| name | Kenya | effect |
|---|---|---|
| `template` | `BridgeFile_GTAP_POW_template.xlsx` | bridge in `templates/` supplying sets, maps, nests, defaults; missing → `KeyError` |
| `baseyear` | 2023 | `C.year0`; without it the template's 2017 (`database.jl:125`) |
| `gtapversion` | `v12p3_y2023_oct_2025` (hybrids: `EMERGING 2023 levels x gtap12 structure (xwf)`) | provenance only |
| `inscale` | 0.001 | SAM multiplier into model units (`sam.jl:31,49`): billion USD; 0.01, 0.1 or 1 where GDP is small, so that model GDP ≥ ~10 (`export:273`); 152 / 12 / 2 / 1 databases |
| `capoutrate0` | 1.950 | K₀ / GDP₀ (steady state, below) |
| `depr0` | 0.0599 | depreciation; also clears the template's per-activity `actPar` rates (`database.jl:136-141`) |
| `debtstkd0 debtstkf0 debtintd0 debtintf0` | 0 | no government debt |
| `gdp` | 108038.9 | GDP at market prices, million USD; stored as `defPar gdp`, read by no equation (a check: `C.gdp0 = gdp × inscale`) |
| `like:a-ely_0` | `a-tnd_0` | rows the extra electricity activity copies (§3.3) |

Any other numeric row overrides the `defPar` scalar of that name (`database.jl:134`); a
non-numeric value other than the three above is ignored silently. The template's
`GDPComposition` (Algeria's path) is always dropped (`database.jl:142`).

**Capital is calibrated to a steady state** (`steady_capital`, `export:248-258`). With `g` the
geometric mean of MFMod growth over 2024–2035 (missing years 2 %), clamped to [0.5, 8] %:
`depr0 = I/K − g` at GTAP's `K = VKB`, bounded to [3, 8] %. Where a bound binds (58 of 167:
28 at 3 %, 30 at 8 %) the stock is reset, `capoutrate0 = I/(g + depr0)/GDP`; otherwise
`capoutrate0 = VKB/GDP`. Either way `K₁ = (1 − δ)K₀ + I₀ = (1 + g)K₀`, so capital starts on the
economy's projected growth path. GTAP's own `VDEP/VKB` is 4 % everywhere. Ghana's test copy is
bound (3 %, K/Y 1.33 against GTAP's 1.76). `summary.json` `capital` records `g`, I/GDP, GTAP's
K/GDP and depreciation, the unbounded rate and `stock_reset`; reset databases carry a caveat.

### 2.3 `elasticities.csv`

`gtap,incp,subp,esbd`, one row per GTAP sector, the country's GTAP 12 values (`export:281-282`).

- `esbd` → `comPar` `sigmam0` **and** `omegax0` of `c-<gtap>` (`database.jl:147-153`): the
  Armington elasticity and the domestic/export CET elasticity are both ESBD, as in the template.
- `incp`, `subp` (CDE expansion and substitution parameters by commodity) are averaged with the
  household's benchmark purchases up the `mapKNestShr` tree (`cde_targets`, `database.jl:57-85`)
  and turned into income and own-price elasticity targets of the nine top bundles (`crops
  meatdairy foodother clothing manu hot_trad serv trans housener`) with the gtapSamV6.gms formulas
  (`:81-83`), written into `hohPar` (`:164-171`):
  `η_k = (ip_k·sp_k − Σ s·ip·sp)/Σ s·ip − (sp_k − 1) + Σ s·sp`,
  `ε_k = (1 − sp_k)(s_k − 1) − s_k(sp_k + η_k − Σ s·sp)`.

Without the file the template's (Algeria's) targets and elasticities apply.

### 2.4 `emissions.csv`

`em,src,usr,value`, **Mt CO2e** (`emissions.jl:26`); the same format `tools/gtap_emissions.jl`
writes for DZA and GHA. `em` is `co2`, `ch4`, `n2o` or `f-gas`. `src` is a GTAP commodity code
(combustion CO2 by fuel, input-linked non-CO2), `lnd0` or `cap0` (land- and capital-linked: soils,
livestock) or `emixp` (output-linked, process). `usr` is a GTAP activity code or `h0`, `gov0`,
`inv0`. CO2 is GTAP 12 combustion (`mdf mmf` by firms, `mdp mmp mdg mmg mdi mmi` by final users,
`export:169-177`); non-CO2 is GTAP 11.1 (2017) of the country's region or its composite, scaled
per unit of activity for composite members and capped (`export:180-200`). The GWP basis of the
GTAP 11.1 non-CO2 values is the pipeline's stage 04e **(unverified)**; for gases with an
inventory total it cancels in the scaling (§8).

### 2.5 `ghg_inventory.csv`

`category,em,year,value`, Mt CO2e (AR4 per `export:23`). CAIT, else EDGAR (`export:231-238`):
161 CAIT, 5 EDGAR, Palestine none (no file, unscaled). Categories `Agri Build ElecHeat Fugi Indu
LULUCF ManuCons Trans Waste`. Only the year nearest the base year is used (2021 for the 2023
databases) and `lulucf`/`bunkerfuels` are excluded (`emissions.jl:105-116`).

### 2.6 `gdp_growth.csv`

`year,gdp_growth_pct`: World Bank MFMod real GDP growth in **percent**, years after the base
year (`export:274`), from `MFMODgdp.gdx` shipped with the GAMS model (the 2022 vintage, per the
exporter's caveat **(unverified)**). 154 files run
to 2100, 6 stop at 2024, 7 databases have none (CUB ESH PRI PRK SHN TKM TWN). Any year missing
gets `default_growth = 2.0` (`database.jl:217-225`).

### 2.7 `population.csv`

`cohort,year,pop_thousands`, cohorts `PLT15 P1564 P65UP`, base year to 2100 (UN, `unPop.gdx`).
The base-year sum over cohorts (a `PTOTL` row would be skipped) × 1000 is `calibrate`'s `pop`
(`database.jl:180-185`), times `pscale = 0.001`, so household population is in thousands.
`P1564` drives labour supply and the cohort sum household population (`database.jl:226-236`).

### 2.8 `summary.json`

Not read by MANAGE.jl (`export:321-334`). Besides identity, units and sector counts it holds
`capital` (§2.2), `institutions` (the two gtapSamV6.gms saving corrections, the enterprise capital
share), `emissions` (sources, unscaled totals, post-scaling kg CO2e per US$), and `caveats`.

### 2.9 The registry row

`data/registry.csv`, one row per database (`export:335-339`, merged at `:347-350`): `id model
family label country base_year currency path loader n_sectors gdp_mp emissions inventory
inventory_year gdp_growth caveats inscale unemployment_rate`, with `model = manage`, `loader =
manage_db` and `currency` following `inscale` (`billion USD`, `100 million USD`, …). MANAGE.jl
never reads it; `check_manage.jl` and the EPS app do. `n_sectors` counts activities with output
**in the export**; the model can keep fewer (Cape Verde: 61 in the registry, 57 in the model, §6).

## 3. The account grammar

### 3.1 Labels and roles

Proto labels are `<prefix>-<name>_0`. Labels the template knows map through its `mapis`; any
other maps to itself without `_0` and, for `a-`/`c-`, adds `<name>` to `mapaGTAP`/`mapcGTAP`
(`database.jl:115-123`). `model_sets` derives the roles from the prefix and the template's sets
(`sam.jl:132-181`); an account counts only if its total flow exceeds 1e-9 of the largest
(`sam.jl:80-83`).

| prefix | role | rule |
|---|---|---|
| `a-` | activity | active with a positive column total |
| `c-` | commodity | active; energy if in set `e` (`c-coa c-oil c-gas c-p_c c-ely`) |
| `f-` | factor | paid by an activity; labour / capital / land / natural resource by sets `l cap lnd natres`, else "other" |
| `t-` | tax | `t-<factor>` is that factor's use tax (`sam.jl:166-171`); others typed by `maptax` |
| `h-` | household | one per account (the databases have one) |
| `g-` | government | exactly one, else error (`sam.jl:149`) |
| `e-` | enterprise | any number |
| `i-` | investment | first member of set `inv` (`i-cgds`); other `ginv` members are public investment |
| `w-` | rest of the world | exactly one, else error (`sam.jl:157-159`) |
| `m-`, `debt` | margins, government debt | absent from the databases |

### 3.2 The SAM as the exporter builds it

The exporter follows gtapSamV6.gms (`export:29-42`, `manage_sam`, `export:72-163`):

| row (receives) | column (pays) | content | export |
|---|---|---|---|
| `a-<g>_0` | `c-<g>_0` | make (MAKB, basic prices incl. output tax), diagonal | 99 |
| `c-<g>_0` | `a-<g>_0` | intermediate use at purchaser prices | 107 |
| `c-` | `h-hhold_0 g-govt_0 i-cgds_0` | final demand at purchaser prices | 112 |
| `c-` | `w-ww_world_0` | exports FOB + margin exports (VST) | 132 |
| `w-ww_world_0` | `c-` | imports CIF (FOB + import margins) | 131 |
| `t-stx_0` | `c-` | sales tax: purchaser minus basic value of all uses | 113 |
| `t-imp_0`, `t-exp_0` | `c-` | tariffs; export taxes (FOB − basic) | 133-134 |
| `f-<e>_0` | `a-` | factor payments EVFB (hybrids: + the activity income tax, pro rata) | 115-118 |
| `t-<e>_0` | `a-` | factor-use tax EVFP − EVFB (hybrids: none) | 120 |
| `t-prodtax_0` | `a-` | output tax (hybrids: + input and factor-use taxes) | 100, 104 |
| `h-hhold_0` | `f-` | all factor income | 136 |
| `e-ent_0` | `f-capital_0` | enterprise share of capital income, `min(1, max(½, VDEP/income))` | 142-143 |
| `h-hhold_0` | `e-ent_0` | that share less depreciation, ≥ 0 | 143 |
| `t-dirtax_0` | `h-hhold_0` | income tax (EVFB − EVOS) | 137 |
| `g-govt_0` | `t-*` | all tax revenue | 144 |
| `i-cgds_0` | `e- g- h- w-` | savings, each institution's residual | 146-147 |
| `h-hhold_0` | `g-govt_0` | positive government saving, rebooked (gtapSamV6) | 148-149 |
| `h-hhold_0` | `w-ww_world_0` | if households dissave and foreign saving > 0: `min(abs(S_h), 0.9·S_f)` + 5 % of government spending, rebooked from foreign saving | 150-153 |

There is no factor income abroad (`w×f`), no debt or margin account, no public investment
account, and a government deficit is a negative `i×g`. Kenya's SAM has 156 accounts and these
blocks only.

### 3.3 Accounts the template lacks: GTAP 12's `a-ely` / `c-ely`

The template is Algeria's GTAP-Power bridge: `c-ely` exists as a *model* commodity fed by eleven
power-technology proto accounts, and transmission is `a-tnd`/`c-tnd`. GTAP 12 has one
electricity sector, exported as `a-ely_0`/`c-ely_0`; these are the only labels in a database the
template's `mapis` lacks (checked on Kenya and Cape Verde). They map to `a-ely`/`c-ely` and GTAP
code `ely` (`database.jl:115-123`). `c-ely` thus lands on the template's commodity, with its
`pnest` row (inside `ely_tnd`), its `mapKNestShr` bundle (`enerele`), set `e` and `comPar` row.
`a-ely` is new and has no rows, so `like:a-ely_0 = a-tnd_0` copies `a-tnd`'s **`fmNest` and
`actPar` rows only** (`database.jl:129-132`, `_copyrow!` `:19-24`): `a-ely` joins `manulab` in
every labour market and takes `a-tnd`'s σ overrides. A new activity gets the `all` production
nest; a new *commodity* must already be a child in `pnest` and `mapKNestShr`, which `like:` does
not provide (§5). Where a hybrid's `a-ely` uses land or natural resources, which `a-tnd` does not,
the calibration attaches it to that factor's root with a warning (`calibration.jl:530-537`).

## 4. What the calibration reads from which cell

`calibrate` (`calibration.jl:221-488`) at benchmark prices of 1 (purchaser prices `(1+tpaf)·pa`
and factor user costs `1+tfac` excepted), after `aggregate_sam` has applied `mapis`, multiplied
by `inscale` and zeroed cells below 1e-8 of both their account totals (`sam.jl:31-77`).

| cell | read into | line |
|---|---|---|
| Σ `(c, aa)` over activities, households, government, investment | absorption at purchaser prices | 232 |
| `(t-stx, c)` | `tpaf = stx / (absorption − stx)` | 233-234 |
| `(w, c)`, `(t-imp, c)`; `(c, w)`, `(t-exp, c)` | imports `xm0` (CIF, `pwm = 1`), `timp = tariff / xm0`; `xe0 = exports − tax`, `texp = tax / xe0`, `pwe0 = 1 + texp` | 235-240 |
| Σ_a `(a, c)` | supply `xs0`; `xd0 = xs0 − xe0` | 241-244 |
| `(c, aa)` | Armington demand `xa0 = v / ((1+tpaf)·pa0)` | 272-275 |
| column total of `a` | output `xp0` (`pp = 1`) | 283-286 |
| `(t-prodtax, a)` | `tprd = tax / (column − tax)`, unit cost `px0 = 1/(1+tprd)` | 284-288 |
| `(c, a)`, `(f, a)`, `(t-<f>, a)` | nest leaves; `xfac0`; `tfac = tax / payment` | 290-302 |
| `(a, c)` | make `x0`, shares `ap`; one product → `omegap = Inf` | 308-314 |
| `(c, h/g/i)` | bundle trees; `akf` of government and investment; CDE budget shares | 327-365, 446-447 |
| `(inst, f)` | factor income shares `chifac` | 368-375 |
| `(inst, w)`, `(inst, inst′)`, `(w, inst′)` | transfers from abroad, domestic transfers, shares `chitr` | 380-400 |
| `(t-dirtax, h)`, `(i-cgds, h)` | `tpit = tax / yh0`; `asav = savh0 / disposable income` | 404-408 |
| `(e, f)`, `(t-dirtax, e)`, `(i-cgds, e)` | `entry0`, `tcit`, `asaventr` | 412-420 |
| `(g, t-*)`, `(g, ·)` | `ygov0`; `govbal0` as residual | 423-427 |
| `(i-cgds, w)` | `savf0`, `savfgdp0 = savf0 / gdp0` | 431-432 |

`gdp0 = Σ final demand + Σ (c, w) − Σ (w, c)` (`:429`); `chitottr[g] = gov→household transfers /
GDP` (`:430`); government and investment real demand become fixed shares of real GDP
(`rshrgdp`, `variables.jl:53-55`).

**Derived, not read.** Nest shares come from benchmark flows (`build_tree`, `:42-128`): for a
normal CES node the aggregate is its value at price 1, for an additive node the volume sum.
**Armington and CET**: `ad, am` from `xd0, xm0, pma0` with `σ = sigmam0`; `gd, ge` from
`xd0, xe0` with `ω = omegax0`, set to `Inf` when either side is zero (`:254-263`). **Capital**:
`kaps0` = capital income, `kstock0 = capoutrate0 · gdp0`, `ror0 = kaps0 / kstock0`, every
activity's `depr = actPar depr` or `depr0` (`:469-477`). **Household demand (CDE)**: per
household, top-bundle shares and the `hohPar` targets go to `calibrate_cde` (`cde.jl:37-65`),
which rescales η for Engel aggregation and fits `b ∈ [1e-3, 0.9999]`, `e ∈ [1e-4, 5]` by
share-weighted least squares (Ipopt); `B = T·y0^b` with `y0` = consumption per head (`:452-456`).

## 5. The balance condition and the hard requirements

Rows must equal columns. The exporter stops above `1e-9 · Σ|M|` (`export:155-156`; Kenya
7e-12). Julia only **warns** above 1e-6 relative after aggregation (`sam.jl:51-53`) and at 1e-6
on each identity it re-derives: commodity uses = supplies (`calibration.jl:265-267`), Armington
demand (`:278`), activity cost = nest value (`:306`), factor income = payments (`:371`), household
and enterprise budgets (`:410`, `:419`), savings = investment (`:435`). The test that counts is the
benchmark: `max_residual(build_model(C))` near 0 and a solve that returns the SAM.

One warning is expected on most databases: `government balance … differs from -new debt 0.0`
(`:428`). It compares the deficit with borrowing from a debt account the databases do not have;
the deficit is financed through `i×g`, which the savings–investment identity covers.

| requirement | if violated |
|---|---|
| every SAM account in `mapis` (automatic in `read_database`) | error `has no entry in mapis` (`sam.jl:37`) |
| one `g-`, one `w-`, at least one `i-` account | error (`sam.jl:149-159`) |
| exactly one capital factor (set `cap`) | warning; with none, `calibrate` fails at `S.cap[1]` (`calibration.jl:469`) |
| exports ≤ supply per commodity | error `exports exceed supply` (`calibration.jl:243`) |
| Armington demand only for commodities with domestic supply or imports | error (`eq_trade.jl:46`) |
| every positive input of an activity reachable from `f-top` in `pnest`; every commodity a final demander buys in `mapKNestShr` | error `leaf … is not connected` (`calibration.jl:101`) |
| quantity cells ≥ 0 (make, intermediate and final use, factors, trade) | non-positive leaves are skipped (`:272-302`), so the benchmark does not replicate |
| a `t-` account is `t-<factor>` or typed in `maptax` | warning and ignored by the tax equations (`sam.jl:173`); its revenue then has no counterpart in the model **(consequence unverified)** |
| `params.csv` overrides every Algeria-specific scalar (`baseyear inscale capoutrate0 depr0 debt*`) | silent: Algeria's base year 2017, K/Y 2.62, per-activity `actPar` depreciation, debt stocks and interest rates apply |
| `population.csv` covers every year from the base year to `lastyear`, or is absent | a missing year reads as 1.0 against levels in thousands (`database.jl:230-231`): labour and population collapse |

The MANAGE export has **no value-added floor** (the SDCGE and CGE exporters have one): a
sector's value added is GTAP's, however small.

## 6. Sectors, factors and families

Sector codes are GTAP's. A `gtap12` database has all 65 as `a-<g>_0`/`c-<g>_0`:

```
afs atp b_t bph c_b chm cmn cmt cns coa ctl dwe edu eeq ele ely fmp frs fsh gas gdt gro hht i_s
ins lea lum mil mvh nfm nmm oap obs ocr ofd ofi oil ome omf omt osd osg otn otp oxt p_c pcr pdr
pfb ppp rmk ros rpp rsa sgr tex trd v_f vol wap whs wht wol wtp wtr
```

64 of them are template accounts; `ely` is the extra one (§3.3). The template's own
power technologies, `tnd`, `ctlrais` and `otpele` never occur. A `hybrid` database uses the same
code list with EMERGING 2023 levels, but the four sectors EMERGING cannot identify, `rmk trd whs
dwe`, are empty and absent: 61 sectors (Eritrea and Somalia also lack `rsa`: 60). After cleaning,
the model keeps the activities above its cut-offs: 65 for every `gtap12`, 61 / 60 for the
hybrids except Cape Verde (57).

Endowments, eight in both families: labour `f-tech_aspros f-clerks f-service_shop
f-off_mgr_pros f-ag_othlowsk` (set `l`), `f-capital` (`cap`), `f-land` (`lnd`), `f-natlres`
(`natres`), each with a use-tax account `t-<name>_0` in `gtap12`. The template's AEZ land types,
gendered labour and water are unused.

| family | databases | content |
|---|---|---|
| `gtap12` | 142 | GTAP 12 (2023) countries; HTI and KGZ excluded for every model, AFG for MANAGE and SDCGE (`excluded_iso3`, `R/00_setup.R:33-36`) |
| `hybrid` | 25 | economies without an own GTAP 12 region: BHS BIH CPV CUB ERI ESH GMB GNB GUY ISL LBR LBY LSO MDA MKD MMR PNG PRK SHN SLE SOM SSD SYC TKM YEM |
| total | **167** | registry `data/registry.csv`, base year 2023 |

There is no 133-sector (`hybrid133`) family for MANAGE: decided, since EMERGING's sectors have no
template rows. PLAN.md §9 still lists it as deferred.

## 7. What is calibrated and what is defaulted

**From the SAM**: every benchmark level, nest share, make and Armington/CET share, tax rate
(`tpaf timp texp tprd tfac tpit tcit`), factor-income and transfer share, saving rate (`asav
asaventr`), `savfgdp0`, `rshrgdp`, `gdp0`, `kaps0`, `ror0` (§4).
**From `params.csv`**: `capoutrate0`, `depr0` (steady state), `inscale`, zero debt.
**From `elasticities.csv`**: CDE `b, e, B` (fitted to the GTAP targets), `sigmam0 = omegax0 =
ESBD` per commodity.

**Template defaults** (Algeria's bridge, kept for every database):

| parameter | value | role |
|---|---|---|
| `subselas` | `f-top` 0, `nd` 0, `va` 0.7, `cap_labsk_ener` 0.25, `cap_labsk` 0.2, `labsk_labus` 0.25, `labsk`/`labus` 0.5, `ener` 0.5, `ener_fossil` 0.5, `ener_gasoil` 0.7 (the three additive), `ely_tnd`, `gas_gdt` 0; crop nests `aez_land` 7.5, `crops`/`anim_meat` 2.0, `wtr_land` 0.5, `nd_wtr_land` 0.25, `crops_land` 0.5 | production nests (`all` rows, crop activities with own rows) |
| `actPar` σ | Algeria's per activity (e.g. `a-tnd`: `va` 0.85, `cap_labsk_ener` 0.1) | override `subselas` (`nests.jl:48-61`) |
| `sigmacNest0`; `sigmaf0` | 0–2 per bundle; 1.01 | demand bundles below the top; government and investment CES over top bundles |
| `omegap0` | 0.2 | make CET; `Inf` in every database (one product per activity) |
| `sigmas0`, `etae0`, `omegam0` | `Inf` | one producer per commodity; small open economy: world export demand and import supply infinitely elastic |
| `sigmam0` / `omegax0` | 5.0 / 3.0 | only where ESBD is missing |
| `fmNest` | labour: root ω 2.0 over `agrlab`/`manulab`/`restlab` (mobile inside), supply elasticity 0.2 to `pgdp`; capital: one mobile market, supply `ror · kstock` (`eq_factors.jl:57`); land: `f-land` ω 0.25 (additive), supply elasticity 0.1, inner `agrland` 0.5, `cropland`/`grasland` 0.75; natural resources: immobile, supply elasticity 0.25 per activity (`eq_factors.jl:43-50`) | factor markets |
| `phipcinv0`; `pscale` | 0.75; 0.001 | productive share of public investment (none in the databases); population in thousands |
| `incelas0` / `prcelas0` | 0.735 / −0.54 | CDE targets only where `hohPar` has none |

`defPar` entries the code never reads include the fund-market, savings-price, risk-premium,
air-pollution and stock-change scalars (`omegasav0`, `omegafund0`, `invelas0`, `rhosavf0`,
`riskprem0`, `airpoleff0`, `alphast0`, `debtgdptgt0`, …) and `gdp`, `usd`, `escale`.

## 8. Emissions and carbon pricing

`calibrate_emissions!` (`emissions.jl:44-138`) maps each `emissions.csv` row to model flows:
GTAP codes through `mapcGTAP`/`mapaGTAP` (+ `mapis`), users `h0`/`gov0`/`inv0` to the household,
government and investment accounts (`:60-63`). Each value is spread over the matching benchmark
cells in proportion to them: commodity use `(c, user)` for a commodity `src`, land or capital use
`xfac0(f, a)` for `lnd0`/`cap0`, output `xp0` for `emixp` (`:73-95`). Rows with no
matching flow are dropped and reported (`:88-98`); the databases pass an empty alias table, so a
GTAP code the maps lack is dropped too. Median dropped share 5e-5; 8 databases above 5 % (COD 25 %,
CPV 21 %, CAF 17 %, BWA 15 %, COM 14 %, AGO 12 %, COG 6 %, MMR 5 %; `check_manage.jl`
`emi_dropped_share`).

**Inventory scaling**: per gas, `scale = inventory total (nearest year, excluding LULUCF and
bunkers) / allocated total`, applied to every cell (`:105-122`); a gas without an inventory total
keeps scale 1 (Kenya's F-gases). Dropped emissions are thus re-spread over the matched cells, and
the GWP of the source data cancels for scaled gases. Coefficients are emissions per unit of
benchmark quantity, `ρ = E / xa0`, `E / xfac0`, `E / xp0` (`:126-134`), in Mt CO2e per model
unit. Benchmark totals: `C.emitot0` by gas, `C.ghg0` in all (Kenya 75.5 Mt, scales CO2 0.72, CH4
0.80, N2O 1.21).

**Carbon tax.** `temi[em, ag] = temi0[em, ag] + temid0` for every emitting pair (`:224`): a
specific tax per Mt CO2e on all gases and all emitters, added to the purchaser price, the
factor user cost and the output price, with revenue to the government. `temid0` is in model
currency per Mt: always convert with `carbon_tax_rate(C, usd_per_t) = price · inscale`
(`:147`), since `inscale` differs across databases (§2.2).

**Cap / ceiling.** `Closure(ghg_ceiling = true)` or `set_ghg_ceiling!` frees `temid0` against
`E_ghgceiling = (ghgtarget − emighg)/ghg0` (`:257`), with the cap `ghgtarget` a fixed variable in
Mt CO2e on the inventory's basis (LULUCF excluded): by default a ceiling, `temid0 ≥ floor`, the tax
at the floor while the cap is slack; `ceiling_mode = :equality` holds emissions at the target with
a free tax (GAMS `emiGHG.fx`, `:280-302`). The cap needs the MCP formulation.

## 9. The dynamic baseline

`database_drivers(dir, C; lastyear, default_growth = 2.0)` returns `Drivers(years, gdp_growth,
pop_wa, pop_tot)` (`dynamics.jl:13-18`). The grid is annual: the base year (2023) is the
benchmark, not solved, and `years = 2024:lastyear`; the README and the EPS app run to 2035
(12 solves), `check_manage.jl` to 2025. Between years `update_period!` (`dynamics.jl:56-97`):

| driver | update |
|---|---|
| capital stock | `K′ = (1 − depr)K + xfd[inv] + phipcinv·xfd[ginv]` |
| labour supply shifters `atfmsup[l]` | × working-age growth (`P1564`) |
| household population | × total population growth |
| real GDP target, transfers from abroad | × `1 + g_t` |
| debt service | from the debt stocks: zero in every database |

**Labour productivity is derived, not supplied.** In a baseline (`run_dynamic!` without
`baseline`) real GDP is fixed to the target and `chil` is free (`eq_macro.jl:35`); `1 + chil`
multiplies every labour input of every activity (`eq_production.jl:17-22`), so `chil` absorbs the
growth that capital and working-age labour do not explain. A scenario fixes `chil` to that path
(the `DynResult` or its cached `Dict`) and GDP is endogenous. Government and investment real demand
keep their benchmark shares of real GDP; foreign saving keeps its share of nominal GDP
(`eq_macro.jl:20-22, 30-33`). The steady-state capital of §2.2 keeps `chil` near balanced growth: by
2035 below zero in 10 of 167 baselines, against 56 of 168 with GTAP's VKB and VDEP (`export:238-247`).

**Time budget and statuses.** `solve!(M; time_limit = 3600, max_steps = 32)` treats `time_limit`
as the budget of the whole call, continuation included; the continuation steps the fixed
variables, and since `f1e8563` any bound the last solution violates (a rising carbon-price
floor), from the last solution (`model.jl:220-280`). `run_dynamic!` passes `solve_opts` to every
year (the EPS app: 60 s). `LOCALLY_SOLVED`, `OPTIMAL` and `ALMOST_LOCALLY_SOLVED` (Ipopt only)
count as solved (`model.jl:283`); any other status, `TIME_LIMIT` included, raises `year Y: solve
failed with status X` (`dynamics.jl:138`). `summary.status` records each year, `BENCHMARK` for
the base year (`:130`).

## 10. Building or checking a database

1. **Export, never edit.** From `~/Documents/Data/CGE`: `Rscript R/11_export_manage.R gtap12 2023
   KEN` (families `gtap12`, `hybrid`; more ISO3 codes, or none for all). It needs MANAGE-WB.jl's
   `tools/bin/gdxdump` (`tools/build_gdx.sh`) and the GAMS model's `dat/*.gdx`; `MANAGE_DATA=<dir>`
   stages elsewhere. The registry row is merged in place.
2. **Check one** (seconds):
   ```julia
   db = load_database(dir); C = db.C                       # warnings: see §5
   C.gdp0 ≈ defpar(db.b, "gdp", NaN) * C.sam.scale         # SAM read as exported
   M = build_model(C); check_square(M); max_residual(M)    # residual ≲ 1e-6
   solve!(M); abs(level(M, :rgdpmp) / C.gdp0 - 1)          # LOCALLY_SOLVED, ≤ 1e-6
   C.misc["emi_scale"], C.misc["emi_unallocated"]          # scaling by gas, dropped Mt
   run_dynamic!(build_model(C), database_drivers(dir, C; lastyear = 2025); verbose = false)
   ```
3. **Check all**: the pipeline's `validation/manage_export_check/check_manage.jl` (run with
   `--project` on this repo; `CHUNK=k/n`, `ONLY=id,id`, `MANAGE_ROOT` for a staged checkout): load
   → square model → benchmark residual → benchmark solve (read `bench_rgdp_dev`) → 50 % tariff cut
   → 30 and 50 USD/t carbon tax → two-year baseline. Last run (2026-11-05, `f6ff6ce`, steady-state
   capital): **167/167** at every stage, `bench_rgdp_dev` ≤ 1.5e-8, start residual ≤ 4.1e-6.
4. **A folder built by hand** needs `sam.csv` in the grammar of §3 and a `params.csv` with
   `template`, `baseyear`, `inscale`, `capoutrate0`, `depr0` and the four debt entries (§5);
   the other files are optional and fall back as in §2. `test/data/gha_2023_gtap12/` is a
   complete example, identical to the production export but for `summary.json`'s `built`.

## 11. Power-link inputs

What the power-link options (`PowerLink`, `docs/power-link.md`) read beyond the database. The
yearly paths (trade volumes, investment, cost changes, generation) are passed as arguments, not
read from files; `docs/power-link.md` gives their items, units and conversions.

### 11.1 The technology table (`power_split.csv`)

Read by `read_power_split(path)` and used by `split_activity(b, sam, tab)` or
`load_database(dir; power_split = path)`. It splits the electricity activity `a-ely` of a
database into technologies at load time. One row per technology:

| column | type | meaning |
|---|---|---|
| `tech` | string | technology label; the activity becomes `a-<tech>`. Use GTAP-Power labels (`coalbl gasbl oilbl nuclearbl hydrobl windbl solarp otherbl gasp hydrop oilp`): the template has their `fmNest`, `actPar` and `mapaGTAP` rows. Any other label copies `a-ely`'s rows |
| `output_share` | number ≥ 0 | share of the technology in the value of base-year electricity output (`a-ely`'s make row); normalised to sum to 1, with a warning if it does not |
| `coal`, `gas`, `oil`, `capital`, `other` | number ≥ 0, optional | shares of the technology's own cost by input group, each row summing to 1; a missing column is zero |

The groups are the inputs of `a-ely`'s SAM column (`POWER_INPUT_GROUPS`, `src/powerlink.jl`):

| group | inputs |
|---|---|
| `coal` | `c-coa` |
| `gas` | `c-gas`, `c-gdt` |
| `oil` | `c-oil`, `c-p_c` |
| `capital` | `f-capital` |
| `other` | every other commodity and factor in the column (labour, materials, services, own electricity) |

**What the split does.** Each input row of the column (each factor with its factor-use tax) is
divided among the technologies by RAS: rows sum to the SAM column, and columns to each
technology's output net of production tax. The seed is `output_share × group cost share × the
input's share of its group`. A group present in the SAM column but in no technology is split by
output share, with a warning. Production-tax rows follow the output shares. The SAM stays
balanced, and every row of the technologies' columns adds up to `a-ely`'s. GDP, the benchmark
emissions and every other account are unchanged.

**Requirements.**

- Every technology with output needs at least one input group that the SAM column has.
- `a-ely`'s column may hold only commodity, factor and tax rows.
- No account `a-<tech>` may exist already.

`test/data/power_split_gha.csv` is an illustrative table for Ghana: gas 60 %, hydro 37 %,
solar 3 %, with round cost shares. It does not come from a power model or from GTAP.

### 11.2 The `PowerMix` sheet of a bridge file

GAMS `powerMix(scen, aElec | "elecPrice", t)`: rows (scenario, model activity or `elecPrice`), a
column per year (`Layout`: `powerMix!A1`, rdim 2, cdim 1). `power_mix(b; scen = "bas")` returns
`(shares = Dict(year => Dict(activity => share)), price = Dict(year => index))`. Shares are of the
supply volume of the electricity commodity (GAMS `elecMix`), and the price index is relative to
the base year. Algeria's sheet holds the benchmark shares of its four technologies (`a-gasbl`
0.694, `a-gasp` 0.274, `a-oilp` 0.030, `a-solarp` 0.003) and a price index of 1 for every year from
2017 to 2100.
