# MANAGE-WB → Julia translation plan

Status legend: `[ ]` not started · `[~]` in progress · `[x]` done. Keep this file current as work progresses.

## 0. Goal and scope

Translate the **essential** World Bank MANAGE-WB model (GAMS, `../MANAGE-WB`) into a Julia package
`MANAGE` (this repo), solved with JuMP + PATH (mixed complementarity) with Ipopt as a fallback, and
validate it on real data that ships with the source repo. "Essential" means the default single-country,
recursive-dynamic template model as described in Section 2 of the MANAGE-WB documentation
(`../MANAGE-WB/paper/MANAGE-WB-Paper.pdf`, markdown copy `MinerU_markdown_MANAGE-WB-Paper_*.md`),
with the default closure rules, and **without** the on-demand extensions listed in Section 9.

Inspiration taken from the sibling Julia repos (`../CGE`, `../Julia-based-CGE-Tutorial`, `../SDCGE`):

- Package layout, one file per equation block, `prepare → build → solve → export` pipeline, residual-at-start
  diagnostics and squareness checks (SDCGE `main`, `envcge-v9`).
- Equations written as `@constraint(m, F ⟂ x)` in JuMP's native nonlinear interface, PATH as solver,
  licence string from `ENV["PATH_LICENSE_STRING"]` with a courtesy fallback (SDCGE).
- Closures via `JuMP.fix`/`unfix` on the complementary variable (envcge-v9), never by rebuilding.
- One model object re-solved in place across periods with warm starts; baseline productivity paired
  with the real-GDP target (`rgdp_target - rgdp ⟂ chiL`) exactly like the tutorial's `tfp` idiom.
- Long-format results DataFrame `(scenario, year, variable, idx1, idx2, value)` (tutorial), plus the
  per-variable `start/value/change` table for replication checks (SDCGE).

What we deliberately do **not** copy: SDCGE's stub-equation closures and per-period rebuild, the
tutorial's integer-position SAM arithmetic, the CGE repo's hard-coded Excel cell ranges and globals.

## 1. What MANAGE-WB is (source analysis)

- GAMS template model driven by an Excel **bridge file** holding everything project-specific: the SAM
  (`SAM` sheet, "proto" accounts suffixed `_0`), sets and subsets (`sets`), maps (`maps`: `mapis`
  proto→model accounts, `maptax`, `mapaagr`, GTAP maps), production nesting (`pnest`), final-demand
  nesting (`mapK`), factor-market nesting (`fmNest`), default parameters (`defPar`), exceptions by
  activity/commodity/household (`actPar`, `comPar`, `hohPar`), labour volumes (`Labor`), and optional
  module sheets (`Energy`, `GHGMitigation`, `PowerMix`, `EnTech`, `MACC`, `EmiInv`, `Nutrients`).
- Main GAMS entry `run.gms` → `inc/Base.inc` (data + benchmark), `inc/cal/*` (calibration),
  `inc/model.inc` (187 KB, all equations), `inc/model_def.inc` (model statements), `inc/solve/*`
  (solve loop), `inc/output/*` (reporting), `inc/shockFiles/*` (scenario shocks). Sensitivity and
  stochastic drivers in `run_sens.gms`, `run_stoch.gms`; SAM estimation in `SAMest.gms`; GTAP→SAM in
  `gtapSamV6.gms`, `loadGtap.gms`. A Java GUI (`gui/`, `manage.bat`) drives GAMS with `--switches`.
  See `../MANAGE-WB/CLAUDE.md` for the full execution flow (written by the exploration subagent).
- Core sets (paper Table 2.1): `is` SAM accounts; `a` activities; `i` commodities; `kNest` demand
  bundles; `fp` factors with subsets `l`, `cap`, `lnd`, `natres` (+ `water`); `h` households; `oa`
  other final demand (`gov`, `inv`, `ginv`); `aa = a ∪ oa` Armington agents; `inst` institutions
  (`h`, `gov`, `entr`, `row`); `v` vintages (`old`, `new`); `t` years.
- Conventions: all prices normalised to 1 in the base year, quantities equal SAM flows (scaled by
  `inscale`), "parameters as variables" so closure swaps are fix/unfix, flexible CES/CET nesting read
  from the bridge file, additive (volume-preserving) CES/CET variants selectable per nest, infinite
  elasticities meaning law-of-one-price / physical aggregation, Walras' law checked through the
  balance of payments, model solved as CNS/MCP/DNLP.

## 2. Data available and tooling

- **Test dataset (in repo):** `../MANAGE-WB/dat/BridgeFile_GTAP_POW_template.xlsx` is a complete
  project bridge file for **Algeria (DZA), base year 2017, GTAP 11c POWER** (253-account proto SAM,
  balanced to 1e-11; 80 activities, 80 commodities incl. 11 power activities that aggregate into
  `c-ely`; factors: 4 gendered labour types, capital, natural resources, 18 AEZ land types, water;
  one household, government, enterprises, debt, ROW; taxes: factor taxes, `t-stx`, `t-prodtax`,
  `t-dirtax`, `t-imp`, `t-exp`). Copied to `data/DZA/BridgeFile_DZA.xlsx`.
  The `GTAP_9` and `GTAP_CE` templates have empty SAMs.
- **Projections:** `dat/MFMODgdp.gdx` (World Bank MFMod real GDP growth by ISO3 and year),
  `dat/unPop.gdx` (UN population by cohort `PLT15/P1564/P65UP`), `dat/debtData.gdx`. Extracted for
  DZA to CSV in `data/DZA/`.
- **GDX access without GAMS:** GAMS's open-source GDX library (`github.com/GAMS-dev/gdx`, MIT) built
  with cmake/ninja from the pip venv; `gdxdump` converts any symbol to CSV
  (`tools/build_gdx.sh`, `tools/gdx2csv.sh`). The pip `gamsapi` package alone cannot read GDX (it
  needs `libgdxcclib64.dylib` from a GAMS system directory). `gtapData9.gdx` (GTAP 9, 140 regions ×
  57 sectors, all standard arrays) is readable this way, which makes a Julia port of the GTAP→SAM
  builder possible later (Section 9).
- Bridge file is read directly with `XLSX.jl`; sheet locations come from its own `Layout` sheet.
- **Emissions:** `gtapData9.gdx` carries the GTAP 9 emission satellite accounts (CO2 from fuel
  combustion by user, non-CO2 by input, endowment and output; the air-pollutant arrays are empty),
  `dat/ghg.gdx` the CAIT/UNFCCC inventories by category, gas and year for 228 countries.
  `tools/gtap_emissions.jl` extracts both to `data/<REG>/emissions_<REG>.csv` and
  `ghg_inventory_<REG>.csv`. Algeria is not a GTAP 9 region: its emissions use the "Rest of North
  Africa" (XNF) structure scaled to the DZA inventory. The non-CO2 arrays are in Mt of gas (the
  inventory scaling factors come out at the AR4 GWPs), so the tool converts with GWP 25 / 298.

- **2023 country databases (CGE-SAMs pipeline):** `~/Documents/Data/CGE` (`AEILabs/CGE-SAMs`)
  builds one master SAM per country from GTAP 12 (2023) or EMERGING 2023 levels × GTAP 12
  structure and exports it to every model. `R/11_export_manage.R` writes
  `data/<iso3>_2023_<family>/` (142 `gtap12` countries, 25 `hybrid` economies) and
  `data/registry.csv`; `R/04e_gtap111_nco2.R` supplies the non-CO2 emission structure (GTAP 12 ships
  none). See §3.10 and the pipeline README §4.

## 3. The essential model (equations to implement)

Paper equation numbers in parentheses; GAMS variable names kept verbatim so the code can be
cross-read with `inc/model.inc`. `t` index dropped: the static model is solved period by period.

### 3.1 Production (flexible nesting, no vintages)
For every activity `a` the `pnest` sheet gives a tree of nests `n` (top `f-top`, e.g. `va`, `nd`,
`ener`, ...) whose leaves are commodities `i` (intermediates) and factors `fp`; a child can enter several
parents with shares. Per nest: `σ` (`eps` = Leontief) and an `additive` flag.
- (1)/(3) child demand: normal `xFac[c,a] = Σ_par α[c,par,a] λ[c,a]^(σ-1) (pxFac[par,a]/pxFac[c,a])^σ xFac[par,a]`;
  additive `xFac[c,a] = Σ_par α λ^(-σ) (pxFacInd[par,a]/pxFac[c,a])^σ xFac[par,a]`.
- (2) normal price `pxFac[par,a] = (Σ_c α (pxFac[c,a]/λ)^(1-σ))^(1/(1-σ))`.
- (4)/(5) additive: `pxFacInd[par] = (Σ α λ^(-σ) pxFac[c]^(-σ))^(-1/σ)`, `pxFac[par] = (Σ α λ^(-σ) pxFac[c]^(1-σ)) pxFacInd[par]^σ`.
- (6)/(7) leaves: `xa[i,a] = xFac[i,a]`, `pxFac[i,a] = paf[i,a]`; factors `pxFac[fp,a] = pxFac_preTax[fp,a](1+τfac[a,fp])` (191).
- (11)/(12) `xp[a] = xFac[top,a]`, `px[a] = pxFac[top,a]`, `pp[a] = (1+τprd[a]+τpsb[a]) px[a]`.
- (10) productivity `λ[n,a] = χF[n] χA[a] χFA[n,a] (1+χL)[n∈l] (1+χK)[n∈cap] ...` collapsed to
  `lamf[n]` (χF), the scalar labour shifter `chiL` used for baseline GDP targeting and, at the top
  nest only, the activity TFP `lama[a]` = χFA[f-top,a] (the shifter GAMS's fixEnergy/fixPowerMix
  closures drive). As in GAMS (1)/(2), the top's λ multiplies its children's λ in their demand from
  the top and divides the top price, so it is Hicks-neutral: `lama = 1.05` cuts unit cost by 1/1.05
  at given input prices. χA, which multiplies EVERY nest of the activity, is not represented: with
  leaves 2-4 nests deep it compounded to a 10-15 % unit-cost cut for "+5 %" (until 2026-11-05 `lama`
  did that, on every node below the top).
- Skipped: twists (8-9), mark-ups, yield targeting (13), differentiated labour productivity (14-17).

### 3.2 Make matrix and commodity supply
- (18)/(19) CET over outputs of `a` (elasticity `omegap0`); law of one price if infinite.
- (20)/(21) CES over activities producing `i` (`sigmas0`, finite for `c-ely`, `c-otp` in DZA), or
  homogeneous aggregation `xs[i] = Σ_a x[a,i]`, `p[a,i] = ps[i]` if infinite. Additive variant (22-24).

### 3.3 Income
- (26) `factY[fp] = Σ_a pxFac_preTax[fp,a] xFac[fp,a]`.
- (28)-(34) households: `yH = Σ_fp χfac[h,fp] factY + Σ_inst transfers[h,inst] + debtPay[h]`;
  `yHDsp = yH(1-τpit) - totTr[h]`; `totTr[h] = χtotTr[h] yH`; `savH = χms asav[h] yHDsp`
  (savings-price elasticity `ω^sav` set to 0 in v1); `yf[h] = yHDsp - savH`.
- (37)-(48) government revenue by tax stream (factor, production, sales `t-stx`, import, export,
  direct household and enterprise taxes), (49)-(56) `yGov`, `totTr[gov] = χtotTr[gov] GDPmp`,
  `govBalance = yGov - totTr[gov] - yf[gov] - yf[ginv] - debtService`.
- (57)-(59) enterprises: income from factors and transfers, savings `asavEntr`, residual transfers.
- (60)/(61) transfers `transfers[inst,dinst] = χtr[inst,dinst] totTr[dinst]`, ROW transfers in foreign
  currency times `eR`.
- Fund market simplified (Section 9 has the full version): `yf[inv] = Σ savH + Σ savEntr + govBalance + eR savF`
  (88 with `fundP = fundT`, i.e. no CET between bonds and investment, interest rates exogenous).
  Government debt stock and service are updated between periods.

### 3.4 Final demand
- Households: CDE top nest over bundles `k` (93)-(98): `cdeInt = akf b u^(e b) (pxak/(yf/pop))^b`,
  `consScale = Σ cdeInt`, `xak = cdeInt/consScale · yf/pxak`, `Σ cdeInt/b = 1` (defines `uh`).
  `b`, `e` calibrated from income and own-price elasticities (`hohPar`) using analytic CDE
  elasticities; Engel aggregation enforced by rescaling. CPI `pf[h]` Paasche (99), `xfd[h] = yf/pf`.
- Government and investment (102)/(103): CES over top bundles with `sigmaf0`.
- Nested bundles from `mapK` for every final demander (104)-(106): children are commodities and/or
  sub-bundles with shares; per-bundle `σ` from `sigmacNest0`; `xa[i,oa]` sums over bundles.
- (115) `yf[oa] = pf[oa] xfd[oa]`. Margins (111-114) and stock changes (116-120) are off in v1.

### 3.5 Trade
- (121)/(122) `pma[i] = eR(1+τimp) pWm[i]`, `pda[i] = pd[i]` (no margins/VAT in v1).
- (123)-(128) Armington: `xaT = Σ_aa xa[i,aa]`, `xd = ad (pa/pda)^σm xaT`, `xm = am (pa/pma)^σm xaT`,
  `pa = (ad pda^(1-σ) + am pma^(1-σ))^(1/(1-σ))`; variables `xm` only exist where imports are nonzero.
- (141)/(142) `paf[i,aa] = (1+τpaf[i,aa]) pa[i]` (`t-stx` is commodity-uniform in DZA).
- (143)-(149) CET domestic/exports: `xd = gd (pd/ps)^ωx xs`, `xe = ge (pe/ps)^ωx xs`,
  `ps = (gd pd^(1+ω) + ge pe^(1+ω))^(1/(1+ω))`, `pe(1+τexp) = eR pWe`; law of one price if `ω = ∞`.
- (150)/(151) small open economy by default (`pWe = pWeROW`, `pWm = pWmROW`), finite export demand /
  import supply elasticities supported.
- (201) Walras check `walras = exports + eR savF + inbound transfers - imports - outbound transfers - foreign factor income`.

### 3.6 Factor markets (flexible nesting from `fmNest`)
Each factor market is a tree: top node = factor `fp` (columns like `f-capital`, `f-m_skl`, ...),
intermediate nodes (`agrLab`, `manuLab`, `restLab`, `cropLand`, `AEZ1_cropLand`, ...), leaves =
activities. Parameters per node: `omegaCET` (`inf` mobile, `eps` immobile, finite sluggish),
`additive` flag, `factSupElas` (top-level supply elasticity); short-run variants ignored in v1.
- (153) `xFac[fp,a] = xfmSup[leaf(a),fp]`, `pxFac_preTax[fp,a] = pfmSup[leaf,fp]`.
- (154) top supply `xfmSup[fp] = atFmSup[fp] (pfmSup[fp]/pGDPmp)^ε`.
- (156)-(158) mobile node (`ω=∞`): `xfmSup[par] = Σ_chl xfmSup[chl]`, `pfmSup[chl] = pfmSup[par]`.
- (157),(161)-(163) sluggish node: `xfmSup[chl] = γ xfmSup[par] (pfmSup[chl]/pfmSup[par])^ω` with the
  CET price aggregator (additive variant uses `pfmSupD`).
- (155) immobile natural resources: activity-specific iso-elastic supply (sigmoid term dropped).
- (166)/(167) capital without vintages: `kapS = ror·kStock` fixes the shifter of the capital tree;
  `trent = pfmSup[cap]`. Factor income distributed to institutions by `χfac` shares from the SAM
  (single economy-wide agent; the institution-specific supply option is off).

### 3.7 Macro identities and closure
(193)/(194) `savF = savfGDP·GDPmp/eR` with `savfGDP` fixed; (205)-(213) nominal/real exports,
imports, `GDPmp`, `rGDPmp`, `pGDPmp` at base-year prices; (219) `rshrGDP[gov]`, `rshrGDP[ginv]` fixed;
`eR` fixed = numeraire. Baseline: `rGDPmp` fixed to the MFMod path, `chiL` free. Policy runs:
`chiL` fixed at baseline values, `rGDPmp` free.

### 3.8 Recursive dynamics
(248) `kStock[t] = (1-depr) kStock[t-1] + prodInv[t-1]` with `prodInv = xfd[inv] + phiPcInv·xfd[ginv]`;
`kStock0 = capoutRate0·GDP0`, `ror0 = kapS0/kStock0`. Labour stocks grow with working-age population
(UN cohort `P1564`), population by household with total population, ROW transfers and government
debt service updated, productivity from the baseline solve. (249) unemployment is reporting only.

### 3.9 Emissions accounting and carbon tax (added after the essential model)
(230-232) `emiComm[em,i,aa] = emical·ρ[em,i,aa]·xa[i,aa]`, `emiFact[em,fp,a] = emical·ρ·xfac[fp,a]`,
`emiXP[em,a] = emical·ρ·xp[a]`; (234, 236, 240) sums by agent, gas and in CO2e. (137) specific tax
`tEmi[em,aa] = tEmi0[em,aa] + tEmiD0` entering (142) `paf`, (191) factor user cost and (12) `pp`
additively; revenue (47-48) in government income. Ceiling closure: `emiGHG` fixed, `tEmiD0` free.
Data: GTAP 9 satellite accounts (`MDF/MIF/MDP/MIP/MDG/MIG`, `NC_*_CEQ`) mapped to model accounts
through `mapcGTAP`/`mapaGTAP` and distributed over SAM flows, scaled by gas to the CAIT inventory
(`ghg.gdx`). Not included: land-use change and land cover (233, 237-239), air pollution (242-247),
MACC, participation shares `p_phiEmi`, the Mtoe re-pricing of energy quantities, damages.

### 3.10 Country databases from the CGE-SAMs pipeline (added after the essential model)

`src/database.jl`. A database is the proto SAM in the account labels of the GTAP-Power bridge
template (`data/templates/BridgeFile_GTAP_POW_template.xlsx`, identical to the Algeria bridge file)
plus `params.csv`, `elasticities.csv`, emission, inventory, GDP-growth and population CSVs.
`read_database` keeps the template's sets, maps, nests and default parameters and replaces:
the SAM; the Algeria-specific settings (base year, `inscale`, `capoutrate0` and `depr0` from the
exporter's steady-state rule (DATA.md §2.2; VKB/GDP and VDEP/VKB until 2026-11-05), debt stocks and rates zero, the `actPar` activity depreciation rates cleared, the
`GDPComposition` projection dropped); the household income and price elasticity targets of the top
demand bundles (`hohPar`, from the country's GTAP CDE parameters with the gtapSamV6.gms formulas,
`cde_targets`); the Armington and CET elasticities (`comPar` sigmam0 = omegax0 = ESBD). Accounts
the template lacks map to their own name and GTAP code and copy the `fmNest`/`actPar` rows named by
`like:` (GTAP 12's single electricity sector `a-ely` copies transmission and distribution, `a-tnd`).
`load_database` calibrates and adds emissions (empty GTAP alias table); `database_drivers` builds
the baseline drivers. The exporter follows gtapSamV6.gms: purchaser-price uses with the sales-tax
wedge on `t-stx`, factor-use taxes by factor, CIF imports and FOB exports with margin exports,
income tax as `t-dirtax`, capital income split with enterprises (more than half where half is below
depreciation), institutional savings as residuals, then the two gtapSamV6.gms saving corrections.
Small economies get a finer `inscale` so that model GDP is at least about 10.

### 3.11 Power link (added after the essential model)

`src/powerlink.jl`, `docs/power-link.md`. Four options for a power-system model, each built only
when `build_model(C; power = PowerLink(...))` asks for it (the default adds no variable or equation):
1. `trade`: contracted export and import volumes of a homogeneous commodity, `xe − xetrade ⟂ pwerow`,
   `xm − xmtrade ⟂ pwmrow` (eqs. 150-151 at zero elasticity). For that commodity the CET takes its
   law-of-one-price branch and the Armington is replaced by volume adding-up (`xat = xd + xm`,
   `er·pwm = pd`, `pa·xat = pd·xd + pma·xm`), so the border prices equal the domestic price.
2. `investment`: an exogenous investment demand `xapow[i]` (construction, electrical equipment,
   machinery) in the Armington demand, nominal and real GDP and the capital stock. It is financed
   from domestic saving (`I_inv`), foreign saving (`M_savf`, share `phipowf`) or the government
   (`I_govbal`, share `phipowg`).
3. `coef`: input requirement indices `coefa[n,a]` on every leaf of an activity: the input's service
   costs `P_n·coefa` (`add_ces_tree!`'s `REQ`). In Leontief and CES nests that is the activity-specific
   node productivity of eq. 10 (GAMS `chixFacFA(n,a) = 1/coefa`). In additive nests it is not,
   because GAMS's `λ^(−σ)` there only moves shares; the fuels sit in such nests. `input_coefs`
   turns changes in cost by input group (coal, gas, oil, capital, other) into indices, kept
   within [0.05, 2], with the rest going to other inputs.
4. `mix`: `elecmix[a] = x[a,i]/Σx` (GAMS `e_elecMix`), targeted through `lama[a]` for all producers but
   the largest, and the supply price `ps` through the largest producer's `lama` (GAMS
   `fixPowerMix.inc` with `fixElecPrice`). `split_activity` splits the single `a-ely` of the 2023
   databases into technologies at load time from a technology table (DATA.md §11; RAS on the SAM
   column). `power_mix` reads a bridge file's `PowerMix` sheet.

## 4. Julia architecture

```
MANAGE-WB.jl/
├── Project.toml            deps: JuMP, PATHSolver, Ipopt, XLSX, DataFrames, CSV, ForwardDiff, NLsolve, PrettyTables
├── src/MANAGE.jl           module: includes below, exports the pipeline
│   ├── bridge.jl           read the bridge workbook via its Layout sheet → Bridge
│   ├── sam.jl              SAM struct: proto→model aggregation (mapis), scaling, balance checks; model_sets
│   ├── nests.jl            parse pnest / mapK / fmNest into NestSpec / FmSpec share tables
│   ├── calibration.jl      Calib and Tree: benchmark values (prices 1, quantities = SAM), shares, tax rates
│   ├── cde.jl              CDE demand system: elasticities, calibration of b/e from targets
│   ├── database.jl         2023 country databases: read_database, load_database, database_drivers (§3.10)
│   ├── emissions.jl        emission coefficients, carbon tax, emission ceiling (§3.9)
│   ├── powerlink.jl        power-link options: contracted trade, power investment, input coefficients, technology mix (§3.11)
│   ├── variables.jl        all JuMP variables (containers, start values, bounds)
│   ├── eq_production.jl    3.1, 3.2         eq_income.jl     3.3
│   ├── eq_demand.jl        3.4              eq_trade.jl      3.5
│   ├── eq_factors.jl       3.6              eq_macro.jl      3.7 + closure target equations
│   ├── model.jl            MModel, Closure, build_model, apply_closure!, solve! (PATH or Ipopt, continuation), residuals
│   ├── dynamics.jl         Drivers, run_dynamic!, update_period! (between-period updates)
│   └── results.jl          long-format results, macro / sector / trade tables
├── data/                   DZA/ and GHA/ bridge files + projections (CSV); templates/ (the GTAP-Power bridge);
│                           <iso3>_2023_<family>/ and registry.csv (git-ignored, from the CGE-SAMs pipeline)
├── tools/                  build_gdx.sh, gdx2csv.sh, gtap_to_bridge.jl (GTAP 9 bridges), gtap_emissions.jl
├── test/                   runtests.jl (see Section 6), solve_and_ceiling.jl, power_link.jl, master_reference.jl,
│                           data/gha_2023_gtap12/, data/master_reference.csv, data/power_split_gha.csv
├── examples/               00_load_data.jl … 07_power_link.jl
└── docs/                   equations.md (GAMS ↔ Julia equation map), power-link.md, simulator_adapter_prompt.md
```

Design rules:
- Every equation is registered as `(name, expression, complementary variable)` through one helper
  `eq!(M, name, F, x)`. `build_model(C; mode = :mcp)` emits `F ⟂ x` (PATH); `mode = :nlp` (Ipopt)
  emits `F == 0` for every equation whose variable is not fixed, plus a dummy objective. The
  pairing follows the GAMS `model_def.inc` pairs where they exist and the "variable the equation
  determines" otherwise.
- Closure swaps are `(instrument variable, target equation)` pairs: the target equation is paired with
  the instrument. Fixing the instrument deactivates the target; unfixing activates it.
- Exogenous drivers that change between periods (population, world prices, tax shifters, capital
  stock, productivity) are fixed JuMP variables; shocks and dynamics call `fix(var, value; force=true)`.
  The model is built once and re-solved in place with warm starts.
- Sets are `Vector{String}`; sparse containers `Dict{Tuple{String,...},VariableRef}` hold only
  elements that exist (nonzero SAM flows or nest membership), so zero rows never create variables.
- `σ == 1` is nudged to `1 - 1e-4`; `eps` → `0` (Leontief handled by the generic formulas);
  `inf`/`+Inf` → `Inf` with explicit branch equations.
- Prices and quantities that enter powers get lower bounds (`PLB = 1e-6`, `QLB = 1e-9`); everything
  else is free.

## 5. Calibration details (from the DZA SAM structure)

SAM blocks (rows receive from columns): `a→c` make matrix (diagonal in the proto SAM, `c-ely` becomes
multi-input after `mapis`); `c→a` intermediates; `c→h/g/i-cgds/w` final demand and exports; `w→c`
imports cif; `t-imp→c`, `t-exp→c`, `t-stx→c` commodity taxes; `f→a` factor payments;
`tf→a` factor taxes; `h/e/w→f` factor income distribution; `t-prodtax→a`; `t-dirtax→h`;
`g→t-*` tax revenue; `h→g`, `e→h`, `g→h`, `w→h/g` transfers; `i-cgds→h/e/w` savings (foreign
savings negative for DZA); `debt` account: `g→debt` new borrowing, `debt→g` debt service,
`debt→h`/`w→debt` interest received.

- Benchmark prices = 1 ⇒ quantities = scaled SAM values; CES share `α` = benchmark cost share;
  CET share `g` = benchmark revenue share; `λ = 1`; `atFmSup` = benchmark supply.
- Tax rates: factor `τfac[a,fp] = tf[fp,a]/f[fp,a]`; production `τprd = t-prodtax[a]/(px xp)` with
  `px xp` = column total net of production tax; import `τimp = t-imp[i]/(w→c)`; export
  `τexp = t-exp[i]/(c→w - t-exp)`; sales `τpaf[i] = t-stx[i]/absorption at basic prices`;
  `τpit = t-dirtax[h]/yH`.
- Institutions: `χfac[inst,fp]` from the `f` row distribution; `χtr` from transfer cells; `asav`
  from `i-cgds` row; `savfGDP` from `i-cgds→w`.
- CDE: budget shares from `c→h` aggregated to bundles through `mapK`; `incElas0`/`prcElas0` from
  `hohPar`; `pop` from `unPop` (DZA 2017).
- Capital stock from `capoutRate0` (`defPar`), depreciation from `actPar[:depr]`, else `depr0` (the
  2023 databases clear the `actPar` rates, so `depr0` applies to every activity).

## 6. Verification strategy (tests in `test/runtests.jl`)

1. Bridge file loads; every SAM account is mapped by `mapis`; aggregated SAM balanced (< 1e-6 rel).
2. Nest trees consistent: child shares sum to 1, every leaf appears, top nest is `f-top`.
3. **Benchmark replication:** max |residual at start| < 1e-7 for every equation (the model is
   initialised at the SAM solution), and a solve with no shock returns start values (max rel. change < 1e-6).
4. Walras variable ≈ 0 after any solve; squareness (free variables = active equations) before PATH.
5. Homogeneity: doubling the numeraire doubles all nominal variables, real ones unchanged.
6. A 50% tariff cut solves (PATH and Ipopt), imports of taxed goods rise, tariff revenue falls.
7. Baseline: 3-period run hits the GDP targets (|rGDP − target| < 1e-6) with `chiL` endogenous;
   a policy run with `chiL` fixed reproduces the baseline when the shock is empty.
8. Power link (`test/power_link.jl`): with every option off, a fixed set of runs agrees with
   aggregates written by master's code (`test/data/master_reference.csv`). With each option on,
   the benchmark replicates the model without it and Walras and homogeneity hold. One shock per
   option has a stated sign and rough size.

## 7. Roadmap

- [x] Phase 0 — Tooling: GDX library built, `gdxdump` available, bridge sheets inspected, DZA identified.
- [x] Phase 1 — Data layer: `bridge.jl`, `sam.jl`, `nests.jl`; DZA loads (68 active activities, 67 commodities, 13 factors); balance and nest checks pass.
- [x] Phase 2 — Calibration: `calibration.jl`, `cde.jl`; GDP, savings-investment and government identities reproduce the SAM; CDE hits all elasticity targets.
- [x] Phase 3 — Static model: 10,650 equations, benchmark residual 1e-14, PATH reproduces the benchmark; tariff shock solves in 0.15 s (PATH) and with Ipopt.
- [x] Phase 4 — Closures and shocks: `Closure(gdp_target, govbal_target)` via fix/unfix, shocks via `setfix!`, homogeneity test.
- [x] Phase 5 — Dynamics: capital/labour/population/debt updates, baseline hits GDP targets to 1e-7, scenario vs BaU (`examples/03_baseline_dynamic.jl`).
- [x] Phase 6 — Results and docs: long-format results, macro/sector/trade tables, README, CLAUDE.md, `docs/equations.md` (GAMS ↔ Julia map).
- [x] Phase 7 — Second dataset: `tools/gtap_to_bridge.jl` builds a bridge file for any GTAP 9 region from `gtapData9.gdx` (core of `gtapSamV6.gms`); Ghana (`data/GHA`, 57 sectors, 2011) replicates its benchmark, solves shocks and a 2012-2020 baseline (`examples/05_ghana.jl`).
- [x] Phase 8 — Emissions and carbon tax (merged; archived as tag `archive/emissions`): `src/emissions.jl`, `tools/gtap_emissions.jl`, DZA and GHA emission data; benchmark replication with emissions, 30 USD/t tax (DZA GHG −16%, GHA −17%), revenue identity, ceiling closure recovers the tax, homogeneity, dynamic tax path and cap (`examples/06_carbon_tax.jl`).

- [x] Phase 9 — 2023 country databases (merged; archived as tag `archive/country-databases`): `src/database.jl`, CGE-SAMs exporter `R/11_export_manage.R`, 169 databases (167 since Afghanistan's and Kyrgyzstan's GTAP 12 databases were dropped), batch check `validation/manage_export_check/` in the pipeline (all 169 solve the benchmark with real GDP ≤ 1e-6, a 50 % tariff cut and a two-year baseline; a 30 USD/t carbon tax solves for 168); `run_dynamic!` gains `on_period`, `abort`, `solve_opts` and accepts a cached `chil` path as `baseline` (for embedding in the National Policy Simulator).
- [x] Phase 10 — Solve and ceiling fixes from the simulator integration (merged; archived as tag `archive/fix/solve-and-ceiling`): the emission cap is a ceiling, `ghgtarget − emighg ⟂ temid0 ≥ 0` (`ceiling_mode = :cap`, default; `:equality` keeps the GAMS `emiGHG.fx`), with `set_ghg_ceiling!` and a price floor; `run_dynamic!` accepts ALMOST_LOCALLY_SOLVED like `solve!` and records each year's status in `summary.status`; `solve!`'s `time_limit` is a budget for the whole call, continuation included (GHA 2011 at 30 USD/t with a 10 s limit: 10.2 s, was 54 s); tests in `test/solve_and_ceiling.jl`.
- [x] Phase 11 — Activity TFP applied once (merged into `master`): `lama` is the top nest's Hicks-neutral shifter (χFA[f-top,a]) instead of a factor on every lower nest; `add_ces_tree!(...; toplam)` carries the GAMS `fpTop` terms of (1)/(2). On DZA 2017 a uniform `lama = 1.05` raises static real GDP 8.4 % (Hulten's first order 7.2 %); baselines are unchanged (`lama = 1` there). Test "activity TFP lama".
- [x] Phase 12 — Power link (merged; archived as tag `archive/claude/power-link-cced50`, §3.11, `docs/power-link.md`): `PowerLink` options for a power-system model (contracted electricity trade, power investment with three financing closures, input coefficients by year, the `fixPowerMix` port with a technology split at load time and the `PowerMix` loader), all off by default. With the options off, results equal master's (test "power link off = master"). On Ghana 2023 with trade fixed, a 5 % cost rise moves the electricity price 5.05 % and supply −2.0 % (free trade: exports −16 %). `examples/07_power_link.jl` runs a dry spell through all four options. End to end with the energy model's bridge (`energy-modelling-dev` c501e91, `scripts/phase3_power_link.py`, its `phase-3-macro-link.md` §8): five option sets on `gtap12` and `gtap12_ely` for South Africa, Zambia and Mozambique converge one way and looped, with no shock the baseline returns to 1e-9, and after the fix of the requirement index in additive nests (8676680) the dry spell through coefficients matches `lama` to 0.1 pp in aggregate (Zambia's price +3.80 % against +3.76 %).

## 7b. Findings from the DZA runs

- The DZA data imply ~11% capital growth per year (investment 39% of GDP, GTAP depreciation 10% of
  GDP, K/Y = 2.6 from `capoutRate0 = vdep/0.04/GDP`); with the MFMod GDP path the baseline labour
  productivity shifter `chil` falls to about -0.5. The GAMS model would produce the same because
  `nonProdInv` defaults to zero; a `capoutRate0` closer to 4-5 would be economically more plausible.
- With the default fiscal closure the deficit is endogenous and widens as debt service accumulates
  (-1.6% of GDP in 2017 to about -7% by 2030). `govbal_target = true` fixes the balance/GDP ratio
  and lets the direct-tax multiplier `tdr` adjust instead.
- A 50% tariff cut raises real GDP by 0.2-0.3% on impact; under the savings-driven closure the
  lost revenue crowds out investment, so the gain turns into a small loss after a decade.

- Complementarity signs matter: equations paired with lower-bounded prices must be supply − demand
  and those paired with quantities cost − revenue; otherwise PATH can settle on spurious corners
  (zero land prices, a shut-down sugar refinery with prices ×100). With the correct orientation the
  DZA baseline is unique and the export-only sugar refinery merely shrinks to 0.2% of its output.
- Cells below 1e-8 of their account totals are zeroed at load (`clean_sam!`); the GAMS SAM carries
  1e-9 placeholders that would otherwise create degenerate variables.
- Large shocks (e.g. −60% oil and gas export prices) need the continuation in `solve!`, which
  steps the fixed variables from the last solved point.
- Ghana (GTAP 9): the government has a small surplus with no debt account, and MFMod growth
  targets are supplied from the CSV rather than the bridge `GDPComposition` sheet.

## 8. Decisions and assumptions

- Vintages: single vintage (`old`) throughout; the `v` index is dropped from containers.
- Fund market, government debt CET and endogenous interest rate: replaced by the standard
  savings-driven investment identity; debt stock is a between-period accounting update.
- Margins, stock changes, climate damages, air pollution: off (parameters zero), but the price
  equations are written so `tmg` and `delst` terms can be added later.
- Emissions (Section 3.9): coefficients per unit of value flow at benchmark prices (no Mtoe
  re-pricing); GTAP totals scaled to the CAIT inventory by gas, not by inventory category (the GAMS
  allocation NLP); the carbon tax is `temid0` in model currency per Mt (`carbon_tax_rate` converts
  a price per tonne); all emitters participate (`p_phiEmi = 1`). The emission target is a ceiling
  (complementarity, tax ≥ 0) by default, where the GAMS model fixes `emiGHG`; the equality is
  `ceiling_mode = :equality`.
- Factor supply short-run elasticities (`*Short`) and intensive-margin elasticities: ignored.
- Household population: single household, total population from UN data.
- Country databases (§3.10): the GAMS converter's choices are kept (50 % of capital income to
  enterprises, government surplus to households, household dissaving partly rebooked against
  foreign saving), with two deviations: the enterprise share rises above one half where half the
  capital income is below depreciation (Japan, Lebanon, Congo, Yemen: a negative transfer breaks
  the calibration of transfer shares), and hybrid economies book input and factor-use taxes as
  output tax (their SAM has activity totals only). GTAP 12's single electricity sector is kept
  (no GTAP-Power split). Emissions: GTAP 12 combustion CO2 + GTAP 11.1 (2017) non-CO2 structure,
  scaled by gas to the CAIT 2021 inventory (EDGAR where CAIT lacks the country). MFMod growth is
  the 2022 vintage shipped with the GAMS model (missing years default to 2 %).
- `t-stx` is treated as an agent-uniform Armington sales tax (that is how it enters the DZA SAM).
- Power link (§3.11, 2026-11-13). Contracted trade makes the commodity homogeneous and values trade
  at the domestic price. The first version kept the finite Armington and CET with endogenous world
  prices; it was dropped because large volume changes moved the border price along the CET or
  Armington curve (Ghana: imports ×17 cut the import price to 0.36). Fixed contract prices were not
  built: they need someone to take the gap. Power investment adds to the one capital stock in full,
  and foreign financing creates no future liability. Under the default fiscal closure, government
  financing has the same real effects as financing from saving. Input coefficients act as
  requirement indices on leaves, not as χFA: in the additive energy nests χFA only reallocates
  shares, so fuel cost changes did not reach the price (found by the end-to-end run, 2026-11-13:
  +1 % of unit cost through coal moved South Africa's price 0.000 %). Inputs absent from the SAM
  column cannot be introduced, and an index is bounded at 2 because a tiny SAM share would need an
  absurd one (gas κ = 257 in `zaf_2023_gtap12_ely`). The technology split uses
  GTAP-Power labels so that the template's rows apply; the elasticity between technologies is the
  template's `sigmas0 = 5` for `c-ely`. Mozambique's electricity price hardly moves under any of
  this: its aluminium smelter buys 59 % of the electricity, with electricity at 90 % of its cost
  in the SAM.

## 9. Deferred features (not part of the essential model)

Vintage capital and disinvestment schedule (169-178); endogenous technical progress (179-190);
forward-looking rolling window and stock changes; twists (8-9); trade and transport margins;
land-use-change emissions and the land-cover module, MACC, emission-tax revenue recycling rules;
climate-change damages and IEC damages;
fiscal-responsibility rule (221-223); alternative foreign-savings closures (195-200); air pollution;
sensitivity (LHS) and stochastic (Monte Carlo) drivers; SAM estimation (`SAMest.gms`); the GUI;
CCDR shock templates (power-mix targeting is ported, §3.11); energy-efficiency projections; for the
2023 databases, a GTAP-Power split of electricity in the pipeline itself. Decided against for now
(2026-11-13): the databases keep the single `a-ely`, and `split_activity` splits it at load time from
the power model's technology table; countries not linked to the power model would get an
Ember-based default table in the same format, with no change to the database SAMs. The 133-sector EMERGING
family (`hybrid133`) was decided against (2026-10-06): it would need template rows for the
EMERGING sectors.
