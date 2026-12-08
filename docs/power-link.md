# Linking MANAGE to a power-system model

Four options let MANAGE take what a power-system model decides: electricity trade, power
investment, the cost structure of electricity, and the technology mix. They exist only in a model
built with a `PowerLink` that asks for them:

```julia
M = build_model(C; power = PowerLink(trade = ["c-ely"], investment = :foreign,
                                     coef = ["a-ely"], mix = "c-ely"))
```

`PowerLink()` is the default and adds nothing: no variable, no equation. The test "power link off =
master" (`test/power_link.jl`) compares a fixed set of runs (Algeria's benchmark, tariff cut and
two-year baseline; Ghana 2023's benchmark, carbon tax and two-year baseline) with aggregates
written by the code of `master` at `705f32c` (`test/data/master_reference.csv`,
`test/master_reference.jl`); they agree to 1e-7.

Code: `src/powerlink.jl` (variables, equations, setters, helpers), with guarded hooks in
`eq_trade.jl`, `eq_production.jl`, `eq_income.jl`, `eq_macro.jl` and `dynamics.jl`.
Example: `examples/07_power_link.jl` (Ghana 2023, all four options, a baseline and a dry spell).

## 0. Conventions that hold for all four

- **Model units.** A model value is a SAM value times `inscale` (`C.sam.scale`; 0.001 in most 2023
  databases, so billion USD; see `params.csv`). A volume is its base-year value at base-year prices
  in those units.
- **The unit value of electricity**, used to turn TWh into model volumes:
  `v = C.xs0["c-ely"] / C.sam.scale / G0` USD per MWh, with `G0` the base-year generation in TWh
  (million USD per TWh is USD per MWh). This is the divisor the bridge already uses for the cost
  index (`phase-3-macro-link.md`, section 3). Ghana 2023: 3,523 million USD over 24 TWh, 147 USD/MWh.
- **The reference pair.** Run MANAGE's reference with the same `PowerLink` as the scenario. With the
  trade option a reference built without it is not the same model (section 1), and the other
  options must be at their reference values in the reference run. The power model's reference was
  planned on a demand from MANAGE, and MANAGE's reference with the options on has a different
  demand: with trade fixed, Mozambique's smelter uses 14 % more electricity in 2030 and Zambia's
  own use is 28 % lower. So the reference pair has to be iterated to a fixed point. The bridge
  needs 4 passes (`gtap12_ely`) to 6 (`gtap12`) for changes below 1e-4.
- **The base year of the power model.** `G0` (section 0) and the base-year net exports
  `nx_ref[y0]` (section 1) come from a run of the power model for the base year: the plant in
  service then, that year's hydrology, nothing built.
- **Years.** Every option is a set of fixed variables. The bridge sets them in `shock!(M, y)`, which
  `run_dynamic!` calls after the between-year update and before the solve. A value stays until it
  is set again, so set every option every year. Years between the power model's years are
  interpolated by the bridge, as it does for the cost index.
- **Results.** Everything below is in `DynResult.results` (long format: `variable, idx1, idx2,
  value`) and, for one solve, in `power_summary(M)`.

## 1. Electricity trade: contracted volumes (`trade = ["c-ely"]`)

### Equations

Two equations are added and the trade block of `c-ely` takes its homogeneous form.

| Equation | Paired with | Meaning |
|---|---|---|
| `L_xe[c-ely]`: `xe − xetrade = 0` | `pwerow[c-ely]` (was a fixed driver) | exports are the contracted volume |
| `L_xm[c-ely]`: `xm − xmtrade = 0` | `pwmrow[c-ely]` (was a fixed driver) | imports are the contracted volume |
| `T_xds`: `pd − ps = 0`, `T_eds`: `pe − ps = 0`, `T_ps`: `xs − xd − xe = 0` | `pd`, `xe`, `ps` | the CET's infinite-elasticity branch (law of one price, volumes add up) replaces the finite CET |
| `T_xdd[c-ely]`: `xd − (xat − xm) = 0` | `xd` | replaces the Armington demand for the domestic good |
| `T_xm[c-ely]`: `er·pwm − pd = 0` | `xm` | replaces the Armington import demand: imports at the domestic price before tariff |
| `T_pa[c-ely]`: `pa·xat − (pd·xd + pma·xm) = 0` | `pa` | replaces the CES price: the user price is the volume-weighted average |

`xetrade` and `xmtrade` are fixed variables, at the benchmark volumes until set. The existing
equations `T_pe` (`pe(1 + texp) = er·pwe`), `T_pwe` (`pwe = pwerow`), `T_pma` and `T_pwm` stay. So
the world prices `pwe`, `pwm` are endogenous and equal the domestic price before trade taxes:
`er·pwe = (1 + texp)·ps`, `er·pwm = pd = ps`. The benchmark replicates exactly: at base-year prices
`pd = pe = ps = 1`, `pwm = 1` and `pa = (xd + pma·xm)/xat` is the calibrated Armington price.

### The closure, and what was weighed against it

**Chosen: a homogeneous commodity traded in contracted volumes, valued at the domestic price.** A
MWh imported, exported or sold at home is the same good. Domestic generation is
`xs = xd + xe`, domestic use is `xat = xd + xm`, there is one price at home, and the border prices
follow it. This is the trade block at its own limits: infinite Armington and transformation
elasticities ("law of one price / physical aggregation" in MANAGE-WB's terms) and zero
elasticities of export demand and import supply (eqs. 150-151 with the contracted volume as the
shifter). It values trade as the power model values it, at the country's own price (`cost.net_imports`
in `power_to_cge`).

Weighed against it:

1. **Volumes fixed, the finite Armington and CET kept, the world prices endogenous** (the first
   version of the power link). The benchmark replicates, and a scenario with the reference's volumes
   reproduces a reference run without the option. But the world price then moves along the CET and
   the Armington curve. On Ghana 2023 (σ = ω = 2.8 for `c-ely`), doubling exports raised the export
   price by 25 %. Imports up from a small base (×17) cut the import price to 0.36 of the benchmark:
   a dry year would bring a terms-of-trade gain. Rejected.
2. **Volumes and contract prices both fixed**, with the gap between the contract price and the
   domestic cost going to someone. In a model with constant returns and no profits, that someone is
   either the government, through an endogenous trade tax, or domestic users, through average-cost
   pricing. The data show neither, and the power model reports no contract prices. Not built. With
   the chosen closure the world prices are variables of the model (`pwe`, `pwm`); a contract price
   can be added later as a tax wedge on them.
3. **Lower Armington and transformation elasticities only** (the note's other route): it does not
   pin the volumes to the power model's. Not built.

What the closure gives up: a scenario with the option on and the reference's volumes is not the
reference run without the option, because the commodity's structure changes. Hence the rule in
section 0: run both with the option on.

### What the power model supplies

`net_export` (TWh) by year from `power_to_cge`, in the scenario and in the reference.

### How the bridge sets it

```julia
v  = C.xs0["c-ely"] / C.sam.scale / G0                      # USD/MWh, section 0
# reference run, year y: the base-year SAM volumes plus the power model's change since the base year
xe, xm = trade_volumes(C.xe0["c-ely"], C.xm0["c-ely"], ely_volume(C, nx_ref[y] - nx_ref[y0], v))
set_trade!(M, "c-ely"; xe, xm)
# scenario run, year y: the reference run's volumes plus the scenario's difference
xe, xm = trade_volumes(xe_ref[y], xm_ref[y], ely_volume(C, nx_scen[y] - nx_ref[y], v))
set_trade!(M, "c-ely"; xe, xm)
```

- `ely_volume(C, twh, v) = twh · v · inscale` (model volume units).
- `trade_volumes(xe, xm, dnet)` adds a rise in net exports to exports and a fall to imports, so
  neither gross flow falls below its reference. Zero volumes are impossible this way, and each
  flow needs a nonzero benchmark value. In the four databases checked, `c-ely` has both exports and
  imports.
- `xe_ref[y]`, `xm_ref[y]` are the reference run's levels: `variable == "xe"` or `"xm"`,
  `idx1 == "c-ely"`.
- `nx_ref[y0]` is the power model's base-year net exports. If its first year is later, interpolate
  the change from zero in the base year.
- `ely_volume` assumes that the SAM values generation, exports and imports at one unit value, as
  the one-price closure does. The revalued databases (`*_gtap12_ely`) scale `a-ely`'s output and
  the exports of `c-ely` but leave imports at their `gtap12` value. Under the closure an imported
  model unit then stands for 2.5 (South Africa), 1.6 (Zambia) and 1.65 (Mozambique) times the MWh
  of a unit made at home: South Africa's base-year imports are 16.3 TWh-equivalent against 6.6 on
  `gtap12`. Passing changes only, as above, keeps the runs right beyond the base-year levels. The
  repair is in the data pipeline (revalue imports too), or a separate unit value for imports in
  `ely_volume`.

### What MANAGE returns

| Variable (`idx1 = "c-ely"`) | Meaning |
|---|---|
| `xe`, `xm` | export and import volumes (= the contract) |
| `pwe`, `pwm` | border prices in foreign currency (`er = 1`): `pwe = (1 + texp)·ps`, `pwm = ps` |
| `ps`, `pd`, `pa` | supply, domestic and Armington price of electricity (one price) |
| `xs`, `xd`, `xat` | generation, domestic sales, domestic use |
| `pwerow`, `pwmrow` | equal to `pwe`, `pwm` (endogenous) |

### Checked

Tests "power link 1" on Ghana 2023: the benchmark replicates to 1e-7 against the model without the
option; Walras' law holds; homogeneity holds (the world price unchanged when `er` doubles). The
shocks:

- **A 5 % cost rise** (`lama[a-ely] = 1/1.05`). Exports and imports stay at the contract and supply
  falls 2.0 %; with free trade, exports fall 16 % and supply falls 3.7 %. The one price rises 5.05 %.
- **Net exports up by 10 % of supply.** Generation rises 10 % at an unchanged price (constant
  returns) and domestic sales hold.
- **Net exports down by 5 % of supply.** Imports replace 5 % of generation, and domestic use holds.

Static checks on the 2023 databases (not in the suite; the data are git-ignored), a 5 % cost rise
with trade fixed against free:

| | Electricity price | Supply | Price with free trade | Supply with free trade |
|---|---|---|---|---|
| South Africa | +4.8 % | −2.5 % | +4.8 % | −3.5 % |
| Zambia | +4.5 % | −2.5 % | +4.3 % | −5.5 % |
| Mozambique | +0.15 % | −36 % | +0.14 % | −36 % |

**Mozambique's flat price is not trade.** The note blamed trade for it (section 6), but with trade
fixed the price still moves 0.15 %. The aluminium smelter (`a-nfm`) takes 59 % of Mozambique's
electricity use and exports 99.7 % of its output, and in the SAM electricity is 90 % of its cost.
At a fixed world price for aluminium, a small rise in the electricity price shuts two thirds of
the smelter. Electricity demand then collapses and `a-ely`'s capital rent falls 8 %. The
revaluation of electricity in the SAMs (the note's item 1) changes that 90 %. Until then
Mozambique's electricity price does not respond in MANAGE, with or without this option.

## 2. Power investment as a flow (`investment = :savings | :foreign | :government`)

### Equations

Fixed variables `xapow[i]` (volume of investment demand for commodity `i`, at base-year purchaser
prices; zero until set) for `i` in `invcomm` (default `["c-cns", "c-eeq", "c-ome"]`: construction,
electrical equipment, machinery), and two financing shares `phipowg`, `phipowf`. With
`Vpow = Σ_i (1 + tpaf[i])·pa[i]·xapow[i]` (its value) and `Rpow = Σ_i (1 + tpaf0[i])·pa0[i]·xapow[i]`
(its volume at base-year prices):

| Equation | Change |
|---|---|
| `T_xat[i]` | `+ xapow[i]` in the Armington demand for `i` (sales tax is paid on it through `tpaf·pa·xat`) |
| `M_gdpmp` | `+ Vpow` in nominal GDP |
| `M_rgdpmp` | `+ Rpow` in real GDP |
| `I_govbal` | `− phipowg·Vpow`: the government's share is government spending |
| `M_savf` | `er·savf = savfgdp·GDP + phipowf·Vpow`: the foreign-financed share is foreign saving |
| `I_inv` | `yf[inv] = savh + saventr + govbal + er·savf − (1 − phipowg)·Vpow`: what the government does not pay comes out of the savings pool, beside private investment |
| `update_period!` | `kstock′ = (1 − δ)·kstock + xfd[inv] + phipcinv·xfd[ginv] + Rpow` |

The investment adds to the economy's one capital stock in full (not scaled by `phipcinv`, which
GAMS applies to government investment). The electricity activity draws its capital from that
stock, and with option 3 it needs more of it.

`PowerLink(capital = false)` leaves `Rpow` out of `update_period!`: the investment is spending
only, and its returns are modelled elsewhere (by productivity or price shocks for what it builds).
The default, `true`, is the stock equation above.

### Closures (`set_power_finance!(M, fin)`, or the `investment` argument at build)

| `fin` | `phipowg` | `phipowf` | Effect |
|---|---|---|---|
| `:savings` | 0 | 0 | domestic private saving pays: private investment falls by about the investment's value |
| `:foreign` | 0 | 1 | foreign saving rises by its value: private investment hardly moves, the real exchange rate appreciates |
| `:government` | 1 | 0 | the government pays: the balance falls by its value |

Under the default fiscal closure (`govbal` endogenous, savings-driven investment), `:government`
and `:savings` have the same real effects: the deficit takes the same saving from private
investment. Only the accounts differ (`govbal` against `yf[inv]`). They part under
`Closure(govbal_target = true)`, where the direct tax rises instead and private investment falls
less.

### What the power model supplies

`investment.<tech>` (USD, overnight cost of what the year builds) and `investment_traded.<tech>`
(share of that cost that is traded equipment), by year, in the scenario and the reference. MANAGE
reads constant base-year USD.

### How the bridge sets it

The reference's investment is in MANAGE's baseline already: the SAM's investment column includes
the power sector's, and the baseline grows it with savings. So the bridge passes the scenario's
difference by technology, which may be negative. The reference run sets zero.

```julia
dusd = Dict(t => inv_scen[t, y] - inv_ref[t, y] for t in techs)          # USD
set_power_investment!(M, power_investment(C, dusd, traded))              # traded: Dict(t => share)
```

`investment.<tech>` of a model year is what enters service in it, built since the model year
before. The bridge spreads it evenly over those years.

`power_investment(C, usd, traded; equipment = ["c-eeq", "c-ome"], works = ["c-cns"])` puts the
traded part, `Σ_t usd_t·traded_t`, on the equipment commodities. The rest goes to construction.
Within each group, the split follows the commodities' benchmark investment purchases
(`sam[i, "i-cgds"]`). The volume of `i` is `usd_i · 1e-6 · inscale / ((1 + tpaf0[i])·pa0[i])`. The
import content then follows each commodity's Armington demand. MANAGE does not force the traded
share onto imports: Ghana 2023 imports 67 % of its electrical equipment and 62 % of its
machinery, Zambia 80 % and 87 %.

### What MANAGE returns

`xapow` (`idx1 = i`), `phipowg`, `phipowf`; `yf[i-cgds]` and `xfd[i-cgds]` (private investment),
`savf`, `govbal`, `tdr`, `kstock`, `rgdpmp`. In `power_summary(M)`: `investment` (value) and
`investment_real` (volume). `macro_summary`'s `investment` remains private investment, as before.

### Checked

Tests "power link 2" on Ghana 2023: the benchmark replicates under each closure; Walras' law and
homogeneity hold. An investment of 1 % of GDP, 60 % traded, gives the following:

- `:savings`: private investment falls by 94 % of the outlay.
- `:foreign`: foreign saving rises by the outlay exactly, private investment moves by less than a
  fifth of it, and real GDP rises.
- `:government`: the balance falls by 94 % of the outlay. Real results equal `:savings`.
- `:government` with `govbal_target`: the direct tax rises, and private investment falls less.
- Foreign-financed investment in 2024 raises the 2025 capital stock by 0.9 to 1.3 times its value;
  with `capital = false`, by less than a fifth of it.

### Not done

Foreign financing creates no liability: no debt service and no repatriated profit in later years.
Power capital joins the economy-wide stock, so there is no sector-specific capital.

## 3. Input coefficients by year (`coef = ["a-ely"]`)

### Equations

Fixed variables `coefa[n, a]` (κ), one per leaf `n` (commodity or factor) of activity `a`'s
production tree, 1 until set. A requirement index: the activity needs κ units of input `n` for one
unit of the service the input gives. The service costs `P_n·κ`. `add_ces_tree!` applies it through
its `REQ` argument in the child demand and the price aggregator of the leaf's parent nest
(`P_<a>_x[n]`, `P_<a>_p[parent]`, `P_<a>_pind[parent]`):

| Parent nest | Demand for the input | Price aggregator |
|---|---|---|
| Leontief (σ = 0) | `α·κ/λ·X` | `Σ α·P_c·κ_c/λ_c` |
| CES | `α·λ^(σ−1)·κ^(1−σ)·(P/P_n)^σ·X` | `(Σ α·(P_c·κ_c/λ_c)^(1−σ))^(1/(1−σ))` |
| additive CES | `α·λ^(−σ)·κ^(1−σ)·(PIND/P_n)^σ·X` | `PIND = (Σ α·λ_c^(−σ)·(P_c·κ_c)^(−σ))^(−1/σ)`, `P = Σ α·λ_c^(−σ)·(P_c·κ_c)^(1−σ)·PIND^σ` |

In Leontief and CES nests κ is the same as an input productivity `1/κ` (GAMS `chixFacFA(n, a)`). In
an additive nest it is not. There GAMS's productivity enters as `λ^(−σ)`, which only moves shares:
the volumes add up whatever λ is, and the nest price does not move. A requirement index instead
makes the input's services add up and raises the nest price. Fuels sit in additive nests:
`ener`, `ener_fossil` and `ener_gasoil` hold coal, oil, oil products and own electricity directly.
GAMS's own shifters (`lamf`, `chil`, `lama`) keep the GAMS form.

To first order the activity's unit cost moves by `Σ_n s_n (κ_n − 1)`, with `s_n` the input's share
in the activity's cost (Shephard). Emissions follow fuel use.

### What the power model supplies

By year, in the scenario and the reference: `cost.fuel.<fuel>`, `cost.variable_om`,
`cost.fixed_om`, `cost.capital` (USD), and generation (sum of `generation.*`, TWh).

### How the bridge sets it

The bridge passes the change in cost per MWh by input group, each divided by the same unit value it
divides the cost index by: the reference run's value of electricity output in the year over the
reference's generation. Then `Σ_g dcost[g]` is exactly the cost index it passes today.
`u = C.px0["a-ely"] · C.xp0["a-ely"] / C.sam.scale / G0`, the base year's cost per MWh, is the
static equivalent.

| `power_to_cge` items | MANAGE group | Inputs of `a-ely` in the group (`POWER_INPUT_GROUPS`) |
|---|---|---|
| `cost.fuel.Coal`, `cost.fuel.Lignite` | `coal` | `c-coa` |
| `cost.fuel.Gas` | `gas` | `c-gas`, `c-gdt` |
| `cost.fuel.Diesel`, `cost.fuel.HFO` | `oil` | `c-oil`, `c-p_c` |
| `cost.capital` | `capital` | `f-capital` |
| `cost.variable_om`, `cost.fixed_om`, other fuels (Uranium, Biomass) | `other` | every other input: labour, materials, services, own electricity |
| `cost.carbon` | not passed | MANAGE's own carbon tax (`temid0`), with emissions on |

```julia
per_mwh(item, run, y) = cost[item, run, y] / (1e6 * generation[run, y])          # USD/MWh
dcost = Dict(g => sum(per_mwh(it, :scen, y) - per_mwh(it, :ref, y) for it in items[g]) / u for g in keys(items))
set_input_coefs!(M, "a-ely", input_coefs(C, "a-ely", dcost))
```

`input_coefs(C, a, dcost)` gives every input of group `g` the index
`κ = 1 + dcost[g] · cost_a / V_g`, with `V_g` the benchmark cost of the group's inputs. So
`Σ_g dcost[g]` is the first-order change in unit cost: the same number the bridge now passes as
the cost index. This option replaces `setfix!(M, :lama, "a-ely", 1/index)`; keep `lama` at 1. The
reference run keeps the indices at 1.

**Bounds.** An index stays within `kmin = 0.05` and `kmax = 2` (keywords of `input_coefs`). What a
bounded index does not carry goes to the `other` group, with a warning, so `Σ_g dcost[g]` still
holds. A group whose SAM share is tiny would otherwise get an absurd index: in the revalued South
African data (`zaf_2023_gtap12_ely`), +1 % of unit cost through gas would need κ = 257 (gas is
0.004 % of the cost). Beyond a doubling, the SAM column says nothing credible about composition,
and substitution in the nest would pass less than the cost. The same applies to a group with no
input in the column (all of its change goes to `other`): in Zambia and South Africa `a-ely` buys
almost no gas, so a new gas plant's fuel bill becomes mostly other inputs. MANAGE cannot add an
input that the SAM column lacks. A coal phase-out stops at 5 % of the base-year coal per unit, and
the rest of the saving goes to the other inputs.

### What MANAGE returns

`coefa` (`idx1` = input, `idx2` = activity); `xfac` (`idx1` = input, `idx2 = "a-ely"`, the input
volumes); `ps`; emissions `emicomm` (`idx1` = gas, `idx2` = fuel, `idx3 = "a-ely"`).

### Checked

Tests "power link 3" on Ghana 2023: the benchmark replicates; `Σ s(κ − 1)` equals the requested
change exactly, after the bounds too.

- **Gas at +5 % of unit cost** (gas in the Leontief nest `gas_gdt`): the electricity price rises
  5.04 %, against 5.02 % for `lama = 1/1.05`. Gas per unit of output rises 16 %, against 5 % with
  `lama`.
- **Gas −5 %, capital +5 %:** the price moves less than 1 %, gas per unit falls 18 % and capital
  per unit rises 25 %.
- **Oil at +2 %** (oil products directly in the additive nest `ener`): the price rises by 0.75 to
  1.1 times what `lama = 1/1.02` gives. Before the fix of the additive form, it rose 0.05 %.
- **Coal at +1 %** (coal is 0.002 % of Ghana's cost): coal's index stops at 2 and the rest goes to
  other inputs; the price rises 1.0 %.

Each group at +1 % of unit cost, static, base year (the bridge session's check; the 2023 data are
not in the suite):

| Database | `lama = 1/1.01` | Coal | Oil | Gas | Capital | Other |
|---|---|---|---|---|---|---|
| `zaf_2023_gtap12_ely` | +1.07 % | +1.21 % | +0.93 % | +1.03 % (κ held at 2) | +0.97 % | +1.03 % |
| `zaf_2023_gtap12` | +0.96 % | +1.11 % | +0.81 % | +0.96 % (held) | +0.91 % | +0.96 % |
| `zmb_2023_gtap12_ely` | +0.93 % | +0.96 % | +0.85 % (held) | +0.92 % (held) | +0.93 % | +0.92 % |
| Ghana (test data) | +1.01 % | +1.00 % (held) | +0.89 % | +1.03 % | +0.99 % | +1.00 % |

The differences from `lama` are general equilibrium: coal's own price rises with the extra coal
demand, and oil is substituted within the nest.

## 4. The technology mix: `fixPowerMix` (`mix = "c-ely"`, `split_activity`, `power_mix`)

### The split at load time

The 2023 databases have one electricity activity, `a-ely`. `split_activity(b, sam, tab)` replaces
it in the aggregated SAM by one activity per row of the technology table (DATA.md §11).
`load_database(dir; power_split = path)` does this before calibration.

- **Make row.** `sam[a-<tech>, c-ely] = output_share · sam[a-ely, c-ely]`.
- **Production-tax rows** follow the output shares.
- **Input rows** (each commodity, and each factor with its factor-use tax) are fitted by RAS, to
  the column's inputs by row and to each technology's output net of production tax by column. The
  RAS starts from `output_share × cost share of the input's group (table) × the input's share of its
  group in the SAM column`. A factor's tax is split in proportion to the factor. Inputs in a group
  that no technology has are split by output share, with a warning.
- The bridge `b` gains: `mapis` and `mapaGTAP` rows for every technology, so that the emissions of
  `ely` follow each technology's fuel; and copies of `a-ely`'s `fmNest`, `actPar`, `pnest` and
  `mapaagr` rows for technologies the template does not know. Under GTAP-Power names
  (`coalbl, gasbl, oilbl, nuclearbl, hydrobl, windbl, solarp, otherbl, gasp, hydrop, oilp`), the
  template's own rows apply. They are the same as `a-tnd`'s, which `a-ely` copies.
- `c-ely` then has several producers and takes the template's elasticity between them,
  `sigmas0 = 5` (`comPar`).

GDP and benchmark emissions are unchanged by the split (test: GDP equal, total GHG equal to 1e-8;
gas emissions only in the gas technology).

### Equations

For `c-ely` with producers `A` and the largest of them `a*` (benchmark output):

| Equation | Paired with | Active |
|---|---|---|
| `L_mix[a]`: `elecmix[a]·Σ_b x[b, c-ely] − x[a, c-ely] = 0` | `elecmix[a]` | always (GAMS `e_elecMix`: share in supply volume) |
| `L_mixtarget[a]`: `elecmix[a] − mixtarget[a] = 0`, `a ≠ a*` | `lama[a]` | while `lama[a]` is free |
| `L_pstarget[c-ely]`: `ps − pstarget = 0` | `lama[a*]` | while `lama[a*]` is free |

`mixtarget` and `pstarget` are fixed variables. This is GAMS `fixPowerMix.inc`: the shares of all
technologies but the largest are fixed and their `chixFacFA("f-top", a)` (here `lama`) freed.
`fixElecPrice` fixes `ps` at `ps(t0) × index` and frees the largest's shifter. The largest
technology's share is what the others leave. With one producer, only the price target exists.

### Closures

- `set_power_mix!(M, Dict(a => share))` fixes the named shares and frees their `lama`.
  `free_power_mix!(M)` fixes them again at their current levels.
- `set_power_price!(M, index)` targets `ps = index`, its benchmark being 1, and frees `lama[a*]`.
  `set_power_price!(M, nothing)` stops.

Both are MCP-only (`mode = :mcp`). In a scenario run, set them in every year, as in the reference.

### What the power model supplies

1. **The technology table, once, for the base year** (DATA.md §11): `tech`, `output_share` and cost
   shares by group (`coal, gas, oil, capital, other`) of each technology's own cost. Name the
   technologies by fuel group, in GTAP-Power labels:

   | `generation.<group>` | `tech` |
   |---|---|
   | `coal` | `coalbl` |
   | `gas` | `gasbl` |
   | `oil` | `oilbl` |
   | `nuclear` | `nuclearbl` |
   | `hydro` | `hydrobl` |
   | `wind` | `windbl` |
   | `solar` | `solarp` |
   | `other_ren` | `otherbl` |

   `output_share` is the technology's share in the value of base-year electricity output. Its
   generation times its cost per MWh, over the sum, is a fair estimate. The cost shares come from
   the power model's base-year cost of each technology: fuel, O&M, and the annuity of the
   existing plant. A technology with no base-year output cannot be in the table, because a share
   cannot be targeted from zero.

2. **`generation.<group>` (TWh) by year**, in the scenario and the reference.

### How the bridge sets it

```julia
gen0 = Dict("a-" * tech[g] => generation[g, :ref, y0] for g in groups)       # base year
gen  = Dict("a-" * tech[g] => generation[g, run, y] for g in groups)
sh   = power_mix_shares(C, "c-ely", gen0, gen)
set_power_mix!(M, Dict(a => s for (a, s) in sh if a != a_largest))
```

`power_mix_shares` holds each technology's base-year output value per unit of generation,
`x0[a, c-ely] / gen0[a]`. So the shares are shares of the supply volume, as `elecmix` is. Levels are
passed in both runs: the shares are relative, so the SAM's levels do not enter.

Because the shares are reached through the technologies' productivity, the mix alone carries a
cost change. A dry year cuts hydro's share by cutting its productivity, which raises its unit
cost. That is the GAMS logic. To leave the cost to the power model, combine the mix with the
price target, as GAMS does, or with coefficients by technology (option 3 with
`coef = techs`). The latter needs costs by technology, which `power_to_cge` does not carry: it
would need items `cost.<item>.<tech>`.

**Use the mix with the price target.** The end-to-end run (`phase-3-macro-link.md` §8) found two
ways the mix alone misleads:

- **The largest technology's share is the residual.** Where hydro is the largest producer, a dry
  year's lower hydro share is reached by raising the other technologies' productivity. Supply
  then rises in a dry year: by 2.2 % in Mozambique. With the price target, hydro's productivity
  carries the price, which then follows the cost index exactly.
- **Shares in base-year values overweight technologies whose utilisation rises.** A MWh carries
  its technology's base-year output value per MWh, `x0[a, c-ely] / gen0[a]`, which includes the
  plant's capacity charge. A plant that ran little in the base year carries a high value per MWh.
  Zambia's coal plant ran at about a third of capacity in 2023, so a coal MWh carries 4.4 times
  a hydro MWh in the bridge's table. When coal generation rises 4.3-fold by 2030 in the power
  reference, coal's share of supply goes from 18 % to 48 % and `lama[a-coalbl]` rises to 1.355.
  This productivity gain is the higher utilisation: more output per unit of plant. On its own it
  lowers Zambia's reference electricity price 6.9 % below the baseline without the mix, against
  the power model's rising cost of supply. The price target removes the level effect. The
  composition still leans towards the technologies whose utilisation rises, through the table's
  capacity charges per MWh.

**With trade fixed, a price target can have no solution.** Contracted imports must stay below
domestic use (`xd = xat − xm ≥ 0`). In Mozambique (`gtap12`), the price target with trade and the
mix fails in 2025 (`ITERATION_LIMIT` after the continuation). A price index of only 1.0054 shuts
the smelter: domestic use of electricity falls from 3.02 to 1.36 model units, below the contracted
imports of 1.64. Mixes without the price target, and the price target without trade, solve. This
is Mozambique's SAM (section 1), not the closure. Until the revaluation, do not combine the trade
option with a price target there.

### The `PowerMix` sheet

`power_mix(b; scen = "bas")` reads a bridge file's `PowerMix` sheet (rows (scenario, activity |
`elecPrice`), a column per year). It returns `(shares = Dict(year => Dict(a => share)),
price = Dict(year => index))`, for `set_power_mix!` and `set_power_price!`. Algeria's sheet holds
the benchmark shares of its four technologies and a price index of 1 for 2017 to 2100.

### What MANAGE returns

`elecmix` (`idx1` = activity), `lama` (`idx1` = activity), `x` (`idx1` = activity,
`idx2 = "c-ely"`, supply by technology), `ps`, `mixtarget`, `pstarget`. In `power_summary(M)`:
`share` and `lama` by technology.

### Checked

Tests "power link 4":

- **Algeria, the PowerMix sheet loaded.** With the 2017 shares and price targeted, the model
  returns the benchmark.
- **Algeria, solar from 0.3 % to 3 % of supply.** `lama[a-solarp] = 1.60`, against 1.58 argued from
  σ = 5.
- **Algeria, price +5 %.** `lama[a-gasbl] = 0.949`.
- **Ghana 2023, split by `test/data/power_split_gha.csv`.** The SAM balances and the technologies'
  columns add up to `a-ely`'s. The benchmark replicates.
- **Ghana, a dry year** (hydro generation −30 %, made up by gas). Hydro's share is reached with
  `lama[a-hydrobl] < 1`, and emissions rise.
- **Ghana, price target.** On the unsplit model with trade fixed, a +5 % target sets
  `lama[a-ely] = 0.953`.
- **Ghana, baseline with the mix held.** A two-year baseline hits the GDP targets.

### The price target where the note found it failing

With trade fixed, a +5 % price target solves statically in all four databases:

| | `lama[a-ely]` |
|---|---|
| Ghana | 0.953 |
| Zambia | 0.948 |
| South Africa | 0.951 |
| Mozambique | 0.884 |

In Mozambique domestic electricity sales fall to 3 % of the benchmark, for the reason given in
section 1.

## 5. One year of the bridge with all four options

```julia
i = "c-ely"
P = PowerLink(trade = [i], investment = :foreign, coef = ["a-ely"])
function reference!(M, y)                                                     # section 1; the rest stays at 1 / 0
    xe, xm = trade_volumes(C.xe0[i], C.xm0[i], ely_volume(C, nx_ref[y] - nx_ref[y0], v))
    set_trade!(M, i; xe, xm)
end
ref = run_dynamic!(build_model(C; power = P), D; scenario = "reference", shock! = reference!)
lev(v, y) = ref.results[(ref.results.variable .== v) .& (ref.results.idx1 .== i) .& (ref.results.year .== y), :value][1]
function scenario!(M, y)
    xe, xm = trade_volumes(lev("xe", y), lev("xm", y), ely_volume(C, nx_scen[y] - nx_ref[y], v))
    set_trade!(M, i; xe, xm)                                                  # section 1
    set_power_investment!(M, power_investment(C, dusd(y), traded))            # section 2
    set_input_coefs!(M, "a-ely", input_coefs(C, "a-ely", dcost(y)))           # section 3
end
sim = run_dynamic!(build_model(C; power = P), D; scenario = "dry", baseline = ref, shock! = scenario!)
```

With the split (section 4), build with `mix = "c-ely"` and call `set_power_mix!` in both
`reference!` and `scenario!`.

`examples/07_power_link.jl` runs all four options on Ghana 2023 (split into gas, hydro and
solar), 2024 to 2030, with illustrative numbers. In the dry years 2026 and 2027, hydro's share
falls from 37 % to 26 % and net exports fall by 1 TWh. Over 2025 to 2030 a foreign-financed solar
programme adds USD 200 million a year. Against the reference, the electricity price rises 8.7 %
in 2026, supply falls 6.7 % (1 TWh of it replaced by imports), real GDP falls 0.27 % and emissions
rise 3.0 %. From 2028 the extra solar capacity lowers the price by 0.7 to 1.1 %, and real GDP is
0.24 to 0.36 % above the reference.

**What the demand bridge reads back** (`cge_to_power`) is unchanged: electricity use by user is
`xfac` (`idx1 = "c-ely"`, `idx2` = activity) and `xa` (`idx2` = household). After a split the
technologies' own use of electricity appears under `a-<tech>`. The bridge should add it to
`electricity.ely`, since `<tech>` is not a GTAP sector.

## 6. What is not done

- **Foreign liabilities.** Foreign-financed investment creates none; there is no sector-specific
  power capital (section 2).
- **Missing inputs.** Inputs absent from the SAM column cannot be introduced (section 3), and the
  split cannot create them. Inputs with a tiny SAM share take at most a doubled index; the rest of
  their cost change goes to other inputs.
- **Import unit value.** The revalued databases value electricity imports at the old unit value
  (section 1).
- **Costs by technology.** `power_to_cge` carries no costs by technology, so option 3 cannot be
  applied per technology after a split.
- **Contract prices.** Trade is valued at the domestic price (section 1).
- **NLP mode.** The mix and price targets need MCP; Ipopt users rebuild after changing them.
- **Mozambique.** The non-response of its electricity price comes from its SAM (the smelter's 90 %
  electricity cost share), not from the link. With trade fixed, a price target there has no
  solution (section 4).
