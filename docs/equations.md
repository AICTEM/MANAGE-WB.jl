# Equation map: MANAGE-WB (GAMS) ↔ MANAGE.jl

Paper numbers refer to Beyene et al. (2025). GAMS names are the equation blocks in
`../MANAGE-WB/inc/model.inc`; Julia names are the `eq!` labels (index sets in brackets) and the
variable each equation is paired with (the variable that is dropped from the system when fixed).
"—" means the GAMS equation has no counterpart because the feature is outside the essential model.

## Production (`src/eq_production.jl`)

| Paper | GAMS | Julia | Paired with | Notes |
|---|---|---|---|---|
| 1, 3 | `e_xfac` | `P_<a>_x[n]` | `xfac[n,a]` | child demand, normal or additive CES; Leontief branch for σ = 0 |
| 2 | `e_pxfac` | `P_<a>_p[n]` | `pxfac[n,a]` | CES price aggregator |
| 4, 5 | `e_pxfac` / `e_pxfacInd` | `P_<a>_pind[n]`, `P_<a>_p[n]` | `pxfacind`, `pxfac` | additive nests |
| 6 | `e_xap` | — | — | `xa[i,a]` is the leaf `xfac[i,a]` itself |
| 7 | `e_pap` | `P_pap[i,a]` | `pxfac[i,a]` | `pxfac = paf = (1+tpaf) pa + Σ_em temi·emical·ρ` |
| 8-9 | `e_twist`, `e_shrxFac` | — | | twists not implemented |
| 10 | `e_lambdaXfac` | `lambda(M,n,a)` expression | | `lamf[n]·(1+chil)[n∈l]`, times `lama[a]` at `f-top` only (Hicks-neutral TFP, GAMS `chixFacFA("f-top",a)`; `e_xfac`/`e_pxfac` apply the top's λ once). GAMS `chixFacA` (every nest) not represented |
| 11 | `e_px` | (identity) | | `px = pxfac[f-top,a]`, `xp = xfac[f-top,a]` |
| 12 | `e_pp` | `P_pp[a]` | `pp[a]` | `(1+tprd+tpsb) px` + output-linked emission taxes |
| 13-17 | yield, diff. labour productivity, land/natres/cap productivity | — | | |
| 18 | `e_x` | `S_x[a,i]` | `x[a,i]` | CET or law of one price |
| 19 | `e_xp` | `S_xp[a]` | `xfac[f-top,a]` | zero-profit closes activity output |
| 20 | `e_p` | `S_p[a,i]` | `p[a,i]` | CES over producers or homogeneous |
| 21 | `e_xs` | `S_xs[i]` | `xs[i]` | |
| 22-25 | additive supply CES | — | | |
| — | `e_elecMix` | `L_mix[a]` | `elecmix[a]` | only with `PowerLink(mix)`; see the power-link section |
| 191 | `e_pxfac_preTax` | `P_pxfac_pretax[fp,a]` | `pxfac[fp,a]` | `pxfac = pxfacpre (1+tfac)` + factor-linked emission taxes |

## Income (`src/eq_income.jl`)

| Paper | GAMS | Julia | Paired with | Notes |
|---|---|---|---|---|
| 26 | `e_facty` | `I_facty[fp]` | `facty[fp]` | |
| 27 | `e_kapy` | — | | reporting |
| 28 | `e_yh` | `I_yh[h]` | `yh[h]` | single factor-market agent (χfac shares) |
| 29 | `e_yhDsp` | `I_yhdsp[h]` | `yhdsp[h]` | direct tax `tdr·tpit` |
| 30-32 | `e_savh`, `e_pindH`, `e_aps` | `I_savh[h]` | `savh[h]` | savings-price elasticity 0 |
| 33 | `e_hhtr` | `tottr(M,h)` expression | | |
| 34 | `e_yfh` | `I_yfh[h]` | `yf[h]` | |
| 35-36 | gini, dependency rate | — | | reporting |
| 37-48 | `e_ygTot*`, `e_ygPit`, `e_ygCit` | `tax_revenue(M)` expression | | factor, production, sales (`t-stx`), import, export, direct |
| 49-50 | `e_ygov`, `e_ygTot` | `I_ygov` | `ygov` | |
| 51-52 | `e_gtax`, `e_govtr` | `tottr(M,gov)` expression | | `χtotTr·GDPmp`; no fiscal-responsibility term |
| 53-56 | primary/fiscal/gov balance | `I_govbal` | `govbal` | debt service exogenous within the year |
| 57-59 | `e_entrY`, `e_savEntr`, `e_entrtr` | `I_entry[e]`, `I_saventr[e]`, `tottr(M,e)` | `entry`, `saventr` | |
| 60-61 | `e_dtransfers`, `e_rowtransfers` | `transfer(M,r,pay)` expression, fixed `rowtransfers` | | |
| 62-87 | fund market, interest rate, debt stocks | — | | replaced by between-period debt accounting in `dynamics.jl` |
| 88 | `e_inv` | `I_inv` | `xfd[inv]` | `yf[inv] = savH + savEntr + govbal + er·savf` |
| 89-92 | demography | drivers | | population from UN data |
| 47-48 | `e_ygEmi`, `e_ygEmiXP` | `emission_tax_revenue(M)` expression in `tax_revenue` | | `Σ temi·emicomm + Σ temi·(emifact + emixp)` |

## Demand (`src/eq_demand.jl`)

| Paper | GAMS | Julia | Paired with | Notes |
|---|---|---|---|---|
| 93 | `e_cdeInt` | `D_cdeint[h,k]` | `cdeint[h,k]` | |
| 94 | `e_consScale` | `D_consscale[h]` | `consscale[h]` | |
| 95 | `e_xakh` | `D_xakh[h,k]` | `xak[h,k]` | |
| 96 | `e_uh` | `D_uh[h]` | `uh[h]` | |
| 97 | `e_mmuh` | — | | money-metric utility not implemented |
| 99 | `e_pfh` | `D_pfh[h]` | `pf[h]` | Paasche CPI; `D_xfdh[h]` gives real consumption |
| 102-103 | `e_xakf`, `e_pf` | `D_<f>_x[k]`, `D_<f>_p[top]` | `xak[f,k]`, `pf[f]` | CES over top bundles with `sigmaf` |
| 104-106 | `e_xak`, `e_pxak`, `e_xaoa` | `D_<oa>_x[k]`, `D_<oa>_p[k]`, `D_<oa>_x[i]` | `xak`, `pxak`, `xa[i,oa]` | generic tree |
| 107-110 | sector-specific investment | — | | |
| 111-114 | margins | — | | |
| 115 | `e_yf` | `D_yf[f]` | `yf[f]` | |
| 116-120 | stock changes | — | | |

## Trade (`src/eq_trade.jl`)

| Paper | GAMS | Julia | Paired with | Notes |
|---|---|---|---|---|
| 121 | `e_pma` | `T_pma[i]` | `pma[i]` | no margins / VAT |
| 122 | `e_pda` | (identity `pda = pd`) | | |
| 123 | `e_xat` | `T_xat[i]` | `xat[i]` | |
| 124-125 | `e_xdd`, `e_xm` | `T_xdd[i]`, `T_xm[i]` | `xd[i]`, `xm[i]` | |
| 126-127, 129-130 | additive Armington | — | | |
| 128 | `e_pa` | `T_pa[i]` | `pa[i]` | |
| 131-141 | tax-rate shifters | fixed variables `tfac, tprd, tpsb, tpaf, timp, texp, tpit, tcit, tdr` | | one multiplicative level only |
| 142 | `e_paf` | `paf(M,i,aa)` expression | | |
| 143-144 | `e_xds`, `e_eds` | `T_xds[i]`, `T_eds[i]` | `pd[i]`, `xe[i]` | |
| 145-148 | additive CET | — | | |
| 147 | `e_ps` | `T_ps[i]` | `ps[i]` | market clearing when ω = ∞ |
| 149 | `e_pe` | `T_pe[i]` | `pe[i]` | |
| 150-151 | `e_pwe`, `e_pwm` | `T_pwe[i]`, `T_pwm[i]` | `pwe[i]`, `pwm[i]` | small open economy or finite elasticities |

## Factor markets (`src/eq_factors.jl`)

| Paper | GAMS | Julia | Paired with | Notes |
|---|---|---|---|---|
| 152-153 | `e_xfacFp` | (leaf identities) | | leaves are `xfac[fp,a]`, `pxfacpre[fp,a]` |
| 154 | `e_xfmSup` (top) | `F_top[fp]` | `xfmsup[fp,root]` | iso-elastic supply, shifter `atfmsup` |
| 155 | `e_xfmSup` (immobile) | `F_sup[fp,a]` | `pxfacpre[fp,a]` | sigmoid term dropped |
| 156, 158 | mobile nodes | `F_agg`, `F_sup` | `pfmsup`, child price/quantity | |
| 157, 161 | sluggish CET | `F_sup`, `F_agg` | | |
| 159 | sticky wages | — | | |
| 160 | immobile average price | `F_pavg` | `pfmsup[fp,root]` | |
| 162-163 | additive CET | `F_pd`, `F_agg` | `pfmsupd`, `pfmsup` | |
| 164-165 | institution-level supply, `corrFac` | — | | |
| 166-167 | `e_atCap`, `e_trent` | `F_kaps[cap]` | `xfmsup[cap,root]` | `kaps = ror·kstock`, `trent = pfmsup[cap,root]` |
| 169-190 | vintages, endogenous technical change | — | | |

## Macro and closure (`src/eq_macro.jl`)

| Paper | GAMS | Julia | Paired with | Notes |
|---|---|---|---|---|
| 193-194 | `e_savfGDP`, `e_savf` | `M_savf` | `savf` | `savfExoRel` closure only |
| 195-200 | other capital-account closures | — | | |
| 201 | `e_walras` | `M_walras` | `walras` | must be ≈ 0 |
| 202-210 | stock and trade aggregates | expressions | | |
| 211-213 | `e_gdpmp`, `e_rgdpmp`, `e_pgdpmp` | `M_gdpmp`, `M_rgdpmp`, `M_pgdpmp` | `gdpmp`, `rgdpmp`, `pgdpmp` | |
| 219 / `e_rshrGDPGov` | government real share | `M_rshrgdp[g]` | `xfd[g]` | fixed `rshrgdp` |
| baseline | `rgdpmp.fx`, `e_rgdpmp ⟂ chixFacL` | `M_gdptarget` | `chil` | active when `chil` is free |
| fiscal | `tDr` | `M_govbaltarget` | `tdr` | active when `tdr` is free |
| 248 | `e_kstock` | `update_period!` | | between periods |
| 249-253 | unemployment, sector shares, intensities | — | | reporting |

## Emissions and carbon tax (`src/emissions.jl`)

Active only after `calibrate_emissions!` (data from `tools/gtap_emissions.jl`). All gases are in
Mt CO2e, so `p_emiConv` is 1 and `emighg` is the plain sum over gases.

| Paper | GAMS | Julia | Paired with | Notes |
|---|---|---|---|---|
| 137 | `e_tEmi` | `E_temi[em,aa]` | `temi[em,aa]` | `temi = temi0[em,aa] + temid0`; multiplicative shifters and `tEmiD1/D2` dropped |
| 138 | `e_rtEmi` | — | | real tax is reporting only |
| 230 | `e_emiComm` | `E_emicomm[em,i,aa]` | `emicomm[em,i,aa]` | `emical·ρ·xa`; `xa` is the `xfac` leaf for activities |
| 231 | `e_emiFact` | `E_emifact[em,fp,a]` | `emifact[em,fp,a]` | land and capital in agriculture |
| 232 | `e_emiProd` | `E_emixp[em,a]` | `emixp[em,a]` | process emissions per unit of `xp` |
| 233 | `e_emiLUCF` | — | | land-use change not implemented |
| 234 | `e_emiSecA` | `E_emiseca[em,aa]` | `emiseca[em,aa]` | |
| 235 | `e_emiInv` | — | | inventory categories: only totals by gas are matched at calibration |
| 236 | `e_emiTot` | `E_emitot[em]` | `emitot[em]` | |
| 237-239 | `e_dCarbon`, `e_lCovArea`, `e_builtupArea` | — | | land cover not implemented |
| 240 | `e_emiGHG` | `E_emighg` | `emighg` | |
| 241 | `e_emiInt` | — | | reporting |
| ceiling | `emiGHG.fx`, `tEmiD0` free (`GHGMitigation.inc`) | `E_ghgceiling`: `(ghgtarget − emighg) / ghg0` | `temid0` | active under `Closure(ghg_ceiling = true)` / `set_ghg_ceiling!`, `ghgtarget` fixed. Default `ceiling_mode = :cap`: `temid0 ≥ 0`, so the pair is `ghgtarget − emighg ≥ 0 ⟂ temid0 ≥ 0` (permit supply − demand ⟂ permit price): the tax is 0 while the cap is slack and emissions never exceed it; a price floor is the bound itself (`floor`). `:equality` drops the bound: emissions = `ghgtarget` with a free tax, the GAMS `emiGHG.fx`, negative when other shocks over-deliver. MCP only |
| 242-247 | air pollution, MACC | — | | |

## Power link (`src/powerlink.jl`, `docs/power-link.md`)

Only in a model built with `PowerLink(...)` asking for the option; the hooks in the other files
are guarded, so the default model has none of this.

| Option | GAMS | Julia | Paired with | Notes |
|---|---|---|---|---|
| `trade` | eqs. 150-151 at zero elasticity | `L_xe[i]`: `xe − xetrade`, `L_xm[i]`: `xm − xmtrade` | `pwerow[i]`, `pwmrow[i]` | contracted volumes; the world prices become endogenous |
| `trade` | infinite Armington / CET elasticities | `T_xdd[i]`: `xd − (xat − xm)`, `T_xm[i]`: `er·pwm − pd`, `T_pa[i]`: `pa·xat − (pd·xd + pma·xm)`; CET at its law-of-one-price branch | `xd`, `xm`, `pa` | the commodity is homogeneous; border prices = domestic price before trade taxes |
| `investment` | — (`ginv` is the GAMS public investment account) | `xapow[i]` in `T_xat[i]`; `Vpow` in `M_gdpmp`, `Rpow` in `M_rgdpmp`, `phipowg·Vpow` in `I_govbal`, `(1 − phipowg)·Vpow` in `I_inv`, `phipowf·Vpow` in `M_savf`; `Rpow` in `update_period!` | (fixed `xapow`, `phipowg`, `phipowf`) | financing `:savings`, `:foreign`, `:government` |
| `coef` | `chixFacFA(n,a)` (eq. 10) on leaves, in Leontief and CES nests | `REQ` in `add_ces_tree!`: the leaf's service costs `P·coefa` and needs `coefa` units of the leaf, in `P_<a>_x[n]`, `P_<a>_p[parent]`, `P_<a>_pind[parent]` | (fixed `coefa`) | input requirement index; in additive nests it differs from GAMS's `λ^(−σ)`, which only moves shares |
| `mix` | `e_elecMix` | `L_mix[a]`: `elecmix[a]·Σx − x[a,i]` | `elecmix[a]` | share in supply volume |
| `mix` | `fixPowerMix.inc`: `elecMix.fx`, `chixFacFA("f-top",a)` free | `L_mixtarget[a]`: `elecmix[a] − mixtarget[a]` | `lama[a]` (all producers but the largest) | active while `lama[a]` is free (`set_power_mix!`) |
| `mix` | `fixElecPrice`: `ps.fx`, largest's `chixFacFA` free | `L_pstarget[i]`: `ps − pstarget` | `lama[largest]` | active while that `lama` is free (`set_power_price!`) |
