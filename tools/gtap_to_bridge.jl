#!/usr/bin/env julia
# tools/gtap_to_bridge.jl
#
# Usage:
#   julia --project=. tools/gtap_to_bridge.jl <REGION>          e.g. GHA (Ghana)
#
# Builds a MANAGE bridge file `data/<REGION>/BridgeFile_<REGION>.xlsx` for any GTAP 9 region code
# straight from the GTAP 9 database shipped with the GAMS model (`../MANAGE-WB/dat/gtapData9.gdx`,
# 140 regions), by re-implementing the *core* proto-SAM construction of `../MANAGE-WB/gtapSamV6.gms`
# (roughly its lines 742-1270: "Build SAM(s)" through "close institutional accounts with savings").
# It also extracts `unpop_<REGION>.csv` and `mfmod_gdp_growth_<REGION>.csv` for the region, in the
# same format as the shipped `data/DZA/*.csv` files.
#
# ------------------------------------------------------------------------------------------------
# What is reproduced from gtapSamV6.gms (comment numbers below match the GAMS source comments)
# ------------------------------------------------------------------------------------------------
#   (1)  Make matrix:                    samFin(a,c)   = tvom(ag,cg,rg)
#   (2)  Factor demand at basic prices:   samFin(f,a)   = vfm(fg,ag,rg)
#   (3)  Intermediate use, agent prices:  samFin(c,a)   = vdfa(cg,ag,rg) + vifa(cg,ag,rg)
#   (4)  Household/gov/investment use:    samFin(c,h/g/i) = vdpa+vipa / vdga+viga / vdfa+vifa(*,cgds)
#   (5)  Sales tax = agent-price minus market-price flows summed over all users, paid to t-stx
#   (6)  Imports at c.i.f.:               samFin(w,c)   = sum_src viws(cg,src,rg)
#   (7)  Exports f.o.b. + margin exports: samFin(c,w)   = sum_dst vxwd(cg,rg,dst) + vst(cg,rg)
#   (9)  Factor income to households, direct tax = factor payments - evoa (net remitted earnings)
#   (10) Production tax:                  samFin(t-prodtax,a) = -osep(ag,rg)
#   (11) Factor taxes/subsidies:          samFin(t-<f>,a) = ftrv(fg,ag,rg) + fbep(fg,ag,rg)
#   (12) Import tariffs:                  samFin(t-imp,c) = sum_src [vims(cg,src,rg) - viws(cg,src,rg)]
#   (14) Export taxes:                    samFin(t-exp,c) = sum_dst [vxwd(cg,rg,dst) - vxmd(cg,rg,dst)]
#        Capital income split 50/50 to households/enterprises; enterprises fund depreciation (vdep)
#        and transfer the remainder to households.
#   (15) Close institutional accounts with savings: for each institution INST in {enterprises,
#        government, households, rest-of-world}, i-cgds receives INST's residual
#        (row total received - column total paid); this closes every account by construction.
#
# ------------------------------------------------------------------------------------------------
# Deliberate simplifications relative to gtapSamV6.gms (see MANAGE-WB.jl/PLAN.md Section 9 and the
# task instructions this script was written against)
# ------------------------------------------------------------------------------------------------
#   - No AEZ land split, no gender-differentiated labour, no water factor. GTAP endowments (`fg`,
#     26 categories for GTAP 9: 5 ILO labour categories, Capital, Land, NatlRes, 18 AEZx land types)
#     are mapped onto 8 factor accounts: the 5 ILO labour categories 1:1, Capital and NatlRes 1:1,
#     and Land = Land + sum(AEZ1..AEZ18) (all land aggregated into a single mobile-land account, as
#     the bridge template's `fmNest` sheet already anticipates: "f-land" is its own fallback nest,
#     used whenever activity-specific AEZ nesting is absent).
#   - No ctlRais / otpEle / care / macc extra accounts, no trade/transport margins, no emissions,
#     nutrients or power-mix modules, no government debt account (left an all-zero row/column).
#     These proto accounts stay in the bridge file (matching `maps!mapis` column G) as zero
#     rows/columns, exactly as the task instructions prescribe for unpopulated accounts.
#   - The GAMS "minProdValue"/"minCostShare" pruning heuristics (dropping economically negligible
#     activities / cost shares before writing the SAM) are skipped: MANAGE.jl's own
#     `aggregate_sam`/`clean_sam!` already drops negligible cells after reading the bridge file, so
#     this is immaterial for the model's own numerics; skipping it keeps this script simple.
#   - The GAMS refinement steps that follow the basic residual closing in step (15) - moving
#     positive government savings into a household transfer, and rebooking part of negative
#     household savings against foreign savings - are NOT reproduced. Institutional savings here
#     are exactly the row-minus-column residual for each of {enterprises, government, households,
#     rest-of-world}. This still balances every account by construction (see the report / the
#     in-script balance check below); it can leave the government or household savings account
#     with a sign gtapSamV6.gms would have redistributed, which is an economic-plausibility
#     refinement, not an accounting requirement.
#   - GTAP's external-debt account (`debt_0`, gtapSamV6.gms lines ~1160-1247, invented debt stocks
#     and flows from World Bank debt data) is not reproduced; `debt_0` is left as an all-zero
#     row/column, exactly like the unused proto accounts above.
#
# ------------------------------------------------------------------------------------------------
# Requirements
# ------------------------------------------------------------------------------------------------
#   - tools/bin/gdxdump (built per tools/build_gdx.sh) and the GTAP 9 database + bridge template
#     shipped in the sibling GAMS repo `../MANAGE-WB` (dat/gtapData9.gdx,
#     dat/BridgeFile_GTAP_9_template.xlsx, dat/unPop.gdx, dat/MFMODgdp.gdx).
#   - CSV, DataFrames, XLSX (already MANAGE.jl project dependencies; no new dependency is added).
#
# The (large) GTAP 9 arrays are extracted once into `data/gtap9_csv/*.csv` (git-ignored) and reused
# on subsequent runs / regions.

using CSV, DataFrames, XLSX, Printf

# ==================================================================================================
# Paths and CLI
# ==================================================================================================

isempty(ARGS) && error("usage: julia --project=. tools/gtap_to_bridge.jl <REGION>   (GTAP 9 region code, e.g. GHA)")
const REG = uppercase(strip(ARGS[1]))

const HERE     = @__DIR__
const ROOT     = normpath(joinpath(HERE, ".."))
const WBROOT   = normpath(joinpath(ROOT, "..", "MANAGE-WB"))
const GDX      = joinpath(WBROOT, "dat", "gtapData9.gdx")
const TEMPLATE = joinpath(WBROOT, "dat", "BridgeFile_GTAP_9_template.xlsx")
const UNPOPGDX = joinpath(WBROOT, "dat", "unPop.gdx")
const MFMODGDX = joinpath(WBROOT, "dat", "MFMODgdp.gdx")
const CSVDIR   = joinpath(ROOT, "data", "gtap9_csv")
const GDXDUMP  = joinpath(ROOT, "tools", "bin", "gdxdump")
const OUTDIR   = joinpath(ROOT, "data", REG)
const OUTFILE  = joinpath(OUTDIR, "BridgeFile_$(REG).xlsx")

isfile(GDX)      || error("GTAP 9 database not found at $GDX")
isfile(TEMPLATE) || error("bridge template not found at $TEMPLATE")
isfile(GDXDUMP)  || error("gdxdump not found at $GDXDUMP -- build it first (tools/build_gdx.sh)")

mkpath(CSVDIR)
mkpath(OUTDIR)

# ==================================================================================================
# GDX extraction
# ==================================================================================================

"Extract GTAP 9 symbol `sym` to `data/gtap9_csv/<sym>.csv` (once; reused across runs/regions)."
function ensure_csv(sym::AbstractString)
    path = joinpath(CSVDIR, "$sym.csv")
    isfile(path) && return path
    @info "extracting $sym from gtapData9.gdx ..."
    open(path, "w") do io
        run(pipeline(`$GDXDUMP $GDX symb=$sym format=csv`, stdout = io))
    end
    return path
end

readsym(sym::AbstractString) = CSV.read(ensure_csv(sym), DataFrame)

"Run gdxdump on an arbitrary gdx/symbol pair and return the result as a DataFrame (not cached)."
function gdxdump_df(gdxfile::AbstractString, sym::AbstractString)
    out = read(`$GDXDUMP $gdxfile symb=$sym format=csv`, String)
    return CSV.read(IOBuffer(out), DataFrame)
end

@info "loading GTAP 9 sets and region '$REG' data ..."
ag_codes = String.(readsym("ag").Dim1)
cg_codes = String.(readsym("cg").Dim1)
fg_codes = String.(readsym("fg").Dim1)
# GTAP 9's `fg` set carries both the generic "Land" endowment AND its AEZ1..AEZ18 breakdown as
# separate, OVERLAPPING records (vfm/ftrv/fbep for "Land" already equal the sum over AEZ1..AEZ18 for
# every activity/region checked): using both would double-count land factor payments. Per the task's
# "ignore AEZ/land splits" simplification we keep only the generic "Land" entry and drop the AEZ
# breakdown entirely (equivalent to gtapSamV6.gms's own `useAEZ=off` branch, which zeroes AEZ vfm).
fg_codes = filter(fg -> !startswith(lowercase(fg), "aez"), fg_codes)
rg_codes = Set(String.(readsym("rg").Dim1))
REG in rg_codes || error("'$REG' is not a GTAP 9 region code (see data/gtap9_csv/rg.csv)")

"Dict(Dim1 => Val) for a 1-dim parameter, region-independent (used for vdep(rg))."
function dict1(sym::AbstractString, region::AbstractString)
    df = readsym(sym)
    d = Dict{String, Float64}()
    for row in eachrow(df)
        row.Dim1 == region || continue
        d[row.Dim1] = get(d, row.Dim1, 0.0) + row.Val
    end
    return d
end

"Dict(Dim1 => Val) for a 2-dim parameter (code, region), filtered to `region`."
function dict2(sym::AbstractString, region::AbstractString)
    df = readsym(sym)
    d = Dict{String, Float64}()
    for row in eachrow(df)
        row.Dim2 == region || continue
        d[row.Dim1] = get(d, row.Dim1, 0.0) + row.Val
    end
    return d
end

"Dict((Dim1, Dim2) => Val) for a 3-dim parameter (code, code, region), filtered to `region`."
function dict3(sym::AbstractString, region::AbstractString)
    df = readsym(sym)
    d = Dict{Tuple{String, String}, Float64}()
    for row in eachrow(df)
        row.Dim3 == region || continue
        k = (row.Dim1, row.Dim2)
        d[k] = get(d, k, 0.0) + row.Val
    end
    return d
end

"Dict((cg, dest) => Val) for a trade cube (cg, exporter, importer), with `region` as EXPORTER."
function trade_export_dict(sym::AbstractString, region::AbstractString)
    df = readsym(sym)
    d = Dict{Tuple{String, String}, Float64}()
    for row in eachrow(df)
        row.Dim2 == region || continue
        k = (row.Dim1, row.Dim3)
        d[k] = get(d, k, 0.0) + row.Val
    end
    return d
end

"Dict((cg, source) => Val) for a trade cube (cg, exporter, importer), with `region` as IMPORTER."
function trade_import_dict(sym::AbstractString, region::AbstractString)
    df = readsym(sym)
    d = Dict{Tuple{String, String}, Float64}()
    for row in eachrow(df)
        row.Dim3 == region || continue
        k = (row.Dim1, row.Dim2)
        d[k] = get(d, k, 0.0) + row.Val
    end
    return d
end

tvom_ = dict3("tvom", REG)                              # (ag,cg) => post-tax output value
vfm_  = dict3("vfm", REG)                                # (fg,ag) => factor demand, basic prices
vdfa_ = dict3("vdfa", REG); vifa_ = dict3("vifa", REG)    # (cg,ag) => intermediate use, agent prices
vdfm_ = dict3("vdfm", REG); vifm_ = dict3("vifm", REG)    # (cg,ag) => intermediate use, market prices
ftrv_ = dict3("ftrv", REG); fbep_ = dict3("fbep", REG)    # (fg,ag) => factor tax / subsidy

vdpa_ = dict2("vdpa", REG); vipa_ = dict2("vipa", REG)    # (cg) => household use, agent prices
vdpm_ = dict2("vdpm", REG); vipm_ = dict2("vipm", REG)    # (cg) => household use, market prices
vdga_ = dict2("vdga", REG); viga_ = dict2("viga", REG)    # (cg) => government use, agent prices
vdgm_ = dict2("vdgm", REG); vigm_ = dict2("vigm", REG)    # (cg) => government use, market prices
vst_  = dict2("vst", REG)                                 # (cg) => margin export demand
evoa_ = dict2("evoa", REG)                                # (fg) => factor earnings remitted
osep_ = dict2("osep", REG)                                # (ag) => production subsidy(-)/tax(+... see sign below)

viws_imp = trade_import_dict("viws", REG)                 # (cg,source)  => imports c.i.f.
vims_imp = trade_import_dict("vims", REG)                 # (cg,source)  => imports, tariff inclusive (sparse)
vxwd_exp = trade_export_dict("vxwd", REG)                 # (cg,dest)    => exports f.o.b.
vxmd_exp = trade_export_dict("vxmd", REG)                 # (cg,dest)    => exports, at market prices (sparse)

viws_by_cg = Dict{String, Float64}()
for ((cg, _), v) in viws_imp; viws_by_cg[cg] = get(viws_by_cg, cg, 0.0) + v; end
vxwd_by_cg = Dict{String, Float64}()
for ((cg, _), v) in vxwd_exp; vxwd_by_cg[cg] = get(vxwd_by_cg, cg, 0.0) + v; end

vdep_reg = get(dict1("vdep", REG), REG, 0.0)

# ==================================================================================================
# Proto-SAM construction (samFin), gtapSamV6.gms "Build SAM(s)"
# ==================================================================================================

alab(x) = "a-" * lowercase(x) * "_0"
clab(x) = "c-" * lowercase(x) * "_0"
"GTAP endowment code -> aggregate factor label: AEZ1..AEZ18 and Land all collapse to 'land'."
faggr(fg) = (c = lowercase(fg); startswith(c, "aez") ? "land" : c)
flab(fg) = "f-" * faggr(fg) * "_0"
tflab(fg) = "t-" * faggr(fg) * "_0"

const HH  = "h-hhold_0"
const GOV = "g-govt_0"
const ENT = "e-ent_0"
const INV = "i-cgds_0"
const ROW = "w-ww_world_0"
const T_STX     = "t-stx_0"
const T_PRODTAX = "t-prodtax_0"
const T_DIRTAX  = "t-dirtax_0"
const T_IMP     = "t-imp_0"
const T_EXP     = "t-exp_0"
const FCAP      = "f-capital_0"

const SAM = Dict{Tuple{String, String}, Float64}()
addsam!(r::AbstractString, c::AbstractString, v::Real) = (v == 0 && return; SAM[(r, c)] = get(SAM, (r, c), 0.0) + v)
getsam(r::AbstractString, c::AbstractString) = get(SAM, (r, c), 0.0)

# (1) Make matrix: samFin(a,c) = tvom(ag,cg,rg)
for ag in ag_codes, cg in cg_codes
    v = get(tvom_, (ag, cg), 0.0)
    v == 0 && continue
    addsam!(alab(ag), clab(cg), v)
end

# (2) Factor demand at basic (pre-tax) prices: samFin(f,a) = vfm(fg,ag,rg)
for fg in fg_codes, ag in ag_codes
    v = get(vfm_, (fg, ag), 0.0)
    v == 0 && continue
    addsam!(flab(fg), alab(ag), v)
end

# (3) Intermediate input use, tax inclusive: samFin(c,a) = vdfa(cg,ag,rg) + vifa(cg,ag,rg)
for cg in cg_codes, ag in ag_codes
    v = get(vdfa_, (cg, ag), 0.0) + get(vifa_, (cg, ag), 0.0)
    v == 0 && continue
    addsam!(clab(cg), alab(ag), v)
end

# (4) Household / government / investment commodity use, tax inclusive
for cg in cg_codes
    c = clab(cg)
    vh = get(vdpa_, cg, 0.0) + get(vipa_, cg, 0.0)
    addsam!(c, HH, vh)
    vg = get(vdga_, cg, 0.0) + get(viga_, cg, 0.0)
    addsam!(c, GOV, vg)
    vi = get(vdfa_, (cg, "cgds"), 0.0) + get(vifa_, (cg, "cgds"), 0.0)
    addsam!(c, INV, vi)
end

# (5) Sales tax by commodity: difference between demand at agent and at market prices, summed over
#     every user (households, government, investment, activities); paid into t-stx, collected by gov.
let gtot = 0.0
    for cg in cg_codes
        c = clab(cg)
        demand_agent = getsam(c, HH) + getsam(c, GOV) + getsam(c, INV) +
                       sum(getsam(c, alab(ag)) for ag in ag_codes)
        demand_market = get(vdpm_, cg, 0.0) + get(vipm_, cg, 0.0) + get(vdgm_, cg, 0.0) + get(vigm_, cg, 0.0) +
                        sum(get(vdfm_, (cg, ag), 0.0) + get(vifm_, (cg, ag), 0.0) for ag in vcat(ag_codes, ["cgds"]))
        tstx = demand_agent - demand_market
        addsam!(T_STX, c, tstx)
        gtot += tstx
    end
    addsam!(GOV, T_STX, gtot)
end

# (6) Imports at c.i.f., summed over source regions: samFin(w,c) = sum_src viws(cg,src,rg)
for cg in cg_codes
    v = get(viws_by_cg, cg, 0.0)
    addsam!(ROW, clab(cg), v)
end

# (7) Exports f.o.b. + international margin exports, summed over destination regions; zeroed if the
#     commodity has no domestic activity (matches gtapSamV6.gms's `$ (not sum(a,samFin(a,c,...)))`).
for cg in cg_codes
    v = get(vxwd_by_cg, cg, 0.0) + get(vst_, cg, 0.0)
    v == 0 && continue
    produced = sum(getsam(alab(ag), clab(cg)) for ag in ag_codes) != 0
    produced && addsam!(clab(cg), ROW, v)
end

# (9) Factor earnings by households, and direct taxation = factor payments received by firms minus
#     factor earnings remitted to owners (evoa) -- the wedge is booked as household direct tax.
factor_labels = unique(flab.(fg_codes))                   # 8 distinct accounts (labour x5, capital, land, natres)
for f in factor_labels
    tot = sum(getsam(f, alab(ag)) for ag in ag_codes)
    addsam!(HH, f, tot)
end
let hf_tot = sum(getsam(HH, f) for f in factor_labels),
    evoa_tot = sum(get(evoa_, fg, 0.0) for fg in fg_codes),
    dirtax = hf_tot - evoa_tot
    addsam!(T_DIRTAX, HH, dirtax)
    addsam!(GOV, T_DIRTAX, dirtax)
end

# (10) Production tax: samFin(t-prodtax,a) = -osep(ag,rg) (osep negative = a tax, per GTAP convention)
let ptot = 0.0
    for ag in ag_codes
        v = -get(osep_, ag, 0.0)
        addsam!(T_PRODTAX, alab(ag), v)
        ptot += v
    end
    addsam!(GOV, T_PRODTAX, ptot)
end

# (11) Factor taxes and subsidies: samFin(t-<f>,a) = ftrv(fg,ag,rg) + fbep(fg,ag,rg), aggregated over
#      the fg -> f mapping (AEZ land types collapse into t-land exactly like the factor itself).
let govtax_by_f = Dict{String, Float64}()
    for fg in fg_codes, ag in ag_codes
        v = get(ftrv_, (fg, ag), 0.0) + get(fbep_, (fg, ag), 0.0)
        v == 0 && continue
        tf = tflab(fg)
        addsam!(tf, alab(ag), v)
        govtax_by_f[tf] = get(govtax_by_f, tf, 0.0) + v
    end
    for (tf, v) in govtax_by_f
        addsam!(GOV, tf, v)
    end
end

# ADDED STEP (not in gtapSamV6.gms; documents a deviation): for a handful of GTAP 9 sectors the raw
# database's own zero-profit identity -- output (tvom) = intermediate cost (vdfa+vifa) + factor cost
# (vfm) + factor tax (ftrv+fbep) + production tax (-osep) -- does not close exactly even before any
# agent/market-price distinction (checked directly against vdfm+vifm+vfm too). This is consistent and
# sector-specific (observed for "oap" - other animal products - in every region checked, at a few
# percent of output; GTAP's national-accounts source data for livestock output is known to include a
# biological-growth/inventory component with no matching current-period cost), not GHA-specific noise.
# gtapSamV6.gms's own HPD routine ("use HPD to remove small balances", explicitly out of scope here)
# exists precisely to clean up small residuals like these before the SAM is used; without it, we close
# each activity's own residual (output minus currently-booked cost) into its capital factor payment --
# capital being the conventional residual factor claimant in national accounts -- so every activity
# balances exactly. This only adds a (typically ~0) correction; it never touches intermediate, labour,
# tax or output cells.
for ag in ag_codes
    a = alab(ag)
    output = sum(getsam(a, clab(cg)) for cg in cg_codes)
    resid = output - sum(getsam(f, a) for f in factor_labels) -
            sum(getsam("t-" * f[3:end], a) for f in factor_labels) - getsam(T_PRODTAX, a) -
            sum(getsam(clab(cg), a) for cg in cg_codes)
    resid == 0 && continue
    SAM[(FCAP, a)] = get(SAM, (FCAP, a), 0.0) + resid
end

# (12) Import tariffs: samFin(t-imp,c) = sum_src [vims(cg,src,rg) - viws(cg,src,rg)]; vims is only
#      stored where it differs from viws, so summing over vims' (sparse) domain is exact.
let itot = 0.0
    imp_tax_by_cg = Dict{String, Float64}()
    for (k, v) in vims_imp
        diff = v - get(viws_imp, k, 0.0)
        diff == 0 && continue
        imp_tax_by_cg[k[1]] = get(imp_tax_by_cg, k[1], 0.0) + diff
    end
    for (cg, v) in imp_tax_by_cg
        addsam!(T_IMP, clab(cg), v)
        itot += v
    end
    addsam!(GOV, T_IMP, itot)
end

# (14) Export taxes: samFin(t-exp,c) = sum_dst [vxwd(cg,rg,dst) - vxmd(cg,rg,dst)]; zeroed like (7)
#      if the commodity has no domestic activity.
let etot = 0.0
    exp_tax_by_cg = Dict{String, Float64}()
    for (k, v) in vxmd_exp
        diff = get(vxwd_exp, k, 0.0) - v
        diff == 0 && continue
        exp_tax_by_cg[k[1]] = get(exp_tax_by_cg, k[1], 0.0) + diff
    end
    for (cg, v) in exp_tax_by_cg
        v == 0 && continue
        produced = sum(getsam(alab(ag), clab(cg)) for ag in ag_codes) != 0
        produced || continue
        addsam!(T_EXP, clab(cg), v)
        etot += v
    end
    addsam!(GOV, T_EXP, etot)
end

# Capital income: 50% moves from households to enterprises; enterprises fund depreciation (vdep) and
# transfer what remains back to households.
let hcap0 = getsam(HH, FCAP), half = hcap0 * 0.5
    SAM[(ENT, FCAP)] = get(SAM, (ENT, FCAP), 0.0) + half
    SAM[(HH, FCAP)] = half
    xfer = half - vdep_reg
    SAM[(HH, ENT)] = get(SAM, (HH, ENT), 0.0) + xfer
end

# (15) Close institutional accounts with savings: each institution's residual (what it received minus
#      what it paid, over every other account) is booked as a payment to i-cgds. This balances every
#      one of {enterprises, government, households, rest-of-world} by construction; because the sum
#      of all row totals equals the sum of all column totals identically (it's the same grand total),
#      and every other account (activities, commodities, factors, taxes) already balances from GTAP's
#      own internal zero-profit / market-clearing identities reproduced above, i-cgds balances too.
function rowsum(acc::AbstractString)
    s = 0.0
    for ((r, c), v) in SAM
        r == acc && (s += v)
    end
    return s
end
function colsum(acc::AbstractString)
    s = 0.0
    for ((r, c), v) in SAM
        c == acc && (s += v)
    end
    return s
end
for inst in (ENT, GOV, HH, ROW)
    resid = rowsum(inst) - colsum(inst)
    SAM[(INV, inst)] = get(SAM, (INV, inst), 0.0) + resid
end

# ==================================================================================================
# Balance check
# ==================================================================================================

accounts = Set{String}()
for (r, c) in keys(SAM)
    push!(accounts, r); push!(accounts, c)
end
maxrel = 0.0
nbad = 0
for acc in accounts
    rs = rowsum(acc); cs = colsum(acc)
    rel = abs(rs - cs) / max(abs(rs), abs(cs), 1.0)
    if rel > maxrel; global maxrel = rel; end
    if rel > 1e-6
        global nbad += 1
        @warn "account $acc does not balance: row=$rs col=$cs (rel $rel)"
    end
end
@printf("proto-SAM: %d accounts, %d nonzero cells, max relative imbalance %.3e (%d accounts over 1e-6)\n",
        length(accounts), count(!=(0.0), values(SAM)), maxrel, nbad)

# ==================================================================================================
# GDP and capital-stock/GDP ratio (defPar `capoutRate0 = vdep / 0.04 / GDP`, gtapSamV6.gms)
# ==================================================================================================

C_h = sum(getsam(clab(cg), HH) for cg in cg_codes)
C_g = sum(getsam(clab(cg), GOV) for cg in cg_codes)
C_i = sum(getsam(clab(cg), INV) for cg in cg_codes)
X   = sum(getsam(clab(cg), ROW) for cg in cg_codes)
M   = sum(getsam(ROW, clab(cg)) for cg in cg_codes)
GDP0 = C_h + C_g + C_i + X - M
capoutRate0 = vdep_reg / 0.04 / GDP0
@printf("GDP0 (market prices, GTAP native units) = %.3f    vdep = %.3f    capoutRate0 = %.4f\n",
        GDP0, vdep_reg, capoutRate0)

# ==================================================================================================
# Write the bridge workbook
# ==================================================================================================

"Ordered list of proto account labels: `maps!G6:G...` (mapis, column G) in the template."
function read_mapis_order(path::AbstractString)
    labels = String[]
    XLSX.openxlsx(path) do xf
        ws = xf["maps"]
        r = 6
        while true
            g = ws[r, 7]
            g === missing && break
            push!(labels, String(strip(string(g))))
            r += 1
        end
    end
    return labels
end

mapis_labels = read_mapis_order(TEMPLATE)
pos = Dict{String, Int}()
for (i, l) in enumerate(mapis_labels)
    k = lowercase(l)
    haskey(pos, k) && error("duplicate proto label in template mapis: $l")
    pos[k] = i
end
@info "template proto-SAM accounts (maps!mapis, column G): $(length(mapis_labels))"

missing_labels = Set{String}()
for (r, c) in keys(SAM)
    haskey(pos, lowercase(r)) || push!(missing_labels, r)
    haskey(pos, lowercase(c)) || push!(missing_labels, c)
end
isempty(missing_labels) || error("SAM account label(s) not found in template maps!mapis: $(sort(collect(missing_labels)))")

n = length(mapis_labels)
cp(TEMPLATE, OUTFILE; force = true)
XLSX.openxlsx(OUTFILE, mode = "rw") do xf
    ws = xf["SAM"]
    for (i, l) in enumerate(mapis_labels)
        ws[1, 1 + i] = l
        ws[1 + i, 1] = l
    end
    ncells = 0
    for ((r, c), v) in SAM
        v == 0 && continue
        ri = pos[lowercase(r)]; ci = pos[lowercase(c)]
        ws[1 + ri, 1 + ci] = v
        ncells += 1
    end
    @info "wrote $ncells nonzero SAM cells into a $(n)x$(n) proto-SAM"

    # defPar!capoutRate0 (column B = parameter name, column C = value; inscale/pscale untouched)
    wd = xf["defPar"]
    dim = XLSX.get_dimension(wd)
    nrow = XLSX.row_number(dim.stop)
    found = false
    for r in 1:nrow
        nm = wd[r, 2]
        nm === missing && continue
        if lowercase(strip(string(nm))) == "capoutrate0"
            wd[r, 3] = capoutRate0
            found = true
            break
        end
    end
    found || error("defPar sheet: 'capoutRate0' row not found in template")

    # sets!GTAPVersion (U6), sets!BaseYear (V6)
    ws2 = xf["sets"]
    ws2[6, 21] = "gtapData9"
    ws2[6, 22] = 2011
end
@info "wrote $OUTFILE"

# ==================================================================================================
# unpop_<REG>.csv and mfmod_gdp_growth_<REG>.csv (same format as data/DZA/*.csv)
# ==================================================================================================

if isfile(UNPOPGDX)
    df = gdxdump_df(UNPOPGDX, "unPop")                      # columns: iso3, cohort, years, Val
    sub = df[String.(df.iso3) .== REG, [:cohort, :years, :Val]]
    rename!(sub, [:cohort, :year, :pop_thousands])
    eltype(sub.year) <: AbstractString && (sub.year = parse.(Int, sub.year))
    sort!(sub, [:cohort, :year])
    isempty(sub) && @warn "no unPop.gdx records found for region '$REG'"
    CSV.write(joinpath(OUTDIR, "unpop_$(REG).csv"), sub)
    @info "wrote $(joinpath(OUTDIR, "unpop_$(REG).csv")) ($(nrow(sub)) rows)"
else
    @warn "unPop.gdx not found at $UNPOPGDX; skipping unpop_$(REG).csv"
end

if isfile(MFMODGDX)
    df = gdxdump_df(MFMODGDX, "MFMODgdp")                   # columns: Dim1=year, Dim2=iso3, Val
    sub = df[String.(df.Dim2) .== REG, [:Dim1, :Val]]
    rename!(sub, [:year, :gdp_growth_pct])
    eltype(sub.year) <: AbstractString && (sub.year = parse.(Int, sub.year))
    sort!(sub, :year)
    isempty(sub) && @warn "no MFMODgdp.gdx records found for region '$REG'"
    CSV.write(joinpath(OUTDIR, "mfmod_gdp_growth_$(REG).csv"), sub)
    @info "wrote $(joinpath(OUTDIR, "mfmod_gdp_growth_$(REG).csv")) ($(nrow(sub)) rows)"
else
    @warn "MFMODgdp.gdx not found at $MFMODGDX; skipping mfmod_gdp_growth_$(REG).csv"
end

@info "done: $REG"
