#!/usr/bin/env julia
# tools/gtap_emissions.jl
#
# Usage:
#   julia --project=. tools/gtap_emissions.jl <REGION> [<GTAP9 REGION>]
#     e.g.  julia --project=. tools/gtap_emissions.jl GHA          (Ghana is a GTAP 9 region)
#           julia --project=. tools/gtap_emissions.jl DZA XNF      (Algeria: use "Rest of North Africa" as proxy)
#
# Extracts the GTAP 9 emission satellite accounts for one region from `../MANAGE-WB/dat/gtapData9.gdx`
# (what `inc/cal/iniEmis.inc` loads) and the CAIT greenhouse-gas inventory of the country from
# `../MANAGE-WB/dat/ghg.gdx`, and writes
#
#   data/<REGION>/emissions_<REGION>.csv       columns em, src, usr, value  (Mt CO2e, GTAP codes)
#   data/<REGION>/ghg_inventory_<REGION>.csv   columns category, em, year, value (Mt CO2e, CAIT)
#
# `src` is a GTAP commodity code (fuel combustion CO2 from MDF/MIF/MDP/MIP/MDG/MIG and non-CO2
# input-linked emissions NC_TRAD_CEQ / NC_HH_CEQ), or `lnd0` / `cap0` (factor-linked non-CO2
# emissions NC_ENDW_CEQ) or `emixp` (output-linked emissions NC_QO_CEQ). `usr` is a GTAP activity
# code, `h0` (households) or `gov0`. Fluorinated gases are aggregated to `f-gas`; CH4 and N2O are
# converted to CO2e with AR4 global warming potentials (see `GWP` below). The air-pollutant arrays
# (APE/APF/APO/APP) are empty in the shipped database and are not extracted.
#
# `MANAGE.calibrate_emissions!` maps these codes to the model accounts with the bridge file's
# `mapcGTAP` / `mapaGTAP` maps (with a GTAP 9 → GTAP 11 alias table for bridge files built from
# GTAP 11) and distributes each cell over the matching SAM flows.

import Pkg; Pkg.activate(joinpath(@__DIR__, ".."))
using CSV, DataFrames

isempty(ARGS) && error("usage: julia --project=. tools/gtap_emissions.jl <REGION> [<GTAP9 REGION>]")
const REG  = uppercase(strip(ARGS[1]))
const GREG = length(ARGS) >= 2 ? uppercase(strip(ARGS[2])) : REG

const ROOT    = normpath(joinpath(@__DIR__, ".."))
const WBROOT  = normpath(joinpath(ROOT, "..", "MANAGE-WB"))
const GDX     = joinpath(WBROOT, "dat", "gtapData9.gdx")
const GHGGDX  = joinpath(WBROOT, "dat", "ghg.gdx")
const GDXDUMP = joinpath(ROOT, "tools", "bin", "gdxdump")
const OUTDIR  = joinpath(ROOT, "data", REG)

isfile(GDXDUMP) || error("gdxdump not found at $GDXDUMP -- build it first (tools/build_gdx.sh)")
isfile(GDX) || error("GTAP 9 database not found at $GDX")
isfile(GHGGDX) || error("GHG inventory not found at $GHGGDX")
mkpath(OUTDIR)

"Dump one symbol to a DataFrame (columns are positional: Dim1..DimN, Val)."
function dump(gdx, sym)
    out = read(`$GDXDUMP $gdx symb=$sym format=csv`, String)
    df = CSV.read(IOBuffer(out), DataFrame; header = 1, normalizenames = false)
    rename!(df, vcat([Symbol("d$k") for k in 1:ncol(df)-1], [:val]))
    for k in 1:ncol(df)-1
        df[!, k] = lowercase.(strip.(string.(df[!, k])))
    end
    return df
end

gas(x) = x in ("co2", "ch4", "n2o") ? x : "f-gas"
# The NC_*_CEQ arrays of the shipped GTAP 9 database are in Mt of gas despite their name: scaling
# them to the CAIT inventories (CO2e) gives factors of ~25 (CH4) and ~300 (N2O), i.e. the AR4 global
# warming potentials. Convert to CO2e here; f-gases come as one CO2e aggregate.
const GWP = Dict("co2" => 1.0, "ch4" => 25.0, "n2o" => 298.0, "f-gas" => 1.0)
greg = lowercase(GREG)

rows = NamedTuple{(:em, :src, :usr, :value), Tuple{String, String, String, Float64}}[]
add!(em, src, usr, v) = v != 0 && push!(rows, (em = em, src = src, usr = usr, value = Float64(v) * GWP[em]))

@info "extracting GTAP 9 emissions for region $GREG ..."
# CO2 from fuel combustion (Mt CO2)
for sym in ("mdf", "mif")
    df = dump(GDX, sym)
    for r in eachrow(df); r.d3 == greg && add!("co2", r.d1, r.d2, r.val); end
end
for (sym, usr) in (("mdp", "h0"), ("mip", "h0"), ("mdg", "gov0"), ("mig", "gov0"))
    df = dump(GDX, sym)
    for r in eachrow(df); r.d2 == greg && add!("co2", r.d1, usr, r.val); end
end
# non-CO2 gases (Mt CO2e)
df = dump(GDX, "nc_trad_ceq")
for r in eachrow(df); r.d4 == greg && add!(gas(r.d1), r.d2, r.d3, r.val); end
df = dump(GDX, "nc_hh_ceq")
for r in eachrow(df); r.d3 == greg && add!(gas(r.d1), r.d2, "h0", r.val); end
df = dump(GDX, "nc_endw_ceq")
for r in eachrow(df)
    r.d4 == greg || continue
    src = r.d2 == "land" ? "lnd0" : r.d2 == "capital" ? "cap0" : nothing
    src === nothing && (@warn "endowment $(r.d2) in nc_endw_ceq ignored"; continue)
    add!(gas(r.d1), src, r.d3, r.val)
end
df = dump(GDX, "nc_qo_ceq")
for r in eachrow(df); r.d3 == greg && add!(gas(r.d1), "emixp", r.d2, r.val); end
isempty(rows) && error("no emission records found for GTAP region $GREG")

emi = combine(groupby(DataFrame(rows), [:em, :src, :usr]), :value => sum => :value)
sort!(emi, [:em, :src, :usr])
f1 = joinpath(OUTDIR, "emissions_$(REG).csv")
CSV.write(f1, emi)
tot = combine(groupby(emi, :em), :value => sum => :mt)
println("GTAP 9 emissions of $GREG (Mt CO2e):"); show(stdout, tot; summary = false); println()

@info "extracting CAIT inventory for $REG ..."
inv = dump(GHGGDX, "p_ghginv")
inv = inv[(inv.d1 .== "cait") .& (inv.d2 .== lowercase(REG)), :]
isempty(inv) && @warn "no CAIT inventory found for $REG"
out = DataFrame(category = inv.d3, em = gas.(inv.d4), year = parse.(Int, inv.d5), value = inv.val)
out = combine(groupby(out, [:category, :em, :year]), :value => sum => :value)
sort!(out, [:year, :category, :em])
f2 = joinpath(OUTDIR, "ghg_inventory_$(REG).csv")
CSV.write(f2, out)
println("wrote $f1 ($(nrow(emi)) rows) and $f2 ($(nrow(out)) rows)")
