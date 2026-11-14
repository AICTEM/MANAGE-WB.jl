# Country databases exported by the CGE-SAMs pipeline (~/Documents/Data/CGE, R/11_export_manage.R).
#
# A database is a folder `data/<iso3>_<year>_<family>/` with
#   sam.csv            proto SAM (row, col, value; rows receive, columns pay; million USD) in the account
#                      labels of a bridge template in data/templates/
#   params.csv         name,value: `template`, `baseyear`, `gtapversion`, defPar overrides and
#                      `like:<account>` = <template account> (rows an extra account copies)
#   elasticities.csv   gtap,incp,subp,esbd: GTAP CDE parameters (→ household income and price
#                      elasticities) and Armington elasticities (→ comPar sigmam0 = omegax0)
#   emissions.csv, ghg_inventory.csv   as written by tools/gtap_emissions.jl (optional)
#   gdp_growth.csv     year,gdp_growth_pct (World Bank MFMod; optional)
#   population.csv     cohort,year,pop_thousands (UN; optional)
#   summary.json       provenance and caveats (not read here)
# `data/registry.csv` lists the databases.

const TEMPLATE_DIR = normpath(joinpath(@__DIR__, "..", "data", "templates"))

"Append to table `name` a copy of row `from` under the key `to` (no-op when `from` is absent)."
function _copyrow!(b::Bridge, name::AbstractString, from::AbstractString, to::AbstractString)
    t = get(b.pars, name, nothing); t === nothing && return b
    k = findfirst(==(from), t.rowkeys); (k === nothing || to in t.rowkeys) && return b
    b.pars[name] = BridgeTable(vcat(t.rowkeys, to), t.colkeys, vcat(t.vals, t.vals[k:k, :]))
    return b
end

"Set column `col` of row `row` in table `name`, appending the row when missing."
function _settable!(b::Bridge, name::AbstractString, row::AbstractString, col, v)
    t = b.pars[name]; j = findfirst(==(col), t.colkeys); j === nothing && return b
    k = findfirst(==(row), t.rowkeys)
    if k === nothing
        b.pars[name] = t = BridgeTable(vcat(t.rowkeys, row), t.colkeys, vcat(t.vals, fill!(Matrix{Any}(undef, 1, length(t.colkeys)), missing)))
        k = length(t.rowkeys)
    end
    t.vals[k, j] = v
    return b
end

function _setdefpar!(b::Bridge, name::AbstractString, v::Real)
    t = b.pars["defpar"]
    k = findfirst(==(name), t.rowkeys)
    if k === nothing
        b.pars["defpar"] = BridgeTable(vcat(t.rowkeys, name), t.colkeys, vcat(t.vals, permutedims(Any[Float64(v)])))
    else
        t.vals[k, 1] = Float64(v)
    end
    return b
end

"""
    cde_targets(b::Bridge, purchases, incp, subp; h = "h-hhold") -> Dict

Income and own-price elasticities of the top household demand bundles implied by GTAP CDE
parameters, as gtapSamV6.gms computes them for the bridge file (`hohPar` `incElas0` / `prcElas0`):
`incp` / `subp` by model commodity are averaged up the `mapKNestShr` tree with the household's
benchmark purchases as weights. Returns `(incelas = Dict(k => η), prcelas = Dict(k => ε), shares = Dict(k => s))`.
"""
function cde_targets(b::Bridge, purchases::AbstractDict, incp::AbstractDict, subp::AbstractDict)
    m = b.pars["mapknestshr"]
    w(r, k) = getnum(m, r, k, 0.0)
    bundles = [String(k) for k in m.colkeys]
    shr = Dict{String, Float64}(); sp = Dict{String, Float64}(); ip = Dict{String, Float64}()
    function agg!(k)
        haskey(shr, k) && return
        s = 0.0; ss = 0.0; si = 0.0
        for r in m.rowkeys
            x = w(r, k); x == 0 && continue
            if r in bundles
                agg!(r); v = x * shr[r]
                s += v; ss += v * sp[r]; si += v * ip[r]
            else
                v = x * get(purchases, r, 0.0)
                s += v; ss += v * get(subp, r, 0.0); si += v * get(incp, r, 0.0)
            end
        end
        shr[k] = s; sp[k] = s > 0 ? ss / s : 0.0; ip[k] = s > 0 ? si / s : 0.0
    end
    foreach(agg!, bundles)
    tops = [k for k in bundles if all(kk -> w(k, kk) == 0, bundles) && shr[k] > 0]
    tot = sum(shr[k] for k in tops)
    s = Dict(k => shr[k] / tot for k in tops)
    Σsip = sum(s[k] * ip[k] * sp[k] for k in tops); Σsi = sum(s[k] * ip[k] for k in tops); Σss = sum(s[k] * sp[k] for k in tops)
    inc = Dict(k => (ip[k] * sp[k] - Σsip) / Σsi - (sp[k] - 1) + Σss for k in tops)
    prc = Dict(k => (1 - sp[k]) * (s[k] - 1) - s[k] * (sp[k] + inc[k] - Σss) for k in tops)
    return (incelas = inc, prcelas = prc, shares = s)
end

"""
    read_database(dir; templates = data/templates) -> Bridge

Read a country database exported by the CGE-SAMs pipeline: the bridge template named in
`params.csv` provides sets, maps, nests and default parameters; `sam.csv` replaces its SAM.
Accounts the template does not know (GTAP's single electricity sector `a-ely_0` / `c-ely_0`, the
template splitting power into GTAP-Power technologies) map to their own name and GTAP code and copy
the activity-specific rows (`fmNest`, `actPar`) of the template account named by `like:<account>`.
The base year, the GTAP release and the defPar entries in `params.csv` override the template's (which
are Algeria's); with `depr0` given, the template's activity depreciation rates (`actPar` depr) are
cleared so that the country rate applies; the template's GDP projection (`GDPComposition`) is
dropped. `elasticities.csv` sets the household income and price elasticities from the country's GTAP
CDE parameters and the Armington and CET elasticities from its ESBD.
"""
function read_database(dir::AbstractString; templates::AbstractString = TEMPLATE_DIR)
    par = CSV.read(joinpath(dir, "params.csv"), DataFrame; types = String)
    p = Dict(canon(r.name) => String(strip(r.value)) for r in eachrow(par))
    b = read_bridge(joinpath(templates, p["template"]))
    # SAM
    sam = CSV.read(joinpath(dir, "sam.csv"), DataFrame; types = Dict(:row => String, :col => String, :value => Float64))
    labs = unique(vcat(canon.(sam.row), canon.(sam.col)))
    idx = Dict(l => k for (k, l) in enumerate(labs))
    vals = Matrix{Any}(missing, length(labs), length(labs))
    for r in eachrow(sam)
        i = idx[canon(r.row)]; j = idx[canon(r.col)]
        vals[i, j] = coalesce(vals[i, j], 0.0) + r.value
    end
    b.pars["sam0"] = BridgeTable(labs, labs, vals)
    # accounts missing from the template map to themselves (and to their GTAP code)
    known = Set(first.(b.maps["mapis"]))
    for l in labs
        l in known && continue
        stem = replace(l, r"_0$" => "")
        push!(b.maps["mapis"], (l, stem))
        startswith(l, "a-") && push!(b.maps["mapagtap"], (stem[3:end], l))
        startswith(l, "c-") && push!(b.maps["mapcgtap"], (stem[3:end], l))
    end
    # base year, release and parameter overrides; the template's GDP path is Algeria's
    haskey(p, "baseyear") && (b.sets["baseyear"] = [p["baseyear"]])
    haskey(p, "gtapversion") && (b.sets["gtapversion"] = [canon(p["gtapversion"])])
    for (k, v) in p
        k in ("template", "baseyear", "gtapversion") && continue
        if startswith(k, "like:")
            to = map0x(b, k[6:end]); from = map0x(b, canon(v))
            _copyrow!(b, "fmnest", from, to); _copyrow!(b, "actpar", from, to)
            continue
        end
        x = tryparse(Float64, v); x === nothing || _setdefpar!(b, k, x)
    end
    if haskey(p, "depr0") && haskey(b.pars, "actpar")
        t = b.pars["actpar"]
        for (j, ck) in enumerate(t.colkeys)
            (ck == "depr" || ck == ("depr", "")) && (t.vals[:, j] .= missing)
        end
    end
    delete!(b.pars, "gdpcomp")
    # household demand (CDE) and Armington elasticities from GTAP
    cdefile = joinpath(dir, "elasticities.csv")
    if isfile(cdefile) && haskey(b.pars, "hohpar")
        cde = CSV.read(cdefile, DataFrame; types = Dict(:gtap => String))
        if hasproperty(cde, :esbd) && haskey(b.pars, "compar")
            for r in eachrow(cde)
                ismissing(r.esbd) && continue
                c = map0x(b, "c-" * canon(r.gtap) * "_0")
                _settable!(b, "compar", c, "sigmam0", Float64(r.esbd)); _settable!(b, "compar", c, "omegax0", Float64(r.esbd))
            end
        end
        map0 = Dict(b.maps["mapis"])
        hh = first(r for r in sam.row if startswith(canon(r), "h-")) |> canon
        purchases = Dict{String, Float64}(); incp = Dict{String, Float64}(); subp = Dict{String, Float64}()
        for r in eachrow(sam)
            canon(r.col) == hh && startswith(canon(r.row), "c-") || continue
            c = map0[canon(r.row)]; purchases[c] = get(purchases, c, 0.0) + r.value
        end
        for r in eachrow(cde)
            c = "c-" * canon(r.gtap); incp[c] = r.incp; subp[c] = r.subp
        end
        el = cde_targets(b, purchases, incp, subp)
        hp = b.pars["hohpar"]
        for (j, ck) in enumerate(hp.colkeys)
            ck isa Tuple || continue
            d = ck[1] == "incelas0" ? el.incelas : ck[1] == "prcelas0" ? el.prcelas : nothing
            (d === nothing || !haskey(d, ck[2])) && continue
            hp.vals[:, j] .= d[ck[2]]
        end
    end
    return b
end

"Model account of a proto account (via `mapis`), or the label itself."
map0x(b::Bridge, l::AbstractString) = get(Dict(b.maps["mapis"]), canon(l), replace(canon(l), r"_0$" => ""))

"Base-year population (persons) from a database's `population.csv`, or `nothing`."
function database_population(dir::AbstractString, year::Integer)
    f = joinpath(dir, "population.csv"); isfile(f) || return nothing
    up = CSV.read(f, DataFrame; types = Dict(:cohort => String))
    rows = up[(up.year .== year) .& (up.cohort .!= "PTOTL"), :]
    return isempty(rows) ? nothing : 1000 * sum(rows.pop_thousands)
end

"""
    load_database(dir; emissions = true, power_split = nothing) -> (b, C, dir)

Read (`read_database`) and calibrate a country database, with the base-year population from
`population.csv` and, when `emissions` is true and the files exist, the emission coefficients from
`emissions.csv` scaled to `ghg_inventory.csv` (`calibrate_emissions!`, GTAP codes resolved without
the GTAP 9 alias table). `power_split` (a technology table, DataFrame or CSV path, DATA.md §11)
splits the electricity activity `a-ely` into technologies before calibration (`split_activity`).
"""
function load_database(dir::AbstractString; emissions::Bool = true, power_split = nothing)
    b = read_database(dir)
    y0 = parse(Int, b.sets["baseyear"][1])
    sam = aggregate_sam(b)
    power_split === nothing ||
        (sam = split_activity(b, sam, power_split isa AbstractString ? read_power_split(power_split) : power_split))
    C = calibrate(b; sam = sam, pop = database_population(dir, y0))
    ef = joinpath(dir, "emissions.csv"); inv = joinpath(dir, "ghg_inventory.csv")
    if emissions && isfile(ef)
        calibrate_emissions!(C, b; data = ef, inventory = isfile(inv) ? inv : nothing, alias = Dict{String, Vector{String}}())
    end
    return (b = b, C = C, dir = String(dir))
end

"""
    database_drivers(dir, C; lastyear, default_growth = 2.0) -> Drivers

Baseline drivers of a country database: real GDP growth targets from `gdp_growth.csv` (World Bank
MFMod; `default_growth` per cent where missing) and working-age and total population from
`population.csv` (constant when the file is missing).
"""
function database_drivers(dir::AbstractString, C::Calib; lastyear::Int, default_growth::Real = 2.0)
    y0 = C.year0; years = collect(y0+1:lastyear)
    g = Dict(y => Float64(default_growth) for y in years)
    gf = joinpath(dir, "gdp_growth.csv")
    if isfile(gf)
        for r in eachrow(CSV.read(gf, DataFrame))
            (haskey(g, r.year) && !ismissing(r.gdp_growth_pct)) && (g[r.year] = r.gdp_growth_pct)
        end
    end
    wa = Dict{Int, Float64}(); tot = Dict{Int, Float64}()
    pf = joinpath(dir, "population.csv")
    up = isfile(pf) ? CSV.read(pf, DataFrame; types = Dict(:cohort => String)) : nothing
    for y in y0:lastyear
        if up === nothing || !any(up.year .== y)
            wa[y] = 1.0; tot[y] = 1.0
        else
            rows = up[up.year .== y, :]
            wa[y] = sum(rows.pop_thousands[rows.cohort .== "P1564"]); tot[y] = sum(rows.pop_thousands[rows.cohort .!= "PTOTL"])
        end
    end
    return Drivers(years = years, gdp_growth = g, pop_wa = wa, pop_tot = tot)
end
