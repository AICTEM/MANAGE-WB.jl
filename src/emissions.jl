# Emissions accounting and carbon taxes (paper eqs. 137, 230-236, 240-241; GAMS e_tEmi, e_emiComm,
# e_emiFact, e_emiProd, e_emiSecA, e_emiTot, e_emiGHG, e_ygEmi, e_ygEmiXP; inc/cal/iniEmis.inc).
#
# Emissions (Mt CO2e) are driven by commodity use (fuel combustion and input-linked non-CO2 gases),
# factor use (land and capital in agriculture: livestock, soils) and output (process emissions):
#   emiComm(em,i,aa) = emical · ρ(em,i,aa) · xa(i,aa)
#   emiFact(em,fp,a) = emical · ρ(em,fp,a) · xfac(fp,a)
#   emiXP(em,a)      = emical · ρ(em,a)    · xp(a)
# Coefficients ρ are calibrated as benchmark emissions per unit of the benchmark quantity (which
# is the SAM value at benchmark prices). The emission tax tEmi(em,aa) is a specific tax per tonne:
# it enters the end-user price paf, the factor user cost and the output price additively, and its
# revenue accrues to the government. The economy-wide additive shifter tEmiD0 is the carbon-tax
# instrument; with the `ghg_ceiling` closure it is endogenous against the emission cap `ghgtarget`:
# by default a ceiling, tEmiD0 ≥ 0 ⟂ ghgtarget − emiGHG ≥ 0 (zero while emissions are below the cap),
# or, with `ceiling_mode = :equality`, emissions held at the target with tEmiD0 free (GAMS emiGHG.fx).
# Land-use-change emissions, air pollutants, participation shares (p_phiEmi) and the multiplicative
# tax shifters are not implemented. Data: tools/gtap_emissions.jl.

"GTAP 9 sector codes → GTAP 11 codes, used when a bridge file built from GTAP 11 has no map entry."
const GTAP9_TO_GTAP11 = Dict{String, Vector{String}}(
    "omn" => ["oxt"], "crp" => ["chm", "bph", "rpp"], "isr" => ["ins"], "obs" => ["obs", "rsa"],
    "osg" => ["osg", "edu", "hht"], "trd" => ["trd", "afs"], "otp" => ["otp", "whs"], "ome" => ["ome", "eeq"],
    "ely" => ["ely", "tnd", "nuclearbl", "coalbl", "gasbl", "windbl", "hydrobl", "oilbl", "otherbl", "gasp", "hydrop", "oilp", "solarp"])

"Emission data (`em, src, usr, value`) written by tools/gtap_emissions.jl."
read_emissions(path::AbstractString) = CSV.read(path, DataFrame; types = Dict(:em => String, :src => String, :usr => String))

"CAIT inventory (`category, em, year, value`) written by tools/gtap_emissions.jl."
read_ghg_inventory(path::AbstractString) = CSV.read(path, DataFrame; types = Dict(:category => String, :em => String))

"True when the calibration carries emission coefficients."
hasemi(C::Calib) = !isempty(C.em)

"""
    calibrate_emissions!(C, b; data, inventory = nothing, alias = GTAP9_TO_GTAP11) -> C

Map GTAP-coded emissions (`read_emissions`) to the model accounts through the bridge maps
`mapcGTAP` / `mapaGTAP` (+ `mapis`), distributing every cell over the matching benchmark SAM flows
(commodity use, factor use or output), and derive the emission coefficients. With an `inventory`
(`read_ghg_inventory`) the emissions of each gas are scaled to the CAIT total of the year closest to
the base year, excluding land-use change and bunker fuels (the GAMS model reconciles GTAP with the
inventory by category; here only the totals by gas are matched).
"""
function calibrate_emissions!(C::Calib, b::Bridge; data, inventory = nothing, alias::AbstractDict = GTAP9_TO_GTAP11,
                              mincell::Real = 1e-9)
    S = C.S; sam = C.sam
    data isa AbstractString && (data = read_emissions(data))
    inventory isa AbstractString && (inventory = read_ghg_inventory(inventory))
    # GTAP code → model accounts
    map0 = Dict{String, String}(b.maps["mapis"])
    function gtapmap(name, valid)
        m = Dict{String, Vector{String}}()
        for (code, acc0) in get(b.maps, name, Tuple{String, String}[])
            acc = get(map0, acc0, nothing)
            (acc === nothing || !(acc in valid)) && continue
            acc in get!(m, code, String[]) || push!(m[code], acc)
        end
        return m
    end
    cmap = gtapmap("mapcgtap", Set(S.i)); amap = gtapmap("mapagtap", Set(S.a))
    (isempty(cmap) || isempty(amap)) && error("bridge file has no mapcGTAP / mapaGTAP maps")
    resolve(code, m) = haskey(m, code) ? m[code] : vcat((m[c] for c in get(alias, code, String[]) if haskey(m, c))...)
    users(u) = u == "h0" ? S.h : u == "gov0" ? [S.gov] : u == "inv0" ? [S.inv] : resolve(u, amap)
    comm = Dict{Tuple{String, String, String}, Float64}(); fact = Dict{Tuple{String, String, String}, Float64}()
    xp = Dict{Tuple{String, String}, Float64}()
    lost = Dict{String, Float64}(); total = Dict{String, Float64}()
    for r in eachrow(data)
        em = canon(r.em); src = canon(r.src); usr = canon(r.usr); v = Float64(r.value)
        v == 0 && continue
        total[em] = get(total, em, 0.0) + v
        us = users(usr)
        cells = Tuple{Any, Float64}[]
        if src == "emixp"
            for a in us; a in S.a && push!(cells, ((em, a), C.xp0[a])); end
            target = xp
        elseif src in ("lnd0", "cap0")
            for f in (src == "lnd0" ? S.lnd : S.cap), a in us
                w = get(C.xfac0, (f, a), 0.0); w > 0 && push!(cells, ((em, f, a), w))
            end
            target = fact
        else
            for i in resolve(src, cmap), ag in us
                w = sam[i, ag]; w > 0 && push!(cells, ((em, i, ag), w))
            end
            target = comm
        end
        wt = sum(w for (_, w) in cells; init = 0.0)
        if wt <= 0
            lost[em] = get(lost, em, 0.0) + v
            continue
        end
        for (k, w) in cells
            target[k] = get(target, k, 0.0) + v * w / wt
        end
    end
    for (em, v) in lost
        @info @sprintf("emissions %s: %.3f of %.3f Mt (%.1f%%) have no matching SAM flow and are dropped", em, v, total[em], 100v / total[em])
    end
    # scale to the inventory totals by gas
    alloc = Dict{String, Float64}()
    for (k, v) in comm; alloc[k[1]] = get(alloc, k[1], 0.0) + v; end
    for (k, v) in fact; alloc[k[1]] = get(alloc, k[1], 0.0) + v; end
    for (k, v) in xp; alloc[k[1]] = get(alloc, k[1], 0.0) + v; end
    scale = Dict(em => 1.0 for em in keys(alloc))
    if inventory !== nothing
        yrs = unique(inventory.year)
        yr = yrs[argmin(abs.(yrs .- C.year0))]
        inv = inventory[(inventory.year .== yr) .& .!(in.(canon.(inventory.category), Ref(("lulucf", "bunkerfuels")))), :]
        target = Dict{String, Float64}()
        for r in eachrow(inv); target[canon(r.em)] = get(target, canon(r.em), 0.0) + r.value; end
        for em in keys(alloc)
            t = get(target, em, 0.0)
            (t > 0 && alloc[em] > 0) && (scale[em] = t / alloc[em])
        end
        C.misc["emi_inventory"] = target; C.misc["emi_inventory_year"] = yr
    end
    C.misc["emi_scale"] = scale; C.misc["emi_unallocated"] = lost; C.misc["emi_raw_total"] = total
    for (d, d0) in ((comm, C.emicomm0), (fact, C.emifact0), (xp, C.emixp0))
        for (k, v) in d
            v *= scale[k[1]]
            v > mincell * alloc[k[1]] * scale[k[1]] && (d0[k] = v)
        end
    end
    # coefficients per unit of benchmark quantity, totals and flags
    empty!(C.rhoemi); empty!(C.rhoemifac); empty!(C.rhoemixp); empty!(C.emitot0); empty!(C.emiflag)
    for ((em, i, ag), v) in C.emicomm0
        C.rhoemi[(em, i, ag)] = v / C.xa0[(i, ag)]; push!(C.emiflag, (em, ag)); C.emitot0[em] = get(C.emitot0, em, 0.0) + v
    end
    for ((em, f, a), v) in C.emifact0
        C.rhoemifac[(em, f, a)] = v / C.xfac0[(f, a)]; push!(C.emiflag, (em, a)); C.emitot0[em] = get(C.emitot0, em, 0.0) + v
    end
    for ((em, a), v) in C.emixp0
        C.rhoemixp[(em, a)] = v / C.xp0[a]; push!(C.emiflag, (em, a)); C.emitot0[em] = get(C.emitot0, em, 0.0) + v
    end
    C.em = sort(collect(keys(C.emitot0)))
    C.ghg0 = sum(Base.values(C.emitot0); init = 0.0)
    return C
end

"""
    carbon_tax_rate(C, price) -> model units

Emission tax per Mt CO2e in model currency units for a `price` per tonne in the currency of the raw
SAM, assuming the raw SAM is in millions of that currency (then price/t × Mt = million currency,
times the SAM scale). For DZA and GHA the SAM is in million USD, so `price` is USD/tCO2e.
"""
carbon_tax_rate(C::Calib, price::Real) = price * C.sam.scale

# ---------------------------------------------------------------------------------------------
# model

"Armington-agent quantity of commodity `i` (activities use `xfac` leaves, final demanders `xa`)."
xa_of(M::MModel, i, ag) = ag in M.C.S.a ? V(M, :xfac, (i, ag)) : V(M, :xa, (i, ag))

"Emission tax per unit of commodity `i` used by agent `ag` (additive term of eq. 142)."
function emitax_comm(M::MModel, i, ag)
    C = M.C
    hasemi(C) || return 0.0
    return sum(V(M, :temi, (em, ag)) * V(M, :emical) * C.rhoemi[(em, i, ag)] for em in C.em if haskey(C.rhoemi, (em, i, ag)); init = 0.0)
end

"Emission tax per unit of factor `f` used by activity `a` (additive term of eq. 191)."
function emitax_fac(M::MModel, f, a)
    C = M.C
    hasemi(C) || return 0.0
    return sum(V(M, :temi, (em, a)) * V(M, :emical) * C.rhoemifac[(em, f, a)] for em in C.em if haskey(C.rhoemifac, (em, f, a)); init = 0.0)
end

"Emission tax per unit of output of activity `a` (additive term of eq. 12)."
function emitax_xp(M::MModel, a)
    C = M.C
    hasemi(C) || return 0.0
    return sum(V(M, :temi, (em, a)) * V(M, :emical) * C.rhoemixp[(em, a)] for em in C.em if haskey(C.rhoemixp, (em, a)); init = 0.0)
end

"Government revenue from emission taxes (eqs. 47-48: e_ygEmi + e_ygEmiXP)."
function emission_tax_revenue(M::MModel)
    C = M.C
    hasemi(C) || return 0.0
    return sum(V(M, :temi, (em, ag)) * V(M, :emicomm, (em, i, ag)) for (em, i, ag) in keys(C.emicomm0); init = 0.0) +
           sum(V(M, :temi, (em, a)) * V(M, :emifact, (em, f, a)) for (em, f, a) in keys(C.emifact0); init = 0.0) +
           sum(V(M, :temi, (em, a)) * V(M, :emixp, (em, a)) for (em, a) in keys(C.emixp0); init = 0.0)
end

function add_emission_variables!(M::MModel, closure::Closure)
    C = M.C
    hasemi(C) || return M
    var!(M, :emical, (); start = 1.0, fixed = true)
    _check_ceiling_mode(closure.ceiling_mode)
    closure.ghg_ceiling && closure.ceiling_mode === :cap && M.mode != :mcp &&
        error("the emission cap (ceiling_mode = :cap) is a complementarity condition; use mode = :mcp, or ceiling_mode = :equality in NLP mode")
    var!(M, :temid0, (); start = 0.0, fixed = !closure.ghg_ceiling,         # economy-wide carbon tax (GAMS tEmiD0)
         lb = closure.ghg_ceiling && closure.ceiling_mode === :cap ? 0.0 : -Inf)
    var!(M, :ghgtarget, (); start = C.ghg0, fixed = true)
    for (em, ag) in C.emiflag
        var!(M, :temi0, (em, ag); start = 0.0, fixed = true)
        var!(M, :temi, (em, ag); start = 0.0)
    end
    for (k, v) in C.emicomm0; var!(M, :emicomm, k; start = v); end
    for (k, v) in C.emifact0; var!(M, :emifact, k; start = v); end
    for (k, v) in C.emixp0; var!(M, :emixp, k; start = v); end
    for (em, ag) in C.emiflag
        var!(M, :emiseca, (em, ag); start = emiseca0(C, em, ag))
    end
    for em in C.em; var!(M, :emitot, em; start = C.emitot0[em]); end
    var!(M, :emighg, (); start = C.ghg0)
    return M
end

"Benchmark emissions of gas `em` by Armington agent `ag`."
function emiseca0(C::Calib, em, ag)
    v = sum(x for ((e, _, g), x) in C.emicomm0 if e == em && g == ag; init = 0.0)
    v += sum(x for ((e, _, a), x) in C.emifact0 if e == em && a == ag; init = 0.0)
    v += get(C.emixp0, (em, ag), 0.0)
    return v
end

function add_emissions!(M::MModel)
    C = M.C; S = C.S
    hasemi(C) || return M
    emical = V(M, :emical)
    for (em, ag) in C.emiflag
        t = V(M, :temi, (em, ag))
        eq!(M, "E_temi[$em,$ag]", t - (V(M, :temi0, (em, ag)) + V(M, :temid0)), t)              # eq. 137
    end
    for (em, i, ag) in keys(C.emicomm0)
        e = V(M, :emicomm, (em, i, ag))
        eq!(M, "E_emicomm[$em,$i,$ag]", e - emical * C.rhoemi[(em, i, ag)] * xa_of(M, i, ag), e)    # eq. 230
    end
    for (em, f, a) in keys(C.emifact0)
        e = V(M, :emifact, (em, f, a))
        eq!(M, "E_emifact[$em,$f,$a]", e - emical * C.rhoemifac[(em, f, a)] * V(M, :xfac, (f, a)), e)   # eq. 231
    end
    for (em, a) in keys(C.emixp0)
        e = V(M, :emixp, (em, a))
        eq!(M, "E_emixp[$em,$a]", e - emical * C.rhoemixp[(em, a)] * V(M, :xfac, (C.ptree[a].top, a)), e)   # eq. 232
    end
    for (em, ag) in C.emiflag
        s = V(M, :emiseca, (em, ag))
        terms = Any[V(M, :emicomm, k) for k in keys(C.emicomm0) if k[1] == em && k[3] == ag]
        append!(terms, [V(M, :emifact, k) for k in keys(C.emifact0) if k[1] == em && k[3] == ag])
        haskey(C.emixp0, (em, ag)) && push!(terms, V(M, :emixp, (em, ag)))
        eq!(M, "E_emiseca[$em,$ag]", s - sum(terms), s)                                            # eq. 234
    end
    for em in C.em
        t = V(M, :emitot, em)
        eq!(M, "E_emitot[$em]", t - sum(V(M, :emiseca, (e, ag)) for (e, ag) in C.emiflag if e == em), t)   # eq. 236
    end
    ghg = V(M, :emighg)
    eq!(M, "E_emighg", ghg - sum(V(M, :emitot, em) for em in C.em), ghg)                            # eq. 240 (all gases in CO2e)
    # emission ceiling closure, active while temid0 is free: cap − emissions ⟂ carbon tax. The cap is the
    # permit supply, so the pair is supply − demand ⟂ price: with temid0 ≥ 0 (`ceiling_mode = :cap`)
    # emissions stay at or below the cap and the tax is zero when the cap is slack; with temid0 free
    # (`:equality`, GAMS emiGHG.fx with tEmiD0 free) the equation holds emissions at the cap. The gap is
    # a share of benchmark emissions: written in Mt, PATH's first attempt failed more often (a DZA 10 %
    # cap over 2018-2020 took 27 s against 11 s scaled).
    eq!(M, "E_ghgceiling", (V(M, :ghgtarget) - ghg) / C.ghg0, V(M, :temid0))
    return M
end

_check_ceiling_mode(mode::Symbol) =
    mode in (:cap, :equality) || error("ceiling_mode must be :cap or :equality, got :$mode")

"""
    set_ghg_ceiling!(M, on::Bool; mode = :cap, floor = 0.0) -> M

Switch the emission ceiling closure in place (MCP mode). `on = true` frees the carbon tax `temid0`
against `E_ghgceiling`, with the cap in the fixed variable `ghgtarget` (Mt CO2e):

* `mode = :cap` — a ceiling, `temid0 ≥ floor ⟂ ghgtarget − emighg ≥ 0`: while emissions are below
  the cap the tax stays at `floor`, and when the cap binds the tax rises to the level that holds
  emissions at it. `floor` (model currency per Mt, `carbon_tax_rate`) is 0 by default — a pure
  cap — or a carbon-price floor under the cap.
* `mode = :equality` — emissions are held at `ghgtarget` and the tax is free: it turns negative (a
  subsidy to emit) when other shocks cut emissions below the target. `floor` is ignored.

`on = false` fixes `temid0` at its current level (it is the carbon-tax instrument again; set it with
`setfix!`). `apply_closure!` calls this with `Closure(ghg_ceiling, ceiling_mode)`.
"""
function set_ghg_ceiling!(M::MModel, on::Bool; mode::Symbol = :cap, floor::Real = 0.0)
    hasemi(M.C) || (on ? error("ghg_ceiling closure requires emission data (calibrate_emissions!)") : return M)
    _check_ceiling_mode(mode)
    t = V(M, :temid0)
    if !on
        is_fixed(t) || fix(t, start_value(t); force = true)
        return M
    end
    if M.mode != :mcp           # NLP: the equations were chosen at build time; only an equality built in is accepted
        (is_fixed(t) || mode === :cap) &&
            error("in NLP mode the emission ceiling is set at build time: build_model(C; mode = :nlp, " *
                  "closure = Closure(ghg_ceiling = true, ceiling_mode = :equality))")
        return M
    end
    is_fixed(t) && unfix(t)
    if mode === :cap
        set_lower_bound(t, floor)
        start_value(t) < floor && set_start_value(t, floor)
    else
        has_lower_bound(t) && delete_lower_bound(t)
    end
    return M
end

# ---------------------------------------------------------------------------------------------
# reporting

"""
    emissions_table(M) -> DataFrame

Emissions (Mt CO2e) by Armington agent and gas, with the total and the agent's emission tax.
"""
function emissions_table(M::MModel)
    C = M.C
    hasemi(C) || return DataFrame()
    agents = sort(unique(ag for (_, ag) in C.emiflag))
    df = DataFrame(agent = agents)
    for em in C.em
        df[!, em] = [hasv(M, :emiseca, (em, ag)) ? level(M, :emiseca, (em, ag)) : 0.0 for ag in agents]
    end
    df[!, :ghg] = sum(df[!, em] for em in C.em)
    df[!, :temi] = [level(M, :temi, (first(em for em in C.em if (em, ag) in C.emiflag), ag)) for ag in agents]
    return df
end
