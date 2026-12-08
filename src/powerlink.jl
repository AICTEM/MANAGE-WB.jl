# Options that link the model to a power-system model (docs/power-link.md). They exist only in a
# model built with a `PowerLink` that asks for them; with the default `PowerLink()` the model is the
# one without them, variable for variable and equation for equation.
#
# 1. trade       export and import volumes of a commodity are fixed (contracted trade over lines):
#                `xe − xetrade ⟂ pwerow`, `xm − xmtrade ⟂ pwmrow`, the export demand and import
#                supply of eqs. 150-151 at zero elasticity. The commodity is homogeneous: the trade
#                block's infinite-elasticity branches (law of one price between domestic sales and
#                exports, volumes adding up with imports, eq_trade.jl), so the world prices,
#                fixed drivers otherwise, become endogenous and equal the domestic price before
#                trade taxes.
# 2. investment  an exogenous investment demand by commodity `xapow` (volumes at base-year purchaser
#                prices) in the Armington demand, GDP, the savings-investment balance and the capital
#                stock, financed from domestic private saving, foreign saving or the government
#                budget (`phipowf`, `phipowg`). With `capital = false` it stays out of the capital stock:
#                spending only, its returns modelled elsewhere.
# 3. coef        input requirement indices `coefa[n,a]` on every input of an activity: the activity
#                needs `coefa` times as much of input n for the same service, whose price is
#                `P_n·coefa` (`add_ces_tree!`'s REQ). In Leontief and CES nests that is GAMS
#                chixFacFA(n,a) = 1/coefa; in additive nests, where GAMS's productivity only moves
#                shares, it is not.
# 4. mix         shares of the producers of a commodity in its supply volume (`elecmix`, GAMS
#                e_elecMix) targeted through the producers' productivity shifters `lama`, all but the
#                largest; the supply price targeted through the largest producer's `lama` (GAMS
#                inc/shockFiles/fixPowerMix.inc). `split_activity` makes the producers at load time
#                from one electricity activity; `power_mix` reads a bridge file's PowerMix sheet.

"Shares of power investment financed by the government and from foreign saving under each closure."
function _power_finance(fin::Symbol)
    fin === :savings && return (0.0, 0.0)
    fin === :foreign && return (0.0, 1.0)
    fin === :government && return (1.0, 0.0)
    error("power investment closure must be :savings, :foreign or :government, got :$fin")
end

"Producers of commodity `i` and the largest of them (benchmark output)."
function _producers(C::Calib, i)
    prods = [a for a in C.S.a if haskey(C.x0, (a, i))]
    isempty(prods) && error("commodity $i has no producer")
    return prods, prods[argmax([C.x0[(a, i)] for a in prods])]
end

function add_power_variables!(M::MModel)
    C = M.C; S = C.S; P = M.power
    for i in P.trade
        (i in C.iexp || i in C.iimp) || error("PowerLink trade: $i is neither exported nor imported in the benchmark")
        i in C.idom || error("PowerLink trade: $i has no domestic sales in the benchmark")
        if i in C.iexp
            var!(M, :xetrade, i; start = C.xe0[i], fixed = true)
            unfix(V(M, :pwerow, i))
        end
        if i in C.iimp
            var!(M, :xmtrade, i; start = C.xm0[i], fixed = true)
            unfix(V(M, :pwmrow, i))
        end
    end
    if P.investment !== :none
        φg, φf = _power_finance(P.investment)
        for i in P.invcomm
            i in C.iarm || error("PowerLink investment: commodity $i has no Armington demand")
            var!(M, :xapow, i; start = 0.0, fixed = true)
        end
        var!(M, :phipowg, (); start = φg, fixed = true)
        var!(M, :phipowf, (); start = φf, fixed = true)
    end
    for a in P.coef
        a in S.a || error("PowerLink coef: $a is not an activity")
        for n in C.ptree[a].leaves
            var!(M, :coefa, (n, a); start = 1.0, fixed = true)
        end
    end
    if !isempty(P.mix)
        i = P.mix
        i in C.iact || error("PowerLink mix: commodity $i is not produced")
        prods, big = _producers(C, i)
        var!(M, :pstarget, i; start = 1.0, fixed = true)
        if length(prods) >= 2
            for a in prods
                var!(M, :elecmix, a; start = C.x0[(a, i)] / C.xs0[i])
                a == big || var!(M, :mixtarget, a; start = C.x0[(a, i)] / C.xs0[i], fixed = true)
            end
        end
    end
    return M
end

"Value of the power investment demand at current purchaser prices (option `investment`)."
power_investment_value(M::MModel) =
    sum((1 + V(M, :tpaf, i)) * V(M, :pa, i) * V(M, :xapow, i) for i in M.power.invcomm)

"Volume of the power investment demand at base-year purchaser prices."
power_investment_real(M::MModel) =
    sum((1 + M.C.tpaf[i]) * M.C.pa0[i] * V(M, :xapow, i) for i in M.power.invcomm)

haspowerinv(M::MModel) = M.power.investment !== :none

function add_power!(M::MModel)
    C = M.C; P = M.power
    for i in P.trade        # contracted volumes ⟂ world prices (eqs. 150-151 at zero elasticity)
        hasv(M, :xetrade, i) && eq!(M, "L_xe[$i]", V(M, :xe, i) - V(M, :xetrade, i), V(M, :pwerow, i))
        hasv(M, :xmtrade, i) && eq!(M, "L_xm[$i]", V(M, :xm, i) - V(M, :xmtrade, i), V(M, :pwmrow, i))
    end
    if !isempty(P.mix)
        i = P.mix
        prods, big = _producers(C, i)
        if length(prods) >= 2
            tot = sum(V(M, :x, (a, i)) for a in prods)
            for a in prods                                  # GAMS e_elecMix: share in supply volume
                eq!(M, "L_mix[$a]", V(M, :elecmix, a) * tot - V(M, :x, (a, i)), V(M, :elecmix, a))
            end
            for a in prods                                  # active while lama[a] is free (set_power_mix!)
                a == big && continue
                eq!(M, "L_mixtarget[$a]", V(M, :elecmix, a) - V(M, :mixtarget, a), V(M, :lama, a))
            end
        end
        # active while lama of the largest producer is free (set_power_price!; GAMS fixElecPrice)
        eq!(M, "L_pstarget[$i]", V(M, :ps, i) - V(M, :pstarget, i), V(M, :lama, big))
    end
    return M
end

# ---------------------------------------------------------------------------------------------
# setting the options

"""
    set_trade!(M, i; xe = nothing, xm = nothing) -> M

Contracted export and import volumes of commodity `i` (option `trade`), in model volume units:
base-year value at base-year prices × `inscale` (`ely_volume`).
"""
function set_trade!(M::MModel, i; xe = nothing, xm = nothing)
    i in M.power.trade || error("commodity $i is not in PowerLink(trade = ...)")
    xe === nothing || setfix!(M, :xetrade, i, xe)
    xm === nothing || setfix!(M, :xmtrade, i, xm)
    return M
end

"""
    ely_volume(C, twh, usd_per_mwh) -> model volume units

Volume of `twh` terawatt-hours of electricity valued at `usd_per_mwh` (the SAM's unit value of
electricity, USD per MWh): TWh × USD/MWh is million USD, times the SAM scale `inscale`.
"""
ely_volume(C::Calib, twh::Real, usd_per_mwh::Real) = twh * usd_per_mwh * C.sam.scale

"""
    trade_volumes(xe, xm, dnet) -> (xe, xm)

Gross export and import volumes after a change `dnet` in net exports from the gross volumes
`xe`, `xm`: a rise is added to exports, a fall to imports, so neither falls below its reference.
"""
trade_volumes(xe::Real, xm::Real, dnet::Real) = dnet >= 0 ? (xe + dnet, xm) : (xe, xm - dnet)

"""
    set_power_investment!(M, vol::AbstractDict) -> M

Power investment demand by commodity (option `investment`): volumes at base-year purchaser
prices, in model units (`power_investment`). Commodities missing from `vol` are set to zero.
"""
function set_power_investment!(M::MModel, vol::AbstractDict)
    haspowerinv(M) || error("the model was built without PowerLink(investment = ...)")
    for i in keys(vol); i in M.power.invcomm || error("commodity $i is not in PowerLink(invcomm = ...)"); end
    for i in M.power.invcomm; setfix!(M, :xapow, i, get(vol, i, 0.0)); end
    return M
end

"""
    set_power_finance!(M, fin::Symbol) -> M

How the power investment is financed: `:savings` (domestic private saving: it crowds out private
investment one for one in value), `:foreign` (foreign saving rises by its value) or `:government`
(the government pays for it: the balance falls by its value, or under `govbal_target` the direct
tax rises).
"""
function set_power_finance!(M::MModel, fin::Symbol)
    haspowerinv(M) || error("the model was built without PowerLink(investment = ...)")
    φg, φf = _power_finance(fin)
    setfix!(M, :phipowg, φg); setfix!(M, :phipowf, φf)
    return M
end

"""
    power_investment(C, usd, traded; equipment = ["c-eeq", "c-ome"], works = ["c-cns"]) -> Dict

Investment demand by commodity (model volumes for `set_power_investment!`) for power investment
`usd` by technology (USD at base-year prices) with traded shares `traded` by technology: the
traded part buys the `equipment` commodities, the rest the `works` commodities, each split in
proportion to the benchmark investment purchases of the commodities in its group. The import
content of each commodity then follows its Armington demand.
"""
function power_investment(C::Calib, usd::AbstractDict, traded::AbstractDict;
                          equipment = ["c-eeq", "c-ome"], works = ["c-cns"])
    tr = sum(v * get(traded, t, 0.0) for (t, v) in usd; init = 0.0)
    nt = sum(v for (_, v) in usd; init = 0.0) - tr
    out = Dict{String, Float64}()
    for (amount, group) in ((tr, equipment), (nt, works))
        w = Dict(i => C.sam[i, C.S.inv] for i in group if i in C.iarm)
        tot = sum(Base.values(w); init = 0.0)
        tot > 0 || (amount == 0 ? continue : error("no benchmark investment purchases of $group"))
        for (i, wi) in w
            out[i] = get(out, i, 0.0) + amount * 1e-6 * C.sam.scale * (wi / tot) / ((1 + C.tpaf[i]) * C.pa0[i])
        end
    end
    return out
end

"Input groups of an electricity activity's SAM column (option `coef`, `split_activity`); `other` is the rest."
const POWER_INPUT_GROUPS = Dict("coal" => ["c-coa"], "gas" => ["c-gas", "c-gdt"], "oil" => ["c-oil", "c-p_c"],
                                "capital" => ["f-capital"])

_group(n, groups) = something(findfirst(g -> n in g, groups), "other")

"""
    set_input_coefs!(M, a, coefs::AbstractDict) -> M

Input requirement indices of activity `a` (option `coef`): `coefs[n] = κ` makes the activity need
κ times as much of input `n` (a leaf of its production tree, commodity or factor) for the same
service. At given prices the unit cost moves by Σ_n s_n (κ_n − 1) to first order, `s_n` the
input's share in the activity's cost. Inputs missing from `coefs` keep their index.
"""
function set_input_coefs!(M::MModel, a, coefs::AbstractDict)
    a in M.power.coef || error("activity $a is not in PowerLink(coef = ...)")
    for (n, κ) in coefs
        hasv(M, :coefa, (n, a)) || error("$n is not an input of $a")
        κ > 0 || error("input requirement index of $n in $a must be positive, got $κ")
        setfix!(M, :coefa, (n, a), κ)
    end
    return M
end

"""
    input_coefs(C, a, dcost; groups = POWER_INPUT_GROUPS, fallback = "other", kmin = 0.05, kmax = 2.0) -> Dict

Input requirement indices of activity `a` (for `set_input_coefs!`) from changes in its unit cost
by input group: `dcost[g]` is the change in the cost of group `g` per unit of output as a share of
the activity's unit cost (for electricity: ΔUSD/MWh of the group over the cost per MWh the bridge
divides the cost index by). Every input of group `g` gets `κ = 1 + dcost[g] · cost / V_g`, `cost`
and `V_g` the benchmark cost of the activity and of the group, so the first-order unit-cost change
is Σ_g dcost[g]. An index is kept within [`kmin`, `kmax`]: what the bounded index does not carry,
and the whole change of a group with no inputs in the activity, goes to `fallback` (with a
warning), so the sum still holds unless the fallback group itself hits a bound. Groups are
`groups`' keys and `"other"` (every input not in a group).
"""
function input_coefs(C::Calib, a, dcost::AbstractDict; groups::AbstractDict = POWER_INPUT_GROUPS,
                     fallback::AbstractString = "other", kmin::Real = 0.05, kmax::Real = 2.0)
    t = C.ptree[a]
    cost = t.q[t.top] * t.p[t.top]
    val = Dict{String, Float64}()
    for n in t.leaves
        g = _group(n, groups); val[g] = get(val, g, 0.0) + t.q[n] * t.p[n]
    end
    get(val, fallback, 0.0) > 0 || error("activity $a has no inputs in the fallback group $fallback")
    d = Dict{String, Float64}()
    for (g, x) in dcost
        (g == "other" || haskey(groups, g)) || error("unknown input group $g")
        if get(val, g, 0.0) <= 0
            x == 0 && continue
            @warn "activity $a has no $g inputs; its cost change $x goes to $fallback"
            g = fallback
        end
        d[g] = get(d, g, 0.0) + x
    end
    κ = Dict{String, Float64}()
    for g in vcat([g for g in keys(d) if g != fallback], [fallback])     # the fallback group last
        haskey(d, g) || continue
        k = 1 + d[g] * cost / val[g]
        kb = clamp(k, kmin, kmax)
        if kb != k
            rest = (k - kb) * val[g] / cost
            if g == fallback
                @warn "activity $a: requirement index of $g is $(round(k, digits = 3)); held at $kb, $(round(rest, sigdigits = 3)) of unit cost not passed"
            else
                @warn "activity $a: requirement index of $g is $(round(k, digits = 3)); held at $kb, the rest ($(round(rest, sigdigits = 3)) of unit cost) goes to $fallback"
                d[fallback] = get(d, fallback, 0.0) + rest
            end
        end
        κ[g] = kb
    end
    return Dict(n => κ[_group(n, groups)] for n in t.leaves if haskey(κ, _group(n, groups)))
end

"""
    set_power_mix!(M, shares::AbstractDict) -> M

Target the shares of the producers named in `shares` in the supply volume of the `mix`
commodity: their `lama` become free, each paired with its share (GAMS fixPowerMix.inc fixes the
shares of all producers but the largest). The largest producer cannot be targeted; its share is
what the others leave. Producers not named keep their `lama` and their share is endogenous.
"""
function set_power_mix!(M::MModel, shares::AbstractDict)
    i = M.power.mix; isempty(i) && error("the model was built without PowerLink(mix = ...)")
    M.mode == :mcp || error("the mix targets switch by fixing and freeing lama, which needs mode = :mcp")
    prods, big = _producers(M.C, i)
    for (a, s) in shares
        a in prods || error("$a does not produce $i")
        a == big && error("$a is the largest producer of $i: its share is the residual (target the price with set_power_price!)")
        setfix!(M, :mixtarget, a, s)
        l = V(M, :lama, a); is_fixed(l) && unfix(l)
    end
    return M
end

"Stop targeting the producer shares: the `lama` of all producers but the largest are fixed at their current levels."
function free_power_mix!(M::MModel)
    prods, big = _producers(M.C, M.power.mix)
    for a in prods
        a == big && continue
        l = V(M, :lama, a); is_fixed(l) || fix(l, start_value(l); force = true)
    end
    return M
end

"""
    set_power_price!(M, index) -> M

Target the supply price `ps` of the `mix` commodity at `index` times its benchmark level (GAMS
fixElecPrice): the `lama` of its largest producer becomes free. `index = nothing` stops targeting
and fixes that `lama` at its current level.
"""
function set_power_price!(M::MModel, index)
    i = M.power.mix; isempty(i) && error("the model was built without PowerLink(mix = ...)")
    M.mode == :mcp || error("the price target switches by fixing and freeing lama, which needs mode = :mcp")
    _, big = _producers(M.C, i)
    l = V(M, :lama, big)
    if index === nothing
        is_fixed(l) || fix(l, start_value(l); force = true)
    else
        setfix!(M, :pstarget, i, index)
        is_fixed(l) && unfix(l)
    end
    return M
end

"""
    power_mix_shares(C, i, gen0, gen) -> Dict

Producer shares of the supply volume of commodity `i` (for `set_power_mix!`) from generation by
technology: `gen0` in the base year, `gen` in the target year (any unit, keyed by activity). Each
technology keeps its base-year output value per unit of generation, `x0[a,i] / gen0[a]`.
"""
function power_mix_shares(C::Calib, i, gen0::AbstractDict, gen::AbstractDict)
    prods, _ = _producers(C, i)
    vol = Dict{String, Float64}()
    for a in prods
        g0 = get(gen0, a, 0.0)
        g0 > 0 || error("producer $a of $i has no base-year generation")
        vol[a] = C.x0[(a, i)] / g0 * get(gen, a, 0.0)
    end
    for a in keys(gen); a in prods || error("$a does not produce $i"); end
    tot = sum(Base.values(vol))
    return Dict(a => v / tot for (a, v) in vol)
end

# ---------------------------------------------------------------------------------------------
# the PowerMix sheet of a bridge file

"""
    power_mix(b::Bridge; scen = "bas") -> (shares = Dict(year => Dict(a => share)), price = Dict(year => index))

The bridge file's `PowerMix` sheet (GAMS `powerMix(scen, aElec|"elecPrice", t)`): output shares
of the electricity activities and the supply price index by year for scenario `scen`.
"""
function power_mix(b::Bridge; scen::AbstractString = "bas")
    t = get(b.pars, "powermix", nothing)
    t === nothing && error("bridge file has no PowerMix sheet")
    shares = Dict{Int, Dict{String, Float64}}(); price = Dict{Int, Float64}()
    for (ri, key) in enumerate(t.rowkeys)
        key isa Tuple && key[1] == canon(scen) || continue
        lab = key[2]
        for (ci, y) in enumerate(t.colkeys)
            v = t.vals[ri, ci]
            v isa Number || continue
            yr = parse(Int, string(y))
            lab == "elecprice" ? (price[yr] = v) : (get!(shares, yr, Dict{String, Float64}())[lab] = v)
        end
    end
    isempty(shares) && isempty(price) && error("PowerMix has no rows for scenario $scen")
    return (shares = shares, price = price)
end

# ---------------------------------------------------------------------------------------------
# technology split of an electricity activity at load time

"""
    read_power_split(path) -> DataFrame

Technology table for `split_activity` (DATA.md §11): one row per technology with columns `tech`,
`output_share` and one column per input group (`coal`, `gas`, `oil`, `capital`, `other`) holding
the shares of the technology's cost.
"""
read_power_split(path::AbstractString) = CSV.read(path, DataFrame; types = Dict(:tech => String))

"""
    split_activity(b, sam, tab; activity = "a-ely", groups = POWER_INPUT_GROUPS, tol = 1e-12) -> SAM

Split activity `activity` of the (aggregated) SAM into technologies `a-<tech>` from the table
`tab` (`read_power_split`). The make row is split by `output_share`. The input rows of the column
(commodities and factors, each factor with its factor-use tax) are split by a biproportional (RAS)
fit to the column's inputs and to each technology's output net of production taxes, starting from
`output_share × cost share of the input's group × the input's share in its group`; production-tax
rows follow the output shares. The bridge `b` is updated: technologies the template does not know
copy the activity's `fmNest`, `actPar`, `pnest` and `mapaagr` rows, and every technology joins the
activity's GTAP codes (`mapaGTAP`, for emissions). Pass the result to `calibrate(b; sam)`.
"""
function split_activity(b::Bridge, sam::SAM, tab::DataFrame; activity::AbstractString = "a-ely",
                        groups::AbstractDict = POWER_INPUT_GROUPS, tol::Real = 1e-12)
    a = canon(activity)
    haskey(sam.idx, a) || error("SAM has no account $a")
    techs = ["a-" * canon(t) for t in tab.tech]
    allunique(techs) || error("technologies are not unique")
    for t in techs; (haskey(sam.idx, t) && t != a) && error("SAM already has an account $t"); end
    sh = Float64.(tab.output_share)
    all(>=(0), sh) && sum(sh) > 0 || error("output shares must be non-negative and not all zero")
    abs(sum(sh) - 1) > 1e-6 && @warn "output shares sum to $(sum(sh)); normalised"
    sh ./= sum(sh)
    gcols = [c for c in names(tab) if !(c in ("tech", "output_share"))]
    for g in gcols; (g == "other" || haskey(groups, g)) || error("unknown input group column $g"); end
    G = Dict(g => Float64.(coalesce.(tab[!, g], 0.0)) for g in gcols)
    labs = sam.labels; n = length(labs); ka = sam.idx[a]
    T = sum(@view sam.M[:, ka])
    abs(T - sum(@view sam.M[ka, :])) > 1e-8 * T && error("account $a does not balance")
    sam.M[ka, ka] == 0 || error("account $a pays itself")
    # factors (with their factor-use tax accounts), other tax rows, input rows
    facs = [l for l in labs if startswith(l, "f-") && sam[l, a] != 0]
    ftax = Dict(f => "t-" * f[3:end] for f in facs if haskey(sam.idx, "t-" * f[3:end]))
    taxrows = [l for l in labs if startswith(l, "t-") && sam[l, a] != 0 && !(l in Base.values(ftax))]
    rows = [l for l in labs if (startswith(l, "c-") || startswith(l, "f-")) && sam[l, a] != 0]
    other = [l for l in labs if sam[l, a] != 0 && !(l in rows) && !(l in taxrows) && !(l in Base.values(ftax))]
    isempty(other) || error("column $a has payments to $other, which split_activity does not handle")
    gross = [sam[r, a] + (haskey(ftax, r) ? sam[ftax[r], a] : 0.0) for r in rows]
    any(<(0), gross) && error("column $a has negative inputs")
    ptax = sum(sam[r, a] for r in taxrows; init = 0.0)
    K = sh .* (T - ptax)                                       # each technology's inputs
    # seed: technology output × cost share of the input's group × the input's share of its group
    rg = [_group(r, groups) for r in rows]
    gval = Dict{String, Float64}()
    for (r, g, v) in zip(rows, rg, gross); gval[g] = get(gval, g, 0.0) + v; end
    X = zeros(length(rows), length(techs))
    for (k, r) in enumerate(rows), j in eachindex(techs)
        c = haskey(G, rg[k]) ? G[rg[k]][j] : 0.0
        X[k, j] = sh[j] * c * gross[k] / gval[rg[k]]
    end
    unseeded = [k for k in eachindex(rows) if gross[k] > 0 && sum(X[k, :]) == 0]
    sum(gross[unseeded]; init = 0.0) > 1e-6 * T &&
        @warn "no technology has cost in the input groups $(join(unique(rg[unseeded]), ", ")) of $a; those inputs are split by output share"
    for k in eachindex(rows)
        gross[k] > 0 && sum(X[k, :]) == 0 && (X[k, :] .= sh)
    end
    for j in eachindex(techs)
        K[j] > 0 && sum(X[:, j]) == 0 && error("technology $(techs[j]) has output but no inputs among the column's rows")
    end
    # RAS: rows to the column's inputs, columns to the technologies' inputs
    err = Inf
    for _ in 1:100_000
        for k in eachindex(rows)
            s = sum(@view X[k, :]); s > 0 && (X[k, :] .*= gross[k] / s)
        end
        for j in eachindex(techs)
            s = sum(@view X[:, j]); s > 0 && (X[:, j] .*= K[j] / s)
        end
        err = maximum(abs(sum(@view X[k, :]) - gross[k]) for k in eachindex(rows)) / T
        err < tol && break
    end
    err < tol || error("RAS split of $a did not converge (max row error $(err * T)); the cost shares leave some input without a technology")
    # the new SAM: the activity replaced by its technologies
    newlabs = vcat(labs[1:ka-1], techs, labs[ka+1:end])
    idx = Dict(l => k for (k, l) in enumerate(newlabs))
    Mn = zeros(length(newlabs), length(newlabs))
    for r in 1:n, c in 1:n
        (r == ka || c == ka) && continue
        Mn[idx[labs[r]], idx[labs[c]]] = sam.M[r, c]
    end
    for (j, t) in enumerate(techs)
        kt = idx[t]
        for c in 1:n                                           # make row and anything else the activity receives
            c == ka && continue
            Mn[kt, idx[labs[c]]] = sh[j] * sam.M[ka, c]
        end
        for (k, r) in enumerate(rows)
            if haskey(ftax, r)                                 # factor and its tax in their benchmark proportion
                Mn[idx[r], kt] = X[k, j] * sam[r, a] / gross[k]
                Mn[idx[ftax[r]], kt] = X[k, j] * sam[ftax[r], a] / gross[k]
            else
                Mn[idx[r], kt] = X[k, j]
            end
        end
        for r in taxrows; Mn[idx[r], kt] = sh[j] * sam[r, a]; end
    end
    any(sam.M[ka, c] != 0 && !startswith(labs[c], "c-") for c in 1:n) && @warn "account $a receives from non-commodity accounts; split by output share"
    out = SAM(newlabs, idx, Mn, sam.scale)
    # bridge rows for the technologies
    map0 = Dict(b.maps["mapis"])
    gmap = get!(b.maps, "mapagtap", Tuple{String, String}[])
    codes = unique(code for (code, p0) in gmap if get(map0, p0, "") == a)
    for t in techs
        p0 = t * "_0"
        haskey(map0, p0) || push!(b.maps["mapis"], (p0, t))
        for code in codes
            (code, p0) in gmap || push!(gmap, (code, p0))
        end
        _copyrow!(b, "fmnest", a, t); _copyrow!(b, "actpar", a, t)
        pn = b.pars["pnest"]
        if !any(r -> r[1] == t, pn.rowkeys)
            ks = [k for (k, r) in enumerate(pn.rowkeys) if r[1] == a]
            isempty(ks) || (b.pars["pnest"] = BridgeTable(vcat(pn.rowkeys, [(t, pn.rowkeys[k][2]) for k in ks]), pn.colkeys, vcat(pn.vals, pn.vals[ks, :])))
        end
        for (agg, x) in collect(get(b.maps, "mapaagr", Tuple{String, String}[]))
            x == a && !((agg, t) in b.maps["mapaagr"]) && push!(b.maps["mapaagr"], (agg, t))
        end
    end
    return out
end

# ---------------------------------------------------------------------------------------------
# reporting

"""
    power_summary(M; i = "c-ely") -> NamedTuple

Levels of the link's variables for commodity `i`: supply price and volume, domestic and world
prices and volumes of trade, the producers' shares and productivity, and the value and volume of
the power investment demand (zero when the option is off).
"""
function power_summary(M::MModel; i::AbstractString = "c-ely")
    C = M.C
    g(name, k) = hasv(M, name, k) ? level(M, name, k) : 0.0
    prods, _ = _producers(C, i)
    tot = sum(level(M, :x, (a, i)) for a in prods)
    inv = haspowerinv(M) ? JuMP.value(start_value, power_investment_value(M)) : 0.0
    rinv = haspowerinv(M) ? JuMP.value(start_value, power_investment_real(M)) : 0.0
    return (year = M.year, ps = g(:ps, i), xs = g(:xs, i), pd = g(:pd, i), xd = g(:xd, i), pa = g(:pa, i), xat = g(:xat, i),
            xe = g(:xe, i), pwe = g(:pwe, i), xm = g(:xm, i), pwm = g(:pwm, i),
            share = Dict(a => level(M, :x, (a, i)) / tot for a in prods),
            lama = Dict(a => level(M, :lama, a) for a in prods),
            investment = inv, investment_real = rinv)
end
