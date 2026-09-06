# Results: long-format snapshots of the solution and a macro summary.

"""
    snapshot(M, scenario, year) -> DataFrame

All variable values as rows `(scenario, year, variable, idx1, idx2, value)`.
"""
function snapshot(M::MModel, scenario::AbstractString, year::Integer)
    n = sum(length(g) for g in Base.values(M.v))
    sc = Vector{String}(undef, n); yr = Vector{Int}(undef, n); nm = Vector{String}(undef, n)
    i1 = Vector{String}(undef, n); i2 = Vector{String}(undef, n); i3 = Vector{String}(undef, n); val = Vector{Float64}(undef, n)
    k = 0
    for (name, g) in M.v, (key, v) in g
        k += 1
        sc[k] = scenario; yr[k] = year; nm[k] = string(name)
        if key isa Tuple
            i1[k] = length(key) >= 1 ? string(key[1]) : ""; i2[k] = length(key) >= 2 ? string(key[2]) : ""
            i3[k] = length(key) >= 3 ? string(key[3]) : ""
        else
            i1[k] = string(key); i2[k] = ""; i3[k] = ""
        end
        val[k] = value_or_start(v)
    end
    return DataFrame(scenario = sc, year = yr, variable = nm, idx1 = i1, idx2 = i2, idx3 = i3, value = val)
end

"Key macro indicators of the current solution as a NamedTuple."
function macro_summary(M::MModel)
    C = M.C; S = C.S
    val(v) = value_or_start(v)
    imports = sum(val(V(M, :pwm, i)) * val(V(M, :xm, i)) for i in C.iimp; init = 0.0)
    exports = sum(val(V(M, :pwe, i)) * val(V(M, :xe, i)) for i in C.iexp; init = 0.0)
    return (year = M.year, gdpmp = val(V(M, :gdpmp)), rgdpmp = val(V(M, :rgdpmp)), pgdpmp = val(V(M, :pgdpmp)),
            consumption = sum(val(V(M, :xfd, h)) for h in S.h), government = val(V(M, :xfd, S.gov)),
            investment = val(V(M, :xfd, S.inv)), exports = exports, imports = imports,
            govbal = val(V(M, :govbal)), savf = val(V(M, :savf)), kstock = val(V(M, :kstock)),
            chil = val(V(M, :chil)), walras = val(V(M, :walras)),
            utility = sum(val(V(M, :uh, h)) for h in S.h) / length(S.h),
            ghg = hasemi(C) ? val(V(M, :emighg)) : NaN, ctax = hasemi(C) ? val(V(M, :temid0)) : NaN)
end

"Write a long-format results DataFrame to CSV."
write_results(df::DataFrame, path::AbstractString) = (mkpath(dirname(path)); CSV.write(path, df); path)

"Pivot a long results frame for one variable to (year × index) for quick inspection."
function wide(df::DataFrame, variable::AbstractString; idx = :idx1)
    d = df[df.variable .== variable, :]
    return unstack(d, :year, idx, :value)
end

"""
    sector_table(M) -> DataFrame

Activity-level table: output (`xp`), market price (`pp`), unit cost (`px`) and factor use by factor.
"""
function sector_table(M::MModel)
    C = M.C; S = C.S
    df = DataFrame(activity = S.a,
                   xp = [level(M, :xfac, (C.ptree[a].top, a)) for a in S.a],
                   px = [level(M, :pxfac, (C.ptree[a].top, a)) for a in S.a],
                   pp = [level(M, :pp, a) for a in S.a])
    for f in S.fp
        df[!, f] = [hasv(M, :xfac, (f, a)) ? level(M, :xfac, (f, a)) : 0.0 for a in S.a]
    end
    return df
end

"""
    trade_table(M) -> DataFrame

Commodity-level table: supply, domestic sales, exports, imports and their prices.
"""
function trade_table(M::MModel)
    C = M.C; S = C.S
    g(name, i) = hasv(M, name, i) ? level(M, name, i) : 0.0
    return DataFrame(commodity = S.i, xs = [g(:xs, i) for i in S.i], ps = [g(:ps, i) for i in S.i],
                     xd = [g(:xd, i) for i in S.i], pd = [g(:pd, i) for i in S.i],
                     xe = [g(:xe, i) for i in S.i], pe = [g(:pe, i) for i in S.i], pwe = [g(:pwe, i) for i in S.i],
                     xm = [g(:xm, i) for i in S.i], pma = [g(:pma, i) for i in S.i], pwm = [g(:pwm, i) for i in S.i],
                     pa = [g(:pa, i) for i in S.i], xat = [g(:xat, i) for i in S.i])
end
