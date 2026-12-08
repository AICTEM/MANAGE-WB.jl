# Recursive dynamics (paper eqs. 248-249 and the between-period updates of inc/solve/iterloop.inc):
# capital accumulation, labour and population growth, government debt accounting, ROW transfers,
# baseline productivity calibration to a real GDP path, and scenarios relative to a baseline.

"""
Exogenous drivers of a dynamic run.

* `years`: simulation years (the base year is the calibration year and is not solved).
* `gdp_growth`: year => real GDP growth in percent (baseline target).
* `pop_wa`, `pop_tot`: year => working-age and total population levels (any units; only ratios
  relative to the base year are used). Must include the base year.
"""
Base.@kwdef struct Drivers
    years::Vector{Int}
    gdp_growth::Dict{Int, Float64}
    pop_wa::Dict{Int, Float64}
    pop_tot::Dict{Int, Float64}
end

"""
    drivers_from_bridge(b::Bridge, C::Calib, unpop::DataFrame; lastyear) -> Drivers

Build drivers from the bridge `GDPComposition` sheet (row (`bas`, `gdp`): growth in %) and a UN
population table with columns `cohort`, `year`, `pop_thousands`.
"""
function drivers_from_bridge(b::Bridge, C::Calib, unpop::DataFrame; lastyear::Int, scen::AbstractString = "bas")
    y0 = C.year0
    years = collect(y0+1:lastyear)
    g = Dict{Int, Float64}()
    t = get(b.pars, "gdpcomp", nothing)
    for y in years
        v = t === nothing ? missing : t[(scen, "gdp"), string(y)]
        g[y] = v isa Number ? Float64(v) : 2.0
    end
    wa = Dict{Int, Float64}(); tot = Dict{Int, Float64}()
    for y in y0:lastyear
        rows = unpop[unpop.year .== y, :]
        wa[y] = sum(rows.pop_thousands[rows.cohort .== "P1564"])
        tot[y] = sum(rows.pop_thousands[rows.cohort .!= "PTOTL"])
    end
    return Drivers(years = years, gdp_growth = g, pop_wa = wa, pop_tot = tot)
end

"Dynamic state carried between periods."
Base.@kwdef mutable struct DynState
    debtstk_dom::Float64
    debtstk_for::Float64
    chil_path::Dict{Int, Float64} = Dict{Int, Float64}()
end

"""
    update_period!(M, st::DynState, D::Drivers, year_new)

Move the fixed driver variables from the last solved year to `year_new` using the current solution.
"""
function update_period!(M::MModel, st::DynState, D::Drivers, ynew::Int)
    C = M.C; S = C.S
    yold = M.year
    val(v) = value_or_start(v)
    # capital: kstock' = (1 - depr) kstock + prodInv (eq. 248, 70, 72)
    cap = S.cap[1]
    kuse = [(a, val(V(M, :xfac, (cap, a)))) for a in S.a if haskey(C.xfac0, (cap, a))]
    depr = sum(C.depra[a] * k for (a, k) in kuse) / sum(k for (_, k) in kuse)
    prodinv = val(V(M, :xfd, S.inv)) + C.phipcinv * sum(val(V(M, :xfd, g)) for g in S.ginv if hasv(M, :xfd, g); init = 0.0)
    haspowerinv(M) && M.power.capital &&                                                  # PowerLink(investment)
        (prodinv += JuMP.value(start_value, power_investment_real(M)))
    setfix!(V(M, :kstock), (1 - depr) * val(V(M, :kstock)) + prodinv)
    # labour supply shifters grow with the working-age population; household population with total
    gwa = D.pop_wa[ynew] / D.pop_wa[yold]; gtot = D.pop_tot[ynew] / D.pop_tot[yold]
    for f in S.l
        setfix!(V(M, :atfmsup, f), val(V(M, :atfmsup, f)) * gwa)
    end
    for h in S.h
        setfix!(V(M, :pop, h), val(V(M, :pop, h)) * gtot)
    end
    # transfers from the rest of the world follow real GDP
    grgdp = val(V(M, :rgdpmp)) / start_gdp(M, yold)
    for ins in inst(S)
        setfix!(V(M, :rowtransfers, ins), val(V(M, :rowtransfers, ins)) * (1 + D.gdp_growth[ynew] / 100))
    end
    # government debt: new borrowing = -min(0, govbal); service = (interest + repayment) * stock (eqs. 80-85)
    newdebt = max(0.0, -val(V(M, :govbal)))
    st.debtstk_dom = st.debtstk_dom * (1 - C.rdebt["dom"]) + newdebt
    st.debtstk_for = st.debtstk_for * (1 - C.rdebt["for"])
    domsvc = (C.debtint["dom"] + C.rdebt["dom"]) * st.debtstk_dom
    forsvc = (C.debtint["for"] + C.rdebt["for"]) * st.debtstk_for
    dompay0 = sum(C.debtpay0[i] for i in vcat(S.h, S.entr))
    for ins in vcat(S.h, S.entr)
        sh = dompay0 > 0 ? C.debtpay0[ins] / dompay0 : 1 / (length(S.h) + length(S.entr))
        setfix!(V(M, :debtpay, ins), sh * domsvc)
    end
    setfix!(V(M, :debtpay, S.row), forsvc)
    setfix!(V(M, :debtservice), domsvc + forsvc)
    # real GDP target
    setfix!(V(M, :rgdptarget), val(V(M, :rgdptarget)) * (1 + D.gdp_growth[ynew] / 100))
    M.year = ynew
    return M
end

start_gdp(M::MModel, year) = value_or_start(V(M, :rgdptarget))

"""
    run_dynamic!(M, D::Drivers; scenario = "bau", baseline = nothing, shock! = nothing, solver = :path, verbose = true,
                 on_period = nothing, abort = nothing, solve_opts = (;))

Solve the model year by year. Without `baseline` the run is a baseline: real GDP is fixed to the
target path and labour productivity `chil` is endogenous. With a `baseline` (a `DynResult`, or its
`chil` path as a `Dict{Int, Float64}`, e.g. read back from a cache), `chil` is fixed to the
baseline path and GDP is endogenous. `shock!(M, year)` is called before each solve,
`on_period(year, summary)` after each solved year, and `abort[]` (a `Ref{Bool}`) is checked before
each year: when set, the run stops and returns the years solved so far. `solve_opts` are passed
to `solve!` (e.g. `(time_limit = 60, max_steps = 8)`; the time limit is each year's budget,
continuation included). `ghg_ceiling = true` frees the carbon tax against `ghgtarget` for the whole
run, as a ceiling by default (`ceiling_mode`, see `set_ghg_ceiling!`). A year counts as solved for
the statuses `solve!` accepts (`LOCALLY_SOLVED`, `OPTIMAL`, `ALMOST_LOCALLY_SOLVED`); a failed
year raises an error. Returns a `DynResult` with the long-format results and the macro summary
per year, whose `status` column is each year's termination status (`"BENCHMARK"` for the base
year, which is not solved); `on_period` receives the same row.
"""
function run_dynamic!(M::MModel, D::Drivers; scenario::AbstractString = "bau", baseline = nothing,
                      shock! = nothing, solver::Symbol = :path, verbose::Bool = true, tol = 1e-8,
                      govbal_target::Bool = false, ghg_ceiling::Bool = false, ceiling_mode::Symbol = :cap,
                      on_period = nothing, abort = nothing, solve_opts::NamedTuple = (;))
    C = M.C
    isbase = baseline === nothing
    chilpath = isbase ? nothing : baseline isa DynResult ? baseline.chil : baseline
    apply_closure!(M, Closure(gdp_target = isbase, govbal_target = govbal_target, ghg_ceiling = ghg_ceiling,
                              ceiling_mode = ceiling_mode))
    st = DynState(debtstk_dom = C.debtstk0["dom"], debtstk_for = C.debtstk0["for"])
    rows = DataFrame[]; summ = NamedTuple[]
    M.year = C.year0
    push!(rows, snapshot(M, scenario, C.year0)); push!(summ, merge(macro_summary(M), (status = "BENCHMARK",)))
    for y in D.years
        (abort !== nothing && abort[]) && break
        update_period!(M, st, D, y)
        isbase || setfix!(M, :chil, chilpath[y])
        shock! === nothing || shock!(M, y)
        status = solve!(M; solver, tol, solve_opts...)
        _ok(status) || error("year $y: solve failed with status $status")
        isbase && (st.chil_path[y] = start_value(V(M, :chil)))
        s = merge(macro_summary(M), (status = string(status),))
        verbose && @printf("%s %d: rGDP %.3f (%.2f%%)  pGDP %.4f  C %.2f  I %.2f  X %.2f  M %.2f  govbal %.2f  chil %.4f  walras %.1e%s%s\n",
                           scenario, y, s.rgdpmp, 100 * (s.rgdpmp / summ[end].rgdpmp - 1), s.pgdpmp, s.consumption, s.investment,
                           s.exports, s.imports, s.govbal, s.chil, s.walras,
                           hasemi(C) ? @sprintf("  GHG %.2f  ctax %.4g", s.ghg, s.ctax) : "",
                           status == MOI.LOCALLY_SOLVED ? "" : "  [$status]")
        push!(rows, snapshot(M, scenario, y)); push!(summ, s)
        on_period === nothing || on_period(y, s)
    end
    return DynResult(scenario, vcat(rows...), DataFrame(summ), isbase ? st.chil_path : Dict{Int, Float64}(chilpath))
end

struct DynResult
    scenario::String
    results::DataFrame
    summary::DataFrame
    chil::Dict{Int, Float64}
end

"Reset all driver variables and start values to the benchmark (to run another scenario)."
function reset_benchmark!(M::MModel, M0::MModel)
    for (name, g) in M0.v, (key, v0) in g
        v = M.v[name][key]
        s = start_value(v0)
        set_start_value(v, s)
        is_fixed(v) && setfix!(v, s)
    end
    M.year = M.C.year0
    return M
end
