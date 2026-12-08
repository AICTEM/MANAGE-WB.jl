# Power-link options (src/powerlink.jl, docs/power-link.md): with every option off the model gives
# master's results; each option replicates the benchmark, keeps Walras' law (and homogeneity where
# the suite checks it) and answers one shock in the direction and rough size argued in the comments.
using Test, MANAGE, CSV, DataFrames, JuMP

include("master_reference.jl")

const SOLVED = (MOI.LOCALLY_SOLVED, MOI.OPTIMAL)
const GHA23DB = joinpath(@__DIR__, "data", "gha_2023_gtap12")

"Largest difference between the levels of every variable of `Mref` and the same variable in `M` (relative above 1)."
maxdiff(M, Mref) = maximum(abs(level(M, n, k) - start_value(v)) / max(1.0, abs(start_value(v))) for (n, g) in Mref.v for (k, v) in g)

"Double the numeraire and the nominal debt flows (as the suite's homogeneity tests do)."
function double_er!(M)
    C = M.C
    setfix!(M, :er, 2.0)
    for ins in MANAGE.inst(C.S); setfix!(M, :debtpay, ins, 2 * C.debtpay0[ins]); end
    setfix!(M, :debtservice, 2 * C.misc["debtservice0"])
    return M
end

@testset "power link off = master" begin
    ref = CSV.read(joinpath(@__DIR__, "data", "master_reference.csv"), DataFrame)
    cur = reference_aggregates()
    @test cur.case == ref.case && cur.variable == ref.variable && cur.n == ref.n
    @test maximum(abs.(cur.sum .- ref.sum) ./ max.(1.0, ref.sumabs)) < 1e-7
    # the default PowerLink adds no variable and no equation
    C = load_database(GHA23DB).C
    M0 = build_model(C); M1 = build_model(C; power = PowerLink())
    @test num_variables(M0.m) == num_variables(M1.m) && [e.name for e in M0.eqs] == [e.name for e in M1.eqs]
end

db = load_database(GHA23DB); Cp = db.C; Sp = Cp.S
M0 = build_model(Cp); solve!(M0)          # benchmark solution with the options off

@testset "power link 1: contracted electricity trade" begin
    i = "c-ely"
    M = build_model(Cp; power = PowerLink(trade = [i]))
    @test check_square(M; verbose = false) && abs(max_residual(M)[1]) < 1e-6
    @test solve!(M) in SOLVED && maxdiff(M, M0) < 1e-7 && abs(level(M, :walras)) < 1e-6
    # unit cost of electricity +5 %: with free trade exports absorb the shock (they fall by a sixth); with
    # contracted volumes they cannot, supply falls less, and the one price of electricity, at home and at
    # the border, rises by the cost
    Mf = build_model(Cp); setfix!(Mf, :lama, "a-ely", 1 / 1.05); @test solve!(Mf) in SOLVED
    setfix!(M, :lama, "a-ely", 1 / 1.05); @test solve!(M) in SOLVED
    @test isapprox(level(M, :xe, i), Cp.xe0[i]; rtol = 1e-8) && isapprox(level(M, :xm, i), Cp.xm0[i]; rtol = 1e-8)
    @test level(Mf, :xe, i) < 0.9 * Cp.xe0[i]
    @test level(M, :xs, i) > level(Mf, :xs, i) && level(M, :ps, i) >= level(Mf, :ps, i) - 1e-8
    @test 1.04 < level(M, :ps, i) < 1.06 && abs(level(M, :walras)) < 1e-6
    @test isapprox(level(M, :pd, i), level(M, :ps, i); rtol = 1e-8) && isapprox(level(M, :pa, i), level(M, :ps, i); rtol = 1e-8)
    @test isapprox(level(M, :pwe, i), level(M, :ps, i) * (1 + Cp.texp[i]); rtol = 1e-8) && isapprox(level(M, :pwm, i), level(M, :ps, i); rtol = 1e-8)
    # net exports up by 10 % of supply: generation rises by about that at an unchanged price (constant
    # returns), domestic sales hardly move; down by 5 %: imports replace domestic generation
    M = build_model(Cp; power = PowerLink(trade = [i]))
    xe, xm = trade_volumes(Cp.xe0[i], Cp.xm0[i], 0.1 * Cp.xs0[i])
    @test (xe, xm) == (Cp.xe0[i] + 0.1 * Cp.xs0[i], Cp.xm0[i])
    set_trade!(M, i; xe, xm); @test solve!(M) in SOLVED
    @test isapprox(level(M, :xe, i), xe; rtol = 1e-8) && abs(level(M, :xs, i) / Cp.xs0[i] - 1.1) < 0.01
    @test abs(level(M, :xd, i) / Cp.xd0[i] - 1) < 0.01 && abs(level(M, :ps, i) - 1) < 0.01 && abs(level(M, :walras)) < 1e-6
    M = build_model(Cp; power = PowerLink(trade = [i]))
    xe, xm = trade_volumes(Cp.xe0[i], Cp.xm0[i], -0.05 * Cp.xs0[i])
    @test (xe, xm) == (Cp.xe0[i], Cp.xm0[i] + 0.05 * Cp.xs0[i])
    set_trade!(M, i; xe, xm); @test solve!(M) in SOLVED
    @test isapprox(level(M, :xm, i), xm; rtol = 1e-8) && abs(level(M, :xs, i) / Cp.xs0[i] - 0.95) < 0.01
    @test abs(level(M, :xat, i) / Cp.xat0[i] - 1) < 0.01 && abs(level(M, :walras)) < 1e-6
    # homogeneity: volumes are real, the endogenous world price is in foreign currency
    pwe = level(M, :pwe, i); rgdp = level(M, :rgdpmp); gdp = level(M, :gdpmp)
    double_er!(M); @test solve!(M) in SOLVED
    @test isapprox(level(M, :gdpmp), 2gdp; rtol = 1e-6) && isapprox(level(M, :rgdpmp), rgdp; rtol = 1e-6)
    @test isapprox(level(M, :pwe, i), pwe; rtol = 1e-6)
    @test isapprox(ely_volume(Cp, 2.0, 150.0), 2.0 * 150.0 * 1e-3)
end

@testset "power link 2: power investment demand and its financing" begin
    # USD 1 % of GDP, 60 % traded: the volumes cost exactly that at base-year purchaser prices
    usd = 0.01 * Cp.gdp0 / Cp.sam.scale * 1e6
    vol = power_investment(Cp, Dict("solarp" => usd), Dict("solarp" => 0.6))
    paf0(i) = (1 + Cp.tpaf[i]) * Cp.pa0[i]
    @test isapprox(sum(paf0(i) * v for (i, v) in vol), 0.01 * Cp.gdp0; rtol = 1e-10)
    @test isapprox(paf0("c-cns") * vol["c-cns"], 0.004 * Cp.gdp0; rtol = 1e-10)
    dinv = Dict{Symbol, Float64}()
    for fin in (:savings, :foreign, :government)
        M = build_model(Cp; power = PowerLink(investment = fin))
        @test check_square(M; verbose = false) && abs(max_residual(M)[1]) < 1e-6
        @test solve!(M) in SOLVED && maxdiff(M, M0) < 1e-7
        set_power_investment!(M, vol); @test solve!(M) in SOLVED
        Vp = JuMP.value(start_value, MANAGE.power_investment_value(M))
        @test isapprox(Vp, 0.01 * Cp.gdp0; rtol = 0.05) && abs(level(M, :walras)) < 1e-6
        dinv[fin] = level(M, :yf, Sp.inv) - level(M0, :yf, Sp.inv)
        if fin == :savings            # private investment is crowded out about one for one
            @test -1.0 < dinv[fin] / Vp < -0.85
        elseif fin == :foreign        # foreign saving rises by the investment; private investment hardly moves
            @test isapprox(level(M, :savf) - level(M, :savfgdp) * level(M, :gdpmp), Vp; rtol = 1e-8)
            @test abs(dinv[fin]) < 0.2Vp && level(M, :rgdpmp) > level(M0, :rgdpmp)
        else                          # the deficit widens by about the investment
            @test -1.0 < (level(M, :govbal) - level(M0, :govbal)) / Vp < -0.85
        end
        rgdp = level(M, :rgdpmp); gdp = level(M, :gdpmp)
        double_er!(M); @test solve!(M) in SOLVED
        @test isapprox(level(M, :gdpmp), 2gdp; rtol = 1e-6) && isapprox(level(M, :rgdpmp), rgdp; rtol = 1e-6)
    end
    # the savings-driven closure turns a deficit into lower private investment: government = savings in real terms
    @test isapprox(dinv[:government], dinv[:savings]; rtol = 1e-6)
    # ... unless the balance is fixed: then the direct tax rises and private investment falls less
    M = build_model(Cp; power = PowerLink(investment = :government), closure = Closure(govbal_target = true))
    set_power_investment!(M, vol); @test solve!(M) in SOLVED
    @test level(M, :tdr) > 1 && level(M, :yf, Sp.inv) - level(M0, :yf, Sp.inv) > dinv[:savings]
    # dynamics: a foreign-financed investment in 2024 raises the 2025 capital stock by about its real value
    D = database_drivers(GHA23DB, Cp; lastyear = 2025)
    bau = run_dynamic!(build_model(Cp; power = PowerLink(investment = :foreign)), D; verbose = false)
    sim = run_dynamic!(build_model(Cp; power = PowerLink(investment = :foreign)), D; scenario = "inv", baseline = bau, verbose = false,
                       shock! = (M, y) -> set_power_investment!(M, y == 2024 ? vol : Dict{String, Float64}()))
    dk = sim.summary.kstock[end] - bau.summary.kstock[end]
    @test 0.9 < dk / (0.01 * Cp.gdp0) < 1.3
    @test all(abs.(sim.summary.walras) .< 1e-6)
    # ... and with capital = false it is spending only: the stock hardly moves
    sim0 = run_dynamic!(build_model(Cp; power = PowerLink(investment = :foreign, capital = false)), D; scenario = "inv0",
                        baseline = bau, verbose = false,
                        shock! = (M, y) -> set_power_investment!(M, y == 2024 ? vol : Dict{String, Float64}()))
    @test abs(sim0.summary.kstock[end] - bau.summary.kstock[end]) < 0.2 * (0.01 * Cp.gdp0)
    @test all(abs.(sim0.summary.walras) .< 1e-6)
end

@testset "power link 3: input requirement indices" begin
    a = "a-ely"
    M = build_model(Cp; power = PowerLink(coef = [a]))
    @test check_square(M; verbose = false) && abs(max_residual(M)[1]) < 1e-6
    @test solve!(M) in SOLVED && maxdiff(M, M0) < 1e-7
    # gas costs 5 % of the unit cost more: the indices add up to that at benchmark prices ...
    t = Cp.ptree[a]; cost = t.q[t.top] * t.p[t.top]
    k = input_coefs(Cp, a, Dict("gas" => 0.05))
    @test Set(keys(k)) == Set(["c-gas", "c-gdt"])
    @test isapprox(sum(t.q[n] * t.p[n] * (κ - 1) for (n, κ) in k) / cost, 0.05; rtol = 1e-12)
    set_input_coefs!(M, a, k); @test solve!(M) in SOLVED && abs(level(M, :walras)) < 1e-6
    # ... so the electricity price rises about as with a 5 % productivity loss, but the gas per unit of
    # output rises by much more than the 5 % of the uniform shifter
    Ml = build_model(Cp); setfix!(Ml, :lama, a, 1 / 1.05); @test solve!(Ml) in SOLVED
    @test isapprox(level(M, :ps, "c-ely") - 1, level(Ml, :ps, "c-ely") - 1; rtol = 0.05)
    gas(M) = level(M, :xfac, ("c-gdt", a)) / level(M, :xfac, ("f-top", a)) / (Cp.xa0[("c-gdt", a)] / t.q[t.top])
    @test gas(M) > 1.1 && gas(Ml) < 1.06
    # less gas, more capital at the same first-order cost: the price hardly moves, the composition does
    M = build_model(Cp; power = PowerLink(coef = [a]))
    set_input_coefs!(M, a, input_coefs(Cp, a, Dict("gas" => -0.05, "capital" => 0.05))); @test solve!(M) in SOLVED
    @test abs(level(M, :ps, "c-ely") - 1) < 0.01 && gas(M) < 0.9
    @test level(M, :xfac, ("f-capital", a)) / level(M, :xfac, ("f-top", a)) > 1.1 * Cp.xfac0[("f-capital", a)] / t.q[t.top]
    # oil products sit directly under the additive energy nest `ener`, where GAMS's productivity only
    # moves shares; a requirement index must still raise the cost (it moved the price 0.05 % per 2 %
    # passed before the fix): +2 % of unit cost through oil moves the price by most of 2 %
    @test t.additive[only(t.parentsof["c-p_c"])]
    M = build_model(Cp; power = PowerLink(coef = [a]))
    set_input_coefs!(M, a, input_coefs(Cp, a, Dict("oil" => 0.02))); @test solve!(M) in SOLVED
    Ml = build_model(Cp); setfix!(Ml, :lama, a, 1 / 1.02); @test solve!(Ml) in SOLVED
    @test 0.75 < (level(M, :ps, "c-ely") - 1) / (level(Ml, :ps, "c-ely") - 1) < 1.1
    # coal is 0.002 % of the cost: +1 % through coal would need κ ≈ 250; the index stops at 2 and the
    # rest goes to the other inputs, so the first-order sum still holds and the price still moves
    k = input_coefs(Cp, a, Dict("coal" => 0.01))
    @test k["c-coa"] == 2.0 && all(κ > 1 for (n, κ) in k)
    @test isapprox(sum(t.q[n] * t.p[n] * (κ - 1) for (n, κ) in k) / cost, 0.01; rtol = 1e-12)
    M = build_model(Cp; power = PowerLink(coef = [a]))
    set_input_coefs!(M, a, k); @test solve!(M) in SOLVED
    @test 0.8 < (level(M, :ps, "c-ely") - 1) / 0.01 < 1.2 && abs(level(M, :walras)) < 1e-6
end

@testset "power link 4: technology mix (fixPowerMix)" begin
    # Algeria: four power technologies and the bridge file's PowerMix sheet
    bd = read_bridge(joinpath(@__DIR__, "..", "data", "DZA", "BridgeFile_DZA.xlsx"))
    Cd = calibrate(bd)
    pm = power_mix(bd)
    techs = ["a-gasbl", "a-gasp", "a-oilp", "a-solarp"]
    @test Set(keys(pm.shares[2017])) == Set(techs) && pm.price[2030] == 1.0
    @test all(isapprox(pm.shares[2017][a], Cd.x0[(a, "c-ely")] / Cd.xs0["c-ely"]; rtol = 1e-8) for a in techs)
    Md0 = build_model(Cd); solve!(Md0)
    M = build_model(Cd; power = PowerLink(mix = "c-ely"))
    @test check_square(M; verbose = false) && abs(max_residual(M)[1]) < 1e-6
    sh = Dict(a => s for (a, s) in pm.shares[2017] if a != "a-gasbl")         # all but the largest, as GAMS
    set_power_mix!(M, sh); set_power_price!(M, pm.price[2017])
    @test check_square(M; verbose = false) && solve!(M) in SOLVED && maxdiff(M, Md0) < 1e-6
    # solar from 0.3 % to 3 % of supply: with σ = 5 between technologies its unit cost must fall to about
    # 10^(-1/5) = 0.63 of the others', so its productivity rises by about 1/0.63
    set_power_price!(M, nothing); sh["a-solarp"] = 0.03; set_power_mix!(M, sh)
    @test solve!(M) in SOLVED && isapprox(level(M, :elecmix, "a-solarp"), 0.03; rtol = 1e-8)
    @test 1.4 < level(M, :lama, "a-solarp") < 1.8 && abs(level(M, :walras)) < 1e-6
    # supply price +5 % through the largest technology's productivity (fixElecPrice)
    set_power_price!(M, 1.05); @test solve!(M) in SOLVED
    @test isapprox(level(M, :ps, "c-ely"), 1.05; rtol = 1e-8) && 0.93 < level(M, :lama, "a-gasbl") < 0.97
    @test isapprox(level(M, :elecmix, "a-solarp"), 0.03; rtol = 1e-8) && abs(level(M, :walras)) < 1e-6
    # Ghana 2023: the single electricity activity split into gas, hydro and solar
    tab = read_power_split(joinpath(@__DIR__, "data", "power_split_gha.csv"))
    bg = read_database(GHA23DB); sam = aggregate_sam(bg)
    sam2 = split_activity(bg, sam, tab)
    tt = ["a-gasbl", "a-hydrobl", "a-solarp"]
    @test !haskey(sam2.idx, "a-ely") && all(haskey(sam2.idx, t) for t in tt)
    @test maximum(abs.(vec(sum(sam2.M, dims = 2)) .- vec(sum(sam2.M, dims = 1)))) < 1e-6
    for r in sam.labels                                    # the technologies' columns add up to the activity's
        r == "a-ely" && continue
        @test isapprox(sum(sam2[r, t] for t in tt), sam[r, "a-ely"]; atol = 1e-9)
    end
    @test all(isapprox(sam2[t, "c-ely"], s * sam["a-ely", "c-ely"]; rtol = 1e-12) for (t, s) in zip(tt, tab.output_share))
    @test sam2["c-gas", "a-hydrobl"] == 0 && sam2["c-gas", "a-solarp"] == 0
    dbs = load_database(GHA23DB; power_split = tab); Cs = dbs.C
    @test isapprox(Cs.gdp0, Cp.gdp0; rtol = 1e-12) && isapprox(Cs.ghg0, Cp.ghg0; rtol = 1e-8)
    gasemi(a) = sum(v for ((em, i, ag), v) in Cs.emicomm0 if ag == a && i in ("c-gas", "c-gdt"); init = 0.0)
    @test gasemi("a-gasbl") > 0 && gasemi("a-hydrobl") == 0 && gasemi("a-solarp") == 0
    Ms = build_model(Cs; power = PowerLink(mix = "c-ely", trade = ["c-ely"]))
    @test check_square(Ms; verbose = false) && abs(max_residual(Ms)[1]) < 1e-6
    @test solve!(Ms) in SOLVED && isapprox(level(Ms, :rgdpmp), Cs.gdp0; rtol = 1e-8)
    # a dry year in shares: hydro generation −30 %, gas makes it up; hydro's productivity falls
    gen0 = Dict("a-gasbl" => 15.0, "a-hydrobl" => 8.7, "a-solarp" => 0.3)
    gen = Dict("a-gasbl" => 17.6, "a-hydrobl" => 0.7 * 8.7, "a-solarp" => 0.3)
    shares = power_mix_shares(Cs, "c-ely", gen0, gen)
    @test isapprox(sum(Base.values(shares)), 1.0; rtol = 1e-12)
    @test isapprox(shares["a-hydrobl"] / shares["a-gasbl"], 0.7 * 8.7 / 17.6 * Cs.x0[("a-hydrobl", "c-ely")] / 8.7 / (Cs.x0[("a-gasbl", "c-ely")] / 15.0); rtol = 1e-12)
    set_power_mix!(Ms, Dict(a => s for (a, s) in shares if a != "a-gasbl")); @test solve!(Ms) in SOLVED
    @test isapprox(level(Ms, :elecmix, "a-hydrobl"), shares["a-hydrobl"]; rtol = 1e-8) && level(Ms, :lama, "a-hydrobl") < 1
    @test level(Ms, :emighg) > Cs.ghg0 && abs(level(Ms, :walras)) < 1e-6
    # with contracted trade the supply price can be targeted on the single activity of the unsplit model
    M = build_model(Cp; power = PowerLink(mix = "c-ely", trade = ["c-ely"]))
    set_power_price!(M, 1.05); @test solve!(M) in SOLVED
    @test isapprox(level(M, :ps, "c-ely"), 1.05; rtol = 1e-8) && 0.93 < level(M, :lama, "a-ely") < 0.97
    # dynamics: a two-year baseline with the mix held at base-year shares hits the GDP targets
    D = database_drivers(GHA23DB, Cs; lastyear = 2025)
    Mb = build_model(Cs; power = PowerLink(mix = "c-ely"))
    base = Dict(a => Cs.x0[(a, "c-ely")] / Cs.xs0["c-ely"] for a in ("a-hydrobl", "a-solarp"))
    bau = run_dynamic!(Mb, D; verbose = false, shock! = (M, y) -> set_power_mix!(M, base))
    @test isapprox(bau.summary.rgdpmp[end] / bau.summary.rgdpmp[1], (1 + D.gdp_growth[2024] / 100) * (1 + D.gdp_growth[2025] / 100); rtol = 1e-6)
    @test isapprox(level(Mb, :elecmix, "a-hydrobl"), base["a-hydrobl"]; rtol = 1e-8)
end
