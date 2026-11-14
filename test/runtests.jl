using Test, MANAGE, CSV, DataFrames, JuMP

const DD = joinpath(@__DIR__, "..", "data", "DZA")
b = read_bridge(joinpath(DD, "BridgeFile_DZA.xlsx"))
unpop = CSV.read(joinpath(DD, "unpop_DZA.csv"), DataFrame)
pop = sum(unpop.pop_thousands[(unpop.year .== 2017) .& (unpop.cohort .!= "PTOTL")]) * 1000

@testset "bridge and SAM" begin
    @test haskey(b.pars, "sam0") && haskey(b.maps, "mapis") && haskey(b.pars, "pnest")
    s = aggregate_sam(b)
    rs = vec(sum(s.M, dims = 2)); cs = vec(sum(s.M, dims = 1))
    @test maximum(abs.(rs .- cs)) < 1e-6 * maximum(rs)
    S = model_sets(b, s)
    @test length(S.a) == 68 && length(S.i) == 67 && length(S.cap) == 1 && length(S.h) == 1
    @test S.gov == "g-govt" && S.inv == "i-cgds" && S.row == "w-ww_world"
end

C = calibrate(b; pop = pop)
S = C.S

@testset "calibration identities" begin
    @test isapprox(C.gdp0, MANAGE.defpar(b, "gdp", NaN) * C.sam.scale; rtol = 1e-8)
    inv = sum(C.savh0[h] for h in S.h) + sum(C.saventr0[e] for e in S.entr) + C.govbal0 + C.savf0
    @test isapprox(inv, C.yf0[S.inv]; rtol = 1e-8)
    @test isapprox(C.govbal0, -C.debtnew0; rtol = 1e-6)
    for a in S.a
        t = C.ptree[a]
        @test isapprox(t.q[t.top] * t.p[t.top], C.xp0[a] * C.px0[a]; rtol = 1e-7)   # SAM cleaning cutoff 1e-8
        for l in t.leaves
            @test isapprox(sum(t.flow[(l, pn)] for pn in t.parentsof[l]), t.q[l]; rtol = 1e-7)
        end
    end
    res = C.misc["cde_h-hhold"]
    @test maximum(abs.(res.eta .- res.eta_target)) < 1e-4
    @test isapprox(sum(res.eta .* (C.ktree["h-hhold"].flow[(k, "top")] / C.yf0["h-hhold"] for k in C.ktop["h-hhold"])), 1.0; atol = 1e-6)
end

@testset "benchmark replication (MCP)" begin
    M = build_model(C; mode = :mcp)
    @test check_square(M; verbose = false)
    r, eqn = max_residual(M)
    @test abs(r) < 1e-6
    x0 = Dict(v => start_value(v) for v in all_variables(M.m))
    st = solve!(M)
    @test st in (MOI.LOCALLY_SOLVED, MOI.OPTIMAL)
    @test maximum(abs(start_value(v) - x0[v]) / max(1e-6, abs(x0[v])) for v in all_variables(M.m)) < 1e-5
    @test abs(level(M, :walras)) < 1e-6
end

@testset "tariff shock and homogeneity" begin
    M = build_model(C; mode = :mcp)
    for i in C.iimp; setfix!(M, :timp, i, 0.5 * C.timp[i]); end
    st = solve!(M)
    @test st in (MOI.LOCALLY_SOLVED, MOI.OPTIMAL)
    @test abs(level(M, :walras)) < 1e-6 * C.gdp0
    @test sum(level(M, :xm, i) for i in C.iimp) > sum(C.xm0[i] for i in C.iimp)
    tar = sum(level(M, :timp, i) * level(M, :pwm, i) * level(M, :xm, i) for i in C.iimp)
    @test tar < sum(C.timp[i] * C.xm0[i] for i in C.iimp)
    gdp1 = level(M, :gdpmp); rgdp1 = level(M, :rgdpmp); xm1 = level(M, :xm, "c-mvh")
    # homogeneity of degree one in the numeraire: doubling er doubles nominal values, leaves real ones
    setfix!(M, :er, 2.0)
    for ins in MANAGE.inst(S); setfix!(M, :debtpay, ins, 2 * C.debtpay0[ins]); end   # debt service is nominal
    setfix!(M, :debtservice, 2 * C.misc["debtservice0"])
    st = solve!(M)
    @test st in (MOI.LOCALLY_SOLVED, MOI.OPTIMAL)
    @test isapprox(level(M, :gdpmp), 2 * gdp1; rtol = 1e-6)
    @test isapprox(level(M, :rgdpmp), rgdp1; rtol = 1e-6)
    @test isapprox(level(M, :xm, "c-mvh"), xm1; rtol = 1e-6)
end

@testset "activity TFP lama: Hicks-neutral, once at the top nest" begin
    M = build_model(C; mode = :mcp)
    r0 = residuals(M).residual
    for a in S.a; setfix!(M, :lama, a, 1.05); end
    df = residuals(M)
    moved = df.equation[abs.(df.residual .- r0) .> 1e-9]
    top = Set(vcat(["P_$(a)_p[$(C.ptree[a].top)]" for a in S.a],
                   ["P_$(a)_x[$n]" for a in S.a for n in C.ptree[a].children[C.ptree[a].top]]))
    @test !isempty(moved) && all(in(top), moved)          # no lower nest sees the shifter
    a = first(S.a)
    @test isapprox(df.residual[df.equation .== "P_$(a)_p[f-top]"][1], 0.05 * C.px0[a]; rtol = 1e-10)
    @test solve!(M) in (MOI.LOCALLY_SOLVED, MOI.OPTIMAL)
    # real GDP rises by about the Domar-weighted gain (Hulten: gross output / GDP × log 1.05, 7.2 %),
    # a little more through labour supply; compounded over the nests it was about three times that
    hulten = sum(C.xp0[a] * C.px0[a] for a in S.a) / C.gdp0 * log(1.05)
    @test hulten < level(M, :rgdpmp) / C.gdp0 - 1 < 1.5 * hulten
end

@testset "Ipopt feasibility formulation" begin
    M = build_model(C; mode = :nlp)
    for i in C.iimp; setfix!(M, :timp, i, 0.5 * C.timp[i]); end
    st = solve!(M; solver = :ipopt, tol = 1e-8)
    @test st in (MOI.LOCALLY_SOLVED, MOI.OPTIMAL, MOI.ALMOST_LOCALLY_SOLVED)
    @test abs(level(M, :walras)) < 1e-5 * C.gdp0
end

@testset "recursive dynamics" begin
    D = drivers_from_bridge(b, C, unpop; lastyear = 2020)
    M = build_model(C; mode = :mcp)
    bau = run_dynamic!(M, D; verbose = false)
    g = bau.summary.rgdpmp
    for (k, y) in enumerate(D.years)
        @test isapprox(g[k + 1] / g[k] - 1, D.gdp_growth[y] / 100; atol = 1e-7)
    end
    @test all(abs.(bau.summary.walras) .< 1e-6)
    # a scenario without shocks reproduces the baseline
    M2 = build_model(C; mode = :mcp)
    sim = run_dynamic!(M2, D; scenario = "none", baseline = bau, verbose = false)
    @test maximum(abs.(sim.summary.rgdpmp .- bau.summary.rgdpmp)) < 1e-6
    # quantities and macro variables must coincide; prices of activities at their lower bound (an
    # export-only sugar refinery shuts down in 2018 in the DZA baseline) are not unique
    qv = Set(["xfac", "xfd", "xa", "xak", "xm", "xe", "xd", "xs", "yh", "ygov", "gdpmp", "rgdpmp", "pgdpmp", "pfmsup", "uh", "kstock"])
    keep = [v in qv for v in bau.results.variable]
    scale = maximum(abs.(bau.results.value[keep]))
    @test maximum(abs.(sim.results.value[keep] .- bau.results.value[keep])) < 1e-6 * scale
end

@testset "Ghana (GTAP 9 bridge built by tools/gtap_to_bridge.jl)" begin
    bg = read_bridge(joinpath(@__DIR__, "..", "data", "GHA", "BridgeFile_GHA.xlsx"))
    Cg = calibrate(bg; pop = 25_000_000)
    @test Cg.year0 == 2011 && length(Cg.S.a) == 57
    Mg = build_model(Cg)
    @test check_square(Mg; verbose = false)
    r, _ = max_residual(Mg)
    @test abs(r) < 1e-5
    st = solve!(Mg)
    @test st in (MOI.LOCALLY_SOLVED, MOI.OPTIMAL)
    @test abs(level(Mg, :walras)) < 1e-6
end

@testset "emissions and carbon tax" begin
    Ce = calibrate(b; pop = pop)
    calibrate_emissions!(Ce, b; data = joinpath(DD, "emissions_DZA.csv"), inventory = joinpath(DD, "ghg_inventory_DZA.csv"))
    @test hasemi(Ce) && Ce.em == ["ch4", "co2", "f-gas", "n2o"]
    inv = Ce.misc["emi_inventory"]                       # totals by gas match the CAIT inventory of the base year
    @test Ce.misc["emi_inventory_year"] == 2017
    for em in ("co2", "ch4", "n2o"); @test isapprox(Ce.emitot0[em], inv[em]; rtol = 1e-6); end
    @test isapprox(Ce.ghg0, sum(Base.values(Ce.emitot0)); rtol = 1e-12)
    # coefficients reproduce the benchmark emissions
    @test all(isapprox(Ce.rhoemi[k] * Ce.xa0[(k[2], k[3])], v; rtol = 1e-10) for (k, v) in Ce.emicomm0)
    M = build_model(Ce)
    @test check_square(M; verbose = false)
    r, _ = max_residual(M)
    @test abs(r) < 1e-6
    st = solve!(M)
    @test st in (MOI.LOCALLY_SOLVED, MOI.OPTIMAL)
    @test isapprox(level(M, :emighg), Ce.ghg0; rtol = 1e-8)
    # carbon tax of 30 USD/t: emissions fall, revenue = tax × emissions, budget balance closes
    tax = carbon_tax_rate(Ce, 30.0)
    @test tax == 0.03                                     # SAM in million USD scaled to billions
    setfix!(M, :temid0, tax)
    st = solve!(M)
    @test st in (MOI.LOCALLY_SOLVED, MOI.OPTIMAL)
    @test abs(level(M, :walras)) < 1e-6
    ghg1 = level(M, :emighg)
    @test ghg1 < 0.9 * Ce.ghg0
    rev = sum(level(M, :temi, k) * level(M, :emiseca, k) for k in Ce.emiflag)
    @test isapprox(rev, tax * ghg1; rtol = 1e-8)
    @test isapprox(JuMP.value(start_value, MANAGE.emission_tax_revenue(M)), rev; rtol = 1e-8)   # revenue term in ygov
    @test level(M, :ygov) > Ce.ygov0                      # net of the erosion of other tax bases
    et = emissions_table(M)
    @test isapprox(sum(et.ghg), ghg1; rtol = 1e-8) && all(isapprox.(et.temi, tax; atol = 1e-8))
    # emission ceiling closure: fixing GHG at the taxed level recovers the tax
    setfix!(M, :temid0, 0.0)
    apply_closure!(M, Closure(ghg_ceiling = true)); setfix!(M, :ghgtarget, ghg1)
    st = solve!(M)
    @test st in (MOI.LOCALLY_SOLVED, MOI.OPTIMAL)
    @test isapprox(level(M, :temid0), tax; atol = 1e-8)
    # homogeneity: the tax is nominal and scales with the numeraire
    rgdp1 = level(M, :rgdpmp)
    apply_closure!(M, Closure()); setfix!(M, :temid0, 2tax); setfix!(M, :er, 2.0)
    for ins in MANAGE.inst(S); setfix!(M, :debtpay, ins, 2 * Ce.debtpay0[ins]); end
    setfix!(M, :debtservice, 2 * Ce.misc["debtservice0"])
    st = solve!(M)
    @test st in (MOI.LOCALLY_SOLVED, MOI.OPTIMAL)
    @test isapprox(level(M, :emighg), ghg1; rtol = 1e-6) && isapprox(level(M, :rgdpmp), rgdp1; rtol = 1e-6)
    # dynamics: a carbon-tax path lowers emissions relative to the baseline; the ceiling closure hits its target
    D = drivers_from_bridge(b, Ce, unpop; lastyear = 2020)
    Mb = build_model(Ce); bau = run_dynamic!(Mb, D; verbose = false)
    @test all(isfinite, bau.summary.ghg) && bau.summary.ghg[end] > bau.summary.ghg[1]
    Mt = build_model(Ce)
    sim = run_dynamic!(Mt, D; scenario = "ctax", baseline = bau, verbose = false,
                       shock! = (M, y) -> setfix!(M, :temid0, carbon_tax_rate(Ce, 10.0 * (y - 2017))))
    @test all(sim.summary.ghg[2:end] .< bau.summary.ghg[2:end])
    @test sim.summary.ctax[end] == carbon_tax_rate(Ce, 30.0)
    Mc = build_model(Ce)
    cap = run_dynamic!(Mc, D; scenario = "cap", baseline = bau, verbose = false, ghg_ceiling = true,
                       shock! = (M, y) -> setfix!(M, :ghgtarget, 0.9 * bau.summary.ghg[y - 2016]))
    @test all(isapprox.(cap.summary.ghg[2:end], 0.9 .* bau.summary.ghg[2:end]; rtol = 1e-8))
    @test all(cap.summary.ctax[2:end] .> 0)
end

@testset "Ghana emissions" begin
    bg = read_bridge(joinpath(@__DIR__, "..", "data", "GHA", "BridgeFile_GHA.xlsx"))
    Cg = calibrate(bg; pop = 25_000_000)
    calibrate_emissions!(Cg, bg; data = joinpath(@__DIR__, "..", "data", "GHA", "emissions_GHA.csv"),
                         inventory = joinpath(@__DIR__, "..", "data", "GHA", "ghg_inventory_GHA.csv"))
    @test Cg.misc["emi_inventory_year"] == 2011
    @test sum(Base.values(Cg.misc["emi_unallocated"])) < 1e-4 * Cg.ghg0   # GTAP 9 cells match the SAM (up to cleaned cells)
    @test isapprox(Cg.emitot0["co2"], Cg.misc["emi_inventory"]["co2"]; rtol = 1e-6)
    Mg = build_model(Cg)
    r, _ = max_residual(Mg)
    @test abs(r) < 1e-5
    st = solve!(Mg)
    @test st in (MOI.LOCALLY_SOLVED, MOI.OPTIMAL)
    @test isapprox(level(Mg, :emighg), Cg.ghg0; rtol = 1e-6)
end

@testset "government balance closure" begin
    M = build_model(C; mode = :mcp, closure = Closure(govbal_target = true))
    for i in C.iimp; setfix!(M, :timp, i, 0.5 * C.timp[i]); end
    st = solve!(M)
    @test st in (MOI.LOCALLY_SOLVED, MOI.OPTIMAL)
    @test isapprox(level(M, :govbal) / level(M, :gdpmp), C.govbal0 / C.gdp0; atol = 1e-8)
    @test level(M, :tdr) > 1.0            # lost tariff revenue is replaced by higher direct taxes
end

@testset "country database (CGE-SAMs pipeline)" begin
    dir = joinpath(@__DIR__, "data", "gha_2023_gtap12")
    b = read_database(dir)
    @test b.sets["baseyear"] == ["2023"]
    @test ("a-ely_0", "a-ely") in b.maps["mapis"] && ("ely", "a-ely_0") in b.maps["mapagtap"]   # account the template lacks
    @test "a-ely" in b.pars["fmnest"].rowkeys                                                    # copied from a-tnd
    @test !haskey(b.pars, "gdpcomp")                                                               # Algeria's GDP path dropped
    @test defpar(b, "debtstkd0", NaN) == 0 && defpar(b, "capoutrate0", NaN) < 3
    @test all(ismissing, b.pars["actpar"].vals[:, findfirst(==(("depr", "")), b.pars["actpar"].colkeys)])
    el = CSV.read(joinpath(dir, "elasticities.csv"), DataFrame)
    @test compar(b, "c-pdr", "sigmam0", NaN) == el.esbd[el.gtap .== "pdr"][1]
    db = load_database(dir); C = db.C
    @test C.year0 == 2023 && "a-ely" in C.S.a
    # CDE targets: budget-share weighted income elasticities add up to one (Engel aggregation), and the
    # targets are what the template's hohPar now holds
    tops = C.ktop["h-hhold"]
    η = [MANAGE.getnum(b.pars["hohpar"], "h-hhold", ("incelas0", k), NaN) for k in tops]
    pur = Dict{String, Float64}(); for i in C.S.i; pur[i] = C.sam[i, "h-hhold"]; end
    elc = CSV.read(joinpath(dir, "elasticities.csv"), DataFrame)
    tg = cde_targets(b, pur, Dict("c-" * g => v for (g, v) in zip(elc.gtap, elc.incp)), Dict("c-" * g => v for (g, v) in zip(elc.gtap, elc.subp)))
    @test isapprox(sum(tg.shares[k] * tg.incelas[k] for k in keys(tg.shares)), 1.0; atol = 1e-10)
    @test all(isapprox(tg.incelas[k], η[j]; rtol = 1e-3) for (j, k) in enumerate(tops))
    @test C.misc["emi_inventory_year"] == 2021
    @test isapprox(C.emitot0["co2"], C.misc["emi_inventory"]["co2"]; rtol = 1e-6)
    M = build_model(C)
    r, _ = max_residual(M)
    @test abs(r) < 1e-6
    st = solve!(M)
    @test st in (MOI.LOCALLY_SOLVED, MOI.OPTIMAL)
    @test isapprox(level(M, :rgdpmp), C.gdp0; rtol = 1e-8)
    setfix!(M, :temid0, carbon_tax_rate(C, 30.0))
    @test solve!(M) in (MOI.LOCALLY_SOLVED, MOI.OPTIMAL)
    @test level(M, :emighg) < 0.9 * C.ghg0
    D = database_drivers(dir, C; lastyear = 2025)
    gr = CSV.read(joinpath(dir, "gdp_growth.csv"), DataFrame)
    @test D.gdp_growth[2024] == gr.gdp_growth_pct[gr.year .== 2024][1]
    @test database_population(dir, 2023) ≈ 1000 * D.pop_tot[2023]
    bau = run_dynamic!(build_model(C), D; verbose = false)
    @test isapprox(bau.summary.rgdpmp[end] / bau.summary.rgdpmp[1], (1 + D.gdp_growth[2024] / 100) * (1 + D.gdp_growth[2025] / 100); rtol = 1e-6)
end

@testset "run_dynamic! hooks for embedding" begin
    dir = joinpath(@__DIR__, "data", "gha_2023_gtap12")
    db = load_database(dir; emissions = false)
    D = database_drivers(dir, db.C; lastyear = 2026)
    seen = Int[]
    bau = run_dynamic!(build_model(db.C), D; verbose = false, on_period = (y, s) -> push!(seen, y))
    @test seen == [2024, 2025, 2026]
    stop = Ref(false)
    part = run_dynamic!(build_model(db.C), D; verbose = false, on_period = (y, s) -> (stop[] = y >= 2025), abort = stop)
    @test part.summary.year == [2023, 2024, 2025]                        # aborted before 2026
    # a scenario run from the cached chil path reproduces the run from the DynResult
    sc1 = run_dynamic!(build_model(db.C), D; scenario = "s", baseline = bau, verbose = false, solve_opts = (time_limit = 60,))
    sc2 = run_dynamic!(build_model(db.C), D; scenario = "s", baseline = copy(bau.chil), verbose = false)
    @test isapprox(sc1.summary.rgdpmp, sc2.summary.rgdpmp; rtol = 1e-10)
    @test isapprox(sc1.summary.rgdpmp, bau.summary.rgdpmp; rtol = 1e-6)  # no shock: scenario = baseline
end

include("solve_and_ceiling.jl")
include("power_link.jl")
