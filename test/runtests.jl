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

@testset "government balance closure" begin
    M = build_model(C; mode = :mcp, closure = Closure(govbal_target = true))
    for i in C.iimp; setfix!(M, :timp, i, 0.5 * C.timp[i]); end
    st = solve!(M)
    @test st in (MOI.LOCALLY_SOLVED, MOI.OPTIMAL)
    @test isapprox(level(M, :govbal) / level(M, :gdpmp), C.govbal0 / C.gdp0; atol = 1e-8)
    @test level(M, :tdr) > 1.0            # lost tariff revenue is replaced by higher direct taxes
end
