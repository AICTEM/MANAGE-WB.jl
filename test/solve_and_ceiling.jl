# Emission ceiling as a complementarity, solve statuses in run_dynamic!, and solve!'s time budget.
# Included by runtests.jl; runs on its own too: julia --project=. test/solve_and_ceiling.jl

using Test, MANAGE, JuMP

const GHA23 = joinpath(@__DIR__, "data", "gha_2023_gtap12")

@testset "emission ceiling: a cap, not an equality" begin
    db = load_database(GHA23); C = db.C
    usd = carbon_tax_rate(C, 1.0)
    taxall!(M, p) = foreach(k -> setfix!(M, :temi0, k, carbon_tax_rate(C, p)), C.emiflag)   # a given price on every gas and emitter
    # binding: a 20 % cut needs a positive price and emissions sit on the cap
    M = build_model(C); solve!(M)
    apply_closure!(M, Closure(ghg_ceiling = true)); setfix!(M, :ghgtarget, 0.8 * C.ghg0)
    @test lower_bound(V(M, :temid0)) == 0.0
    @test solve!(M) == MOI.LOCALLY_SOLVED
    p20 = level(M, :temid0) / usd
    @test p20 > 1
    @test isapprox(level(M, :emighg), 0.8 * C.ghg0; rtol = 1e-8)
    # slack: a 30 US$/t tax on every pair already cuts more than 10 %, so the cap's price is zero and
    # emissions stay below it (the equality gave a negative price and emissions exactly at the cap)
    M = build_model(C); solve!(M); taxall!(M, 30.0)
    apply_closure!(M, Closure(ghg_ceiling = true)); setfix!(M, :ghgtarget, 0.9 * C.ghg0)
    @test solve!(M) == MOI.LOCALLY_SOLVED
    @test abs(level(M, :temid0)) < 1e-8 * usd
    ghg_slack = level(M, :emighg)
    @test ghg_slack < 0.89 * C.ghg0
    M2 = build_model(C); solve!(M2); taxall!(M2, 30.0); solve!(M2)            # the same tax without a cap
    @test isapprox(level(M2, :emighg), ghg_slack; rtol = 1e-7)
    # the old equality stays available
    M = build_model(C); solve!(M); taxall!(M, 30.0)
    apply_closure!(M, Closure(ghg_ceiling = true, ceiling_mode = :equality)); setfix!(M, :ghgtarget, 0.9 * C.ghg0)
    @test !has_lower_bound(V(M, :temid0))
    @test solve!(M) == MOI.LOCALLY_SOLVED
    @test level(M, :temid0) < -1 * usd
    @test isapprox(level(M, :emighg), 0.9 * C.ghg0; rtol = 1e-8)
    # a price floor under the cap: at the floor while the cap is slack, above it when it binds
    M = build_model(C); solve!(M)
    set_ghg_ceiling!(M, true; floor = carbon_tax_rate(C, 30.0)); setfix!(M, :ghgtarget, 0.9 * C.ghg0)
    @test solve!(M) == MOI.LOCALLY_SOLVED
    @test isapprox(level(M, :temid0), carbon_tax_rate(C, 30.0); rtol = 1e-8)
    @test isapprox(level(M, :emighg), ghg_slack; rtol = 1e-7)
    setfix!(M, :ghgtarget, 0.7 * C.ghg0)
    @test solve!(M) == MOI.LOCALLY_SOLVED
    @test level(M, :temid0) > carbon_tax_rate(C, 31.0)
    @test isapprox(level(M, :emighg), 0.7 * C.ghg0; rtol = 1e-8)
    # off again: the tax is an instrument at its last level
    set_ghg_ceiling!(M, false); @test is_fixed(V(M, :temid0))
    # the cap cannot be written in NLP mode; unknown modes are refused
    @test_throws ErrorException build_model(C; mode = :nlp, closure = Closure(ghg_ceiling = true))
    @test_throws ErrorException apply_closure!(build_model(C), Closure(ghg_ceiling = true, ceiling_mode = :fixed))
    # dynamic, ramped cap on top of a 30 US$/t tax: slack while the cut is below what the tax
    # delivers (price 0), binding once it is deeper (price positive, emissions on the cap)
    D = database_drivers(GHA23, C; lastyear = 2026)
    bau = run_dynamic!(build_model(C), D; verbose = false)
    cut = Dict(2024 => 0.05, 2025 => 0.10, 2026 => 0.30)
    cap = run_dynamic!(build_model(C), D; scenario = "cap", baseline = bau, verbose = false, ghg_ceiling = true,
                       shock! = (M, y) -> (taxall!(M, 30.0); setfix!(M, :ghgtarget, (1 - cut[y]) * bau.summary.ghg[y - 2022])))
    target = [(1 - cut[y]) * bau.summary.ghg[y - 2022] for y in 2024:2026]
    @test cap.summary.status == ["BENCHMARK", "LOCALLY_SOLVED", "LOCALLY_SOLVED", "LOCALLY_SOLVED"]
    @test all(cap.summary.ctax .>= 0)
    @test all(abs.(cap.summary.ctax[2:3]) .< 1e-8 * usd)                 # slack years
    @test all(cap.summary.ghg[2:3] .< 0.99 .* target[1:2])
    @test cap.summary.ctax[4] > usd                                       # binding year
    @test isapprox(cap.summary.ghg[4], target[3]; rtol = 1e-8)
end

@testset "solve!: the continuation moves a price floor that rose under a cap" begin
    # Ghana 2023: a carbon tax of 0, 25, 50 US$/t in 2024-2026 and, from 2026, a 5 % cap that it
    # leaves slack. In 2026 the tax becomes the cap's floor, a lower bound on the free temid0 that
    # jumps from last year's 25 to 50; the first PATH attempt fails, and a continuation on the
    # fixed variables alone faced the whole jump at every step (ITERATION_LIMIT after 8 steps).
    # It now moves the bound too; the price ends at its floor, emissions below the cap.
    db = load_database(GHA23); C = db.C
    D = database_drivers(GHA23, C; lastyear = 2026)
    bau = run_dynamic!(build_model(C), D; verbose = false)
    price = Dict(2024 => 0.0, 2025 => 25.0, 2026 => 50.0)
    shock!(M, y) = y < 2026 ? setfix!(M, :temid0, carbon_tax_rate(C, price[y])) :
        (set_ghg_ceiling!(M, true; floor = carbon_tax_rate(C, price[y]));
         setfix!(M, :ghgtarget, 0.95 * bau.summary.ghg[y - 2022]))
    sim = run_dynamic!(build_model(C), D; scenario = "floor", baseline = bau, verbose = false, shock!,
                       solve_opts = (time_limit = 60, max_steps = 8))
    @test sim.summary.status[end] == "LOCALLY_SOLVED"
    @test isapprox(sim.summary.ctax[end], carbon_tax_rate(C, 50.0); rtol = 1e-8)
    @test sim.summary.ghg[end] < 0.95 * bau.summary.ghg[end]
end

@testset "run_dynamic! statuses: ALMOST_LOCALLY_SOLVED is a solved year" begin
    db = load_database(GHA23; emissions = false); C = db.C
    D = database_drivers(GHA23, C; lastyear = 2024)
    bau = run_dynamic!(build_model(C), D; verbose = false)
    @test bau.summary.status == ["BENCHMARK", "LOCALLY_SOLVED"]
    seen = String[]
    # Ipopt stops at its acceptable level when the tolerance is out of reach: ALMOST_LOCALLY_SOLVED,
    # which solve! accepts and run_dynamic! raised on before
    sim = run_dynamic!(build_model(C; mode = :nlp), D; scenario = "ipopt", baseline = bau, solver = :ipopt,
                       verbose = false, tol = 1e-30, solve_opts = (ipopt_opts = Dict("acceptable_iter" => 1),),
                       on_period = (y, s) -> push!(seen, s.status))
    @test sim.summary.status == ["BENCHMARK", "ALMOST_LOCALLY_SOLVED"]
    @test seen == ["ALMOST_LOCALLY_SOLVED"]
    @test isapprox(sim.summary.rgdpmp[end], bau.summary.rgdpmp[end]; rtol = 1e-6)   # no shock: the baseline
end

@testset "solve!: time_limit is a budget for the whole call" begin
    # GHA 2011 (GTAP 9) at 30 US$/t: PATH's first call does not finish and the continuation needs
    # about 100 s; with a 10 s limit per PATH call the old solve! ran 54 s (6 calls)
    G = joinpath(@__DIR__, "..", "data", "GHA")
    bg = read_bridge(joinpath(G, "BridgeFile_GHA.xlsx"))
    Cg = calibrate(bg; pop = 25_000_000)
    calibrate_emissions!(Cg, bg; data = joinpath(G, "emissions_GHA.csv"), inventory = joinpath(G, "ghg_inventory_GHA.csv"))
    M = build_model(Cg); solve!(M)
    tax = carbon_tax_rate(Cg, 30.0)
    setfix!(M, :temid0, tax)
    tl = 10.0
    t = @elapsed st = solve!(M; time_limit = tl, max_steps = 8)
    @test t < 1.5 * tl
    @test st in (MOI.TIME_LIMIT, MOI.LOCALLY_SOLVED)       # LOCALLY_SOLVED only on a much faster machine
    @test fix_value(V(M, :temid0)) == tax                   # the instruments are back at the requested values
    st0 = solve!(M; time_limit = 0.0)                       # no time at all: one call, no continuation
    @test st0 == MOI.TIME_LIMIT
end
