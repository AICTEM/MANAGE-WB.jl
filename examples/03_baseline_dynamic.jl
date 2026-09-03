# Baseline (GDP-targeted, endogenous labour productivity) and a tariff-cut scenario, DZA 2018-2030.
import Pkg; Pkg.activate(joinpath(@__DIR__, ".."))
using MANAGE, CSV, DataFrames, JuMP
dd = joinpath(@__DIR__, "..", "data", "DZA")
b = read_bridge(joinpath(dd, "BridgeFile_DZA.xlsx"))
unpop = CSV.read(joinpath(dd, "unpop_DZA.csv"), DataFrame)
pop = sum(unpop.pop_thousands[(unpop.year .== 2017) .& (unpop.cohort .!= "PTOTL")]) * 1000
C = calibrate(b; pop = pop); S = C.S
D = drivers_from_bridge(b, C, unpop; lastyear = 2030)
println("GDP growth targets: ", [round(D.gdp_growth[y], digits = 2) for y in D.years])
M = build_model(C; mode = :mcp)
@time bau = run_dynamic!(M, D; scenario = "bau")
# scenario: halve tariffs from 2020 on, productivity fixed at baseline values
M2 = build_model(C; mode = :mcp)
tariff!(M, y) = (y >= 2020 && foreach(i -> setfix!(V(M, :timp, i), 0.5 * C.timp[i]), C.iimp))
@time sim = run_dynamic!(M2, D; scenario = "tariff", baseline = bau, shock! = tariff!)
res = vcat(bau.results, sim.results)
write_results(res, joinpath(@__DIR__, "..", "results", "dza_bau_tariff.csv"))
write_results(vcat(insertcols!(copy(bau.summary), 1, :scenario => "bau"), insertcols!(copy(sim.summary), 1, :scenario => "tariff")),
              joinpath(@__DIR__, "..", "results", "dza_summary.csv"))
println("real GDP, tariff vs bau (%): ", [round(100 * (sim.summary.rgdpmp[k] / bau.summary.rgdpmp[k] - 1), digits = 3) for k in 1:nrow(bau.summary)])
