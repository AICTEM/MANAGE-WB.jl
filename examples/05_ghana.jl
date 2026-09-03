# Ghana (GTAP 9, 2011) built by tools/gtap_to_bridge.jl: benchmark, tariff shock, 2012-2020 baseline.
import Pkg; Pkg.activate(joinpath(@__DIR__, ".."))
using MANAGE, CSV, DataFrames, JuMP
dd = joinpath(@__DIR__, "..", "data", "GHA")
b = read_bridge(joinpath(dd, "BridgeFile_GHA.xlsx"))
unpop = CSV.read(joinpath(dd, "unpop_GHA.csv"), DataFrame)
C = calibrate(b; pop = sum(unpop.pop_thousands[(unpop.year .== 2011) .& (unpop.cohort .!= "PTOTL")]) * 1000); S = C.S
println(S, "  base year ", C.year0, "  GDP0 ", C.gdp0)
M = build_model(C); check_square(M); println("max residual: ", max_residual(M))
for i in C.iimp; setfix!(M, :timp, i, 0.5 * C.timp[i]); end
st = solve!(M); println("tariff cut: ", st, " rGDP ", level(M, :rgdpmp) / C.gdp0, " walras ", level(M, :walras))
gr = CSV.read(joinpath(dd, "mfmod_gdp_growth_GHA.csv"), DataFrame)
D = drivers_from_bridge(b, C, unpop; lastyear = 2020)
for r in eachrow(gr); haskey(D.gdp_growth, r.year) && (D.gdp_growth[r.year] = r.gdp_growth_pct); end   # MFMod path instead of the 2% default
println("growth targets: ", [round(D.gdp_growth[y], digits = 2) for y in D.years])
M = build_model(C)
@time bau = run_dynamic!(M, D)
