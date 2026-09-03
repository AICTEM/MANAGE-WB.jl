# Build the static model at the DZA benchmark, check replication, solve, apply a tariff shock.
import Pkg; Pkg.activate(joinpath(@__DIR__, ".."))
using MANAGE, CSV, DataFrames, JuMP
b = read_bridge(joinpath(@__DIR__, "..", "data", "DZA", "BridgeFile_DZA.xlsx"))
pop = let df = CSV.read(joinpath(@__DIR__, "..", "data", "DZA", "unpop_DZA.csv"), DataFrame)
    sum(df.pop_thousands[(df.year .== 2017) .& (df.cohort .!= "PTOTL")]) * 1000
end
C = calibrate(b; pop = pop); S = C.S
@time M = build_model(C; mode = :mcp)
check_square(M)
df = residuals(M)
act = df[.!df.var_fixed, :]
sort!(act, :residual, by = abs, rev = true)
println("max |residual| at benchmark: ", act.residual[1], " (", act.equation[1], ")")
println(first(act, 12))
println("nonzero residuals (>1e-8): ", count(abs.(act.residual) .> 1e-8))
# ---- solve without shock: should reproduce the benchmark ----
x0 = Dict(v => start_value(v) for v in JuMP.all_variables(M.m))
st = solve!(M; output = false)
println("status: ", st)
chg = maximum(abs(start_value(v) - x0[v]) / max(1e-6, abs(x0[v])) for v in JuMP.all_variables(M.m) if !is_fixed(v))
println("max relative change from benchmark: ", chg)
println("walras = ", level(M, :walras), " gdp = ", level(M, :gdpmp), " rgdp = ", level(M, :rgdpmp))
# ---- shock: halve all import tariffs ----
for i in C.iimp
    setfix!(V(M, :timp, i), 0.5 * C.timp[i])
end
@time st = solve!(M; output = false)
println("status: ", st, " walras = ", level(M, :walras))
imp0 = sum(C.xm0[i] for i in C.iimp); imp1 = sum(level(M, :xm, i)) for i in C.iimp)
exp0 = sum(C.xe0[i] for i in C.iexp); exp1 = sum(level(M, :xe, i)) for i in C.iexp)
println("imports: ", imp0, " -> ", imp1, "  exports: ", exp0, " -> ", exp1)
println("real GDP: ", C.gdp0, " -> ", level(M, :rgdpmp)), "  GDP deflator: ", level(M, :pgdpmp)))
println("tariff revenue: ", sum(C.timp[i]*C.xm0[i] for i in C.iimp), " -> ", sum(level(M,:timp,i))*level(M,:pwm,i))*level(M,:xm,i)) for i in C.iimp))
println("gov balance: ", C.govbal0, " -> ", level(M, :govbal)), "  investment: ", C.xfd0[S.inv], " -> ", level(M, :xfd, S.inv)))
println("hh consumption real: ", C.xfd0["h-hhold"], " -> ", level(M, :xfd, "h-hhold")), " utility: ", level(M, :uh, "h-hhold")))
println("wage f-m_nsk: ", level(M, :pfmsup, ("f-m_nsk", "f-m_nsk"))), " rent: ", level(M, :pfmsup, ("f-capital", "f-capital"))))
