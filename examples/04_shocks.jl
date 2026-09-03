# Robustness of the static solve to larger shocks (DZA).
import Pkg; Pkg.activate(joinpath(@__DIR__, ".."))
using MANAGE, CSV, DataFrames, JuMP, Printf
dd = joinpath(@__DIR__, "..", "data", "DZA")
b = read_bridge(joinpath(dd, "BridgeFile_DZA.xlsx"))
C = calibrate(b; pop = 41_136_546); S = C.S
function report(name, M, t, st = termination_status(M.m))
    @printf("%-28s %-16s t=%.2fs rGDP %+6.2f%%  pGDP %.4f  C %+6.2f%%  I %+6.2f%%  X %+6.2f%%  M %+6.2f%%  govbal %+6.2f  wage %.3f rent %.3f natres %.3f walras %.1e\n",
        name, string(st), t, 100*(level(M,:rgdpmp)/C.gdp0-1), level(M,:pgdpmp),
        100*(level(M,:xfd,"h-hhold")/C.xfd0["h-hhold"]-1), 100*(level(M,:xfd,S.inv)/C.xfd0[S.inv]-1),
        100*(sum(level(M,:xe,i) for i in C.iexp)/sum(C.xe0[i] for i in C.iexp)-1),
        100*(sum(level(M,:xm,i) for i in C.iimp)/sum(C.xm0[i] for i in C.iimp)-1),
        level(M,:govbal), level(M,:pfmsup,("f-m_nsk","f-m_nsk")), level(M,:pfmsup,("f-capital","f-capital")),
        level(M,:pfmsup,("f-natlres","f-natlres")), level(M,:walras))
end
shocks = [
  ("oil+gas export price -30%", M -> foreach(i -> setfix!(M, :pwerow, i, 0.7 * C.pwe0[i]), ["c-oil", "c-gas"])),
  ("oil+gas export price -60%", M -> foreach(i -> setfix!(M, :pwerow, i, 0.4 * C.pwe0[i]), ["c-oil", "c-gas"])),
  ("energy sales tax +50pp",    M -> foreach(i -> setfix!(M, :tpaf, i, C.tpaf[i] + 0.5), intersect(S.e, C.iarm))),
  ("labour productivity +20%",  M -> setfix!(M, :chil, 0.2)),
  ("capital stock +30%",        M -> setfix!(M, :kstock, 1.3 * C.kstock0)),
  ("all import prices +25%",    M -> foreach(i -> setfix!(M, :pwmrow, i, 1.25), C.iimp)),
  ("foreign savings 0",         M -> setfix!(M, :savfgdp, 0.0)),
  ("gov share of GDP +5pp",     M -> setfix!(M, :rshrgdp, S.gov, C.xfd0[S.gov]/C.gdp0 + 0.05)),
]
for (name, f) in shocks
    M = build_model(C)
    f(M)
    t = @elapsed st = solve!(M)
    report(name, M, t, st)
end
# fiscal closure variant
M = build_model(C; closure = Closure(govbal_target = true))
foreach(i -> setfix!(M, :pwerow, i, 0.7 * C.pwe0[i]), ["c-oil", "c-gas"])
t = @elapsed st = solve!(M); report("oil -30%, fixed deficit", M, t, st); println("   tdr = ", level(M, :tdr))
