# Calibrate the DZA benchmark and print key checks.
import Pkg; Pkg.activate(joinpath(@__DIR__, ".."))
using MANAGE, CSV, DataFrames
b = read_bridge(joinpath(@__DIR__, "..", "data", "DZA", "BridgeFile_DZA.xlsx"))
pop = let df = CSV.read(joinpath(@__DIR__, "..", "data", "DZA", "unpop_DZA.csv"), DataFrame)
    sum(df.pop_thousands[(df.year .== 2017) .& (df.cohort .!= "PTOTL")]) * 1000
end
@time C = calibrate(b; pop = pop)
S = C.S
println("GDP0 = ", C.gdp0, "  (defPar GDP*inscale = ", MANAGE.defpar(b, "gdp", NaN) * C.sam.scale, ")")
println("kaps0 = ", C.kaps0, " kstock0 = ", C.kstock0, " ror0 = ", C.ror0)
println("govbal0 = ", C.govbal0, " debtnew0 = ", C.debtnew0, " savf0 = ", C.savf0, " savfgdp0 = ", C.savfgdp0)
println("yh0 = ", C.yh0, " tpit = ", C.tpit, " asav = ", C.asav)
println("entry0 = ", C.entry0, " asaventr = ", C.asaventr)
println("rowtransfers0 = ", C.rowtransfers0, " debtpay0 = ", C.debtpay0)
println("chitottr = ", C.chitottr)
println("debt: ", C.debtstk0, " ", C.debtint, " ", C.rdebt)
t = C.ptree["a-pdr"]
println("a-pdr tree: leaves=", length(t.leaves), " parents=", t.parents)
for p in t.parents; println("   ", p, " q=", round(t.q[p], digits=3), " p=", round(t.p[p], digits=4), " σ=", t.sigma[p], " add=", t.additive[p], " children=", t.children[p]); end
t = C.ptree["a-gasbl"]; println("a-gasbl parents: ", [(p, round(t.q[p],digits=1), t.sigma[p]) for p in t.parents])
println("make c-ely: ", [(a, round(C.as[(a,"c-ely")],digits=3)) for a in S.a if haskey(C.as,(a,"c-ely"))], " sigmas=", C.sigmas["c-ely"])
kt = C.ktree["h-hhold"]; println("hh ktree parents: ", [(p, round(kt.q[p],digits=1), kt.sigma[p]) for p in kt.parents])
println("hh top bundles: ", C.ktop["h-hhold"])
res = C.misc["cde_h-hhold"]; println("CDE b=", round.(res.b, digits=3), "\n    e=", round.(res.e, digits=3), "\n    eta=", round.(res.eta, digits=3), " target=", round.(res.eta_target, digits=3), "\n    eps=", round.(res.eps, digits=3))
println("gov ktree: ", C.ktop["g-govt"], " akf=", [round(C.akf[("g-govt",k)],digits=3) for k in C.ktop["g-govt"]])
for f in S.fp
    ft = C.fmtree[f]
    println("fm ", f, ": root=", ft.top, " parents=", [(p, round(ft.q[p],digits=1), ft.sigma[p]) for p in ft.parents][1:min(end,5)], " nleaves=", length(ft.leaves), " supelas=", C.supelas[f])
end
println("epsfma: ", C.epsfma)
println("iimp=", length(C.iimp), " iexp=", length(C.iexp), " idom=", length(C.idom), " iact=", length(C.iact), " iarm=", length(C.iarm))
println("tpaf c-p_c=", C.tpaf["c-p_c"], " timp c-mvh=", C.timp["c-mvh"], " texp c-gas=", C.texp["c-gas"], " pa0 c-mvh=", C.pa0["c-mvh"])
