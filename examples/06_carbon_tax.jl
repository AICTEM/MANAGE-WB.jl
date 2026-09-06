# Emissions accounting and carbon taxes on the DZA dataset: benchmark emissions, a static carbon tax,
# an emission ceiling, and a dynamic carbon-tax path and cap relative to the baseline (2018-2030).
import Pkg; Pkg.activate(joinpath(@__DIR__, ".."))
using MANAGE, CSV, DataFrames, JuMP, Printf
DD = joinpath(@__DIR__, "..", "data", "DZA")
b = read_bridge(joinpath(DD, "BridgeFile_DZA.xlsx"))
unpop = CSV.read(joinpath(DD, "unpop_DZA.csv"), DataFrame)
pop = sum(unpop.pop_thousands[(unpop.year .== 2017) .& (unpop.cohort .!= "PTOTL")]) * 1000
C = calibrate(b; pop = pop); S = C.S
# GTAP 9 emissions (proxy region XNF for Algeria) scaled to the CAIT inventory; see tools/gtap_emissions.jl
calibrate_emissions!(C, b; data = joinpath(DD, "emissions_DZA.csv"), inventory = joinpath(DD, "ghg_inventory_DZA.csv"))
println("benchmark emissions (Mt CO2e): ", C.emitot0, "  total ", C.ghg0)
println("scaling GTAP → CAIT by gas: ", C.misc["emi_scale"])

# ---- static: 30 USD/tCO2e ----
M = build_model(C)
solve!(M)
et0 = emissions_table(M)
tax = carbon_tax_rate(C, 30.0)                 # model units: billion USD per Mt = USD/t × SAM scale
setfix!(M, :temid0, tax)
@time st = solve!(M)
et1 = emissions_table(M)
@printf("status %s: GHG %.1f -> %.1f Mt (%.1f%%), revenue %.2f bn USD, real GDP %.2f -> %.2f, deflator %.4f, hh utility %.4f\n",
        st, C.ghg0, level(M, :emighg), 100 * (level(M, :emighg) / C.ghg0 - 1), tax * level(M, :emighg), C.gdp0,
        level(M, :rgdpmp), level(M, :pgdpmp), level(M, :uh, "h-hhold"))
cmp = DataFrame(agent = et0.agent, ghg0 = et0.ghg, ghg1 = et1.ghg)
cmp.change = 100 .* (cmp.ghg1 ./ cmp.ghg0 .- 1)
sort!(cmp, :ghg0, rev = true)
println("largest emitters:"); println(first(cmp, 12))

# ---- static: emission ceiling at -20%, carbon tax endogenous ----
setfix!(M, :temid0, 0.0)
apply_closure!(M, Closure(ghg_ceiling = true))
setfix!(M, :ghgtarget, 0.8 * C.ghg0)
st = solve!(M)
@printf("ceiling -20%%: status %s, carbon tax %.1f USD/t, real GDP %.2f\n", st, level(M, :temid0) / C.sam.scale, level(M, :rgdpmp))

# ---- dynamic: baseline vs a carbon tax rising to 60 USD/t by 2030 vs a cap at 80% of baseline ----
D = drivers_from_bridge(b, C, unpop; lastyear = 2030)
bau = run_dynamic!(build_model(C), D; verbose = false)
ctax = run_dynamic!(build_model(C), D; scenario = "ctax", baseline = bau, verbose = false,
                    shock! = (M, y) -> setfix!(M, :temid0, carbon_tax_rate(C, 60.0 * (y - 2017) / 13)))
cap = run_dynamic!(build_model(C), D; scenario = "cap", baseline = bau, verbose = false, ghg_ceiling = true,
                   shock! = (M, y) -> setfix!(M, :ghgtarget, (y < 2020 ? 1.0 : 0.8) * bau.summary.ghg[y - 2016]))
tab = DataFrame(year = bau.summary.year, ghg_bau = bau.summary.ghg, ghg_ctax = ctax.summary.ghg, ghg_cap = cap.summary.ghg,
                tax_ctax = ctax.summary.ctax ./ C.sam.scale, tax_cap = cap.summary.ctax ./ C.sam.scale,
                rgdp_bau = bau.summary.rgdpmp, rgdp_ctax = ctax.summary.rgdpmp, rgdp_cap = cap.summary.rgdpmp)
println(tab)
mkpath(joinpath(@__DIR__, "..", "results"))
CSV.write(joinpath(@__DIR__, "..", "results", "carbon_tax_summary.csv"), tab)
