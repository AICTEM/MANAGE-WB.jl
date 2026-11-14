# The power-link options (docs/power-link.md) on Ghana 2023 (test/data/gha_2023_gtap12): the
# electricity activity split into gas, hydro and solar from a technology table, a baseline 2024-2030
# with all four options on, and a dry-spell scenario passed through them. The technology table and
# every power-sector number below are illustrative round figures, not output of a power model.
import Pkg; Pkg.activate(joinpath(@__DIR__, ".."))
using MANAGE, CSV, DataFrames, JuMP, Printf
dir = joinpath(@__DIR__, "..", "test", "data", "gha_2023_gtap12")
db = load_database(dir; power_split = joinpath(@__DIR__, "..", "test", "data", "power_split_gha.csv"))
C = db.C; i = "c-ely"
techs = ["a-gasbl", "a-hydrobl", "a-solarp"]
D = database_drivers(dir, C; lastyear = 2030)
P = PowerLink(trade = [i], investment = :foreign, coef = ["a-gasbl"], mix = i)

# what the power model supplies (illustrative): generation by technology in TWh, the base year first
gen0 = Dict("a-gasbl" => 15.0, "a-hydrobl" => 8.7, "a-solarp" => 0.3)
usd_per_mwh = C.xs0[i] / C.sam.scale / sum(values(gen0))         # the SAM's unit value of electricity
@printf("electricity output %.0f million USD, %.0f TWh: %.0f USD/MWh\n", C.xs0[i] / C.sam.scale, sum(values(gen0)), usd_per_mwh)
println("benchmark shares in supply: ", Dict(a => round(C.x0[(a, i)] / C.xs0[i], digits = 3) for a in techs))
dry = Set([2026, 2027])
gen(y) = y in dry ? Dict("a-gasbl" => 17.6, "a-hydrobl" => 0.7 * 8.7, "a-solarp" => 0.3 + 0.1 * (y - 2024)) :
                    Dict("a-gasbl" => 15.0, "a-hydrobl" => 8.7, "a-solarp" => 0.3 + 0.1 * (y - 2024))
gen_ref(y) = Dict("a-gasbl" => 15.0, "a-hydrobl" => 8.7, "a-solarp" => 0.3)
dnet(y) = y in dry ? -1.0 : 0.0                                   # net exports against the reference, TWh
dgas(y) = y in dry ? 0.05 : 0.0                                   # gas cost of the gas plants, share of their unit cost
solar_usd(y) = y >= 2025 ? 200e6 : 0.0                            # solar investment against the reference, USD per year

# reference: trade grows with real GDP, the mix stays at base-year shares, no extra investment
function reference!(M, y)
    g = level(M, :rgdptarget) / C.gdp0
    set_trade!(M, i; xe = C.xe0[i] * g, xm = C.xm0[i] * g)
    set_power_mix!(M, Dict(a => s for (a, s) in power_mix_shares(C, i, gen0, gen_ref(y)) if a != "a-gasbl"))
end
bau = run_dynamic!(build_model(C; power = P), D; scenario = "reference", shock! = reference!)

# dry spell 2026-2027 and a solar programme: every option moves
function dry!(M, y)
    xe =bau.results[(bau.results.variable .== "xe") .& (bau.results.idx1 .== i) .& (bau.results.year .== y), :value][1]
    xm = bau.results[(bau.results.variable .== "xm") .& (bau.results.idx1 .== i) .& (bau.results.year .== y), :value][1]
    xe, xm = trade_volumes(xe, xm, ely_volume(C, dnet(y), usd_per_mwh))
    set_trade!(M, i; xe, xm)
    set_power_mix!(M, Dict(a => s for (a, s) in power_mix_shares(C, i, gen0, gen(y)) if a != "a-gasbl"))
    set_input_coefs!(M, "a-gasbl", input_coefs(C, "a-gasbl", Dict("gas" => dgas(y))))
    set_power_investment!(M, power_investment(C, Dict("solarp" => solar_usd(y)), Dict("solarp" => 0.7)))
end
sim = run_dynamic!(build_model(C; power = P), D; scenario = "dry", baseline = bau, shock! = dry!)

val(R, v, k1, y) = R[(R.variable .== v) .& (R.idx1 .== k1) .& (R.year .== y), :value][1]
pct(a, b) = 100 * (a / b - 1)
tab = DataFrame(year = bau.summary.year,
                hydro_share_ref = [val(bau.results, "elecmix", "a-hydrobl", y) for y in bau.summary.year],
                hydro_share = [val(sim.results, "elecmix", "a-hydrobl", y) for y in bau.summary.year],
                lama_hydro = [val(sim.results, "lama", "a-hydrobl", y) for y in bau.summary.year],
                ely_price_pct = [pct(val(sim.results, "ps", i, y), val(bau.results, "ps", i, y)) for y in bau.summary.year],
                ely_supply_pct = [pct(val(sim.results, "xs", i, y), val(bau.results, "xs", i, y)) for y in bau.summary.year],
                rgdp_pct = pct.(sim.summary.rgdpmp, bau.summary.rgdpmp),
                consumption_pct = pct.(sim.summary.consumption, bau.summary.consumption),
                private_inv_pct = pct.(sim.summary.investment, bau.summary.investment),
                ghg_pct = pct.(sim.summary.ghg, bau.summary.ghg))
show(stdout, tab; allrows = true, allcols = true); println()
mkpath(joinpath(@__DIR__, "..", "results"))
CSV.write(joinpath(@__DIR__, "..", "results", "power_link_summary.csv"), tab)
