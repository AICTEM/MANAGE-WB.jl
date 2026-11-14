"""
    MANAGE

Julia translation of the essential World Bank MANAGE-WB recursive-dynamic CGE model.
Pipeline: `read_bridge` → `aggregate_sam` / `model_sets` → `calibrate` → `build_model` →
`solve!` → `results`. See PLAN.md for scope and design.
"""
module MANAGE

using XLSX, DataFrames, CSV, JuMP, PATHSolver, Ipopt
using LinearAlgebra, Printf, Statistics

include("bridge.jl")
include("sam.jl")
include("nests.jl")
include("cde.jl")
include("calibration.jl")
include("model.jl")
include("variables.jl")
include("eq_production.jl")
include("eq_trade.jl")
include("eq_demand.jl")
include("eq_income.jl")
include("eq_factors.jl")
include("eq_macro.jl")
include("emissions.jl")
include("powerlink.jl")
include("results.jl")
include("dynamics.jl")
include("database.jl")

export read_bridge, aggregate_sam, clean_sam!, model_sets, ModelSets, SAM, Bridge, BridgeTable,
       pnest_spec, knest_spec, fmnest_spec, top_bundles, defpar, actpar, compar,
       calibrate, Calib, Tree, build_tree, calibrate_cde, cde_elasticities,
       MModel, Closure, build_model, apply_closure!, solve!, residuals, max_residual, check_square, warmstart!, V, level, setfix!,
       snapshot, macro_summary, write_results, wide, sector_table, trade_table, Drivers, drivers_from_bridge, run_dynamic!, DynResult, update_period!,
       calibrate_emissions!, read_emissions, read_ghg_inventory, hasemi, carbon_tax_rate, emissions_table, set_ghg_ceiling!, GTAP9_TO_GTAP11,
       read_database, load_database, database_drivers, database_population, cde_targets,
       PowerLink, set_trade!, ely_volume, trade_volumes, set_power_investment!, set_power_finance!, power_investment,
       set_input_coefs!, input_coefs, POWER_INPUT_GROUPS, set_power_mix!, free_power_mix!, set_power_price!, power_mix_shares,
       power_mix, read_power_split, split_activity, power_summary

end # module
