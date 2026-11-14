# Aggregates of the solutions of a fixed set of runs, to compare the model with every power-link
# option off against the code of `master` it was branched from (test "power link off = master").
#
#   julia --project=. test/master_reference.jl      writes test/data/master_reference.csv
#
# The shipped file was written by the code of master at 705f32c, before the power-link options.
#
# The file holds, per run and variable group, the number of variables, the sum and the sum of
# absolute values of their levels: totals over all sectors, no sector detail.
using MANAGE, CSV, DataFrames, JuMP

function _aggregates(M, case)
    rows = NamedTuple[]
    for (name, g) in M.v
        vals = [start_value(v) for v in Base.values(g)]
        push!(rows, (case = case, variable = string(name), n = length(vals), sum = sum(vals), sumabs = sum(abs, vals)))
    end
    return rows
end

function reference_aggregates()
    root = joinpath(@__DIR__, "..")
    dd = joinpath(root, "data", "DZA")
    b = read_bridge(joinpath(dd, "BridgeFile_DZA.xlsx"))
    unpop = CSV.read(joinpath(dd, "unpop_DZA.csv"), DataFrame)
    pop = sum(unpop.pop_thousands[(unpop.year .== 2017) .& (unpop.cohort .!= "PTOTL")]) * 1000
    C = calibrate(b; pop = pop)
    rows = NamedTuple[]
    M = build_model(C); solve!(M); append!(rows, _aggregates(M, "dza_benchmark"))
    for i in C.iimp; setfix!(M, :timp, i, 0.5 * C.timp[i]); end
    solve!(M); append!(rows, _aggregates(M, "dza_tariff"))
    D = drivers_from_bridge(b, C, unpop; lastyear = 2019)
    M = build_model(C); run_dynamic!(M, D; verbose = false); append!(rows, _aggregates(M, "dza_baseline_2019"))
    dir = joinpath(@__DIR__, "data", "gha_2023_gtap12")
    db = load_database(dir)
    M = build_model(db.C); solve!(M); append!(rows, _aggregates(M, "gha2023_benchmark"))
    setfix!(M, :temid0, carbon_tax_rate(db.C, 30.0)); solve!(M); append!(rows, _aggregates(M, "gha2023_ctax30"))
    D = database_drivers(dir, db.C; lastyear = 2025)
    M = build_model(db.C); run_dynamic!(M, D; verbose = false); append!(rows, _aggregates(M, "gha2023_baseline_2025"))
    return sort(DataFrame(rows), [:case, :variable])
end

if abspath(PROGRAM_FILE) == @__FILE__
    out = joinpath(@__DIR__, "data", "master_reference.csv")
    CSV.write(out, reference_aggregates())
    println("wrote ", out)
end
