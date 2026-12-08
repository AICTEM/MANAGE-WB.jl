# Model container, variable containers, equation registry, closure handling, diagnostics.
#
# Every equation is registered as (name, F, x) meaning F(vars) = 0 paired with variable x. In MCP
# mode (PATH) this becomes `F ⟂ x`; fixing x deactivates the equation. In NLP mode (Ipopt) the
# equation is added as `F == 0` unless x is fixed at build time, and a dummy objective is used.

const PATH_COURTESY_LICENSE = "1259252040&Courtesy&&&USR&GEN2035&5_1_2026&1000&PATH&GEN&31_12_2035&0_0_0&6000&0_0"

"""
    PowerLink(; trade = String[], investment = :none, invcomm = ["c-cns", "c-eeq", "c-ome"],
              capital = true, coef = String[], mix = "")

Power-link options for `build_model(C; power = PowerLink(...))`, all off by default:

* `trade`: commodities whose export and import volumes are exogenous (`set_trade!`); the commodity
  is homogeneous (law of one price, volumes add up) and its world prices `pwerow`, `pwmrow` become
  endogenous, equal to the domestic price before trade taxes.
* `investment`: `:savings`, `:foreign` or `:government` adds an exogenous investment demand
  `xapow[i]` for the commodities `invcomm` (`set_power_investment!`) financed that way
  (`set_power_finance!`); `:none` leaves it out. `capital = false` keeps the investment out of the
  capital stock: it is spending only, its returns modelled elsewhere.
* `coef`: activities whose inputs get requirement indices `coefa[(input, a)]` (`set_input_coefs!`).
* `mix`: a commodity with several producers whose shares (`set_power_mix!`) and supply price
  (`set_power_price!`) can be targeted through the producers' `lama`.
"""
Base.@kwdef struct PowerLink
    trade::Vector{String} = String[]
    investment::Symbol = :none
    invcomm::Vector{String} = ["c-cns", "c-eeq", "c-ome"]
    capital::Bool = true
    coef::Vector{String} = String[]
    mix::String = ""
end

struct Equation
    name::String
    expr::Any
    var::VariableRef
end

mutable struct MModel
    C::Calib
    m::Model
    v::Dict{Symbol, Dict{Any, VariableRef}}
    eqs::Vector{Equation}
    eqof::Dict{VariableRef, String}
    mode::Symbol
    year::Int
    lastsol::Dict{VariableRef, Float64}     # levels of all variables at the last successful solve (or benchmark)
    power::PowerLink                        # power-link options (src/powerlink.jl)
end

"""
Closure switches. `gdp_target = true` fixes real GDP to `rgdptarget` and frees the labour
productivity shifter `chil` (baseline mode); otherwise `chil` is fixed and GDP is endogenous.
`ghg_ceiling = true` frees the carbon tax `temid0` against the emission target `ghgtarget`;
`ceiling_mode` decides what the target is (see `set_ghg_ceiling!`): `:cap` (the default) a
ceiling — `temid0 ≥ 0 ⟂ ghgtarget − emighg ≥ 0`, the tax is zero while emissions are below the
cap — and `:equality` emissions held at the target with the tax free (negative when other
shocks cut emissions further; GAMS `emiGHG.fx`).
"""
Base.@kwdef struct Closure
    gdp_target::Bool = false
    govbal_target::Bool = false     # fix the government balance (share of GDP) and free the direct-tax shifter tdr
    ghg_ceiling::Bool = false       # free the carbon tax `temid0` against the emission target `ghgtarget`
    ceiling_mode::Symbol = :cap     # :cap (temid0 ≥ 0, emissions ≤ ghgtarget) or :equality (temid0 free, emissions = ghgtarget)
end

# ---------------------------------------------------------------------------------------------
# variables

"Create (or return) the container for variable group `name`."
group!(M::MModel, name::Symbol) = get!(M.v, name, Dict{Any, VariableRef}())

"""
    var!(M, name, key; start, lb = -Inf, ub = Inf, fixed = false)

Create a scalar JuMP variable belonging to group `name` with index `key`, start value `start`.
"""
function var!(M::MModel, name::Symbol, key; start::Real, lb::Real = -Inf, ub::Real = Inf, fixed::Bool = false)
    g = group!(M, name)
    haskey(g, key) && error("variable $name[$key] already exists")
    v = @variable(M.m, base_name = string(name, "[", _keystr(key), "]"))
    set_start_value(v, start)
    isfinite(lb) && set_lower_bound(v, lb)
    isfinite(ub) && set_upper_bound(v, ub)
    fixed && fix(v, start; force = true)
    g[key] = v
    return v
end
_keystr(k::Tuple) = join(k, ",")
_keystr(k) = string(k)

"Variable accessor: `V(M, :xfac, (\"va\", \"a-pdr\"))`, `V(M, :gdpmp)` for scalars."
V(M::MModel, name::Symbol, key) = M.v[name][key]
V(M::MModel, name::Symbol) = M.v[name][()]
hasv(M::MModel, name::Symbol, key) = haskey(M.v, name) && haskey(M.v[name], key)

"Register equation `expr = 0` paired with `var`."
function eq!(M::MModel, name::AbstractString, expr, var::VariableRef)
    haskey(M.eqof, var) && error("variable $(JuMP.name(var)) already paired with equation $(M.eqof[var]) (new: $name)")
    push!(M.eqs, Equation(String(name), expr, var))
    M.eqof[var] = String(name)
    if M.mode == :mcp
        @constraint(M.m, expr ⟂ var)
    elseif M.mode == :nlp
        is_fixed(var) || @constraint(M.m, expr == 0)
    else
        error("unknown mode $(M.mode)")
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# build

"""
    build_model(C::Calib; mode = :mcp, closure = Closure(), power = PowerLink()) -> MModel

Build the static model at the benchmark. `mode` is `:mcp` (PATH, complementarity pairs) or
`:nlp` (Ipopt feasibility problem). `power` adds the options that link the model to a power-system
model (`PowerLink`, docs/power-link.md); the default adds none.
"""
function build_model(C::Calib; mode::Symbol = :mcp, closure::Closure = Closure(), power::PowerLink = PowerLink())
    m = Model()
    M = MModel(C, m, Dict{Symbol, Dict{Any, VariableRef}}(), Equation[], Dict{VariableRef, String}(), mode, C.year0,
               Dict{VariableRef, Float64}(), power)
    add_variables!(M, closure)
    add_emission_variables!(M, closure)
    add_power_variables!(M)
    for v in all_variables(m); M.lastsol[v] = start_value(v); end
    add_production!(M)
    add_supply!(M)
    add_trade!(M)
    add_demand!(M)
    add_income!(M)
    add_factors!(M)
    add_macro!(M)
    add_emissions!(M)
    add_power!(M)
    mode == :nlp && @objective(m, Min, 0)
    return M
end

"""
    apply_closure!(M, closure)

Switch closure by fixing/unfixing instrument variables (MCP mode only; rebuild in NLP mode).
"""
function apply_closure!(M::MModel, closure::Closure)
    swap!(v, free) = free ? (is_fixed(v) && unfix(v)) : (is_fixed(v) || fix(v, start_value(v); force = true))
    swap!(V(M, :chil), closure.gdp_target)
    swap!(V(M, :tdr), closure.govbal_target)
    if hasemi(M.C)
        set_ghg_ceiling!(M, closure.ghg_ceiling; mode = closure.ceiling_mode)
    elseif closure.ghg_ceiling
        error("ghg_ceiling closure requires emission data (calibrate_emissions!)")
    end
    return M
end

"Current level of a variable: solutions are copied into the start values after every solve."
value_or_start(v::VariableRef) = start_value(v)

"Fix a variable to `x` and make `x` its level (start value)."
setfix!(v::VariableRef, x::Real) = (fix(v, x; force = true); set_start_value(v, x); v)
setfix!(M::MModel, name::Symbol, key, x::Real) = setfix!(V(M, name, key), x)
setfix!(M::MModel, name::Symbol, x::Real) = setfix!(V(M, name), x)

# ---------------------------------------------------------------------------------------------
# diagnostics

"Evaluate every registered equation at the start values (or current solution with `f = value`)."
function residuals(M::MModel; f = start_value)
    names = String[]; res = Float64[]; vars = String[]; fixedflag = Bool[]
    for e in M.eqs
        push!(names, e.name)
        push!(res, JuMP.value(f, e.expr))
        push!(vars, JuMP.name(e.var)); push!(fixedflag, is_fixed(e.var))
    end
    return DataFrame(equation = names, residual = res, variable = vars, var_fixed = fixedflag)
end

"Largest residual among active equations (paired variable not fixed)."
function max_residual(M::MModel; f = start_value)
    df = residuals(M; f)
    act = df[.!df.var_fixed, :]
    k = argmax(abs.(act.residual))
    return act.residual[k], act.equation[k]
end

"Count free variables and active equations; error if the MCP is not square."
function check_square(M::MModel; verbose = true)
    allvars = all_variables(M.m)
    free = [v for v in allvars if !is_fixed(v)]
    active = [e for e in M.eqs if !is_fixed(e.var)]
    unpaired = [v for v in free if !haskey(M.eqof, v)]
    verbose && println("variables: $(length(allvars)) total, $(length(free)) free; equations: $(length(M.eqs)) total, $(length(active)) active; unpaired free: $(length(unpaired))")
    if !isempty(unpaired)
        println("unpaired free variables (first 20): ", JuMP.name.(unpaired[1:min(end, 20)]))
        error("model is not square")
    end
    return length(free) == length(active)
end

# ---------------------------------------------------------------------------------------------
# solve

"""
    solve!(M; solver = :path, tol = 1e-8, time_limit = 3600, output = false, continuation = true,
           max_steps = 32, kwargs...)

Solve the model in place and return the termination status (`LOCALLY_SOLVED`, `OPTIMAL` and
`ALMOST_LOCALLY_SOLVED` count as solved, here and in `run_dynamic!`). When the solver fails, a
continuation on the fixed variables moves them from the last solved point to the requested one in
2, 4, ... `max_steps` steps, together with any bound of a free variable that the last solution
violates (the carbon-price floor under an emission cap, `set_ghg_ceiling!`, when it rose since). `time_limit` (seconds) is the budget of the WHOLE call, continuation included:
every solver call gets the time that is left, and when it runs out the continuation stops and
`solve!` returns `TIME_LIMIT` (the fixed variables are back at their requested values, the start
values at the last attempt). Checks the Walras residual after every successful solve.
"""
function solve!(M::MModel; solver::Symbol = (M.mode == :mcp ? :path : :ipopt), tol::Real = 1e-8,
                time_limit::Real = 3600, output::Bool = false, ipopt_opts = Dict{String, Any}(), path_opts = Dict{String, Any}(),
                continuation::Bool = true, max_steps::Int = 32)
    deadline = time() + time_limit
    once!() = _solve_once!(M; solver, tol, time_limit = max(deadline - time(), 0.0), output, ipopt_opts, path_opts)
    st = once!()
    _ok(st) && return st
    continuation || return st
    # homotopy on the fixed variables: move from the last solved point to the requested one in steps
    fixedvars = [v for v in all_variables(M.m) if is_fixed(v)]
    target = Dict(v => fix_value(v) for v in fixedvars)
    from = Dict(v => M.lastsol[v] for v in fixedvars)
    moving = [v for v in fixedvars if abs(target[v] - from[v]) > 1e-12 * max(1.0, abs(from[v]))]
    # ... and on the bounds of free variables that cut off the last solution (a carbon-price floor
    # under an emission cap that rose since last year): from the last solved level to the bound
    cut(x, b) = abs(x - b) > 1e-12 * max(1.0, abs(b))
    lbs = [(v, M.lastsol[v], lower_bound(v)) for v in all_variables(M.m)
           if !is_fixed(v) && has_lower_bound(v) && M.lastsol[v] < lower_bound(v) && cut(M.lastsol[v], lower_bound(v))]
    ubs = [(v, M.lastsol[v], upper_bound(v)) for v in all_variables(M.m)
           if !is_fixed(v) && has_upper_bound(v) && M.lastsol[v] > upper_bound(v) && cut(M.lastsol[v], upper_bound(v))]
    bounds!(λ) = (for (v, a, b) in lbs; set_lower_bound(v, a + λ * (b - a)); end;
                  for (v, a, b) in ubs; set_upper_bound(v, a + λ * (b - a)); end)
    if isempty(moving) && isempty(lbs) && isempty(ubs)
        @warn "solve failed ($st) and no fixed variable or bound changed since the last solution; nothing to continue on"
        return st
    end
    first_st = st
    nsteps = 2
    ran_out = false
    tried = false
    while nsteps <= max_steps
        time() < deadline || (ran_out = true; break)
        tried = true
        for v in all_variables(M.m); set_start_value(v, M.lastsol[v]); end       # restart from the last solution
        for v in moving; setfix!(v, from[v]); end
        failed = false
        for k in 1:nsteps
            λ = k / nsteps
            for v in moving; setfix!(v, from[v] + λ * (target[v] - from[v])); end
            bounds!(λ)
            st = time() < deadline ? once!() : MOI.TIME_LIMIT
            if !_ok(st)
                failed = true
                ran_out = st == MOI.TIME_LIMIT
                output && println("continuation with $nsteps steps failed at step $k ($st)")
                break
            end
        end
        failed || return st
        ran_out && break
        nsteps *= 2
    end
    for v in moving; setfix!(v, target[v]); end
    bounds!(1.0)
    if ran_out
        @warn "solve! used up its time budget of $(time_limit) s (first attempt: $first_st; " *
              (tried ? "the continuation stopped at $nsteps steps)" : "no time left for the continuation)")
        return MOI.TIME_LIMIT
    end
    @warn "continuation failed after $max_steps steps"
    return st
end

_ok(st) = st in (MOI.LOCALLY_SOLVED, MOI.OPTIMAL, MOI.ALMOST_LOCALLY_SOLVED)

function _solve_once!(M::MModel; solver, tol, time_limit, output, ipopt_opts, path_opts)
    m = M.m
    if solver == :path
        M.mode == :mcp || error("PATH requires an MCP model (mode = :mcp)")
        PATHSolver.c_api_License_SetString(get(ENV, "PATH_LICENSE_STRING", PATH_COURTESY_LICENSE))
        set_optimizer(m, PATHSolver.Optimizer)
        set_optimizer_attribute(m, "convergence_tolerance", tol)
        set_optimizer_attribute(m, "time_limit", time_limit)
        set_optimizer_attribute(m, "output", output ? "yes" : "no")
        for (k, val) in path_opts; set_optimizer_attribute(m, k, val); end
    elseif solver == :ipopt
        M.mode == :nlp || error("Ipopt requires an NLP model (mode = :nlp)")
        set_optimizer(m, Ipopt.Optimizer)
        set_optimizer_attribute(m, "tol", tol)
        set_optimizer_attribute(m, "max_iter", 3000)
        set_optimizer_attribute(m, "max_wall_time", Float64(time_limit))
        set_optimizer_attribute(m, "print_level", output ? 5 : 0)
        for (k, val) in ipopt_opts; set_optimizer_attribute(m, k, val); end
    else
        error("unknown solver $solver")
    end
    check_square(M; verbose = output)
    optimize!(m)
    st = termination_status(m)
    if _ok(st)
        w = value(V(M, :walras)); g = value(V(M, :gdpmp))
        abs(w) > 1e-4 * g && @warn "Walras residual $w exceeds 0.01% of GDP $g"
        warmstart!(M)
        for v in all_variables(m); M.lastsol[v] = start_value(v); end
    else
        output && @warn "solve ended with status $st"
    end
    return st
end

"Copy the current solution into the start values (warm start for the next period)."
function warmstart!(M::MModel)
    vars = [v for v in all_variables(M.m) if !is_fixed(v)]
    vals = value.(vars)                       # query everything before modifying the model
    for (v, x) in zip(vars, vals)
        set_start_value(v, x)
    end
    return M
end

"Current level of a variable, e.g. `level(M, :gdpmp)` or `level(M, :xm, \"c-mvh\")`."
level(M::MModel, name::Symbol, key) = start_value(V(M, name, key))
level(M::MModel, name::Symbol) = start_value(V(M, name))

"Value of variable group as a Dict (solution if available, else start values)."
function values(M::MModel, name::Symbol)
    g = M.v[name]
    return Dict(k => value_or_start(v) for (k, v) in g)
end
