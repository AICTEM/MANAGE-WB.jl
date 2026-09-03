# Nesting specifications read from the bridge file: production nests (`pnest`), final-demand
# bundles (`mapK`) and factor-market nests (`fmNest`). These are the raw specifications; the
# pruned, calibrated trees used by the model are built in calibration.jl.

"Specification of a CES/CET nesting: parent nests with elasticities and child→parent shares."
struct NestSpec
    parents::Vector{String}
    sigma::Dict{String, Float64}
    additive::Dict{String, Bool}
    shares::Dict{Tuple{String, String}, Float64}   # (child, parent) => share of the child's flow in that parent
end

_isnum(v) = v isa Number

# ---------------------------------------------------------------------------------------------
# Production nesting

"""
    pnest_spec(b::Bridge, a::AbstractString; sigma_override = Dict()) -> NestSpec

Production nesting for activity `a`: default rows labelled `all` are replaced, child by child, by
rows labelled with the activity. `sigma_override` maps nest → elasticity (from `actPar`).
"""
function pnest_spec(b::Bridge, a::AbstractString; sigma_override::AbstractDict = Dict{String, Float64}())
    t = b.pars["pnest"]; se = b.pars["subselas"]
    parents = String[p for p in t.colkeys]
    sigma = Dict{String, Float64}(); additive = Dict{String, Bool}()
    for p in parents
        v = se["subselas", p]
        sigma[p] = haskey(sigma_override, p) ? sigma_override[p] : (_isnum(v) ? Float64(v) : 0.0)
        av = se["additive", p]
        additive[p] = _isnum(av) && av != 0
    end
    specific = Set(child for (act, child) in t.rowkeys if act == a)
    shares = Dict{Tuple{String, String}, Float64}()
    for (ri, (act, child)) in enumerate(t.rowkeys)
        act == a || (act == "all" && !(child in specific)) || continue
        for (ci, p) in enumerate(parents)
            v = t.vals[ri, ci]
            (_isnum(v) && v != 0) || continue
            shares[(child, p)] = get(shares, (child, p), 0.0) + Float64(v)
        end
    end
    return NestSpec(parents, sigma, additive, shares)
end

"Activity-specific elasticity overrides from `actPar` (columns (nest, \"old\") or (nest, \"\"))."
function actpar_sigma(b::Bridge, a::AbstractString, nests)
    t = get(b.pars, "actpar", nothing)
    out = Dict{String, Float64}()
    t === nothing && return out
    for n in nests
        for key in ((n, "old"), (n, ""), n)
            v = t[a, key]
            if _isnum(v)
                out[n] = Float64(v); break
            end
        end
    end
    return out
end

"Any `actPar` scalar column for activity `a` (e.g. `depr`, `physprod`), with default."
function actpar(b::Bridge, a::AbstractString, col::AbstractString, default)
    t = get(b.pars, "actpar", nothing)
    t === nothing && return default
    for key in ((col, ""), col, (col, "old"))
        v = t[a, key]
        _isnum(v) && return Float64(v)
    end
    return default
end

"Commodity parameter from `comPar` with default (`sigmas0`, `sigmam0`, `omegax0`, `omegam0`, `etae0`, ...)."
function compar(b::Bridge, i::AbstractString, col::AbstractString, default)
    t = get(b.pars, "compar", nothing)
    t === nothing && return default
    v = t[i, col]
    return _isnum(v) ? Float64(v) : default
end

# ---------------------------------------------------------------------------------------------
# Final demand nesting

"""
    knest_spec(b::Bridge) -> NestSpec

Final-demand bundle nesting from `mapK` (child rows: commodities or bundles; parent columns:
bundles; entries: shares) with bundle elasticities from `sigmacNest0`.
"""
function knest_spec(b::Bridge)
    t = b.pars["mapknestshr"]; sg = b.pars["sigmacnest0"]
    parents = String[p for p in t.colkeys]
    sigma = Dict{String, Float64}(); additive = Dict{String, Bool}()
    for p in parents
        v = sg["value", p]
        sigma[p] = _isnum(v) ? Float64(v) : 1.0
        additive[p] = false
    end
    shares = Dict{Tuple{String, String}, Float64}()
    for (ri, child) in enumerate(t.rowkeys), (ci, p) in enumerate(parents)
        v = t.vals[ri, ci]
        (_isnum(v) && v != 0) || continue
        shares[(child, p)] = get(shares, (child, p), 0.0) + Float64(v)
    end
    return NestSpec(parents, sigma, additive, shares)
end

"Top-level bundles: parents that never appear as a child."
function top_bundles(sp::NestSpec)
    children = Set(c for (c, _) in keys(sp.shares))
    return [p for p in sp.parents if !(p in children)]
end

# ---------------------------------------------------------------------------------------------
# Factor market nesting

"Factor-market nesting: nests with CET elasticities and membership rows (activities or nests)."
struct FmSpec
    nests::Vector{String}
    omega::Dict{String, Float64}       # CET elasticity: Inf = mobile, 0 = immobile, finite = sluggish
    additive::Dict{String, Bool}
    supelas::Dict{String, Float64}     # top-level supply elasticity (0 = fixed)
    members::Dict{String, Vector{Tuple{String, Float64}}}   # nest => [(member label, entry)]
end

function fmnest_spec(b::Bridge)
    t = b.pars["fmnest"]; pp = b.pars["fmnestpar"]
    nests = String[n for n in t.colkeys]
    omega = Dict{String, Float64}(); additive = Dict{String, Bool}(); supelas = Dict{String, Float64}()
    members = Dict{String, Vector{Tuple{String, Float64}}}()
    for n in nests
        v = pp["omegacet", n]; omega[n] = _isnum(v) ? Float64(v) : Inf
        av = pp["additive", n]; additive[n] = _isnum(av) && av != 0
        sv = pp["factsupelas", n]; supelas[n] = _isnum(sv) ? Float64(sv) : 0.0
        members[n] = Tuple{String, Float64}[]
    end
    for (ri, lab) in enumerate(t.rowkeys), (ci, n) in enumerate(nests)
        v = t.vals[ri, ci]
        (_isnum(v) && v != 0) || continue
        push!(members[n], (lab, Float64(v)))
    end
    return FmSpec(nests, omega, additive, supelas, members)
end
