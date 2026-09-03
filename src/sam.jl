# Social accounting matrix: proto → model aggregation, scaling, balance checks, labelled access,
# and the derivation of the model sets from the account labels (mirrors the prefix scan in
# `inc/Base.inc`).

struct SAM
    labels::Vector{String}
    idx::Dict{String, Int}
    M::Matrix{Float64}
    scale::Float64          # multiplier applied to the raw SAM (defPar `inscale`)
end

"Flow from column account `c` to row account `r` (receiver = row, payer = column); 0 when absent."
function Base.getindex(s::SAM, r::AbstractString, c::AbstractString)
    ri = get(s.idx, r, 0); ci = get(s.idx, c, 0)
    (ri == 0 || ci == 0) && return 0.0
    return s.M[ri, ci]
end
rowsum(s::SAM, r::AbstractString) = haskey(s.idx, r) ? sum(@view s.M[s.idx[r], :]) : 0.0
colsum(s::SAM, c::AbstractString) = haskey(s.idx, c) ? sum(@view s.M[:, s.idx[c]]) : 0.0
"What column account `c` pays to the row accounts `rows`: Σ_{r∈rows} s[r, c]."
pay(s::SAM, rows, c::AbstractString) = sum(s[r, c] for r in rows; init = 0.0)
"What row account `r` receives from the column accounts `cols`: Σ_{c∈cols} s[r, c]."
recv(s::SAM, r::AbstractString, cols) = sum(s[r, c] for c in cols; init = 0.0)

"""
    aggregate_sam(b::Bridge; scale = defpar(b, "inscale", 1.0)) -> SAM

Aggregate the proto SAM (`SAM0`, accounts suffixed `_0`) to model accounts with the `mapis` map,
multiply by `scale`, and check that the result is balanced.
"""
function aggregate_sam(b::Bridge; scale::Float64 = defpar(b, "inscale", 1.0), cutoff::Real = 1e-8)
    t = b.pars["sam0"]
    map0 = Dict{String, String}(p for p in b.maps["mapis"])
    labels = String[]
    for l0 in t.rowkeys
        l = get(map0, l0, nothing)
        l === nothing && error("SAM account '$l0' has no entry in mapis")
        l in labels || push!(labels, l)
    end
    idx = Dict(l => k for (k, l) in enumerate(labels))
    n = length(labels)
    M = zeros(n, n)
    cidx = Dict(c => k for (k, c) in enumerate(t.colkeys))
    for (ri, r0) in enumerate(t.rowkeys), (ci, c0) in enumerate(t.colkeys)
        v = t.vals[ri, ci]
        (v === missing || !(v isa Number) || v == 0) && continue
        M[idx[map0[r0]], idx[map0[c0]]] += v
    end
    M .*= scale
    s = SAM(labels, idx, M, scale)
    imb = maximum(abs.(vec(sum(M, dims = 2)) .- vec(sum(M, dims = 1))))
    tot = maximum(abs.(vec(sum(M, dims = 2))))
    imb / tot > 1e-6 && @warn "aggregated SAM is not balanced: max |row-col| = $imb (max account total $tot)"
    cutoff > 0 && clean_sam!(s; cutoff)
    return s
end

"""
    clean_sam!(s::SAM; cutoff = 1e-8)

Zero every cell smaller than `cutoff` times the smaller of its row and column totals: placeholder
flows such as 1e-9 make the corresponding prices numerically undetermined. No rebalancing is done;
the imbalance introduced is below `cutoff` relative to the account totals. Returns the number of
cells removed.
"""
function clean_sam!(s::SAM; cutoff::Real = 1e-8)
    M = s.M; n = size(M, 1)
    rs = vec(sum(M, dims = 2)); cs = vec(sum(M, dims = 1))
    k = 0
    for i in 1:n, j in 1:n
        v = M[i, j]
        if v != 0 && abs(v) < cutoff * min(abs(rs[i]), abs(cs[j]))     # negligible for both accounts
            M[i, j] = 0.0; k += 1
        end
    end
    return k
end

"Accounts whose total flow exceeds `tol` times the largest account total."
function active_accounts(s::SAM; tol = 1e-9)
    tot = vec(sum(abs, s.M, dims = 2)) .+ vec(sum(abs, s.M, dims = 1))
    return [l for (k, l) in enumerate(s.labels) if tot[k] > tol * maximum(tot)]
end

# ---------------------------------------------------------------------------------------------
# Model sets

Base.@kwdef mutable struct ModelSets
    is::Vector{String} = String[]        # active model SAM accounts
    a::Vector{String} = String[]         # activities with positive output
    i::Vector{String} = String[]         # commodities with any flow
    mg::Vector{String} = String[]        # trade and transport margin accounts (m-)
    fp::Vector{String} = String[]        # factors with nonzero payments
    l::Vector{String} = String[]
    cap::Vector{String} = String[]
    lnd::Vector{String} = String[]
    natres::Vector{String} = String[]
    ofp::Vector{String} = String[]       # other factors (e.g. water)
    h::Vector{String} = String[]
    gov::String = ""
    entr::Vector{String} = String[]
    inv::String = ""
    ginv::Vector{String} = String[]
    row::String = ""
    debt::Vector{String} = String[]
    tax::Vector{String} = String[]       # all tax accounts
    taxtype::Dict{String, String} = Dict{String, String}()   # tax account => dtx|ptx|stx|mtx|etx|vat|ftx|psb|ssb|ctx
    ftax::Dict{String, String} = Dict{String, String}()      # factor => its factor-tax account
    e::Vector{String} = String[]         # energy commodities
    aagr::Dict{String, Vector{String}} = Dict{String, Vector{String}}()   # activity aggregates
    desc::Dict{String, String} = Dict{String, String}()
end

"Institutions (households, government, enterprises, rest of world)."
inst(S::ModelSets) = vcat(S.h, [S.gov], S.entr, [S.row])
"Domestic institutions."
dinst(S::ModelSets) = vcat(S.h, [S.gov], S.entr)
"Final demand agents (households, government, investment accounts)."
fd(S::ModelSets) = vcat(S.h, [S.gov, S.inv], S.ginv)
"Other (non-household) final demand agents."
ofd(S::ModelSets) = vcat([S.gov, S.inv], S.ginv)
"Armington agents: activities plus final demanders."
aa(S::ModelSets) = vcat(S.a, fd(S))

"""
    model_sets(b::Bridge, s::SAM) -> ModelSets

Derive the model sets from the aggregated SAM's account labels (prefix conventions `a-`, `c-`,
`m-`, `f-`, `h-`, `g-`, `e-`, `i-`, `t-`, `w-`) and the bridge subsets (`l`, `cap`, `lnd`, `natres`,
`e`, `inv`, `ginv`, `row`, `debt`, `maptax`, `mapaagr`).
"""
function model_sets(b::Bridge, s::SAM)
    S = ModelSets()
    act = active_accounts(s)
    S.is = act
    pre(p) = [l for l in act if startswith(l, p)]
    S.a = [l for l in pre("a-") if colsum(s, l) > 0]
    S.i = pre("c-"); S.mg = pre("m-")
    fac = pre("f-")
    S.fp = [f for f in fac if any(a -> s[f, a] != 0, S.a)]
    inset(name) = Set(get(b.sets, name, String[]))
    S.l = [f for f in S.fp if f in inset("l")]
    S.cap = [f for f in S.fp if f in inset("cap")]
    S.lnd = [f for f in S.fp if f in inset("lnd")]
    S.natres = [f for f in S.fp if f in inset("natres")]
    S.ofp = [f for f in S.fp if !(f in S.l || f in S.cap || f in S.lnd || f in S.natres)]
    length(S.cap) == 1 || @warn "model expects exactly one capital account, found $(S.cap)"
    S.h = pre("h-")
    g = pre("g-"); length(g) == 1 || error("expected one government account, found $g")
    S.gov = g[1]
    S.entr = pre("e-")
    invs = [l for l in act if l in inset("inv")]
    isempty(invs) && (invs = pre("i-"))
    length(invs) >= 1 || error("no investment account found")
    S.inv = first(invs)
    S.ginv = [l for l in act if l in inset("ginv") && l != S.inv]
    r = [l for l in act if l in inset("row")]; isempty(r) && (r = pre("w-"))
    length(r) == 1 || error("expected one rest-of-world account, found $r")
    S.row = r[1]
    S.debt = [l for l in act if l in inset("debt")]
    S.tax = pre("t-")
    for (typ, acc) in get(b.maps, "maptax", Tuple{String, String}[])
        acc == "na" && continue
        S.taxtype[acc] = typ
    end
    for f in S.fp
        tacc = "t-" * f[3:end]
        if tacc in S.tax
            S.ftax[f] = tacc; S.taxtype[tacc] = "ftx"
        end
    end
    for tacc in S.tax
        haskey(S.taxtype, tacc) || @warn "tax account $tacc has no type (maptax) and is not a factor tax; ignored"
    end
    S.e = [c for c in S.i if c in inset("e")]
    for (agg, a) in get(b.maps, "mapaagr", Tuple{String, String}[])
        a in S.a && push!(get!(S.aagr, agg, String[]), a)
    end
    S.desc = get(b.descr, "is", Dict{String, String}())
    return S
end

function Base.show(io::IO, S::ModelSets)
    print(io, "ModelSets(", length(S.a), " activities, ", length(S.i), " commodities, ", length(S.fp),
          " factors [l=", length(S.l), " cap=", length(S.cap), " lnd=", length(S.lnd), " natres=", length(S.natres),
          " other=", length(S.ofp), "], ", length(S.h), " households, ", length(S.tax), " tax accounts)")
end
