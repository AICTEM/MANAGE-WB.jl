# Benchmark calibration: nest trees pruned to nonzero SAM flows, share parameters, tax rates,
# institutional flows, and the initial values of every model variable (all at base-year prices).
#
# Conventions (following inc/cal/inical.inc): market prices of activities `pp`, commodity supply
# prices `ps`, `pd`, `pe`, world prices, factor prices and all CES/CET aggregate prices equal 1 in the
# benchmark. Purchaser prices `paf = (1 + tpaf) pa` and factor user costs `1 + tfac` differ from 1.
# For a normal CES nest the aggregate quantity is the benchmark value (price 1); for an additive
# (volume-preserving) nest the aggregate quantity is the sum of child quantities.

const SIGMA_ONE_NUDGE = 1 - 1e-4

_fixsigma(σ) = (isfinite(σ) && abs(σ - 1) < 1e-6) ? SIGMA_ONE_NUDGE : σ

"""
A calibrated nesting tree. Leaves carry benchmark quantities and prices; every internal node has an
elasticity, an additive flag, and calibrated share parameters for each child→parent edge.
"""
struct Tree
    top::String
    nodes::Vector{String}                       # all nodes, children before parents
    leaves::Vector{String}
    parents::Vector{String}                     # internal nodes, children before parents
    children::Dict{String, Vector{String}}
    parentsof::Dict{String, Vector{String}}
    q::Dict{String, Float64}                    # benchmark quantity of a node
    p::Dict{String, Float64}                    # benchmark price of a node
    flow::Dict{Tuple{String, String}, Float64}  # benchmark quantity of child flowing into parent
    alpha::Dict{Tuple{String, String}, Float64} # calibrated share parameter (child, parent)
    sigma::Dict{String, Float64}
    additive::Dict{String, Bool}
end

nleaves(t::Tree) = length(t.leaves)

"""
    build_tree(spec, leafq, leafp; top = "f-top", cet = false, name = "")

Build a calibrated tree from a nesting specification and the benchmark leaf quantities/prices.
Parents without active children are pruned. With `cet = true` the tree is a CET supply tree:
shares are `flow/q_parent` and aggregates are volume sums (all benchmark prices are 1).
"""
function build_tree(spec::NestSpec, leafq::AbstractDict, leafp::AbstractDict; top::AbstractString = "f-top",
                    cet::Bool = false, name::AbstractString = "", topprice::Real = 1.0)
    leaves = [l for (l, v) in leafq if v > 0]
    isempty(leaves) && error("tree $name: no active leaves")
    parents_all = spec.parents
    childrows = Dict{String, Vector{Tuple{String, Float64}}}()      # parent => [(child, share)]
    for ((c, p), sh) in spec.shares
        sh > 0 || continue
        push!(get!(childrows, p, Tuple{String, Float64}[]), (c, sh))
    end
    q = Dict{String, Float64}(); p = Dict{String, Float64}(); flow = Dict{Tuple{String, String}, Float64}()
    children = Dict{String, Vector{String}}()
    visiting = Set{String}()
    function value!(n)
        haskey(q, n) && return q[n] * p[n]
        if haskey(leafq, n)
            q[n] = leafq[n]; p[n] = leafp[n]
            return q[n] * p[n]
        end
        n in parents_all || return 0.0
        n in visiting && error("tree $name: cycle at nest $n")
        push!(visiting, n)
        V = 0.0; Q = 0.0; kids = String[]
        for (c, sh) in get(childrows, n, Tuple{String, Float64}[])
            vc = value!(c)
            vc > 0 || continue
            fq = sh * q[c]
            flow[(c, n)] = fq; V += sh * vc; Q += fq
            push!(kids, c)
        end
        delete!(visiting, n)
        if V <= 0
            q[n] = 0.0; p[n] = 1.0
            return 0.0
        end
        children[n] = kids
        if cet || spec.additive[n]
            q[n] = Q; p[n] = V / Q
        else
            q[n] = V; p[n] = 1.0
        end
        return V
    end
    Vtop = value!(top)
    Vtop > 0 || error("tree $name: top nest $top has no value")
    if topprice != 1.0 && !(cet || spec.additive[top])   # top measured at price `topprice` (e.g. unit cost px)
        p[top] = topprice; q[top] = Vtop / topprice
    end
    # topological order from the top
    order = String[]; seen = Set{String}()
    function visit(n)
        n in seen && return
        push!(seen, n)
        for c in get(children, n, String[]); visit(c); end
        push!(order, n)
    end
    visit(top)
    activeleaves = [n for n in order if haskey(leafq, n)]
    for l in leaves
        l in seen || error("tree $name: leaf $l (value $(leafq[l]*leafp[l])) is not connected to $top")
    end
    parents = [n for n in order if haskey(children, n)]
    parentsof = Dict{String, Vector{String}}()
    for pn in parents, c in children[pn]
        push!(get!(parentsof, c, String[]), pn)
    end
    # leaf coverage: shares of a leaf over its active parents should sum to one
    for l in activeleaves
        tot = sum(flow[(l, pn)] for pn in parentsof[l]) / q[l]
        abs(tot - 1) > 1e-6 && @warn "tree $name: shares of $l over active parents sum to $tot"
    end
    sigma = Dict{String, Float64}(); additive = Dict{String, Bool}(); alpha = Dict{Tuple{String, String}, Float64}()
    for pn in parents
        σ = _fixsigma(spec.sigma[pn]); sigma[pn] = σ; additive[pn] = cet ? spec.additive[pn] : spec.additive[pn]
        for c in children[pn]
            f = flow[(c, pn)]
            if cet
                alpha[(c, pn)] = f / q[pn]                                     # all prices 1
            elseif additive[pn]
                alpha[(c, pn)] = (f / q[pn]) * p[c]^σ                           # pInd = 1
            else
                alpha[(c, pn)] = (f / q[pn]) * (p[c] / p[pn])^σ                 # p_parent = 1
            end
        end
    end
    return Tree(String(top), order, activeleaves, parents, children, parentsof, q, p, flow, alpha, sigma, additive)
end

# ---------------------------------------------------------------------------------------------

"Benchmark database for the model."
Base.@kwdef mutable struct Calib
    S::ModelSets
    sam::SAM
    year0::Int = 2017
    # production
    ptree::Dict{String, Tree} = Dict()
    xp0::Dict{String, Float64} = Dict()          # activity output (market value at pp = 1)
    px0::Dict{String, Float64} = Dict()          # unit cost
    tprd::Dict{String, Float64} = Dict()
    tpsb::Dict{String, Float64} = Dict()
    tfac::Dict{Tuple{String, String}, Float64} = Dict()   # (a, fp)
    xfac0::Dict{Tuple{String, String}, Float64} = Dict()  # (fp, a) factor use
    # make matrix and commodity supply
    x0::Dict{Tuple{String, String}, Float64} = Dict()     # (a, i)
    ap::Dict{Tuple{String, String}, Float64} = Dict()
    as::Dict{Tuple{String, String}, Float64} = Dict()
    omegap::Dict{String, Float64} = Dict()
    sigmas::Dict{String, Float64} = Dict()
    xs0::Dict{String, Float64} = Dict()
    # trade
    xm0::Dict{String, Float64} = Dict(); xe0::Dict{String, Float64} = Dict(); xd0::Dict{String, Float64} = Dict()
    timp::Dict{String, Float64} = Dict(); texp::Dict{String, Float64} = Dict(); tpaf::Dict{String, Float64} = Dict()
    sigmam::Dict{String, Float64} = Dict(); omegax::Dict{String, Float64} = Dict()
    etae::Dict{String, Float64} = Dict(); omegam::Dict{String, Float64} = Dict()
    ad::Dict{String, Float64} = Dict(); am::Dict{String, Float64} = Dict()
    gd::Dict{String, Float64} = Dict(); ge::Dict{String, Float64} = Dict()
    pa0::Dict{String, Float64} = Dict(); pma0::Dict{String, Float64} = Dict(); pwe0::Dict{String, Float64} = Dict()
    xat0::Dict{String, Float64} = Dict()
    iimp::Vector{String} = String[]; iexp::Vector{String} = String[]; idom::Vector{String} = String[]
    iact::Vector{String} = String[]; iarm::Vector{String} = String[]
    # demand
    xa0::Dict{Tuple{String, String}, Float64} = Dict()    # (i, aa)
    ktree::Dict{String, Tree} = Dict()                    # per final demander
    ktop::Dict{String, Vector{String}} = Dict()           # top bundles per final demander
    sigmaf::Dict{String, Float64} = Dict()
    akf::Dict{Tuple{String, String}, Float64} = Dict()    # (oa, k) top-level share / CDE scale
    bh::Dict{Tuple{String, String}, Float64} = Dict()     # CDE substitution parameter
    eh::Dict{Tuple{String, String}, Float64} = Dict()     # CDE expansion parameter
    xfd0::Dict{String, Float64} = Dict(); yf0::Dict{String, Float64} = Dict()
    pop0::Dict{String, Float64} = Dict()                  # household population
    poptot0::Float64 = 1.0
    # income
    facty0::Dict{String, Float64} = Dict()
    chifac::Dict{Tuple{String, String}, Float64} = Dict() # (inst, fp)
    yh0::Dict{String, Float64} = Dict(); tpit::Dict{String, Float64} = Dict()
    chitottr::Dict{String, Float64} = Dict()              # inst => share of income (h: yh, entr: n/a, gov: GDP)
    asav::Dict{String, Float64} = Dict(); savh0::Dict{String, Float64} = Dict()
    transfers0::Dict{Tuple{String, String}, Float64} = Dict()   # (receiver, payer) domestic
    chitr::Dict{Tuple{String, String}, Float64} = Dict()        # (receiver, payer)
    rowtransfers0::Dict{String, Float64} = Dict()         # from ROW to inst (foreign currency)
    debtpay0::Dict{String, Float64} = Dict()              # government debt service received by inst (incl. row)
    entry0::Dict{String, Float64} = Dict(); tcit::Dict{String, Float64} = Dict()
    asaventr::Dict{String, Float64} = Dict(); saventr0::Dict{String, Float64} = Dict()
    ygov0::Float64 = 0.0; govbal0::Float64 = 0.0; debtnew0::Float64 = 0.0
    savf0::Float64 = 0.0; savfgdp0::Float64 = 0.0
    gdp0::Float64 = 0.0
    # factor markets
    fmtree::Dict{String, Tree} = Dict()
    fmomega::Dict{Tuple{String, String}, Float64} = Dict()      # (fp, node) CET elasticity
    fmadditive::Dict{Tuple{String, String}, Bool} = Dict()
    supelas::Dict{String, Float64} = Dict()                     # top-level supply elasticity
    epsfma::Dict{Tuple{String, String}, Float64} = Dict()       # immobile activity-specific supply elasticity
    # capital and dynamics
    kaps0::Float64 = 0.0; kstock0::Float64 = 0.0; ror0::Float64 = 1.0
    depra::Dict{String, Float64} = Dict(); depr0::Float64 = 0.04; phipcinv::Float64 = 0.75
    debtstk0::Dict{String, Float64} = Dict(); debtint::Dict{String, Float64} = Dict(); rdebt::Dict{String, Float64} = Dict()
    # emissions (Mt CO2e; empty unless `calibrate_emissions!` was called)
    em::Vector{String} = String[]
    emicomm0::Dict{Tuple{String, String, String}, Float64} = Dict()   # (em, i, aa) commodity-use emissions
    emifact0::Dict{Tuple{String, String, String}, Float64} = Dict()   # (em, fp, a) factor-use emissions
    emixp0::Dict{Tuple{String, String}, Float64} = Dict()             # (em, a) output-linked emissions
    rhoemi::Dict{Tuple{String, String, String}, Float64} = Dict()     # emissions per unit of xa
    rhoemifac::Dict{Tuple{String, String, String}, Float64} = Dict()  # per unit of xfac
    rhoemixp::Dict{Tuple{String, String}, Float64} = Dict()           # per unit of xp
    emitot0::Dict{String, Float64} = Dict()
    emiflag::Set{Tuple{String, String}} = Set()                       # (em, aa) with emissions
    ghg0::Float64 = 0.0
    misc::Dict{String, Any} = Dict()
end

_pos(x) = x > 0 ? x : 0.0

"""
    calibrate(b::Bridge; sam = aggregate_sam(b), S = model_sets(b, sam), pop = nothing) -> Calib

Calibrate the benchmark database from the bridge file. `pop` (optional) is the total population
in the base year in the units used for per-capita income (defaults to 1).
"""
function calibrate(b::Bridge; sam::SAM = aggregate_sam(b), S::ModelSets = model_sets(b, sam), pop = nothing)
    C = Calib(S = S, sam = sam)
    yr = get(b.sets, "baseyear", String[])
    isempty(yr) || (C.year0 = parse(Int, yr[1]))
    A = S.a; I = S.i; FP = S.fp; H = S.h; FD = fd(S); AA = aa(S); INST = inst(S); DINST = dinst(S)
    taxacc(typ) = [t for t in S.tax if get(S.taxtype, t, "") == typ]
    stx = taxacc("stx"); ssb = taxacc("ssb"); ptx = taxacc("ptx"); psb = taxacc("psb"); mtx = taxacc("mtx"); etx = taxacc("etx")
    dtx = taxacc("dtx"); ctx = taxacc("ctx")

    # ---------------- commodity taxes, trade, Armington ----------------
    for i in I
        absorption = recv(sam, i, AA)                     # domestic absorption at purchaser prices
        stax = pay(sam, stx, i) + pay(sam, ssb, i)
        C.tpaf[i] = absorption - stax > 0 ? stax / (absorption - stax) : 0.0
        C.xm0[i] = sam[S.row, i]
        C.timp[i] = C.xm0[i] > 0 ? pay(sam, mtx, i) / C.xm0[i] : 0.0
        exval = sam[i, S.row]; etax = pay(sam, etx, i)
        C.xe0[i] = exval - etax                                        # producer receipts, pe = 1
        C.texp[i] = C.xe0[i] > 0 ? etax / C.xe0[i] : 0.0
        C.pwe0[i] = 1 + C.texp[i]                                      # er * pwe = pe (1 + texp)
        C.xs0[i] = pay(sam, A, i)                                      # make-matrix column: commodity pays activities (ps = 1)
        C.xd0[i] = C.xs0[i] - C.xe0[i]
        C.xd0[i] < -1e-9 * max(1.0, C.xs0[i]) && error("commodity $i: exports exceed supply")
        C.xd0[i] = _pos(C.xd0[i])
        C.pma0[i] = 1 + C.timp[i]
        C.xat0[i] = C.xd0[i] + C.xm0[i]
        C.pa0[i] = C.xat0[i] > 0 ? (C.xd0[i] + C.pma0[i] * C.xm0[i]) / C.xat0[i] : 1.0
        C.sigmam[i] = _fixsigma(compar(b, i, "sigmam0", defpar(b, "sigmam0", 5.0)))
        C.omegax[i] = compar(b, i, "omegax0", defpar(b, "omegax0", 3.0))
        C.etae[i] = compar(b, i, "etae0", defpar(b, "etae0", Inf))
        C.omegam[i] = compar(b, i, "omegam0", defpar(b, "omegam0", Inf))
        C.sigmas[i] = _fixsigma(compar(b, i, "sigmas0", defpar(b, "sigmas0", Inf)))
        # Armington shares (normal CES, pda = 1, pma, pa0)
        if C.xat0[i] > 0
            σ = C.sigmam[i]
            C.ad[i] = (C.xd0[i] / C.xat0[i]) * (1.0 / C.pa0[i])^σ
            C.am[i] = (C.xm0[i] / C.xat0[i]) * (C.pma0[i] / C.pa0[i])^σ
        end
        # CET shares (pd = pe = ps = 1)
        if C.xs0[i] > 0
            (C.xe0[i] == 0 || C.xd0[i] == 0) && (C.omegax[i] = Inf)      # one-sided supply: law of one price
            C.gd[i] = C.xd0[i] / C.xs0[i]; C.ge[i] = C.xe0[i] / C.xs0[i]
        end
        # consistency check of the commodity account: uses = supplies
        uses = absorption + exval
        supplies = C.xs0[i] + C.xm0[i] * C.pma0[i] + stax + etax
        abs(uses - supplies) > 1e-6 * max(1.0, uses) && @warn "commodity account $i does not balance: uses $uses vs supplies $supplies"
    end
    C.iimp = [i for i in I if C.xm0[i] > 0]; C.iexp = [i for i in I if C.xe0[i] > 0]
    C.idom = [i for i in I if C.xd0[i] > 0]; C.iact = [i for i in I if C.xs0[i] > 0]
    C.iarm = [i for i in I if C.xat0[i] > 0]
    for i in I, ag in AA
        v = sam[i, ag]
        v > 0 && (C.xa0[(i, ag)] = v / ((1 + C.tpaf[i]) * C.pa0[i]))
    end
    for i in C.iarm
        tot = sum(get(C.xa0, (i, ag), 0.0) for ag in AA)
        abs(tot - C.xat0[i]) > 1e-6 * max(1.0, tot) && @warn "Armington demand of $i ($tot) differs from xd+xm ($(C.xat0[i]))"
    end

    # ---------------- production ----------------
    for a in A
        coltot = colsum(sam, a)
        prodtax = pay(sam, ptx, a); prodsub = pay(sam, psb, a)
        cost = coltot - prodtax - prodsub
        C.xp0[a] = coltot                     # pp = 1
        C.tprd[a] = prodtax / cost; C.tpsb[a] = prodsub / cost
        C.px0[a] = 1 / (1 + C.tprd[a] + C.tpsb[a])
        leafq = Dict{String, Float64}(); leafp = Dict{String, Float64}()
        for i in I
            v = get(C.xa0, (i, a), 0.0)
            v > 0 || continue
            leafq[i] = v; leafp[i] = (1 + C.tpaf[i]) * C.pa0[i]
        end
        for f in FP
            v = sam[f, a]
            v > 0 || continue
            C.xfac0[(f, a)] = v
            tax = haskey(S.ftax, f) ? sam[S.ftax[f], a] : 0.0
            C.tfac[(a, f)] = tax / v
            leafq[f] = v; leafp[f] = 1 + C.tfac[(a, f)]
        end
        spec = pnest_spec(b, a; sigma_override = actpar_sigma(b, a, b.pars["pnest"].colkeys))
        C.ptree[a] = build_tree(spec, leafq, leafp; top = "f-top", name = "pnest[$a]", topprice = C.px0[a])
        tv = C.ptree[a].q["f-top"] * C.ptree[a].p["f-top"]
        abs(tv - cost) > 1e-6 * max(1.0, cost) && @warn "activity $a: nest top value $tv differs from cost $cost"
        # make matrix
        outs = [i for i in I if sam[a, i] > 0]
        C.omegap[a] = actpar(b, a, "omegap0", defpar(b, "omegap0", 0.2))
        length(outs) <= 1 && (C.omegap[a] = Inf)
        for i in outs
            C.x0[(a, i)] = sam[a, i]
            C.ap[(a, i)] = sam[a, i] / coltot           # p = pp = 1
        end
    end
    for i in C.iact
        prods = [a for a in A if get(C.x0, (a, i), 0.0) > 0]
        length(prods) <= 1 && (C.sigmas[i] = Inf)
        for a in prods
            C.as[(a, i)] = C.x0[(a, i)] / C.xs0[i]        # p = ps = 1
        end
    end

    # ---------------- final demand nesting ----------------
    kspec = knest_spec(b)
    C.sigmaf["default"] = _fixsigma(defpar(b, "sigmaf0", 1.01))
    for ag in FD
        leafq = Dict{String, Float64}(); leafp = Dict{String, Float64}()
        for i in I
            v = get(C.xa0, (i, ag), 0.0)
            v > 0 || continue
            leafq[i] = v; leafp[i] = (1 + C.tpaf[i]) * C.pa0[i]
        end
        isempty(leafq) && continue
        # synthetic top over the top bundles, built by adding the bundle→"top" edges
        shares = copy(kspec.shares)
        tops = top_bundles(kspec)
        for k in tops; shares[(k, "top")] = 1.0; end
        sig = copy(kspec.sigma); add = copy(kspec.additive)
        σf = C.sigmaf["default"]
        othp = get(b.pars, "othpar", nothing)
        if othp !== nothing
            v = othp[ag, "sigmaf0"]; v isa Number && (σf = _fixsigma(Float64(v)))
        end
        sig["top"] = ag in S.h ? 1.0 : σf; add["top"] = false
        spec = NestSpec(vcat(kspec.parents, ["top"]), sig, add, shares)
        C.ktree[ag] = build_tree(spec, leafq, leafp; top = "top", name = "knest[$ag]")
        C.ktop[ag] = [k for k in tops if haskey(C.ktree[ag].children, k)]
        C.yf0[ag] = pay(sam, I, ag)
        C.xfd0[ag] = C.yf0[ag]                             # pf = 1
    end
    # other final demand: CES over top bundles
    for f in ofd(S)
        haskey(C.ktree, f) || continue
        t = C.ktree[f]
        σ = C.sigmaf["default"]
        othp = get(b.pars, "othpar", nothing)
        if othp !== nothing
            v = othp[f, "sigmaf0"]; v isa Number && (σ = _fixsigma(Float64(v)))
        end
        C.sigmaf[f] = σ
        for k in C.ktop[f]
            C.akf[(f, k)] = t.flow[(k, "top")] * t.p[k] / C.xfd0[f]   # p_k = 1, pf = 1
        end
    end

    # ---------------- institutions ----------------
    for f in FP
        C.facty0[f] = sum(get(C.xfac0, (f, a), 0.0) for a in A)
        tot = sum(sam[ins, f] for ins in INST)
        abs(tot - C.facty0[f]) > 1e-6 * max(1.0, tot) && @warn "factor $f: income $tot differs from payments $(C.facty0[f])"
        for ins in INST
            C.chifac[(ins, f)] = tot > 0 ? sam[ins, f] / tot : 0.0
        end
    end
    debtacc = S.debt
    for ins in INST
        # what the debt account pays to the institution: debt service for creditors, new borrowing for the government
        C.debtpay0[ins] = ins == S.gov ? 0.0 : sum(sam[ins, d] for d in debtacc; init = 0.0)
        C.rowtransfers0[ins] = sam[ins, S.row]
    end
    C.rowtransfers0[S.row] = 0.0
    for r in DINST, pay in DINST
        r == pay && continue
        v = sam[r, pay]
        v > 0 && (C.transfers0[(r, pay)] = v)
    end
    # transfers from domestic institutions to the rest of the world
    for pay in DINST
        v = sam[S.row, pay]
        v > 0 && (C.transfers0[(S.row, pay)] = v)
    end
    totTr = Dict{String, Float64}()
    for pay in DINST
        totTr[pay] = sum(v for ((r, p), v) in C.transfers0 if p == pay; init = 0.0)
        for r in vcat(DINST, [S.row])
            v = get(C.transfers0, (r, pay), 0.0)
            C.chitr[(r, pay)] = totTr[pay] > 0 ? v / totTr[pay] : 0.0
        end
    end
    for h in H
        C.yh0[h] = sum(sam[h, f] for f in FP) + sum(get(C.transfers0, (h, p), 0.0) for p in DINST) +
                   C.rowtransfers0[h] + C.debtpay0[h]
        C.tpit[h] = pay(sam, dtx, h) / C.yh0[h]
        C.chitottr[h] = totTr[h] / C.yh0[h]
        C.savh0[h] = sam[S.inv, h] + sum(sam[d, h] for d in debtacc; init = 0.0)
        ydsp = C.yh0[h] * (1 - C.tpit[h]) - totTr[h]
        C.asav[h] = C.savh0[h] / ydsp
        cons = ydsp - C.savh0[h]
        abs(cons - C.yf0[h]) > 1e-6 * max(1.0, cons) && @warn "household $h: income identity off by $(cons - C.yf0[h])"
    end
    for e in S.entr
        C.entry0[e] = sum(sam[e, f] for f in FP) + sum(get(C.transfers0, (e, p), 0.0) for p in DINST) +
                      C.rowtransfers0[e] + C.debtpay0[e]
        C.tcit[e] = pay(sam, vcat(dtx, ctx), e) / C.entry0[e]
        C.saventr0[e] = sam[S.inv, e] + sum(sam[d, e] for d in debtacc; init = 0.0)
        C.asaventr[e] = C.saventr0[e] / (C.entry0[e] * (1 - C.tcit[e]))
        resid = C.entry0[e] * (1 - C.tcit[e]) - C.saventr0[e]
        abs(resid - totTr[e]) > 1e-6 * max(1.0, resid) && @warn "enterprise $e: transfer residual $resid vs SAM $(totTr[e])"
    end
    # government
    g = S.gov
    taxrev = sum(sam[g, t] for t in S.tax)
    C.ygov0 = taxrev + sum(sam[g, f] for f in FP) + sum(get(C.transfers0, (g, p), 0.0) for p in DINST) + C.rowtransfers0[g]
    C.debtnew0 = sum(sam[g, d] for d in debtacc; init = 0.0)
    govservice = sum(sam[d, g] for d in debtacc; init = 0.0)
    C.govbal0 = C.ygov0 - totTr[g] - get(C.yf0, g, 0.0) - sum(get(C.yf0, gi, 0.0) for gi in S.ginv; init = 0.0) - govservice
    abs(C.govbal0 + C.debtnew0) > 1e-6 * max(1.0, abs(C.govbal0)) && @warn "government balance $(C.govbal0) differs from -new debt $(C.debtnew0)"
    C.gdp0 = sum(C.yf0[ag] for ag in FD if haskey(C.yf0, ag)) + sum(sam[i, S.row] for i in I) - sum(sam[S.row, i] for i in I)
    C.chitottr[g] = totTr[g] / C.gdp0
    C.savf0 = sam[S.inv, S.row] + sum(sam[d, S.row] for d in debtacc; init = 0.0)
    C.savfgdp0 = C.savf0 / C.gdp0
    C.misc["debtservice0"] = govservice
    inv0 = sum(C.savh0[h] for h in H) + sum(C.saventr0[e] for e in S.entr; init = 0.0) + C.govbal0 + C.savf0
    abs(inv0 - C.yf0[S.inv]) > 1e-6 * max(1.0, inv0) && @warn "savings $inv0 differ from investment $(C.yf0[S.inv])"

    # ---------------- households: population and CDE ----------------
    pscale = defpar(b, "pscale", 1.0)
    C.poptot0 = pop === nothing ? 1.0 : pop * pscale
    for h in H
        C.pop0[h] = C.poptot0 / length(H)          # equal split unless hohPar gives hpop0
        hp = get(b.pars, "hohpar", nothing)
        if hp !== nothing
            v = hp[h, ("hpop0", "")]; v isa Number && (C.pop0[h] = Float64(v) * pscale)
        end
        t = C.ktree[h]; tops = C.ktop[h]
        s = [t.flow[(k, "top")] * t.p[k] / C.yf0[h] for k in tops]
        hp = get(b.pars, "hohpar", nothing)
        inc0 = defpar(b, "incelas0", 1.0); prc0 = defpar(b, "prcelas0", -0.5)
        eta_t = [hp === nothing ? inc0 : getnum(hp, h, ("incelas0", k), inc0) for k in tops]
        eps_t = [hp === nothing ? prc0 : getnum(hp, h, ("prcelas0", k), prc0) for k in tops]
        y0 = C.yf0[h] / C.pop0[h]
        res = calibrate_cde(s, eta_t, eps_t, y0)
        for (j, k) in enumerate(tops)
            C.bh[(h, k)] = res.b[j]; C.eh[(h, k)] = res.e[j]; C.akf[(h, k)] = res.B[j]
        end
        C.misc["cde_$h"] = res
    end

    # ---------------- factor markets ----------------
    fm = fmnest_spec(b)
    for f in FP
        use = Dict(a => v for ((ff, a), v) in C.xfac0 if ff == f)
        C.supelas[f] = get(fm.supelas, f, 0.0)
        C.fmtree[f] = fm_tree(fm, f, use, C)
    end

    # ---------------- capital and dynamics ----------------
    cap = S.cap[1]
    C.kaps0 = C.facty0[cap]
    caprate = defpar(b, "capoutrate0", 3.0)
    C.kstock0 = caprate * C.gdp0
    C.ror0 = C.kaps0 / C.kstock0
    C.depr0 = defpar(b, "depr0", 0.04)
    for a in A
        C.depra[a] = actpar(b, a, "depr", C.depr0)
    end
    C.phipcinv = defpar(b, "phipcinv0", 0.75)
    scale = sam.scale
    C.debtstk0["dom"] = defpar(b, "debtstkd0", 0.0) * scale
    C.debtstk0["for"] = defpar(b, "debtstkf0", 0.0) * scale
    C.debtint["dom"] = defpar(b, "debtintd0", 0.0) / 100
    C.debtint["for"] = defpar(b, "debtintf0", 0.0) / 100
    dompay = sum(C.debtpay0[ins] for ins in vcat(H, S.entr); init = 0.0)
    C.rdebt["dom"] = C.debtstk0["dom"] > 0 ? max(0.0, (dompay - C.debtint["dom"] * C.debtstk0["dom"]) / C.debtstk0["dom"]) : 0.0
    C.rdebt["for"] = C.debtstk0["for"] > 0 ? max(0.0, (C.debtpay0[S.row] - C.debtint["for"] * C.debtstk0["for"]) / C.debtstk0["for"]) : 0.0
    return C
end

"""
    fm_tree(fm::FmSpec, fp, use, C) -> Tree

Factor-market CET tree for factor `fp`: root = the factor's column in `fmNest`, internal nodes =
nests, leaves = activities using the factor. A nest column without members takes every user of the
factor as a direct child. Users not reached by any nest are attached to the root with a warning.
"""
function fm_tree(fm::FmSpec, fp::AbstractString, use::AbstractDict, C::Calib)
    parents = String[]; sigma = Dict{String, Float64}(); additive = Dict{String, Bool}()
    shares = Dict{Tuple{String, String}, Float64}()
    covered = Set{String}()
    function expand!(node)
        push!(parents, node)
        ω = get(fm.omega, node, Inf); sigma[node] = ω; additive[node] = get(fm.additive, node, false)
        C.fmomega[(fp, node)] = ω; C.fmadditive[(fp, node)] = additive[node]
        members = get(fm.members, node, Tuple{String, Float64}[])
        if isempty(members)
            for a in keys(use)
                shares[(a, node)] = 1.0; push!(covered, a)
            end
            return
        end
        for (lab, val) in members
            if haskey(use, lab)
                shares[(lab, node)] = 1.0; push!(covered, lab)
                ω == 0 && (C.epsfma[(fp, lab)] = val)
            elseif lab in fm.nests && !(lab in parents)
                expand!(lab)
                shares[(lab, node)] = 1.0
            end
        end
    end
    root = fp in fm.nests ? fp : "fm-" * fp
    if fp in fm.nests
        expand!(fp)
    else
        push!(parents, root); sigma[root] = Inf; additive[root] = false
        C.fmomega[(fp, root)] = Inf; C.fmadditive[(fp, root)] = false
        for a in keys(use); shares[(a, root)] = 1.0; push!(covered, a); end
    end
    for a in keys(use)
        a in covered && continue
        @warn "factor $fp: activity $a not covered by fmNest; attached to $root"
        shares[(a, root)] = 1.0
        if sigma[root] == 0                                # immobile root: activity-specific supply needs an elasticity
            el = [v for ((f, _), v) in C.epsfma if f == fp]
            C.epsfma[(fp, a)] = isempty(el) ? 0.0 : sum(el) / length(el)
        end
    end
    spec = NestSpec(parents, sigma, additive, shares)
    leafq = Dict(a => v for (a, v) in use); leafp = Dict(a => 1.0 for a in keys(use))
    return build_tree(spec, leafq, leafp; top = root, cet = true, name = "fmNest[$fp]")
end
