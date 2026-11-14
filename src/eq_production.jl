# Production block: flexible nested CES (paper eqs. 1-7, 10-12) and the make matrix /
# commodity supply (eqs. 18-21). GAMS equations: e_xfac, e_pxfac, e_pxfacInd, e_pap,
# e_pxfac_preTax, e_px, e_pp, e_x, e_xp, e_p, e_xs.

"Purchaser price of commodity `i` for Armington agent `ag`: paf = (1 + tpaf) pa + emission taxes (eq. 142)."
paf(M::MModel, i, ag) = (1 + V(M, :tpaf, i)) * V(M, :pa, i) + emitax_comm(M, i, ag)

"""
Input-augmenting productivity of node `n` in activity `a` (eq. 10, collapsed): `lamf[n]`, times
`1 + chil` on labour, and at the top nest times the activity's Hicks-neutral TFP `lama[a]` (GAMS
`chixFacFA("f-top", a)`, the shifter MANAGE-WB's own energy and power-mix closures drive). The
top's productivity enters eqs. 1-2 once (`add_ces_tree!`'s `toplam`), so `lama = 1.05` lowers unit
cost by 1/1.05 at given input prices. GAMS's `chixFacA`, which multiplies every nest of the
activity and so compounds with the depth of the tree, has no counterpart. The requirement indices
of `PowerLink(coef)` are not productivity in this sense; `add_ces_tree!` applies them (`REQ`).
"""
function lambda(M::MModel, n, a)
    ex = V(M, :lamf, n)
    n == M.C.ptree[a].top && (ex = ex * V(M, :lama, a))
    n in M.C.S.l && (ex = ex * (1 + V(M, :chil)))
    return ex
end

"""
    add_ces_tree!(M, t, X, P, PIND, LAM, prefix; skip_x, skip_p, toplam = false, REQ = n -> nothing)

Generic nested CES demand system for tree `t` with accessor functions for the quantity `X(n)`,
price `P(n)`, additive price index `PIND(n)` and productivity `LAM(n)` of each node.
Adds the child demand equation for every non-top node not in `skip_x` (paired with X(n)) and the
price aggregator for every parent not in `skip_p` (paired with P(n) / PIND(n)).
With `toplam` the top node's own productivity `LAM(top)` is Hicks-neutral, as in GAMS `e_xfac` /
`e_pxfac` (the `fpTop` terms): it multiplies the productivity of the top's children in their demand
from the top and divides the top's price (`pxfac·λ = CES`, `pxfacInd·λ` for an additive top).
`REQ(n)` is a requirement index κ (`PowerLink(coef)`; `nothing` for none): the node's service costs
`P(n)·κ` and needs κ units of the node per unit of service, in every kind of nest. In a normal or
Leontief nest that is the same as productivity 1/κ; in an additive nest, where GAMS's λ^(−σ) only
moves shares (volumes add up whatever λ), it is not: there the service volumes add up.
"""
function add_ces_tree!(M::MModel, t::Tree, X, P, PIND, LAM, prefix::AbstractString;
                       skip_x = Set{String}(), skip_p = Set{String}(), toplam = false, REQ = n -> nothing)
    Pe(c) = (κ = REQ(c); κ === nothing ? P(c) : P(c) * κ)          # price of the node's service
    for n in t.nodes
        (n == t.top || n in skip_x) && continue
        terms = Any[]
        κ = REQ(n)
        for pn in t.parentsof[n]
            σ = t.sigma[pn]; α = t.alpha[(n, pn)]
            λ = toplam && pn == t.top ? LAM(n) * LAM(pn) : LAM(n)
            if σ == 0
                push!(terms, κ === nothing ? α / λ * X(pn) : α * κ / λ * X(pn))
            elseif t.additive[pn]
                term = α * λ^(-σ) * (PIND(pn) / P(n))^σ * X(pn)
                push!(terms, κ === nothing ? term : term * κ^(1 - σ))
            else
                term = α * λ^(σ - 1) * (P(pn) / P(n))^σ * X(pn)
                push!(terms, κ === nothing ? term : term * κ^(1 - σ))
            end
        end
        eq!(M, "$(prefix)_x[$n]", X(n) - sum(terms), X(n))
    end
    for pn in t.parents
        pn in skip_p && continue
        σ = t.sigma[pn]; kids = t.children[pn]
        Pλ = toplam && pn == t.top ? P(pn) * LAM(pn) : P(pn)
        if σ == 0
            eq!(M, "$(prefix)_p[$pn]", Pλ - sum(t.alpha[(c, pn)] * Pe(c) / LAM(c) for c in kids), P(pn))
        elseif t.additive[pn]
            PINDλ = toplam && pn == t.top ? PIND(pn) * LAM(pn) : PIND(pn)
            eq!(M, "$(prefix)_pind[$pn]", PINDλ - sum(t.alpha[(c, pn)] * LAM(c)^(-σ) * Pe(c)^(-σ) for c in kids)^(-1 / σ), PIND(pn))
            eq!(M, "$(prefix)_p[$pn]", P(pn) - sum(t.alpha[(c, pn)] * LAM(c)^(-σ) * Pe(c)^(1 - σ) for c in kids) * PIND(pn)^σ, P(pn))
        else
            eq!(M, "$(prefix)_p[$pn]", P(pn) - sum(t.alpha[(c, pn)] * (Pe(c) / LAM(c))^(1 - σ) for c in kids)^(1 / (1 - σ)), P(pn))
        end
    end
    return M
end

function add_production!(M::MModel)
    C = M.C; S = C.S
    for a in S.a
        t = C.ptree[a]
        X(n) = V(M, :xfac, (n, a)); P(n) = V(M, :pxfac, (n, a)); PIND(n) = V(M, :pxfacind, (n, a))
        LAM(n) = lambda(M, n, a)
        REQ(n) = hasv(M, :coefa, (n, a)) ? V(M, :coefa, (n, a)) : nothing      # PowerLink(coef)
        add_ces_tree!(M, t, X, P, PIND, LAM, "P_$a"; toplam = true, REQ)
        # leaf prices: commodities (eq. 7) and factors (eq. 191)
        for n in t.leaves
            if haskey(C.xa0, (n, a))
                eq!(M, "P_pap[$n,$a]", P(n) - paf(M, n, a), P(n))
            else
                eq!(M, "P_pxfac_pretax[$n,$a]", P(n) - (V(M, :pxfacpre, (n, a)) * (1 + V(M, :tfac, (a, n))) + emitax_fac(M, n, a)), P(n))
            end
        end
        # output price (eq. 12): pp = (1 + tprd + tpsb) px + emission taxes on output, px = pxfac[top]
        eq!(M, "P_pp[$a]", V(M, :pp, a) - ((1 + V(M, :tprd, a) + V(M, :tpsb, a)) * P(t.top) + emitax_xp(M, a)), V(M, :pp, a))
    end
    return M
end

"Make matrix (CET over outputs, eqs. 18-19) and commodity supply (CES over producers, eqs. 20-21)."
function add_supply!(M::MModel)
    C = M.C; S = C.S
    for a in S.a
        outs = [i for i in S.i if haskey(C.x0, (a, i))]
        xp = V(M, :xfac, (C.ptree[a].top, a)); pp = V(M, :pp, a)
        ω = C.omegap[a]
        if isfinite(ω)
            for i in outs
                eq!(M, "S_x[$a,$i]", V(M, :x, (a, i)) - C.ap[(a, i)] * (V(M, :p, (a, i)) / pp)^ω * xp, V(M, :x, (a, i)))
            end
            eq!(M, "S_xp[$a]", pp - sum(C.ap[(a, i)] * V(M, :p, (a, i))^(1 + ω) for i in outs)^(1 / (1 + ω)), xp)
        else
            for i in outs
                eq!(M, "S_x[$a,$i]", pp - V(M, :p, (a, i)), V(M, :x, (a, i)))              # cost − revenue ⟂ output
            end
            eq!(M, "S_xp[$a]", xp - sum(V(M, :x, (a, i)) for i in outs), xp)
        end
    end
    for i in C.iact
        prods = [a for a in S.a if haskey(C.x0, (a, i))]
        σ = C.sigmas[i]; xs = V(M, :xs, i); ps = V(M, :ps, i)
        if isfinite(σ)
            for a in prods
                eq!(M, "S_p[$a,$i]", V(M, :x, (a, i)) - C.as[(a, i)] * (ps / V(M, :p, (a, i)))^σ * xs, V(M, :p, (a, i)))
            end
            eq!(M, "S_xs[$i]", sum(C.as[(a, i)] * V(M, :p, (a, i))^(1 - σ) for a in prods)^(1 / (1 - σ)) - ps, xs)   # cost − price ⟂ xs
        else
            for a in prods
                eq!(M, "S_p[$a,$i]", V(M, :p, (a, i)) - ps, V(M, :p, (a, i)))
            end
            eq!(M, "S_xs[$i]", xs - sum(V(M, :x, (a, i)) for a in prods), xs)
        end
    end
    return M
end
