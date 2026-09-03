# Factor market block: flexible CET supply trees (eqs. 152-168).
# GAMS: e_xfacFp, e_xfmSup, e_pfmSup, e_pfmSupD, e_atCap, e_trent.
#
# Sign convention (Rutherford): an equation paired with a price is written as supply − demand, one
# paired with a quantity as cost − revenue, so that a variable at its lower bound implies a
# legitimate regime (excess supply at zero price, unprofitable activity) and no spurious corners.
# Per factor `f` the tree has the factor as root, nests as internal nodes and activities as
# leaves. Leaf quantity = xfac[(f,a)] (from the production block), leaf price = pxfacpre[(f,a)].
# Node elasticity ω: Inf = perfectly mobile (price equality, volume adding-up), finite > 0 =
# sluggish CET, 0 = immobile (activity-specific iso-elastic supply; only allowed at the root).

function add_factors!(M::MModel)
    C = M.C; S = C.S
    pgdp = V(M, :pgdpmp)
    for f in S.fp
        t = C.fmtree[f]
        X(n) = haskey(C.xfac0, (f, n)) ? V(M, :xfac, (f, n)) : V(M, :xfmsup, (f, n))
        P(n) = haskey(C.xfac0, (f, n)) ? V(M, :pxfacpre, (f, n)) : V(M, :pfmsup, (f, n))
        # the supply equation of a child determines its price if it is an activity (its quantity
        # comes from production) and its quantity if it is a nest (its price comes from its own aggregator)
        pair(n) = haskey(C.xfac0, (f, n)) ? P(n) : X(n)
        for pn in t.parents
            ω = t.sigma[pn]; kids = t.children[pn]
            if !isfinite(ω)                      # mobile: adding-up ⟂ price, price equality ⟂ child price
                eq!(M, "F_agg[$f,$pn]", X(pn) - sum(X(c) for c in kids), P(pn))
                for c in kids
                    eq!(M, "F_sup[$f,$c]", P(c) - P(pn), pair(c))
                end
            elseif ω > 0                         # sluggish CET
                if t.additive[pn]
                    pd = V(M, :pfmsupd, (f, pn))
                    eq!(M, "F_pd[$f,$pn]", pd - sum(t.alpha[(c, pn)] * P(c)^ω for c in kids)^(1 / ω), pd)
                    eq!(M, "F_agg[$f,$pn]", P(pn) - sum(t.alpha[(c, pn)] * P(c)^(1 + ω) for c in kids) * pd^(-ω), P(pn))
                    for c in kids
                        eq!(M, "F_sup[$f,$c]", t.alpha[(c, pn)] * (P(c) / pd)^ω * X(pn) - X(c), pair(c))
                    end
                else
                    eq!(M, "F_agg[$f,$pn]", P(pn) - sum(t.alpha[(c, pn)] * P(c)^(1 + ω) for c in kids)^(1 / (1 + ω)), P(pn))
                    for c in kids
                        eq!(M, "F_sup[$f,$c]", t.alpha[(c, pn)] * (P(c) / P(pn))^ω * X(pn) - X(c), pair(c))
                    end
                end
            else                                  # immobile root: activity-specific supply
                pn == t.top || error("immobile nest $pn of factor $f is not the root (unsupported)")
                eq!(M, "F_agg[$f,$pn]", X(pn) - sum(X(c) for c in kids), X(pn))
                eq!(M, "F_pavg[$f,$pn]", P(pn) * X(pn) - sum(P(c) * X(c) for c in kids), P(pn))
                for c in kids
                    ε = get(C.epsfma, (f, c), 0.0)
                    eq!(M, "F_sup[$f,$c]", V(M, :atfma, (f, c)) * (P(c) / pgdp)^ε - X(c), P(c))
                end
            end
        end
        # root supply (eq. 154) or capital stock link (eq. 166)
        root = t.top; ω = t.sigma[root]
        ω == 0 && continue
        if f in S.cap
            eq!(M, "F_kaps[$f]", X(root) - V(M, :ror) * V(M, :kstock), X(root))
        else
            ε = C.supelas[f]
            eq!(M, "F_top[$f]", X(root) - V(M, :atfmsup, f) * (P(root) / pgdp)^ε, X(root))
        end
    end
    return M
end
