# Final demand block: CDE household demand (eqs. 93-96, 99), CES top nest for other final
# demanders (102-103), nested bundles (104-106), expenditure identity (115).
# GAMS: e_cdeInt, e_consScale, e_xakh, e_uh, e_pfh, e_xakf, e_pf, e_xak, e_pxak, e_xaoa, e_yf.

function add_demand!(M::MModel)
    C = M.C; S = C.S
    for ag in fd(S)
        haskey(C.ktree, ag) || continue
        t = C.ktree[ag]
        ish = ag in S.h
        X(n) = n == "top" ? V(M, :xfd, ag) : (haskey(C.xa0, (n, ag)) ? V(M, :xa, (n, ag)) : V(M, :xak, (ag, n)))
        P(n) = n == "top" ? V(M, :pf, ag) : (haskey(C.xa0, (n, ag)) ? paf(M, n, ag) : V(M, :pxak, (ag, n)))
        PIND(n) = error("additive bundles are not supported in final demand")
        LAM(n) = 1.0
        tops = Set(C.ktop[ag])
        add_ces_tree!(M, t, X, P, PIND, LAM, "D_$ag"; skip_x = ish ? tops : Set{String}(), skip_p = ish ? Set(["top"]) : Set{String}())
        yf = V(M, :yf, ag); xfd = V(M, :xfd, ag); pf = V(M, :pf, ag)
        if ish
            h = ag
            pop = V(M, :pop, h); uh = V(M, :uh, h); cs = V(M, :consscale, h)
            for k in C.ktop[h]
                b = C.bh[(h, k)]; e = C.eh[(h, k)]; akf = C.akf[(h, k)]
                ci = V(M, :cdeint, (h, k)); pk = V(M, :pxak, (h, k))
                eq!(M, "D_cdeint[$h,$k]", ci - akf * b * uh^(e * b) * (pk / (yf / pop))^b, ci)
                eq!(M, "D_xakh[$h,$k]", V(M, :xak, (h, k)) - ci / cs * yf / pk, V(M, :xak, (h, k)))
            end
            eq!(M, "D_consscale[$h]", cs - sum(V(M, :cdeint, (h, k)) for k in C.ktop[h]), cs)
            eq!(M, "D_uh[$h]", sum(V(M, :cdeint, (h, k)) / C.bh[(h, k)] for k in C.ktop[h]) - 1, uh)
            # Paasche consumer price index (eq. 99) and real consumption
            leaves = t.leaves
            eq!(M, "D_pfh[$h]", pf * sum(V(M, :xa, (i, h)) * t.p[i] for i in leaves) - sum(V(M, :xa, (i, h)) * paf(M, i, h) for i in leaves), pf)
            eq!(M, "D_xfdh[$h]", yf - pf * xfd, xfd)
            # yf paired in the income block (eq. 34)
        else
            eq!(M, "D_yf[$ag]", yf - pf * xfd, yf)
            # xfd paired in the macro/closure block (government share of GDP, investment = savings)
        end
    end
    return M
end
