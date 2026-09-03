# Declaration of all model variables with benchmark start values, bounds and fixed status.

const QLB = 1e-9     # lower bound for quantities that enter powers
const PLB = 1e-6     # lower bound for prices that enter powers

"Names of all nest nodes (factors, commodities, nests) appearing in production trees."
function all_pnest_nodes(C::Calib)
    s = Set{String}()
    for t in Base.values(C.ptree), n in t.nodes; push!(s, n); end
    return sort(collect(s))
end

function add_variables!(M::MModel, closure::Closure)
    C = M.C; S = C.S
    A = S.a; I = S.i; FP = S.fp; H = S.h; FD = [ag for ag in fd(S) if haskey(C.ktree, ag)]
    INST = inst(S)
    # ---- exogenous drivers and policy instruments (fixed variables) ----
    var!(M, :er, (); start = 1.0, fixed = true)
    var!(M, :chims, (); start = 1.0, fixed = true)
    var!(M, :chil, (); start = 0.0, fixed = !closure.gdp_target)
    var!(M, :rgdptarget, (); start = C.gdp0, fixed = true)
    var!(M, :savfgdp, (); start = C.savfgdp0, fixed = true)
    var!(M, :tdr, (); start = 1.0, fixed = !closure.govbal_target)          # direct-tax multiplier (GAMS tDr)
    var!(M, :govbaltarget, (); start = C.govbal0 / C.gdp0, fixed = true)    # government balance / GDP target
    var!(M, :debtservice, (); start = C.misc["debtservice0"], fixed = true)
    var!(M, :kstock, (); start = C.kstock0, fixed = true)
    var!(M, :ror, (); start = C.ror0, fixed = true)
    for n in all_pnest_nodes(C); var!(M, :lamf, n; start = 1.0, fixed = true); end
    for a in A
        var!(M, :lama, a; start = 1.0, fixed = true)
        var!(M, :tprd, a; start = C.tprd[a], fixed = true)
        var!(M, :tpsb, a; start = C.tpsb[a], fixed = true)
        for f in FP
            haskey(C.tfac, (a, f)) && var!(M, :tfac, (a, f); start = C.tfac[(a, f)], fixed = true)
        end
    end
    for i in I
        i in C.iarm && var!(M, :tpaf, i; start = C.tpaf[i], fixed = true)
        i in C.iimp && var!(M, :timp, i; start = C.timp[i], fixed = true)
        i in C.iimp && var!(M, :pwmrow, i; start = 1.0, fixed = true)
        i in C.iexp && var!(M, :texp, i; start = C.texp[i], fixed = true)
        i in C.iexp && var!(M, :pwerow, i; start = C.pwe0[i], fixed = true)
    end
    for h in H
        var!(M, :tpit, h; start = C.tpit[h], fixed = true)
        var!(M, :pop, h; start = C.pop0[h], fixed = true)
    end
    for e in S.entr; var!(M, :tcit, e; start = C.tcit[e], fixed = true); end
    for ins in INST
        var!(M, :rowtransfers, ins; start = C.rowtransfers0[ins], fixed = true)
        var!(M, :debtpay, ins; start = C.debtpay0[ins], fixed = true)
    end
    for g in vcat([S.gov], S.ginv)
        haskey(C.xfd0, g) && var!(M, :rshrgdp, g; start = C.xfd0[g] / C.gdp0, fixed = true)
    end
    for f in FP
        f in S.cap && continue
        t = C.fmtree[f]
        var!(M, :atfmsup, f; start = t.q[t.top], fixed = true)
        for a in t.leaves
            haskey(C.epsfma, (f, a)) && var!(M, :atfma, (f, a); start = C.xfac0[(f, a)], fixed = true)
        end
    end
    # ---- production ----
    for a in A
        t = C.ptree[a]
        for n in t.nodes
            var!(M, :xfac, (n, a); start = t.q[n], lb = QLB)
            var!(M, :pxfac, (n, a); start = t.p[n], lb = PLB)
        end
        for pn in t.parents
            t.additive[pn] && t.sigma[pn] > 0 && var!(M, :pxfacind, (pn, a); start = 1.0, lb = PLB)
        end
        var!(M, :pp, a; start = 1.0, lb = PLB)
        for f in FP
            haskey(C.xfac0, (f, a)) && var!(M, :pxfacpre, (f, a); start = 1.0, lb = PLB)
        end
        for i in I
            haskey(C.x0, (a, i)) || continue
            var!(M, :x, (a, i); start = C.x0[(a, i)], lb = QLB)
            var!(M, :p, (a, i); start = 1.0, lb = PLB)
        end
    end
    for i in C.iact
        var!(M, :xs, i; start = C.xs0[i], lb = QLB)
        var!(M, :ps, i; start = 1.0, lb = PLB)
    end
    # ---- trade ----
    for i in I
        if i in C.idom
            var!(M, :xd, i; start = C.xd0[i], lb = QLB); var!(M, :pd, i; start = 1.0, lb = PLB)
        end
        if i in C.iimp
            var!(M, :xm, i; start = C.xm0[i], lb = QLB); var!(M, :pma, i; start = C.pma0[i], lb = PLB)
            var!(M, :pwm, i; start = 1.0, lb = PLB)
        end
        if i in C.iexp
            var!(M, :xe, i; start = C.xe0[i], lb = QLB); var!(M, :pe, i; start = 1.0, lb = PLB)
            var!(M, :pwe, i; start = C.pwe0[i], lb = PLB)
        end
        if i in C.iarm
            var!(M, :pa, i; start = C.pa0[i], lb = PLB); var!(M, :xat, i; start = C.xat0[i], lb = QLB)
        end
    end
    # ---- final demand ----
    for ag in FD
        t = C.ktree[ag]
        for n in t.nodes
            n == "top" && continue
            if haskey(C.xa0, (n, ag))                  # commodity leaf
                var!(M, :xa, (n, ag); start = t.q[n], lb = QLB)
            else
                var!(M, :xak, (ag, n); start = t.q[n], lb = QLB)
                var!(M, :pxak, (ag, n); start = t.p[n], lb = PLB)
            end
        end
        var!(M, :xfd, ag; start = C.xfd0[ag], lb = QLB)
        var!(M, :pf, ag; start = 1.0, lb = PLB)
        var!(M, :yf, ag; start = C.yf0[ag])
    end
    for h in H
        tops = C.ktop[h]
        s = [C.ktree[h].flow[(k, "top")] * C.ktree[h].p[k] / C.yf0[h] for k in tops]
        T = cde_T([C.bh[(h, k)] for k in tops], s)
        for (j, k) in enumerate(tops)
            var!(M, :cdeint, (h, k); start = C.bh[(h, k)] * T[j], lb = QLB)
        end
        var!(M, :consscale, h; start = sum(C.bh[(h, k)] * T[j] for (j, k) in enumerate(tops)), lb = QLB)
        var!(M, :uh, h; start = 1.0, lb = PLB)
    end
    # ---- income ----
    for f in FP; var!(M, :facty, f; start = C.facty0[f]); end
    for h in H
        var!(M, :yh, h; start = C.yh0[h])
        ydsp = C.yh0[h] * (1 - C.tpit[h]) - C.chitottr[h] * C.yh0[h]
        var!(M, :yhdsp, h; start = ydsp)
        var!(M, :savh, h; start = C.savh0[h])
    end
    for e in S.entr
        var!(M, :entry, e; start = C.entry0[e]); var!(M, :saventr, e; start = C.saventr0[e])
    end
    var!(M, :ygov, (); start = C.ygov0)
    var!(M, :govbal, (); start = C.govbal0)
    var!(M, :savf, (); start = C.savf0)
    var!(M, :walras, (); start = 0.0)
    var!(M, :gdpmp, (); start = C.gdp0, lb = QLB)
    var!(M, :rgdpmp, (); start = C.gdp0, lb = QLB)
    var!(M, :pgdpmp, (); start = 1.0, lb = PLB)
    # ---- factor markets ----
    for f in FP
        t = C.fmtree[f]
        for pn in t.parents
            var!(M, :xfmsup, (f, pn); start = t.q[pn], lb = QLB)
            var!(M, :pfmsup, (f, pn); start = 1.0, lb = PLB)
            ω = t.sigma[pn]
            isfinite(ω) && ω > 0 && t.additive[pn] && var!(M, :pfmsupd, (f, pn); start = 1.0, lb = PLB)
        end
    end
    return M
end
