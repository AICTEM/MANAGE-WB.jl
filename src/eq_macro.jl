# Macro block: foreign savings (193-194), balance of payments / Walras (201), GDP identities
# (205-213), government closure (219 / e_rshrGDPGov), baseline GDP target (paired with chil).

function add_macro!(M::MModel)
    C = M.C; S = C.S; er = V(M, :er)
    FD = [ag for ag in fd(S) if hasv(M, :yf, ag)]
    exports = sum(V(M, :pwe, i) * V(M, :xe, i) for i in C.iexp; init = 0.0)          # foreign currency
    imports = sum(V(M, :pwm, i) * V(M, :xm, i) for i in C.iimp; init = 0.0)
    rexports = sum(C.pwe0[i] * V(M, :xe, i) for i in C.iexp; init = 0.0)
    rimports = sum(1.0 * V(M, :xm, i) for i in C.iimp; init = 0.0)
    gdp = V(M, :gdpmp); rgdp = V(M, :rgdpmp); pgdp = V(M, :pgdpmp)
    fdem = sum(V(M, :yf, ag) for ag in FD); rfdem = sum(V(M, :xfd, ag) for ag in FD)
    if haspowerinv(M)           # PowerLink(investment): power investment is final demand
        fdem = fdem + power_investment_value(M); rfdem = rfdem + power_investment_real(M)
    end
    eq!(M, "M_gdpmp", gdp - (fdem + er * exports - er * imports), gdp)
    eq!(M, "M_rgdpmp", rgdp - (rfdem + rexports - rimports), rgdp)
    eq!(M, "M_pgdpmp", pgdp * rgdp - gdp, pgdp)
    savf = V(M, :savf)
    fsav = V(M, :savfgdp) * gdp
    haspowerinv(M) && (fsav = fsav + V(M, :phipowf) * power_investment_value(M))    # PowerLink(investment), foreign-financed share
    eq!(M, "M_savf", savf * er - fsav, savf)
    # balance of payments in foreign currency (eq. 201); walras should be zero
    INST = inst(S)
    bop = exports + savf + sum(V(M, :rowtransfers, ins) for ins in INST) - imports -
          sum(transfer(M, S.row, pay) for pay in dinst(S) if get(C.chitr, (S.row, pay), 0.0) != 0; init = 0.0) / er -
          sum(C.chifac[(S.row, f)] * V(M, :facty, f) for f in S.fp) / er - V(M, :debtpay, S.row) / er
    eq!(M, "M_walras", V(M, :walras) - bop, V(M, :walras))
    # government real expenditure as a fixed share of real GDP (default closure)
    for g in vcat([S.gov], S.ginv)
        hasv(M, :xfd, g) || continue
        eq!(M, "M_rshrgdp[$g]", V(M, :xfd, g) - V(M, :rshrgdp, g) * rgdp, V(M, :xfd, g))
    end
    # baseline: real GDP target reached by the labour productivity shifter
    eq!(M, "M_gdptarget", rgdp - V(M, :rgdptarget), V(M, :chil))
    # alternative fiscal closure: government balance as a share of GDP reached by the direct-tax shifter
    eq!(M, "M_govbaltarget", V(M, :govbal) - V(M, :govbaltarget) * gdp, V(M, :tdr))
    return M
end
