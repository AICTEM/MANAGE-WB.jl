# Income block: factor income (eq. 26), households (28-34), government (37-56), enterprises
# (57-59), transfers (60-61), savings-investment (88, simplified fund market).
# GAMS: e_facty, e_yh, e_yhDsp, e_savh, e_hhtr, e_yfh, e_ygTot*, e_ygov, e_govtr, e_govBalance,
# e_entrY, e_savEntr, e_entrtr, e_dtransfers, e_rowtransfers, e_inv.

"Total transfers paid by domestic institution `pay` (eqs. 33, 52, 59)."
function tottr(M::MModel, pay)
    C = M.C; S = C.S
    if pay in S.h
        return C.chitottr[pay] * V(M, :yh, pay)
    elseif pay == S.gov
        return C.chitottr[S.gov] * V(M, :gdpmp)
    else   # enterprise: residual after taxes and savings
        return V(M, :entry, pay) * (1 - V(M, :tdr) * V(M, :tcit, pay)) - V(M, :saventr, pay)
    end
end

"Transfer received by `r` from domestic institution `pay` (eq. 60)."
transfer(M::MModel, r, pay) = M.C.chitr[(r, pay)] * tottr(M, pay)

"Institution `ins` income from factors, transfers, ROW transfers and debt service (eqs. 28, 49, 57)."
function inst_income(M::MModel, ins)
    C = M.C; S = C.S
    ex = sum(C.chifac[(ins, f)] * V(M, :facty, f) for f in S.fp) +
         sum(transfer(M, ins, pay) for pay in dinst(S) if pay != ins && get(C.chitr, (ins, pay), 0.0) != 0; init = 0.0) +
         V(M, :er) * V(M, :rowtransfers, ins) + V(M, :debtpay, ins)
    return ex
end

"Government tax revenue by stream (eqs. 37-48, including emission taxes)."
function tax_revenue(M::MModel)
    C = M.C; S = C.S; er = V(M, :er)
    fac = sum(V(M, :tfac, (a, f)) * V(M, :pxfacpre, (f, a)) * V(M, :xfac, (f, a)) for a in S.a, f in S.fp if haskey(C.tfac, (a, f)))
    prd = sum((V(M, :tprd, a) + V(M, :tpsb, a)) * V(M, :pxfac, (C.ptree[a].top, a)) * V(M, :xfac, (C.ptree[a].top, a)) for a in S.a)
    sales = sum(V(M, :tpaf, i) * V(M, :pa, i) * V(M, :xat, i) for i in C.iarm)
    imp = sum(V(M, :timp, i) * er * V(M, :pwm, i) * V(M, :xm, i) for i in C.iimp; init = 0.0)
    exp_ = sum(V(M, :texp, i) * V(M, :pe, i) * V(M, :xe, i) for i in C.iexp; init = 0.0)
    dir = V(M, :tdr) * (sum(V(M, :tpit, h) * V(M, :yh, h) for h in S.h) + sum(V(M, :tcit, e) * V(M, :entry, e) for e in S.entr; init = 0.0))
    return fac + prd + sales + imp + exp_ + dir + emission_tax_revenue(M)
end

function add_income!(M::MModel)
    C = M.C; S = C.S; er = V(M, :er)
    for f in S.fp
        eq!(M, "I_facty[$f]", V(M, :facty, f) - sum(V(M, :pxfacpre, (f, a)) * V(M, :xfac, (f, a)) for a in S.a if haskey(C.xfac0, (f, a))), V(M, :facty, f))
    end
    for h in S.h
        yh = V(M, :yh, h); ydsp = V(M, :yhdsp, h); savh = V(M, :savh, h)
        eq!(M, "I_yh[$h]", yh - inst_income(M, h), yh)
        eq!(M, "I_yhdsp[$h]", ydsp - (yh * (1 - V(M, :tdr) * V(M, :tpit, h)) - tottr(M, h)), ydsp)
        eq!(M, "I_savh[$h]", savh - V(M, :chims) * C.asav[h] * ydsp, savh)
        eq!(M, "I_yfh[$h]", V(M, :yf, h) - (ydsp - savh), V(M, :yf, h))
    end
    for e in S.entr
        ey = V(M, :entry, e); se = V(M, :saventr, e)
        eq!(M, "I_entry[$e]", ey - inst_income(M, e), ey)
        eq!(M, "I_saventr[$e]", se - V(M, :chims) * C.asaventr[e] * ey * (1 - V(M, :tdr) * V(M, :tcit, e)), se)
    end
    ygov = V(M, :ygov); govbal = V(M, :govbal)
    eq!(M, "I_ygov", ygov - (tax_revenue(M) + inst_income(M, S.gov)), ygov)
    gspend = V(M, :yf, S.gov) + sum(V(M, :yf, g) for g in S.ginv if hasv(M, :yf, g); init = 0.0)
    # PowerLink(investment): the government pays the share phipowg of the power investment
    haspowerinv(M) && (gspend = gspend + V(M, :phipowg) * power_investment_value(M))
    eq!(M, "I_govbal", govbal - (ygov - tottr(M, S.gov) - gspend - V(M, :debtservice)), govbal)
    # savings = investment (eq. 88 with fundP = fundT - new debt, i.e. the deficit crowds out investment)
    sav = sum(V(M, :savh, h) for h in S.h) + sum(V(M, :saventr, e) for e in S.entr; init = 0.0) + govbal + er * V(M, :savf)
    # the rest of the power investment is paid from the savings pool, beside private investment
    haspowerinv(M) && (sav = sav - (1 - V(M, :phipowg)) * power_investment_value(M))
    eq!(M, "I_inv", V(M, :yf, S.inv) - sav, V(M, :xfd, S.inv))
    return M
end
