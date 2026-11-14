# Trade block: Armington (eqs. 121-128), CET domestic/export allocation (143-149), world
# prices (150-151). GAMS: e_pma, e_pda, e_xat, e_xdd, e_xm, e_pa, e_xds, e_eds, e_ps, e_pe, e_pwe, e_pwm.

"All Armington agents demanding commodity `i` (activities via xfac leaves, final demanders via xa)."
function armington_demand(M::MModel, i)
    C = M.C; S = C.S
    terms = Any[]
    for a in S.a
        haskey(C.xa0, (i, a)) && push!(terms, V(M, :xfac, (i, a)))
    end
    for ag in fd(S)
        hasv(M, :xa, (i, ag)) && push!(terms, V(M, :xa, (i, ag)))
    end
    hasv(M, :xapow, i) && push!(terms, V(M, :xapow, i))          # PowerLink(investment)
    return terms
end

function add_trade!(M::MModel)
    C = M.C; S = C.S; er = V(M, :er)
    for i in S.i
        hasd = i in C.idom; hasm = i in C.iimp; hase = i in C.iexp; hass = i in C.iact
        # PowerLink(trade): a homogeneous good traded in contracted volumes (src/powerlink.jl)
        link = i in M.power.trade
        # Armington composite (eqs. 123-125, 128)
        if i in C.iarm
            pa = V(M, :pa, i); xat = V(M, :xat, i); σ = C.sigmam[i]
            terms = armington_demand(M, i)
            eq!(M, "T_xat[$i]", xat - sum(terms), xat)
            if link && hasd && hasm       # volumes add up, imports at the domestic price before tariff
                pd = V(M, :pd, i); pma = V(M, :pma, i); xm = V(M, :xm, i)
                eq!(M, "T_xdd[$i]", V(M, :xd, i) - (xat - xm), V(M, :xd, i))
                eq!(M, "T_xm[$i]", er * V(M, :pwm, i) - pd, xm)
                eq!(M, "T_pa[$i]", pa * xat - (pd * V(M, :xd, i) + pma * xm), pa)
            elseif hasd && hasm
                pd = V(M, :pd, i); pma = V(M, :pma, i)
                eq!(M, "T_xdd[$i]", V(M, :xd, i) - C.ad[i] * (pa / pd)^σ * xat, V(M, :xd, i))
                eq!(M, "T_xm[$i]", V(M, :xm, i) - C.am[i] * (pa / pma)^σ * xat, V(M, :xm, i))
                eq!(M, "T_pa[$i]", pa - (C.ad[i] * pd^(1 - σ) + C.am[i] * pma^(1 - σ))^(1 / (1 - σ)), pa)
            elseif hasd
                eq!(M, "T_xdd[$i]", V(M, :xd, i) - xat, V(M, :xd, i))
                eq!(M, "T_pa[$i]", pa - V(M, :pd, i), pa)
            elseif hasm
                eq!(M, "T_xm[$i]", V(M, :xm, i) - xat, V(M, :xm, i))
                eq!(M, "T_pa[$i]", pa - V(M, :pma, i), pa)
            else
                error("commodity $i has Armington demand but neither domestic supply nor imports")
            end
        end
        # import price (eq. 121, no margins/VAT) and import supply (eq. 151)
        if hasm
            pma = V(M, :pma, i); pwm = V(M, :pwm, i)
            eq!(M, "T_pma[$i]", pma - er * (1 + V(M, :timp, i)) * pwm, pma)
            ω = C.omegam[i]
            if isfinite(ω)
                chim = C.xm0[i]
                eq!(M, "T_pwm[$i]", V(M, :xm, i) - chim * (pwm / V(M, :pwmrow, i))^ω, pwm)
            else
                eq!(M, "T_pwm[$i]", pwm - V(M, :pwmrow, i), pwm)
            end
        end
        # export price (eq. 149) and export demand (eq. 150)
        if hase
            pe = V(M, :pe, i); pwe = V(M, :pwe, i)
            eq!(M, "T_pe[$i]", pe * (1 + V(M, :texp, i)) - er * pwe, pe)
            η = C.etae[i]
            if isfinite(η)
                chie = C.xe0[i]
                eq!(M, "T_pwe[$i]", V(M, :xe, i) - chie * (V(M, :pwerow, i) / pwe)^η, pwe)
            else
                eq!(M, "T_pwe[$i]", pwe - V(M, :pwerow, i), pwe)
            end
        end
        # CET allocation of supply between domestic sales and exports (eqs. 143-147)
        if hass
            xs = V(M, :xs, i); ps = V(M, :ps, i); ω = C.omegax[i]
            if hasd && hase && isfinite(ω) && !link
                pd = V(M, :pd, i); pe = V(M, :pe, i)
                eq!(M, "T_xds[$i]", C.gd[i] * (pd / ps)^ω * xs - V(M, :xd, i), pd)          # supply − demand ⟂ pd
                eq!(M, "T_eds[$i]", V(M, :xe, i) - C.ge[i] * (pe / ps)^ω * xs, V(M, :xe, i))
                eq!(M, "T_ps[$i]", ps - (C.gd[i] * pd^(1 + ω) + C.ge[i] * pe^(1 + ω))^(1 / (1 + ω)), ps)
            else
                hasd && eq!(M, "T_xds[$i]", V(M, :pd, i) - ps, V(M, :pd, i))
                hase && eq!(M, "T_eds[$i]", V(M, :pe, i) - ps, V(M, :xe, i))
                eq!(M, "T_ps[$i]", xs - (hasd ? V(M, :xd, i) : 0.0) - (hase ? V(M, :xe, i) : 0.0), ps)
            end
        end
    end
    return M
end
