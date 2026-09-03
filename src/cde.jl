# Constant-difference-of-elasticities (CDE) demand system (paper eqs. 93-97).
#
# Implicit utility:  Σ_k B_k u^(e_k b_k) (p_k / Y)^(b_k) = 1,  T_k := B_k u^(e_k b_k) (p_k/Y)^(b_k)
# Budget shares:     s_k = b_k T_k / Σ_j b_j T_j
# In the model `cdeInt_k = b_k T_k` (with akf_k = B_k), `consScale = Σ cdeInt`, `Σ cdeInt_k/b_k = 1`.
#
# Elasticities at a point (derived from the implicit function theorem; all in logs):
#   A = Σ b_k T_k,  E = Σ e_k b_k T_k,  C = Σ b_k² T_k,  D = Σ e_k b_k² T_k
#   ∂ln u/∂ln p_j = -b_j T_j / E,     ∂ln u/∂ln Y = A / E
#   η_i   = 1 - b_i + e_i b_i A/E + (C - D A/E)/A
#   ε_ii  = b_i - e_i b_i² T_i/E - (b_i² T_i - b_i T_i D/E)/A - 1
# These satisfy Engel aggregation Σ s_i η_i = 1 and homogeneity by construction.

"Budget-share-consistent benchmark T_k for given b and shares (u = 1, p = 1)."
function cde_T(b::AbstractVector, s::AbstractVector)
    w = s ./ b
    return w ./ sum(w)
end

"Income and own-price (uncompensated) elasticities of the CDE at the benchmark point."
function cde_elasticities(b::AbstractVector, e::AbstractVector, s::AbstractVector)
    T = cde_T(b, s)
    A = sum(b .* T); E = sum(e .* b .* T); C = sum(b .^ 2 .* T); D = sum(e .* b .^ 2 .* T)
    eta = @. 1 - b + e * b * A / E + (C - D * A / E) / A
    eps = @. b - e * b^2 * T / E - (b^2 * T - b * T * D / E) / A - 1
    return eta, eps
end

"""
    calibrate_cde(s, eta_target, eps_target; blo = 1e-3, bup = 0.9999, elo = 1e-4, eup = 5.0)

Find CDE parameters `b` (substitution) and `e` (expansion) whose benchmark income and own-price
elasticities are as close as possible (budget-share weighted least squares) to the targets. The
income-elasticity targets are first rescaled to satisfy Engel aggregation. Returns
`(b, e, B, eta, eps)` with `B` the scale parameters for u = 1, p = 1 and per-capita income `y0`.
"""
function calibrate_cde(s::AbstractVector, eta_target::AbstractVector, eps_target::AbstractVector, y0::Real;
                       blo = 1e-3, bup = 0.9999, elo = 1e-4, eup = 5.0)
    K = length(s)
    s = s ./ sum(s)
    eta_t = eta_target ./ sum(s .* eta_target)          # Engel aggregation
    m = Model(Ipopt.Optimizer)
    set_silent(m)
    set_optimizer_attribute(m, "tol", 1e-10)
    set_optimizer_attribute(m, "max_iter", 2000)
    @variable(m, blo <= b[k = 1:K] <= bup, start = 0.5)
    @variable(m, elo <= e[k = 1:K] <= eup, start = max(elo, min(eup, eta_t[k])))
    @variable(m, T[k = 1:K] >= 1e-8, start = (s[k] / 0.5) / sum(s ./ 0.5))
    @constraint(m, [k = 1:K], T[k] * sum(s[j] / b[j] for j in 1:K) == s[k] / b[k])
    @expression(m, A, sum(b[k] * T[k] for k in 1:K))
    @expression(m, E, sum(e[k] * b[k] * T[k] for k in 1:K))
    @expression(m, C, sum(b[k]^2 * T[k] for k in 1:K))
    @expression(m, D, sum(e[k] * b[k]^2 * T[k] for k in 1:K))
    @expression(m, eta[k = 1:K], 1 - b[k] + e[k] * b[k] * A / E + (C - D * A / E) / A)
    @expression(m, eps[k = 1:K], b[k] - e[k] * b[k]^2 * T[k] / E - (b[k]^2 * T[k] - b[k] * T[k] * D / E) / A - 1)
    @objective(m, Min, sum(s[k] * ((eta[k] - eta_t[k])^2 + (eps[k] - eps_target[k])^2) for k in 1:K))
    optimize!(m)
    st = termination_status(m)
    st in (MOI.LOCALLY_SOLVED, MOI.OPTIMAL, MOI.ALMOST_LOCALLY_SOLVED) || @warn "CDE calibration ended with status $st"
    bv = value.(b); ev = value.(e)
    Tv = cde_T(bv, s)
    B = Tv .* y0 .^ bv
    etav, epsv = cde_elasticities(bv, ev, s)
    return (b = bv, e = ev, B = B, eta = etav, eps = epsv, eta_target = eta_t)
end
