# Soliton levels of the 2DEG ring in the Andreev approximation (notes/soliton_crossings.tex), with every parameter
# explicit, for comparisons with hN2 in test.jl and crossing_bands.jl. Same formulas as panels 3–4 of
# self_consistent.jl, but with the dispersion of hN2: r = (; R, N, m, ħ2ome) with R the ring radius (nm), N the number
# of sites (N = 0: continuum), m the effective mass and ħ2ome = ħ²/mₑ (meV nm²). µ is the chemical potential measured
# from the band bottom (µN of hN2), Φ the flux through the ring (the Φ of build), V(θ) = Vg(1 − cos mθ)/2 the gate
# (m = r.mult, default 1).
#   Δn = 2: kinks at θ₁ = π/2 − φ/2, θ₂ = θ₁ + π; levels σ s̄ ± √(Δs² + d²), d = |t_A − t_B e^{iχ}|, tracked level
#           ε_t = s̄ − √(Δs² + d²) (σ = +); s₁, s₂ averaged over the soliton envelopes (tk_shift2).
#   Pass the gate shape in r (r.mult): without it the theory is that of the cos θ gate.
#   Δn = 1: one kink at θ_k = π − φ; levels ±s, s averaged over the soliton envelope.
tk_a0(r) = 2r.R * sin(π / r.N)
tk_kF(r, µe)  = r.N > 0 ? acos(1 - r.m * µe * tk_a0(r)^2 / r.ħ2ome) / tk_a0(r) : sqrt(2r.m * µe / r.ħ2ome)     # nm⁻¹
tk_ħvF(r, µe) = r.N > 0 ? r.ħ2ome * sin(tk_a0(r) * tk_kF(r, µe)) / (r.m * tk_a0(r)) : r.ħ2ome * tk_kF(r, µe) / r.m   # meV nm
# gate V(θ) = Vg(1 − cos mθ)/2 with m = r.mult (default 1, the one-sided gate), as gate_potential of build
tk_mult(r) = get(r, :mult, 1)
tk_gate(θ, Vg, m = 1) = Vg * (1 - cos(m * θ)) / 2
tk_quad(f, a, b; n = 200) = (h = (b - a) / n; h * sum(f(a + (k - 0.5) * h) for k in 1:n))   # midpoint rule

# Fermi phase around the ring, χ = ∮k_F dx − π(n₀ + n)/2
tk_χ(r, µ, Vg, mbar) = r.R * tk_quad(θ -> tk_kF(r, µ - tk_gate(θ, Vg, tk_mult(r))), 0, 2π) - π * mbar
# gate period δVg = 2π/|dχ/dVg|, meV
tk_period(r, µ, Vg) = 2π / (r.R * tk_quad(θ -> tk_gate(θ, 1.0, tk_mult(r)) / tk_ħvF(r, µ - tk_gate(θ, Vg, tk_mult(r))), 0, 2π))

# Δn = 2: shift of the soliton at θk, s = v̄ q + δΔ γ with v̄ = ⟨ħv_F⟩ and γ = ⟨cos x⟩ over its envelope
# |ψ|² ∝ exp(−2R ∫₀ˣ |Δ|/ħv_F)/ħv_F (ψ = v^{-1/2} g, notes/soliton_crossings.tex), |Δ| = 2Δb|cos(θk + x + φ/2)|,
# x ∈ [−π/2, π/2] (half way to the other soliton).
# In a uniform region this is the point-kink s = v q + δΔ e^{−v/(8Δb R)} (Gaussian envelope, ⟨x²⟩ = v/(4Δb R)), but
# the soliton (≈ 0.3–0.4 rad wide) samples the gate: for cos(2θ) the point kink overshoots the swing of s by ≈ 30%.
function tk_shift2(v, R, Δb, δΔ, q, θk, φ; n = 801)
    xs = range(-π/2, π/2, n); h = step(xs); c = n ÷ 2 + 1
    κ = [2Δb * abs(cos(θk + x + φ/2)) * R / v(θk + x) for x in xs]
    S = zeros(n)                                                  # ∫₀ˣ κ, trapezoid outwards from x = 0
    for k in c+1:n;    S[k] = S[k-1] + h * (κ[k] + κ[k-1]) / 2; end
    for k in c-1:-1:1; S[k] = S[k+1] + h * (κ[k] + κ[k+1]) / 2; end
    vs = v.(θk .+ xs)
    wt = exp.(-2 .* S) ./ vs; Z = sum(wt)                         # |ψ|² on the uniform θ grid
    return q * sum(wt .* vs) / Z + δΔ * sum(wt .* cos.(xs)) / Z
end

# Δn = 2 at phase φ: (s̄, √(Δs² + d²)) in meV; the four levels are ±s̄ ± √(Δs² + d²).
# envelope = true: the shifts s1, s2 averaged over the soliton envelope (tk_shift2); false: point kinks
function tk_levels2(r, µ, Δ0, Δ1, n0, n, Φ, φ, Vg; envelope = true)
    Δb, δΔ, R = (Δ0 + Δ1) / 2, Δ1 - Δ0, r.R
    v(θ) = tk_ħvF(r, µ - tk_gate(θ, Vg, tk_mult(r)))
    θ1 = π/2 - φ/2; θ2 = θ1 + π
    w(θ) = abs(2Δb * cos(θ + φ/2)) * R / v(θ)
    SA, SB = tk_quad(w, θ1, θ2), tk_quad(w, θ2, θ1 + 2π)
    v1, v2 = v(θ1), v(θ2)
    pre = sqrt(sqrt(v1 * v2) * 2Δb / (π * R))
    q = (Φ - (n0 + n) / 2) / (2R)
    s1, s2 = envelope ? (tk_shift2(v, R, Δb, δΔ, q, θ1, φ), tk_shift2(v, R, Δb, δΔ, q, θ2, φ)) :
                        (v1 * q + δΔ * exp(-v1 / (8Δb * R)), v2 * q + δΔ * exp(-v2 / (8Δb * R)))
    d = abs(pre * exp(-SA) - pre * exp(-SB) * cis(tk_χ(r, µ, Vg, (n0 + n) / 2)))
    return (s1 + s2) / 2, sqrt(((s1 - s2) / 2)^2 + d^2)
end

# Δn = 1 at phase φ: s in meV (levels ±s)
function tk_shift1(r, µ, Δ0, Δ1, n0, n, Φ, φ, Vg)
    Δb, δΔ, θk = (Δ0 + Δ1) / 2, Δ1 - Δ0, π - φ
    v(θ) = tk_ħvF(r, µ - tk_gate(θ, Vg, tk_mult(r)))
    δϕ2 = v(θk) / (r.R * Δb)
    w(x) = exp(-(4sin(x / 4))^2 / δϕ2)                           # soliton envelope, x = θ − θ_k ∈ [−2π, 2π]
    Z = tk_quad(w, -2π, 2π)
    vbar = tk_quad(x -> w(x) * v(θk + x), -2π, 2π) / Z
    γ = tk_quad(x -> w(x) * cos(x / 2), -2π, 2π) / Z
    return vbar * (Φ - (n0 + n) / 2) / (2r.R) + δΔ * γ
end

# Tracked level over φ (Δn = 2: ε_t; Δn = 1: s)
tk_tracked(r, µ, Δ0, Δ1, n0, n, Φ, φ, Vg; kw...) = n - n0 == 1 ? tk_shift1(r, µ, Δ0, Δ1, n0, n, Φ, φ, Vg) :
    ((sb, rt) = tk_levels2(r, µ, Δ0, Δ1, n0, n, Φ, φ, Vg; kw...); sb - rt)

# Crossing amplitude min(max ε_t, −min ε_t) over φ ∈ [0, π] (0 if no crossing), meV: what level_gap measures.
# kw: envelope (tk_levels2)
function tk_amplitude(r, µ, Δ0, Δ1, n0, n, Φ, Vg; nφ = 61, kw...)
    ε = [tk_tracked(r, µ, Δ0, Δ1, n0, n, Φ, φ, Vg; kw...) for φ in range(0, π, nφ)]
    return minimum(ε) < 0 < maximum(ε) ? min(maximum(ε), -minimum(ε)) : 0.0
end

# Best crossing over the gate scan Vg ∈ [Vgmin, µ − µmin Δ̄] in steps of δVg/40 (resolves the Fermi phase χ):
# (amplitude, Vg at the best, width of the window of Vg holding it, gate period there; meV) and whether the window is
# cut by an end of the scan. For Δn = 1 the shift s(φ) is monotone in the kink position, so φ = 0 and π (kink fully
# gated, ungated) give its extremes. Used by self_consistent.jl (panels 3–4, scanned over µ and Vg).
function best_crossing(r, µ, Δ0, Δ1, n0, n, Φ; µmin = 5.0, Vgmin = 0.0)
    Vgs, As = Float64[], Float64[]
    Vg, Vgtop = Vgmin, µ - µmin * (Δ0 + Δ1) / 2
    while Vg ≤ Vgtop
        push!(Vgs, Vg); push!(As, tk_amplitude(r, µ, Δ0, Δ1, n0, n, Φ, Vg; nφ = n - n0 == 1 ? 2 : 61))
        Vg += tk_period(r, µ, Vg) / 40
    end
    isempty(As) && return (NaN, NaN, NaN, NaN, false)
    k = argmax(As)
    As[k] > 0 || return (0.0, NaN, NaN, NaN, false)
    a = b = k                                                     # the window holding the best crossing
    while a > 1 && As[a-1] > 0; a -= 1; end
    while b < length(As) && As[b+1] > 0; b += 1; end
    lo = a > 1 ? (Vgs[a-1] + Vgs[a]) / 2 : Vgs[a]                 # edges halfway between samples
    hi = b < length(As) ? (Vgs[b] + Vgs[b+1]) / 2 : Vgs[b]
    P = n - n0 == 2 ? tk_period(r, µ, Vgs[k]) : NaN               # Δn = 1 has no gate period
    return (As[k], Vgs[k], hi - lo, P, a == 1 || b == length(As))
end
