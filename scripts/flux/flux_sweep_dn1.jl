using Revise
include(joinpath(@__DIR__, "..", "..", "src", "setup.jl"))
include(joinpath(@__DIR__, "..", "..", "src", "two_kink.jl"))
# Δn = 1 counterpart of flux_sweep.jl, built on the self-consistent setup of the last run of self_consistent.jl
# (data/self_consistent_setup.jld2: device, materials, 2DEG, self-consistent windings and gaps per flux, best crossings).
# Run self_consistent.jl first, with a flux grid covering the Δn = 1 window you want.
# The window used is the Δn = 1 window holding the best Δn = 1 crossing of that run, at its best gate voltage.
#   Left:  the two soliton levels ±s against B (both chiralities: filled +, open −) at the phase ϕ_B, where they cross
#          zero inside the window; the shaded bands are the range each level covers as ϕ goes around (a crossing in ϕ
#          wherever a band straddles zero).
#   Right: the level of one chirality against ϕ (period 2π) at a few fields, the colours of the dots on the left;
#          dotted: theory.
# Theory (two_kink.jl, tk_shift1): s = ⟨ħv_F⟩(Φ₂DEG − m̄)/2R + (Δ1 − Δ0)γ, averaged over the soliton envelope; the single
# kink sits at θ_k = π − ϕ (ϕ = 0: in the most gated spot, ϕ = π: ungated).

sc = load(datapath("self_consistent_setup.jld2"))
(; R_nm, L_nm, R2, mat_inner, mat_outer, µ2deg_meV, m2deg, ħ2ome, B_mT) = (; (Symbol(k) => v for (k, v) in sc)...)
Φall, Δns, n0s, ns, Δ0s, Δ1s, best = sc["Φs"], sc["Δns"], sc["n0s"], sc["ns"], sc["Δ0s"], sc["Δ1s"], sc["best"]
f2 = (R2 / R_nm)^2                                                  # Φ₂DEG / Φ

# the Δn = 1 window holding the best Δn = 1 crossing, and its gate voltage
i1 = findall(==(1), Δns)
isempty(i1) && error("no Δn = 1 flux points in the self-consistent run: widen its flux grid")
ib = i1[argmax([isnan(best[i][1]) ? -Inf : best[i][1] for i in i1])]
length(best[ib]) ≥ 6 && !isnan(best[ib][6]) && (µ2deg_meV = best[ib][6])   # µ of that best (self_consistent.jl scans µ)
function window_around(ib)                                         # contiguous run of the same windings around ib
    a = b = ib
    while a > 1 && Δns[a-1] == 1 && n0s[a-1] == n0s[ib]; a -= 1; end
    while b < length(Φall) && Δns[b+1] == 1 && n0s[b+1] == n0s[ib]; b += 1; end
    return a:b
end
win = window_around(ib); a, b = first(win), last(win)
n0, n = n0s[ib], ns[ib]
Vg = isnan(best[ib][2]) ? 0.0 : best[ib][2]                          # best Vg of the run, meV (0 if nothing crosses)
@printf("self-consistent setup: %s inner / %s outer, µ = %g meV;  Δn = 1 window n0 = %d, n = %d, Φ = %.2f–%.2f Φ₀ (B = %.2f–%.2f mT)\n",
        mat_inner.name, mat_outer.name, µ2deg_meV, n0, n, Φall[a], Φall[b], Φall[a] * B_mT, Φall[b] * B_mT)
@printf("best Δn = 1 crossing of the run: %.2f µeV at Φ = %.2f (B = %.2f mT), Vg = %.3f meV\n",
        1e3 * best[ib][1], Φall[ib], Φall[ib] * B_mT, Vg)

# ── 2DEG ring (hN2, lattice N = 1000) and theory with the same dispersion ─────────────────────────────────────────
p = merge(base_params, (; R = R2, N = 1000, µ = µ2deg_meV, m = m2deg, ħ2ome, n0, n, Vg, mult = 1, λg = Inf))
(; hN2) = build(; p...)
r = (; p.R, p.N, p.m, p.ħ2ome)
solver = ES.ShiftInvert(ES.ArnoldiMethod(; nev = 8), 0)
s_th(i, ϕ) = tk_shift1(r, p.µ, Δ0s[i], Δ1s[i], n0, n, f2 * Φall[i], ϕ, Vg)    # meV, levels ±s

# phase of the field sweep: the first of π, 3π/4, π/2, π/4, 0 at which s changes sign inside the window
φcands = [π, 3π/4, π/2, π/4, 0.0]
kφ = findfirst(ϕ -> any(j -> s_th(win[j], ϕ) * s_th(win[j+1], ϕ) < 0, 1:length(win)-1), φcands)
φB = isnothing(kφ) ? π : φcands[kφ]

# chirality: sign of the mean momentum around the ring of both Nambu components (see flux_sweep.jl)
function chirality(ψ)
    e, hh = view(ψ, 1:2:length(ψ)), view(ψ, 2:2:length(ψ)); N = length(e)
    return sign(sum(imag(conj(e[j]) * e[mod1(j + 1, N)]) + imag(conj(hh[j]) * hh[mod1(j + 1, N)]) for j in 1:N))
end
# the two soliton levels (nearest zero) at flux point i and phase ϕ: (energy, chirality) sorted by energy
function soliton(i, ϕ)
    sp = spectrum(hN2(; p..., Φ = f2 * Φall[i], Δ0 = Δ0s[i], Δ1 = Δ1s[i], ϕ); solver)
    e, ψ = real(energies(sp)), states(sp)
    return sort([(e[k], chirality(ψ[:, k])) for k in sortperm(abs.(e))[1:2]])
end

Bw = Φall[win] .* B_mT
εs = [soliton(i, φB) for i in win]
th = [s_th(i, φB) for i in win]
lo = [min(s_th(i, 0.0), s_th(i, π)) for i in win]                  # range of s over ϕ (extremes at ϕ = 0, π)
hi = [max(s_th(i, 0.0), s_th(i, π)) for i in win]
k  = findfirst(j -> th[j] * th[j+1] < 0, 1:length(win)-1)
@printf("field sweep at ϕ = %.3f:  %s;  crossing in ϕ for B ≥ %s\n", φB,
        isnothing(k) ? "no zero inside the window" : @sprintf("s = 0 at B ≈ %.3f mT", (Bw[k] + Bw[k+1]) / 2),
        (j = findfirst(j -> lo[j] < 0 < hi[j], eachindex(win)); isnothing(j) ? "— (none)" : @sprintf("%.2f mT", Bw[j])))

# ── levels against the phase at seven fields across the window (always including the best point) ──────────────────
ipick = sort(unique([win[argmin(abs.(Bw .- B))] for B in range(first(Bw), last(Bw), 7)] ∪ [ib]))
cols  = Makie.to_colormap(:tab10)[mod1.(1:length(ipick), 10)]     # up to 10 distinct colours
φs = tracked_phases(120, 1)                                         # 120 phases over [0, 2π)
εφ = [[soliton(i, ϕ) for ϕ in φs] for i in ipick]

# ── figure ─────────────────────────────────────────────────────────────────────────────────────────────────────────
χphase, αφ = 1, 0.7
chiral!(ax, x, y, χ, c; ms = 7) = for (s, kw) in ((1, (; color = c)), (-1, (; color = :transparent, strokecolor = c, strokewidth = 1.5)))
    sel = findall(==(s), χ)
    isempty(sel) || scatter!(ax, x[sel], y[sel]; markersize = ms, kw...)
end
fig = Figure(size = (1400, 560), fontsize = 18)
ax = Axis(fig[1, 1], xlabel = "B  (mT)", ylabel = "ε  (µeV)",
          title = @sprintf("Δn = 1:  %s / %s, n₀ = %d, n = %d, µ = %g meV, Vg = %.2f meV, ϕ = %.2f",
                           mat_inner.name, mat_outer.name, n0, n, p.µ, Vg, φB))
band!(ax, Bw, 1e3 .* lo, 1e3 .* hi, color = (:gray, 0.2), label = "range over ϕ")
band!(ax, Bw, -1e3 .* hi, -1e3 .* lo, color = (:gray, 0.2))
lines!(ax, Bw, 1e3 .* th, color = :red, linestyle = :dash, label = "theory  ±s")
lines!(ax, Bw, -1e3 .* th, color = :red, linestyle = :dash)
chiral!(ax, [B for (B, e) in zip(Bw, εs) for _ in e], [1e3 * x[1] for e in εs for x in e], [x[2] for e in εs for x in e], :gray40)
for (i, c) in zip(ipick, cols)
    e = εs[findfirst(==(i), win)]
    chiral!(ax, fill(Φall[i] * B_mT, 2), [1e3 * x[1] for x in e], [x[2] for x in e], c; ms = 16)
end
scatter!(ax, [NaN], [NaN], color = :gray40, label = "chirality +")
scatter!(ax, [NaN], [NaN], color = :transparent, strokecolor = :gray40, strokewidth = 1.5, label = "chirality −")
hlines!(ax, 0, color = :black, linewidth = 1)
axislegend(ax, position = :lt)

axφ = Axis(fig[1, 2], xlabel = "ϕ", ylabel = "ε  (µeV)",
           title = @sprintf("soliton level against the phase (chirality %s)", χphase > 0 ? "+" : "−"),
           xticks = (0:π/2:2π, ["0", "π/2", "π", "3π/2", "2π"]))
for (i, c, e) in zip(ipick, cols, εφ)
    lines!(axφ, φs, [(k = findfirst(y -> y[2] == χphase, x); isnothing(k) ? NaN : 1e3 * x[k][1]) for x in e],
           color = (c, αφ), linewidth = 3, label = @sprintf("B = %.2f mT", Φall[i] * B_mT))
    lines!(axφ, φs, [χphase * 1e3 * s_th(i, ϕ) for ϕ in φs], color = c, linewidth = 1.5, linestyle = :dot)
end
lines!(axφ, [NaN], [NaN], color = :gray30, linewidth = 1.5, linestyle = :dot, label = "theory")
hlines!(axφ, 0, color = :black, linewidth = 1)
linkyaxes!(ax, axφ)
Legend(fig[1, 3], axφ, framevisible = false)
save(figpath("flux_sweep_dn1.png"), fig)
display(fig)
