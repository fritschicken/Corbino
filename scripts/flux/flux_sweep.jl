using Revise
include(joinpath(@__DIR__, "..", "..", "src", "setup.jl"))
include(joinpath(@__DIR__, "..", "..", "src", "two_kink.jl"))
# Zero crossing of the soliton levels when the field is tuned, at fixed φ and gate Vg (Vg = 0: no gate; then the levels
# do not depend on φ), plus the levels against φ at a few fields. Each state is marked by its chirality (filled / open),
# to show that the levels crossing zero belong to opposite chiralities (a protected crossing). Two devices (case, below);
# :alal is the self-consistent Al/Al device
# of self_consistent.jl (R_nm = 500, w0_nm = 150, L_nm = 100, w_nm = 50), Δn = 2 window with n0 = 2, n = 4
# (Φ ≈ 2.25–2.88 Φ₀ through r = R): Δ0(Φ), Δ1(Φ) from the cached Usadel ground states (0.01 Φ₀ grid), the 2DEG ring at
# R = 550 nm sees Φ₂DEG = 1.21 Φ. The levels are ±s ± d with s = ħv_F(Φ₂DEG − m̄)/2R + (Δ1 − Δ0)e^{−ξ/8R}: s is linear
# in B with slope ħv_F/2R per flux quantum and crosses zero near Φ₂DEG = m̄ = 3. Gray bands: the range over ϕ of the two
# theory levels of chirality +, s̄ ∓ √(Δs² + d²) (a crossing in ϕ wherever the lower band straddles zero).

# ground state (winding, |Δ| in the middle of the body) per flux from a cache file of self_consistent.jl
function ground(path)
    best = Dict{Float64, Tuple{Int, Float64, Float64}}()
    for line in Iterators.drop(eachline(path), 1)
        f = split(line, ',')
        length(f) ≥ 6 || error("$path has no Delta_mid_meV column: re-run self_consistent.jl with these materials")
        _, n, Φ, _, Ω, Δ = f                                       # Δ: |Δ| in the middle of the body (Δmiddle)
        k, n, Δ, Ω = round(parse(Float64, Φ), digits = 4), parse(Int, n), parse(Float64, Δ), parse(Float64, Ω)
        Ω < 0 && Ω < get(best, k, (0, 0.0, 0.0))[3] && (best[k] = (n, Δ, Ω))
    end
    return best
end
# case :setup      — the self-consistent setup of the last run of self_consistent.jl (data/self_consistent_setup.jld2;
#                    run it first): the Δn = 2 window holding the best Δn = 2 crossing of that run, at its best Vg
# case :alal       — Al/Al as solved, window n0 = 2, n = 4, µ = 2.7 meV, Vg = 1.4 meV
# case :candidate  — the strongest Δn = 2 candidate of test.jl: inner gap raised by δ0 = 0.04 meV (Δbulk ≈ 0.24, the
#                    Al/Al Little–Parks shape shifted), window n0 = 1, n = 3 (Φ ≈ 1.61–2.09), µ = 10 meV, Vg = 8.642 meV;
#                    the theory has the φ-crossing for B ≈ 5.19–5.50 mT, largest (≈ 11 µeV) near 5.42 mT
case = :setup
function load_case(case)
    if case == :setup
        sc = load(datapath("self_consistent_setup.jld2"))
        Φall, Δns, n0s, ns, best = sc["Φs"], sc["Δns"], sc["n0s"], sc["ns"], sc["best"]
        idx = findall(==(2), Δns)
        isempty(idx) && error("no Δn = 2 flux points in the self-consistent run")
        ib = idx[argmax([isnan(best[i][1]) ? -Inf : best[i][1] for i in idx])]
        a = b = ib                                                 # the window of the same windings around ib
        while a > 1 && n0s[a-1] == n0s[ib] && ns[a-1] == ns[ib]; a -= 1; end
        while b < length(Φall) && n0s[b+1] == n0s[ib] && ns[b+1] == ns[ib]; b += 1; end
        Φs = round.(Φall[a:b], digits = 4)
        @printf("self-consistent setup: best Δn = 2 crossing %.2f µeV at Φ = %.2f, Vg = %.3f meV\n",
                1e3 * best[ib][1], Φall[ib], best[ib][2])
        return (; name = "$(sc["mat_inner"].name) / $(sc["mat_outer"].name)", n0 = n0s[ib], n = ns[ib],
                µ = length(best[ib]) ≥ 6 ? best[ib][6] : sc["μ2deg_meV"], Vg = best[ib][2], R2 = sc["R2"], f2 = (sc["R2"] / sc["R_nm"])^2, B1 = sc["B_mT"],
                Φs, Δ0 = Dict(zip(Φs, sc["Δ0s"][a:b])), Δ1 = Dict(zip(Φs, sc["Δ1s"][a:b])), Φbest = round(Φall[ib], digits = 4),
                picks = nothing)
    end
    inner = ground(datapath("corbino_inner_xi60_R500_w0150_h0.1_Phi0.01-3.csv"))
    ring  = ground(datapath("corbino_ring_xi60_R500_L100_w50_h0.1_Phi0.01-3.csv"))
    c = case == :alal ?
        (; name = "Al/Al", n0 = 2, n = 4, µ = 2.7, Vg = 1.4, δ0 = 0.0, picks = (6.0, 6.3, 6.45, 6.5, 6.55, 6.7, 7.2)) :
        (; name = "inner Δ + 0.04 / Al", n0 = 1, n = 3, µ = 10.0, Vg = 8.642, δ0 = 0.04, picks = (4.5, 4.9, 5.1, 5.2, 5.3, 5.42, 5.5))
    Φs = [Φ for Φ in round.(1.5:0.01:3.0, digits = 4) if inner[Φ][1] == c.n0 && ring[Φ][1] == c.n]   # the whole window
    return (; c.name, c.n0, c.n, c.µ, c.Vg, R2 = 550.0, f2 = 1.21, B1 = 2.067833848e-15 / (π * (500e-9)^2) * 1e3,
            Φs, Δ0 = Dict(Φ => inner[Φ][2] + c.δ0 for Φ in Φs), Δ1 = Dict(Φ => ring[Φ][2] for Φ in Φs), Φbest = nothing,
            c.picks)
end
cfg = load_case(case)
(; n0, n, Vg, Φs, B1, f2) = cfg
Δ0of(Φ) = cfg.Δ0[Φ]                                                # gaps at the junction, meV
Δ1of(Φ) = cfg.Δ1[Φ]

p = merge(base_params, (; R = cfg.R2, N = 1000, cfg.µ, n0, n, Vg, mult = 1, λg = Inf))
(; hN2) = build(; p...)
r = (; p.R, p.N, p.m, p.ħ2ome)
φ = 0.0                                                            # fixed phase (without gate the levels barely depend on it)
solver = ES.ShiftInvert(ES.ArnoldiMethod(; nev = 8), 0)

# Chirality of a state of hN2 (orbitals e = c↑, h = c↓† per site, sites ordered counterclockwise): the sign of its mean
# momentum along the ring, Σ_j Im(ψ_j* ψ_{j+1}) over both components (in sector σ both go as e^{iσk_F x}, and
# k_F ≫ Φ/2R, so the sign is robust). The two crossing levels must have opposite chirality: then they do not couple
# (without backscattering) and the crossing is a true one.
function chirality(ψ)
    e, h = view(ψ, 1:2:length(ψ)), view(ψ, 2:2:length(ψ)); N = length(e)
    return sign(sum(imag(conj(e[j]) * e[mod1(j + 1, N)]) + imag(conj(h[j]) * h[mod1(j + 1, N)]) for j in 1:N))
end
# the four soliton levels (nearest zero) at flux Φ (through r = R) and phase ϕ: (energy, chirality) sorted by energy
function soliton(Φ, ϕ)
    sp = spectrum(hN2(; p..., Φ = f2 * Φ, Δ0 = Δ0of(Φ), Δ1 = Δ1of(Φ), ϕ); solver)
    e, ψ = real(energies(sp)), states(sp)
    return sort([(e[i], chirality(ψ[:, i])) for i in sortperm(abs.(e))[1:4]])
end
εs = [soliton(Φ, φ) for Φ in Φs]
th = [tk_levels2(r, p.µ, Δ0of(Φ), Δ1of(Φ), n0, n, f2 * Φ, φ, Vg) for Φ in Φs]   # (s̄, √(Δs² + d²))
k  = findfirst(i -> th[i][1] * th[i+1][1] < 0, 1:length(Φs)-1)                     # s̄ changes sign (if it does)
@printf("window Φ = %.2f–%.2f Φ₀ (B = %.2f–%.2f mT);  %s;  slope %.1f µeV per mT\n",
        first(Φs), last(Φs), first(Φs) * B1, last(Φs) * B1,
        isnothing(k) ? "s̄ keeps its sign at ϕ = 0" : @sprintf("s̄ = 0 at Φ ≈ %.3f (B ≈ %.3f mT)", Φs[k], Φs[k] * B1),
        1e3 * (th[end][1] - th[1][1]) / ((last(Φs) - first(Φs)) * B1))

# Range of each theory level σs̄ ± √(Δs² + d²) as ϕ goes around (period 2π: the two kinks swap places), drawn as gray
# bands in the field sweep: the tracked level s̄ − √(Δs² + d²) crosses zero in ϕ wherever its band straddles zero
φband = range(0, 2π, 61)
thφ = [[tk_levels2(r, p.µ, Δ0of(Φ), Δ1of(Φ), n0, n, f2 * Φ, ϕ, Vg) for ϕ in φband] for Φ in Φs]
function levelrange(σ, pm)                                         # (min, max) over ϕ per flux, µeV
    v = [[1e3 * (σ * t[1] + pm * t[2]) for t in ts] for ts in thφ]
    return minimum.(v), maximum.(v)
end
let (lo, hi) = levelrange(1, -1), j = findall(i -> lo[i] < 0 < hi[i], eachindex(Φs))
    @printf("tracked level crosses zero in ϕ for %s\n", isempty(j) ? "no field of the window" :
            @sprintf("B ≈ %.2f–%.2f mT", Φs[first(j)] * B1, Φs[last(j)] * B1))
end

# Soliton levels against the phase at a few fields of the sweep: the four levels nearest zero over the full period 4π
# (Δn = 2), one colour per field, marked with dots of the same colour in the field sweep
Φpick = isnothing(cfg.picks) ?                                    # :setup: seven fields across the window and the best one
    sort(unique([Φs[argmin(abs.(Φs .- x))] for x in range(first(Φs), last(Φs), 7)] ∪ [cfg.Φbest])) :
    [Φs[argmin(abs.(Φs .* B1 .- B))] for B in cfg.picks]          # mT, on the 0.01 Φ₀ grid
cols  = Makie.to_colormap(:tab10)[mod1.(1:length(Φpick), 10)]
φs = tracked_phases(60, odd_period_factor(p))                      # 120 phases over [0, 4π)
εφ = [[soliton(Φ, ϕ) for ϕ in φs] for Φ in Φpick]

# chiralities to draw: (1,) only +, (-1,) only −, (1, -1) both; one is the mirror image ε → −ε of the other.
# Flux panel: both (+ filled, − open circles). Phase panel: only χphase, as lines (the two levels of one chirality,
# lower and upper, do not cross each other: they are coupled by d).
χshow  = (1, -1)
χphase = 1
chiral!(ax, x, y, χ, c; ms = 7) = for (s, kw) in ((1, (; color = c)), (-1, (; color = :transparent, strokecolor = c, strokewidth = 1.5)))
    s in χshow || continue
    sel = findall(==(s), χ)
    isempty(sel) || scatter!(ax, x[sel], y[sel]; markersize = ms, kw...)
end
fig = Figure(size = (1400, 550), fontsize = 18)
ax = Axis(fig[1, 1], xlabel = "B  (mT)", ylabel = "ε  (µeV)",
          title = @sprintf("%s, n₀ = %d, n = %d, µ = %g meV, Vg = %.3g meV, ϕ = %g", cfg.name, n0, n, p.µ, Vg, φ))
for (k, pm) in enumerate((-1, 1))                                  # range over ϕ of the lower and upper level of chirality +
    lo, hi = levelrange(1, pm)
    band!(ax, Φs .* B1, lo, hi, color = (:gray, 0.2), label = k == 1 ? "range over ϕ" : nothing)
end
for σ in χshow, pm in (1, -1)                                      # theory sector σ = numerical chirality σ
    lines!(ax, Φs .* B1, [1e3 * (σ * t[1] + pm * t[2]) for t in th], color = :red, linestyle = :dash,
           label = pm == 1 && σ == first(χshow) ? "theory  σs̄ ± √(Δs² + d²)" : nothing)
end
xs = [Φ * B1 for (Φ, e) in zip(Φs, εs) for _ in e]
chiral!(ax, xs, [1e3 * x[1] for e in εs for x in e], [x[2] for e in εs for x in e], :gray40)
for (Φ, c) in zip(Φpick, cols)                                     # the picked fields, at ϕ = 0
    e = εs[findfirst(==(Φ), Φs)]
    chiral!(ax, fill(Φ * B1, 4), [1e3 * x[1] for x in e], [x[2] for x in e], c; ms = 16)
end
1 in χshow && scatter!(ax, [NaN], [NaN], color = :gray40, label = "chirality +")
-1 in χshow && scatter!(ax, [NaN], [NaN], color = :transparent, strokecolor = :gray40, strokewidth = 1.5, label = "chirality −")
hlines!(ax, 0, color = :black, linewidth = 1)
axislegend(ax, position = :lt)

axφ = Axis(fig[1, 2], xlabel = "ϕ", ylabel = "ε  (µeV)", title = @sprintf("soliton levels against the phase (chirality %s)", χphase > 0 ? "+" : "−"),
           xticks = (0:π:4π, ["0", "π", "2π", "3π", "4π"]))
# The lower (solid) and upper (dashed) level of chirality χphase. They never cross each other (coupled by d); in each
# 2π half-cycle the lower one sits mostly on the soliton passing through the gated side, and that one crosses zero.
αφ = 0.7
for (Φ, c, e) in zip(Φpick, cols, εφ)
    lv = [(x = sort([y[1] for y in es if y[2] == χphase]); length(x) == 2 ? x : [NaN, NaN]) for es in e]
    for (k, ls) in ((1, :solid), (2, :dash))
        lines!(axφ, φs, [1e3 * x[k] for x in lv], color = (c, αφ), linewidth = 3, linestyle = ls)
    end
    lines!(axφ, [NaN], [NaN], color = (c, αφ), linewidth = 3, label = @sprintf("B = %.2f mT", Φ * B1))
end
lines!(axφ, [NaN], [NaN], color = :gray30, linewidth = 3, label = "lower level")
lines!(axφ, [NaN], [NaN], color = :gray30, linewidth = 3, linestyle = :dash, label = "upper level")
hlines!(axφ, 0, color = :black, linewidth = 1)
linkyaxes!(ax, axφ)
ylim = 1.15e3 * maximum(t -> abs(t[1]) + t[2], th)                 # µeV, the largest theory level of the window
ylims!(axφ, -ylim, ylim)                                           # after linking, so both panels keep the zoom
Legend(fig[1, 3], axφ, framevisible = false)
save(figpath("flux_sweep_dn2_$(case).png"), fig)
display(fig)
