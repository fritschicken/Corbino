using Revise
include("setup.jl")

q = merge(base_params, (; R = 550.0, N = 1000, µ = 10.0, n0 = 1, n = 3, Δ0 = 0.198614 + 0.04, Δ1 = 0.200029,
                          Φ = 2.05 * 1.21, mult = 1, λg = Inf))
(;t, hN2) = build(; q...)
# zoom on the wedge of the full scan (µ/2t ∈ [0, 1], Vg/µ ∈ [0.8, 1.2], 50×50, figures/crossing_bands2.png)
n, m = 60, 60
μs = 2t .* range(0.0, 1.0, n)                   # µ/2t step ≈ 0.0075 (was 0.02); µ = 0 has no states
vs = range(0.0, 1.1, m)                          # Vg/µ step ≈ 0.0042 (was 0.0082)
# weak = min(max ε, −min ε): margin of the parity you relax into; strong = max: excited-state energy reached after
# moving φ across the crossing (level_excursions in plots.jl)
weak, strong = zeros(n, m), zeros(n, m)
nev = 2; l = 400
solver = ES.ShiftInvert(ES.ArnoldiMethod(; nev), 0)
prog = Progress(n * m; desc = "gaps ", showspeed = true)
ProgressMeter.update!(prog, 0)                    # draw the bar now, before the first (compiling) point
for (i,μ) in enumerate(μs)
    for (j, v) in enumerate(vs)
        weak[i, j], strong[i, j] = level_excursions(hN2, merge(q, (; µN = μ, Vg = v*μ)), l, solver)
        next!(prog)
    end
end

fig = Figure(size = (1150, 450), fontsize = 18)
for (k, (A, title, label)) in enumerate(((weak, "weak side (preparation)", "min(max ε, −min ε)  (µeV)"),
                                         (strong, "strong side (excitation)", "max(max ε, −min ε)  (µeV)")))
    ax = Axis(fig[1, 2k - 1]; xlabel = "µ/2t", ylabel = "Vg/μ", title)
    hm = heatmap!(ax, μs ./ 2t, vs, 1e3 .* A; colorrange = (0, max(1e3 * maximum(A), eps())))
    Colorbar(fig[1, 2k], hm; label)
end
display(fig)
save(joinpath(@__DIR__, "figures", "crossing_bands_zoom2.png"), fig)


## ── Fig. 4 style (San-Jose & Prada, PRR 8, 013076) for this device ────────────────────────────────────────────────
# BdG spectrum of hN2 vs µ/W, measured from the band center: W = 2t is the half bandwidth, µN = W (1 + µ/W). The 2Δn
# levels nearest zero (the soliton levels) are red. (b) a few periods around the device µ = q.µ, as levels.
# Unlike the paper's Δn = 1 ring, these levels oscillate in µ with period ΔkF R = 1 (two-soliton hybridization for
# Δn = 2; ≈ 0.0064 W near µ/W = −0.19). A grid uniform in µ with ~400 points samples that only a few times per period
# and fakes smooth bands, so the sweep is uniform in θ = kF a0 (µ/W = −cos θ), with ppp points per period.
# (a) the whole band spans ~450 periods, too many to draw as levels (they alias into stripes again), so it shows per
# period the range swept by the soliton levels (red, with their closest approach to zero as a line: a zero crossing
# where it touches 0) and the gap to the other levels (gray from the lowest of them outwards).
vg4 = 0.84                                          # Vg/µN along the sweep (0: no gate, as in the paper)
ppp = 30                                           # points per oscillation period, Δθ = a0/R
xlims4 = (-0.99, 0.99)                             # µ/W range of (a); ±1 are the band edges
solver4 = ES.ShiftInvert(ES.ArnoldiMethod(; nev = 24), 0)
Δn = q.n - q.n0
a0 = q.R * 2sin(π / q.N)

# per θ: the 2Δn soliton energies (sol) and the other nev − 2Δn (rest)
function fig4_sweep(θs; desc)
    prog = Progress(length(θs); desc, showspeed = true)
    sol, rest = Vector{Float64}[], Vector{Float64}[]
    for θ in θs
        µN = 2t * (1 - cos(θ))
        e = real.(first(spectrum(hN2; solver = solver4, q..., µN, Vg = vg4 * µN)))
        p = sortperm(abs.(e))
        push!(sol, e[p[1:2Δn]]); push!(rest, e[p[2Δn+1:end]])
        next!(prog)
    end
    return (; x = -cos.(θs), sol, rest)
end

# per period (ppp consecutive points): center, soliton |ε| range lo..hi, lowest other |ε|
function fig4_envelope(s)
    per = collect(Iterators.partition(eachindex(s.x), ppp))
    xc = [sum(s.x[i]) / length(i) for i in per]
    lo = [minimum(j -> minimum(abs, s.sol[j]), i) for i in per]
    hi = [maximum(j -> maximum(abs, s.sol[j]), i) for i in per]
    edge = [minimum(j -> minimum(abs, s.rest[j]), i) for i in per]
    return (; xc, lo, hi, edge)
end

θa = acos.(.-xlims4)
θ0 = acos(1 - q.µ / 2t)                            # the device µ
sweep_a = fig4_sweep(range(θa..., round(Int, ppp * (θa[2] - θa[1]) * q.R / a0)); desc = "fig4 (a) ")
sweep_b = fig4_sweep(range(θ0 - 3a0 / q.R, θ0 + 3a0 / q.R, 400); desc = "fig4 (b) ")

fig4 = Figure(size = (900, 450), fontsize = 16)
common4 = (; xlabel = "µ/W", limits = (nothing, (-0.5, 0.5)), xgridvisible = false)
ax = Axis(fig4[1, 1]; ylabel = "ε  (meV)", title = "whole band (per-period envelopes)", common4...)
env = fig4_envelope(sweep_a)
top = fill(1.0, length(env.xc))
for sgn in (1, -1)
    band!(ax, env.xc, sgn .* env.edge, sgn .* top; color = (:gray, 0.4))
    band!(ax, env.xc, sgn .* env.lo, sgn .* env.hi; color = (:red, 0.35))
    lines!(ax, env.xc, sgn .* env.lo; color = :red, linewidth = 1.5)
end
vlines!(ax, -cos(θ0); color = :black, linestyle = :dash, linewidth = 1)
ax = Axis(fig4[1, 2]; title = "around µ = $(q.µ) meV", common4...)
for (es, color) in ((sweep_b.rest, :gray), (sweep_b.sol, :red))
    scatter!(ax, repeat(sweep_b.x; inner = length(es[1])), reduce(vcat, es); color, markersize = 3)
end
Label(fig4[0, 1:2], @sprintf("Δ0 = %.3f, Δ1 = %.3f meV,  n0 = %d, n = %d,  Φ = %.2f,  Vg/µ = %g,  W = %.1f meV,  R = %g nm",
                             q.Δ0, q.Δ1, q.n0, q.n, q.Φ, vg4, 2t, q.R); fontsize = 14)
display(fig4)
save(joinpath(@__DIR__, "figures", "crossing_bands_fig2.png"), fig4)
