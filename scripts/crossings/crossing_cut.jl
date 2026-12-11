using Revise
include(joinpath(@__DIR__, "..", "..", "src", "setup.jl"))

# Cross cut of the zero-crossing amplitude through the maximum of the zoomed map of crossing_bands.jl
# (figures/crossing_bands_zoom.png: the bright pixel at µ/2t ≈ 0.204, Vg/µ ≈ 0.991, read off the plot).
# Left: along µ at fixed Vg/µ = v0. Right: along Vg/µ at fixed µ/2t = x0. Dashed lines mark the crossing point.
# (Earlier cut at Vg/µ = 0.97, µ/2t ∈ [0.04, 0.12]: figures/crossing_cut_v97.png, smooth, no Fermi-phase oscillation.)
# Diabatic tracking here (diabatic_gap), not level_gap: near depletion (Vg/µ ≈ 0.99) the subbands of bands join the
# level and its zero-energy partner the wrong way, so the level bounces off zero and level_gap gives spurious zeros.
q = merge(base_params, (; R = 550.0, N = 1000, µ = 10.0, n0 = 1, n = 3, Δ0 = 0.198614 + 0.04, Δ1 = 0.200029,
                          Φ = 2.05 * 1.21, mult = 1, λg = Inf))
(; t, hN2) = build(; q...)

x0, v0 = 0.204, 0.991                             # µ/2t, Vg/µ of the maximum
n = 200
xs = range(0.15, 0.35, n)                         # µ/2t at Vg/µ = v0: step 0.001 (map: 0.0075)
vs = range(0.90, 1.02, n)                         # Vg/µ at µ/2t = x0: step 0.0006 (map: 0.0042)
gx, gv = zeros(n), zeros(n)

# As level_gap, but on the diabatic level (diabatic_branches, parallel transport) that starts lowest above zero at
# φ = π/l, followed over φ ∈ [0, π]. across_zero = true carries it through the ≈ 0.1–0.2 µeV anticrossing at zero near
# depletion (with the default :continuity the result there depends on l: crossing at l = 200, none at l = 400).
# Only the l/2 spectra of [0, π] are computed; the second half of the [0, 2π) grid diabatic_branches expects is padded
# with them (ν = 1/2 never reaches it).
function diabatic_gap(h, p, l, solver; across_zero = true, kw...)
    half = [spectrum(h(; p..., ϕ = φ); solver) for φ in tracked_phases(l, 1/2)]
    εk, ψk = [real(energies(sp)) for sp in half], [states(sp) for sp in half]
    edge = clamp(length(εk[1]) ÷ 2 - 2, 0, 4)                       # solver-window check that works for small nev
    (; ε) = diabatic_branches(h, p, l, solver; ν = 1/2, spectra = (vcat(εk, εk), vcat(ψk, ψk)), edge, across_zero, kw...)
    return minimum(ε) < 0 < maximum(ε) ? min(-minimum(ε), maximum(ε)) : 0.0
end

nev = 8; l = 200                                  # same values as nev = 4, l = 400, ~2.5× faster, no edge warnings
solver = ES.ShiftInvert(ES.ArnoldiMethod(; nev), 0)
cut_gap(x, v) = diabatic_gap(hN2, merge(q, (; µN = 2t * x, Vg = v * 2t * x)), l, solver)
prog = Progress(2n; desc = "cross ", showspeed = true)
ProgressMeter.update!(prog, 0)                    # draw the bar now, before the first (compiling) point
for (i, x) in enumerate(xs); gx[i] = cut_gap(x, v0); next!(prog); end
for (i, v) in enumerate(vs); gv[i] = cut_gap(x0, v); next!(prog); end

fig = Figure(size = (1200, 420), fontsize = 18)
ax1 = Axis(fig[1, 1], xlabel = "µ/2t", ylabel = "crossing  (µeV)", title = "Vg/µ = $v0")
ax2 = Axis(fig[1, 2], xlabel = "Vg/µ", title = "µ/2t = $x0")
scatterlines!(ax1, xs, 1e3 .* gx; markersize = 4)
scatterlines!(ax2, vs, 1e3 .* gv; markersize = 4)
vlines!(ax1, x0; color = :black, linestyle = :dash, linewidth = 0.5)
vlines!(ax2, v0; color = :black, linestyle = :dash, linewidth = 0.5)
linkyaxes!(ax1, ax2)
display(fig)
save(figpath("crossing_cross.png"), fig)
