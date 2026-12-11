using Revise
include(joinpath(@__DIR__, "..", "..", "src", "setup.jl"))
include(joinpath(@__DIR__, "..", "..", "src", "two_kink.jl"))

# Two-kink theory (two_kink.jl, tk_amplitude) of the zero-crossing amplitude in the regime of crossing_bands.jl, for
# comparison with hN2:
#   left:  same grid as the zoomed map (figures/crossing_bands_zoom.png): µ/2t ∈ [0.01, 0.45], Vg/µ ∈ [0.8, 1.05], 60×60
#   right: same cut as the right panel of crossing_cut.jl (figures/crossing_cross.png): µ/2t = 0.204, Vg/µ ∈ [0.90, 1.02]
# The theory needs a populated ring (µ − V(θ) > 0 everywhere, Andreev approximation), i.e. Vg/µ < 1: blank above.
q = merge(base_params, (; R = 550.0, N = 1000, µ = 10.0, n0 = 1, n = 3, Δ0 = 0.198614 + 0.04, Δ1 = 0.200029,
                          Φ = 2.05 * 1.21, mult = 1, λg = Inf))
(; t) = build(; q...)
r = (; q.R, q.N, q.m, q.ħ2ome, q.mult)
amp(x, v) = v < 1 ? tk_amplitude(r, 2t * x, q.Δ0, q.Δ1, q.n0, q.n, q.Φ, v * 2t * x) : NaN   # meV; x = µ/2t, v = Vg/µ

xs = range(0.01, 0.45, 60)
vs = range(0.8, 1.05, 60)
theory = [amp(x, v) for x in xs, v in vs]

x0 = 0.204
vcut = range(0.90, 1.02, 200)
tcut = [amp(x0, v) for v in vcut]

fig = Figure(size = (1200, 450), fontsize = 18)
ax1 = Axis(fig[1, 1], xlabel = "µ/2t", ylabel = "Vg/µ", title = "two-kink theory")
hm = heatmap!(ax1, xs, vs, 1e3 .* theory; colorrange = (0, 1e3 * maximum(filter(!isnan, theory))))
hlines!(ax1, 1; color = :white, linestyle = :dash, linewidth = 1)
vlines!(ax1, x0; color = :white, linestyle = :dot, linewidth = 1)
Colorbar(fig[1, 2], hm, label = "crossing  (µeV)")
ax2 = Axis(fig[1, 3], xlabel = "Vg/µ", ylabel = "crossing  (µeV)", title = "theory,  µ/2t = $x0")
scatterlines!(ax2, vcut, 1e3 .* tcut; markersize = 4)
vlines!(ax2, 1; color = :black, linestyle = :dash, linewidth = 0.5)
display(fig)
save(figpath("crossing_theory.png"), fig)
