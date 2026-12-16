using Revise
include(joinpath(@__DIR__, "..", "..", "src", "setup.jl"))

# The µ × Vg map of crossing_pairs.jl for the first excited band, the lowest positive (soliton) level at each phase
# (excited_level in plots.jl): its energy at φ = 0 and the difference ε(πνF) − ε(0). Points where a level crosses
# zero between 0 and πνF (zero_crossing of excited_level) are grey; solitons crossing each other are not masked.
# Δn = 2 away from the zero-crossing flux: Φ = 2.8 (crossing_pairs.jl uses 2.05·1.21 ≈ 2.48, where the Doppler shift
# cancels Δ1 − Δ0). A 40 × 40 scan of Φ ∈ [1.8, 3] put the largest difference without a crossing, ≈ 65 µeV, here
# (it grows with |Φ − (n0 + n)/2|), with the remaining crossings at µ/2t ≤ 0.1. Above the n0 = 1, n = 3 window of the
# DEVICE of figures.jl (Φ ≲ 2.53).
q = merge(base_params, (; R = 550.0, N = 1000, µ = 10.0, n0 = 1, n = 3, Δ0 = 0.198614 + 0.04, Δ1 = 0.200029,
                          Φ = 2.8, mult = 1, λg = Inf))
(; t, hN2) = build(; q...)
Δn = winding_difference(q)

n, m = 200, 200
μs = 2t .* range(0.0, 1.0, n)
vs = range(0.0, 1.0, m)
solver = ES.ShiftInvert(ES.ArnoldiMethod(; nev = 2Δn + 2), 0)
J = velocity_operator(hN2)

ε0, diff, crosses = fill(NaN, n, m), fill(NaN, n, m), falses(n, m)
prog = Progress(n * m; desc = "excited ", showspeed = true)
for (i, μ) in enumerate(μs), (j, v) in enumerate(vs)
    r = excited_level(hN2, merge(q, (; µN = μ, Vg = v * μ)), solver; J)
    ε0[i, j], diff[i, j], crosses[i, j] = r.ε0, r.diff, r.zero_crossing
    next!(prog)
end

fig = Figure(size = (1150, 450), fontsize = 18)
dmax = max(1e3 * maximum(abs, filter(isfinite, diff[.!crosses]); init = 0.0), eps())
masked(a) = ifelse.(crosses, NaN, a)
ax = Axis(fig[1, 1]; xlabel = "µ/2t", ylabel = "Vg/μ", title = "first excited band: ε(0),  Φ = $(q.Φ)")
hm = heatmap!(ax, μs ./ 2t, vs, 1e3 .* masked(ε0); nan_color = :grey70)
Colorbar(fig[1, 2], hm; label = "µeV")
ax = Axis(fig[1, 3]; xlabel = "µ/2t", ylabel = "Vg/μ", title = "first excited band: ε(πνF) − ε(0)")
hm = heatmap!(ax, μs ./ 2t, vs, 1e3 .* masked(diff); colorrange = (-dmax, dmax), colormap = :balance,
              nan_color = :grey70)
Colorbar(fig[1, 4], hm; label = "µeV")
display(fig)
save(figpath("crossing_excited_Phi$(q.Φ).png"), fig)
