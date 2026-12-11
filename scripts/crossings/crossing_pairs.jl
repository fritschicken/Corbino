using Revise
include(joinpath(@__DIR__, "..", "..", "src", "setup.jl"))

# The µ × Vg map of crossing_bands.jl, from the soliton levels at φ = 0 and πνF only (soliton_crossings in plots.jl):
# per soliton pair (one row each, Δn rows), the zero crossing min(|ε(0)|, |ε(πνF)|) where the level changes sign, and
# the difference ε(πνF) − ε(0) of the two levels.
q = merge(base_params, (; R = 550.0, N = 1000, µ = 10.0, n0 = 1, n = 3, Δ0 = 0.198614 + 0.04, Δ1 = 0.200029,
                          Φ = 2.05 * 1.21, mult = 1, λg = Inf))
(; t, hN2) = build(; q...)
Δn = winding_difference(q)

n, m = 200, 200
μs = 2t .* range(0.0, 1.0, n)
vs = range(0.0, 1.0, m)
solver = ES.ShiftInvert(ES.ArnoldiMethod(; nev = 2Δn + 2), 0)
J = velocity_operator(hN2)

crossing, diff = fill(NaN, n, m, Δn), fill(NaN, n, m, Δn)
prog = Progress(n * m; desc = "pairs ", showspeed = true)
for (i, μ) in enumerate(μs), (j, v) in enumerate(vs)
    r = soliton_crossings(hN2, merge(q, (; µN = μ, Vg = v * μ)), solver; J)
    crossing[i, j, :] .= r.crossing
    diff[i, j, :] .= r.diff
    next!(prog)
end

fig = Figure(size = (1150, 450 * Δn), fontsize = 18)
cmax = max(1e3 * maximum(filter(isfinite, crossing); init = 0.0), eps())
dmax = max(1e3 * maximum(abs, filter(isfinite, diff); init = 0.0), eps())
for k in 1:Δn
    ax = Axis(fig[k, 1]; xlabel = "µ/2t", ylabel = "Vg/μ", title = "pair $k: crossing")
    hm = heatmap!(ax, μs ./ 2t, vs, 1e3 .* crossing[:, :, k]; colorrange = (0, cmax))
    Colorbar(fig[k, 2], hm; label = "min(|ε(0)|, |ε(πνF)|)  (µeV)")
    ax = Axis(fig[k, 3]; xlabel = "µ/2t", ylabel = "Vg/μ", title = "pair $k: ε(πνF) − ε(0)")
    hm = heatmap!(ax, μs ./ 2t, vs, 1e3 .* diff[:, :, k]; colorrange = (-dmax, dmax), colormap = :balance)
    Colorbar(fig[k, 4], hm; label = "µeV")
end
display(fig)
save(figpath("crossing_pairs.png"), fig)
