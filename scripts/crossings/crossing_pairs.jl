using Revise
include(joinpath(@__DIR__, "..", "..", "src", "setup.jl"))

# Zero crossings: µ × Vg map from the soliton levels at φ = 0 and πνF only (soliton_crossings in plots.jl), on the old
# geometry tuned for zero crossings: R = 550 nm (N = 1000, a0 = 3.46 nm), Δn = 2 (n0 = 1, n = 3), Δ0 = Δ1 + 40 µeV,
# and Φ = 2.05 · 1.21 ≈ 2.48, where the Doppler shift of Φ − n̄ cancels Δ1 − Δ0 so the soliton levels sit near zero.
# Per soliton pair (one row each, Δn rows, followed by chirality): the zero crossing min(|ε(0)|, |ε(πνF)|) where the
# level changes sign (0: no crossing), and the difference ε(πνF) − ε(0). The levels oscillate in µ with k_F R (period
# 0.0066–0.0094 in µ/2t, about one pixel), which a plain grid aliases into arcs; each pixel is therefore the envelope of
# K samples spread over a window W ≥ one period around it: the largest crossing, and the ε(πνF) − ε(0) of largest
# magnitude. Saved in
# data/crossing_pairs.jld2 (recomputed when the grid or the parameters change). Run with threads: julia --project -t 5 scripts/crossings/crossing_pairs.jl
q = merge(base_params, (; R = 550.0, N = 1000, µ = 10.0, n0 = 1, n = 3, Δ0 = 0.198614 + 0.04, Δ1 = 0.200029,
                          Φ = 2.05 * 1.21, mult = 1, λg = Inf))
Δn = winding_difference(q)
twot = q.ħ2ome / (q.m * (q.R * 2sin(π / q.N))^2)  # 2t of build
xs = range(0.01, 1.0, 140)                        # µ/2t (1: band centre)
K, W = 6, 0.010                                   # samples per pixel, spread over a µ/2t window W around it:
xsub = [x + ((k - 0.5) / K - 0.5) * W for k in 1:K, x in xs]   # W ≥ the period (0.0066–0.0094), K × length(xs)
µs = twot .* vec(xsub)
vs = range(0.0, 0.99, 140)                        # Vg/µ < 1: the ring stays populated everywhere
solver = ES.ShiftInvert(ES.ArnoldiMethod(; nev = 2Δn + 2), 0)

file = datapath("crossing_pairs.jld2")
key = (q, collect(µs), collect(vs))
r = isfile(file) && load(file, "key") == key ? load(file, "r") :
    let r = µvg_map((h, p, J) -> soliton_crossings(h, p, solver; J), q; µs, vs, desc = "pairs ")
        jldsave(file; key, r); r
    end
rs = reshape(r, K, length(xs), length(vs))       # sub-sample, µ pixel, Vg
maxabs(v) = v[argmax(abs.(v))]
crossing = [maximum(rs[l, i, j].crossing[k] for l in 1:K) for i in axes(rs, 2), j in axes(rs, 3), k in 1:Δn]
diff     = [maxabs([rs[l, i, j].diff[k] for l in 1:K]) for i in axes(rs, 2), j in axes(rs, 3), k in 1:Δn]

fig = Figure(size = (1250, 430 * Δn + 40), fontsize = 18)
cmax = max(1e3 * maximum(filter(isfinite, crossing); init = 0.0), 1.0)   # at least 1 µeV (all 0: no crossing)
dmax = max(1e3 * maximum(abs, filter(isfinite, diff); init = 0.0), eps())
for k in 1:Δn
    for (c, (A, title, label, kw)) in enumerate(((crossing, "pair $k: zero crossing (envelope)", "min(|ε(0)|, |ε(πνF)|)  (µeV)",
                                                  (; colorrange = (0, cmax))),
                                                 (diff, "pair $k: ε(πνF) − ε(0) (envelope)", "µeV",
                                                  (; colorrange = (-dmax, dmax), colormap = :balance))))
        ax = Axis(fig[k, 2c - 1]; xlabel = "µ/2t", ylabel = "Vg/µ", title)
        hm = heatmap!(ax, xs, vs, 1e3 .* A[:, :, k]; nan_color = :grey70, kw...)
        Colorbar(fig[k, 2c], hm; label)
    end
end
Label(fig[0, 1:4], @sprintf("R = %g nm, N = %d,  Δ0 = %.1f, Δ1 = %.1f µeV,  n0 = %d, n = %d,  Φ − n̄ = %.3f,  m = %d",
                            q.R, q.N, 1e3q.Δ0, 1e3q.Δ1, q.n0, q.n, q.Φ - (q.n0 + q.n) / 2, q.mult); fontsize = 15)
display(fig)
save(figpath("crossing_pairs.png"), fig)
