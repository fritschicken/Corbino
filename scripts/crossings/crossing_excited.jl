using Revise
include(joinpath(@__DIR__, "..", "figures.jl"))      # the article device and its cases (case_params)

# High swing without a zero crossing: µ × Vg map of the first excited level, the lowest positive (soliton) level at each
# phase (excited_level in plots.jl), on the best device (FIG_DEVICE, Δn = 2, m = 1 at B = 1.945 mT: the R = 1050 nm
# window ceiling). Left: its energy ε(0) at φ = 0, the distance from zero; right: the swing ε(πνF) − ε(0). Points where
# a level crosses zero between 0 and πνF (zero_crossing of excited_level) are grey; solitons crossing each other are not
# masked. Only µ and Vg change: Δ0, Δ1, n0, n and Φ stay those of the device. Star: the device (µ/2t = 0.76, Andreev
# limit Vg = µ − 5Δ̄). Saved in data/crossing_excited.jld2 (recomputed when the grid or the device changes).
# Run with threads: julia --project -t 5 scripts/crossings/crossing_excited.jl
# N = 1200 sites (a0 = 5.5 nm) instead of the 1909 of the fixed lattice spacing: at the device the lowest soliton level
# moves by 0.1 µeV, ε(0) by 3 µeV, the upper level at πνF by 10 µeV. µ in units of 2t of this lattice (2t = ħ²/m a0²
# = 38.8 meV; the device µ = 29.45 meV is µ/2t = 0.76 here, 0.30 for N = 1909).
q = merge(case_params(CASES[3]), (; N = 1200))    # dn2_m1
Δn = winding_difference(q)
twot = q.ħ2ome / (q.m * (q.R * 2sin(π / q.N))^2)  # 2t of build
xs = range(0.01, 1.0, 80)                         # µ/2t (1: band centre)
µs = twot .* xs
vs = range(0.0, 0.99, 80)                         # Vg/µ < 1: the ring stays populated everywhere
solver = ES.ShiftInvert(ES.ArnoldiMethod(; nev = 2Δn + 2), 0)

file = datapath("crossing_excited.jld2")
key = (q, collect(µs), collect(vs))
r = isfile(file) && load(file, "key") == key ? load(file, "r") :
    let r = µvg_map((h, p, J) -> excited_level(h, p, solver; J), q; µs, vs, desc = "excited ")
        jldsave(file; key, r); r
    end
ε0, diff, crosses = getfield.(r, :ε0), getfield.(r, :diff), getfield.(r, :zero_crossing)

fig = Figure(size = (1250, 480), fontsize = 18)
masked(a) = ifelse.(crosses, NaN, 1e3 .* a)
dmax = max(1e3 * maximum(abs, diff[.!crosses]; init = 0.0), eps())
star = (q.µ / twot, q.Vg / q.µ)
for (k, (A, title, kw)) in enumerate(((masked(ε0), "first excited level: ε(0)", (; colormap = :viridis)),
                                       (masked(diff), "swing ε(πνF) − ε(0)", (; colorrange = (-dmax, dmax), colormap = :balance))))
    ax = Axis(fig[1, 2k - 1]; xlabel = "µ/2t", ylabel = "Vg/µ", title)
    hm = heatmap!(ax, xs, vs, A; nan_color = :grey70, kw...)
    scatter!(ax, [star[1]], [star[2]]; marker = :star5, markersize = 20, color = :white, strokecolor = :black,
             strokewidth = 1.5)
    Colorbar(fig[1, 2k], hm; label = "µeV")
end
Label(fig[0, 1:4], @sprintf("R = %g nm, N = %d,  Δ0 = %.1f, Δ1 = %.1f µeV,  n0 = %d, n = %d,  Φ − n̄ = %.3f,  m = %d;  grey: zero crossing",
                            q.R, q.N, 1e3q.Δ0, 1e3q.Δ1, q.n0, q.n, q.Φ - (q.n0 + q.n) / 2, q.mult); fontsize = 15)
display(fig)
save(figpath("crossing_excited.png"), fig)
