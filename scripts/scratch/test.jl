using Revise
using CairoMakie
include(joinpath(@__DIR__, "..", "..", "src", "setup.jl"))
include(joinpath(@__DIR__, "..", "..", "src", "two_kink.jl"))
# Strongest Δn = 2 candidate of the analytic survey: the self-consistent Al/Al device of self_consistent.jl
# (R_nm = 500, w0_nm = 150, L_nm = 100, w_nm = 50) with the bulk gap of the inner ring raised by 0.04 meV (Δbulk ≈ 0.24,
# a thinner Al film), at Φ = 2.05 Φ₀ through r = R (B ≈ 5.40 mT):
#   inner ring n0 = 1, Δ0 = 0.1986 + 0.04 meV;  outer ring (Al) n = 3, Δ1 = 0.2000 meV;  Δ1 − Δ0 = −39 µeV  (|Δ| in the
#   middle of each ring, Δmiddle; at the junction edges 0.1981 + 0.04 and 0.2000)
#   2DEG ring at R = R_nm + L_nm/2 = 550 nm: Φ = 2.05 (1 + L/2R)² = 2.4805, µ = 10 meV (from the band bottom)
# Two-kink theory (two_kink.jl, lattice dispersion of N = 1000): crossing ≈ 10.3 µeV at Vg = 8.64 meV, window
# Vg ≈ 7.15–8.90 meV (gate period 0.29 meV). The Δn = 1 reproduction of the paper is in notes/paper_dn1_check.jl.
# (The windings and Little–Parks shapes are those of Al/Al; a real thinner film also has a shorter ξ₀, to be checked
# with the Usadel solve.)
p = merge(base_params, (; R = 550.0, N = 1000, µ = 3.0, n0 = 1, n = 3, Δ0 = 0.198614 + 0.04, Δ1 = 0.200029,
                          Φ = 1.05 * 1.21, Vg = 2.642, mult = 2, λg = Inf))
(; hN2) = build(; p...)
r = (; p.R, p.N, p.m, p.ħ2ome, p.mult)                         # mult: the gate shape of the theory (default 1)
tk(φ) = tk_levels2(r, p.µ, p.Δ0, p.Δ1, p.n0, p.n, p.Φ, φ, p.Vg)   # (s̄, √(Δs² + d²)), meV

nev = 8; l = 200
solver = ES.ShiftInvert(ES.ArnoldiMethod(; nev), 0)

# crossing amplitude: hN2 (bands over φ ∈ [0, π], as in crossing_bands.jl) against the theory
Anum = level_gap(hN2, p, 400, solver)
Ath  = tk_amplitude(r, p.µ, p.Δ0, p.Δ1, p.n0, p.n, p.Φ, p.Vg)
@printf("crossing amplitude:  hN2 %.3f µeV,  theory %.3f µeV\n", 1e3Anum, 1e3Ath)

# spectrum over the full period 2πν of the odd branch (ν = 2 for Δn = 2), theory levels ±s̄ ± √(Δs² + d²) on top
ν  = odd_period_factor(p)
φs = tracked_phases(l, ν)
εs = [sort(real(energies(spectrum(hN2(; p..., ϕ = φ); solver)))) for φ in φs]
th = tk.(φs)

ezoom = 3 * maximum(t -> abs(t[1]) + t[2], th)                   # µeV window: 3× the largest theory level
fig = Figure(size = (900, 550), fontsize = 18)
ax = Axis(fig[1, 1], xlabel = "ϕ", ylabel = "ε  (µeV)",
          title = @sprintf("n₀ = %d, n = %d,  Φ = %.4f,  µ = %g meV,  Vg = %g meV,  Δ1 − Δ0 = %.1f µeV",
                           p.n0, p.n, p.Φ, p.µ, p.Vg, 1e3 * (p.Δ1 - p.Δ0)))
for (φ, e) in zip(φs, εs); scatter!(ax, fill(φ, length(e)), 1e3 .* e, color = :gray, markersize = 5); end
for σ in (1, -1), pm in (1, -1)
    lines!(ax, φs, [1e3 * (σ * t[1] + pm * t[2]) for t in th], color = :red, linestyle = :dash,
           label = σ == pm == 1 ? "theory  ±s̄ ± √(Δs² + d²)" : nothing)
end
hlines!(ax, 0, color = :black, linewidth = 1)
ylims!(ax, -1e3ezoom, 1e3ezoom)
axislegend(ax, position = :rt)
display(fig)

# the same levels as bands of hN2 over the phase (subbands connected through the crossings)
nev = 40; l = 200
solver = ES.ShiftInvert(ES.ArnoldiMethod(; nev), 0)
b = bands(hN2, φs; mapping = φ -> ftuple(; p..., ϕ = φ), solver)
display(qplot(b; hide = :nodes))