using Revise
include(joinpath(@__DIR__, "..", "..", "src", "setup.jl"))

# Levels ε(φ) across the drop of the cross cut along Vg/µ (crossing_cut.jl, figures/crossing_cross.png, right panel):
# at µ/2t = 0.204 the crossing peaks at ≈ 16 µeV (Vg/µ ≈ 0.973) and falls to 0 at Vg/µ ≈ 0.9935.
# One panel per Vg/µ: before the drop, just after it, well after it (gated side depleted from Vg/µ = 1 on).
# Grey dots: all nev levels at each φ. Colour: the diabatic level of crossing_cut.jl (diabatic_branches, parallel
# transport, across_zero = true) that starts lowest above zero at φ = π/l, over φ ∈ [0, π].
q = merge(base_params, (; R = 550.0, N = 1000, µ = 10.0, n0 = 1, n = 3, Δ0 = 0.198614 + 0.04, Δ1 = 0.200029,
                          Φ = 2.05 * 1.21, mult = 1, λg = Inf))
(; t, hN2) = build(; q...)

x0 = 0.204                                        # µ/2t
vs = [0.990, 0.995, 1.01]                         # Vg/µ
nev = 8; l = 200
solver = ES.ShiftInvert(ES.ArnoldiMethod(; nev), 0)
params(x, v) = merge(q, (; µN = 2t * x, Vg = v * 2t * x))

# spectra on φ ∈ [0, π] and the diabatic level over it (as diabatic_gap in crossing_cut.jl)
function diabatic_level(h, p, l, solver; across_zero = true, kw...)
    φs = tracked_phases(l, 1/2)
    half = [spectrum(h(; p..., ϕ = φ); solver) for φ in φs]
    εk, ψk = [real(energies(sp)) for sp in half], [states(sp) for sp in half]
    edge = clamp(length(εk[1]) ÷ 2 - 2, 0, 4)
    (; ε) = diabatic_branches(h, p, l, solver; ν = 1/2, spectra = (vcat(εk, εk), vcat(ψk, ψk)), edge, across_zero, kw...)
    return (; φ = φs, ε, εk)
end

fig = Figure(size = (1400, 450), fontsize = 16)
for (k, v) in enumerate(vs)
    (; φ, ε, εk) = diabatic_level(hN2, params(x0, v), l, solver)
    gap = minimum(ε) < 0 < maximum(ε) ? min(-minimum(ε), maximum(ε)) : 0.0
    ax = Axis(fig[1, k], xlabel = "φ / π", ylabel = k == 1 ? "ε  (µeV)" : "",
              title = "µ/2t = $x0,  Vg/µ = $v\ncrossing = $(round(1e3 * gap; digits = 2)) µeV")
    for (φi, εi) in zip(φ, εk)
        scatter!(ax, fill(φi / π, length(εi)), 1e3 .* εi; color = (:gray, 0.6), markersize = 3)
    end
    lines!(ax, φ ./ π, 1e3 .* ε; color = Makie.wong_colors()[1], linewidth = 3)
    hlines!(ax, 0; color = :black, linewidth = 0.5)
    w = max(40, 1.2 * maximum(abs, 1e3 .* ε))     # µeV
    ylims!(ax, -w, w)
end
display(fig)
save(figpath("crossing_levels_drop.png"), fig)
