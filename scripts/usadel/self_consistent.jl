using CairoMakie, Printf, JLD2, ProgressMeter

# The Usadel solver (geometry, solve_body, Δjunction, …) lives in corbino_sc.jl, shared with junction_params
include(joinpath(@__DIR__, "..", "..", "src", "paths.jl"))   # figpath, datapath
include(joinpath(@__DIR__, "..", "..", "src", "usadel", "corbino_sc.jl"))
using .CorbinoSC: usadel_settings, geometry, solve_body, Δjunction, Δmiddle

# Self-consistent order parameters of the two superconductors of a Corbino Josephson junction
# (San-Jose & Prada, Phys. Rev. Research 8, 013076 (2026)) against the applied field B:
# an inner ring R − w0 ≤ r ≤ R (a disk for w0 = R) and an outer ring R + L ≤ r ≤ R + L + w, thin superconducting films
# (field unscreened), separated by the 2DEG junction of length L. Δ₀, Δ₁ are |Δ| in the middle of each body (r = R − w0/2,
# R + L + w/2; Δmiddle), as are the Little–Parks curves of panel 1; the edge values facing the junction (Δjunction) are kept
# in the caches and the setup file as Δ0edge, Δ1edge.
# Each superconductor is solved on its own with the radial Usadel functional of exercise6.jl, with its own material
# (bulk gap and coherence length), so the two bodies can be different superconductors.
# Flux convention: Φ is the flux through r = R, πR²B; the 2DEG at mid-junction sees Φ (1 + L/2R)².

# ── device ────────────────────────────────────────────────────────────────────────────
R_nm      = 300.0         # outer radius of the inner body (junction edge)
w0_nm     = 50.0         # width of the inner ring, R_nm − w0_nm ≤ r ≤ R_nm; w0_nm = R_nm gives the solid disk
L_nm      = 100.0         # junction length: gap between the inner body and the inner edge of the outer ring
w_nm      = 50.0         # width of the outer ring

# ── materials of the two bodies ─────────────────────────────────────────────────────────
# Δbulk_meV: bulk gap; ξ0_nm: ξ₀ = √(ħD/2πk_BT_c) of the film (the paper's ξ ≈ 100 nm). Both bodies are solved at the
# same reduced temperature T/T_c (below), deep in the low-T limit for either material.
Al = (; name = "Al", Δbulk_meV = 0.2, ξ0_nm = 60.0)
Pb = (; name = "Pb", Δbulk_meV = 1.3, ξ0_nm = 50.0)     # dirty-film ξ₀: an estimate, set it for your films
Althin = (; name = "Al thin", Δbulk_meV = 0.22, ξ0_nm = 55.0)   # thinner Al film: higher T_c, shorter ξ₀
Al24   = (; name = "Al 0.24", Δbulk_meV = 0.24, ξ0_nm = 55.0)   # still thinner Al: the strongest Δn = 2 candidate
                                                                # (test.jl; ξ₀ an estimate, as for the D0.24 ring cache)
mat_outer = Al       # outer ring (Δ₁)
mat_inner = Al24     # inner ring (Δ₀); Al24 + Al outer, R_nm = 500, µ2deg_meV = 10: the candidate of test.jl
# ── 2DEG (only for the predicted zero crossings of panels 3–4) ─────────────────────────────
µ2deg_meVs = range(15.0, 35.0, 9)   # chemical potentials of the 2DEG scanned in panel 3 (meV, from the band bottom;
                          # µ/2t ≈ 0.15–0.36 for N2deg = 1000, R2 = 550 nm: the regime of the largest crossings of
                          # crossing_bands.jl / crossing_cut.jl)
m2deg     = 0.065         # effective mass, in mₑ
ħ2ome     = 76.2          # ħ²/mₑ in meV nm²
µeff_min  = 1.0           # panels 3–4 scan the gate amplitude Vg up to µ − µeff_min Δ̄: the two-kink theory (Andreev
                          # approximation) needs Δ̄ ≪ µ − Vg; against hN2 (diabatic cut, µ/2t = 0.204) it holds to ~10%
                          # up to Vg/µ ≈ 0.99, i.e. µ − Vg ≈ Δ̄
Vg_frac_min = 0.8         # Δn = 2: the gate scan starts at Vg = Vg_frac_min µ (the crossings sit at Vg/µ ≈ 0.9–0.99;
                          # from 0 it costs ~5× more). Δn = 1 is scanned from Vg = 0 (cheap, its window opens at a threshold)
N2deg     = 1000          # dispersion of the 2DEG: 0 continuum; N > 0 that of the tight-binding ring of build (hN2, N sites)

# ── Usadel parameters (reduced units: energy δω = 2πT_c, length ξ₀, T in units of T_c) ──
T      = 0.1              # temperature in T_c
ωD     = 5.0              # Debye cutoff in δω
Δ0     = 0.2807           # bulk gap at this T, in δω
h      = 0.1              # target radial cell, in ξ₀
fluxes = 0:0.01:3.0      # Φ/Φ₀ through r = R, πR²B

Φ₀   = 2.067833848e-15                                    # h/2e in Wb
B_mT = Φ₀ / (π * (R_nm * 1e-9)^2) * 1e3                   # field of one Φ₀ through r = R, in mT
us_inner = usadel_settings(; T, ωD, Δ0, h, mat_inner.Δbulk_meV)   # one δω in meV differs per material
us_outer = usadel_settings(; T, ωD, Δ0, h, mat_outer.Δbulk_meV)

# --- geometry, cached branches -----------------------------------------------------
# Every branch (ground and metastable) of each body is saved in data/: columns body, winding n, flux Φ, |Δ| at the
# junction [meV], ΔΩ (free energy per area, reduced units). The inner body and the outer ring have separate cache files
# named after the parameters they depend on, so changing L_nm or w_nm only re-solves the outer ring, and w0_nm only the
# inner body (the solid disk, w0_nm = R_nm, keeps its old file name). A body with a bulk gap other than Al's 0.2 meV gets
# _D<gap> in its file name (Al keeps the old names). recompute = true forces a new solve.
recompute = false
0 < w0_nm ≤ R_nm || throw(ArgumentError("w0_nm = $w0_nm must be in (0, R_nm = $R_nm]"))
isdisk = w0_nm == R_nm
inner  = isdisk ? "disk" : "inner"          # body name in the cache files
# radii in units of each body's own ξ₀; the junction radius Rj = R_nm sets the flux convention for both
ξi, ξo = mat_inner.ξ0_nm, mat_outer.ξ0_nm
inner_geo = geometry((R_nm - w0_nm) / ξi, R_nm / ξi, max(round(Int, w0_nm / ξi / h), 2), R_nm / ξi)
ring_geo  = geometry((R_nm + L_nm) / ξo, (R_nm + L_nm + w_nm) / ξo, max(round(Int, w_nm / ξo / h), 2), R_nm / ξo)

data(f) = datapath(f)
gaptag(m) = m.Δbulk_meV == 0.2 ? "" : @sprintf("_D%g", m.Δbulk_meV)
# flux grid in the name: step and end, plus the start when it is not 0 (grids from 0 keep the old names)
fluxtag = (first(fluxes) == 0 ? "" : @sprintf("%g-", first(fluxes))) * @sprintf("%g-%g", step(fluxes), last(fluxes))
innerfile = data(isdisk ?
    @sprintf("corbino_disk_xi%g%s_R%g_h%g_Phi%s.csv", ξi, gaptag(mat_inner), R_nm, h, fluxtag) :
    @sprintf("corbino_inner_xi%g%s_R%g_w0%g_h%g_Phi%s.csv", ξi, gaptag(mat_inner), R_nm, w0_nm, h, fluxtag))
ringfile  = data(@sprintf("corbino_ring_xi%g%s_R%g_L%g_w%g_h%g_Phi%s.csv", ξo, gaptag(mat_outer), R_nm, L_nm, w_nm, h,
                          fluxtag))

# a cache file is used only if it holds every flux of the grid (older files named without the start may cover less)
# and the mid-body gap column Delta_mid_meV (older files hold only the junction edge: re-solved)
covers(path) = occursin("Delta_mid_meV", first(eachline(path))) && issubset(round.(fluxes, digits = 4),
                        Set(round(parse(Float64, split(l, ',')[3]), digits = 4) for l in Iterators.drop(eachline(path), 1)))
function load_or_solve(name, geo, path, us, mat)
    (recompute || !isfile(path) || !covers(path)) || return path
    @printf("%s (%s): %.2f–%.2f ξ₀ (%d cells), %d Matsubara frequencies, ξ₀ = %g nm, Δbulk = %g meV\n",
            name, mat.name, geo.Rin, geo.Rout, geo.N, length(us.ωs), mat.ξ0_nm, mat.Δbulk_meV)
    body = solve_body(name, geo, fluxes, us)
    mkpath(dirname(path))
    open(path, "w") do io
        println(io, "body,n,Phi,Delta_meV,dOmega,Delta_mid_meV")      # Delta_meV: junction edge; Delta_mid_meV: middle
        for n in sort(collect(keys(body.branches))), r in body.branches[n]
            @printf(io, "%s,%d,%.4f,%.6f,%.6e,%.6f\n", name, n, r.Φ, Δjunction(body.geo, r, us), r.ΔΩ,
                    Δmiddle(body.geo, r, us))
        end
    end
    return path
end

load_or_solve(inner, inner_geo, innerfile, us_inner, mat_inner)
load_or_solve("ring", ring_geo, ringfile, us_outer, mat_outer)

# --- figure: Little–Parks oscillations of |Δ| in the middle of each body ----------------
# From the saved branches: at each flux, the ground state of each body is the winding with the lowest ΔΩ < 0.
function ground_from_file(paths = (innerfile, ringfile))
    best = Dict{Tuple{String, Float64}, NTuple{4, Any}}()   # (body, Φ) => (n, Δ edge, Ω, Δ middle)
    for path in paths, line in Iterators.drop(eachline(path), 1)
        body, n, Φ, Δ, Ω, Δm = split(line, ',')
        k = (body, round(parse(Float64, Φ), digits = 4))
        n, Δ, Ω, Δm = parse(Int, n), parse(Float64, Δ), parse(Float64, Ω), parse(Float64, Δm)
        Ω < 0 && Ω < get(best, k, (0, 0.0, 0.0, 0.0))[3] && (best[k] = (n, Δ, Ω, Δm))
    end
    get_(body) = [get(best, (body, round(Φ, digits = 4)), (-1, 0.0, 0.0, 0.0)) for Φ in fluxes]
    return get_(inner), get_("ring")
end

disk_gs, ring_gs = ground_from_file()
Φs = collect(fluxes)
cdisk, cring = Makie.wong_colors()[1], Makie.wong_colors()[2]
innerlabel = isdisk ? "inner disk" : "inner ring"

fig = Figure(size = (1250, 1400), fontsize = 18)
Label(fig[0, 1:2], isdisk ?
    @sprintf("%s disk  R = %g nm  (ξ₀ = %g nm)     junction  L = %g nm     %s outer ring  w = %g nm  (ξ₀ = %g nm)",
             mat_inner.name, R_nm, ξi, L_nm, mat_outer.name, w_nm, ξo) :
    @sprintf("%s inner ring  R = %g nm, w₀ = %g nm  (ξ₀ = %g nm)     junction  L = %g nm     %s outer ring  w = %g nm  (ξ₀ = %g nm)",
             mat_inner.name, R_nm, w0_nm, ξi, L_nm, mat_outer.name, w_nm, ξo), font = :bold, fontsize = 18, tellwidth = false)
# Both bodies against the field B, on the same axis as panels 2–4 (B = Φ B_mT). Dotted lines: half-integer flux
# through the middle of each body, r_mid = R − w0/2 (R/2 for the disk) and R + L + w/2, near its Little–Parks minima.
Bs = Φs .* B_mT
rmid0, rmid1 = isdisk ? R_nm / 2 : R_nm - w0_nm / 2, R_nm + L_nm + w_nm / 2
ax1 = Axis(fig[1, 1], ylabel = "|Δ| in the middle  (meV)", xlabel = "B  (mT)")
for (r, c, name) in ((rmid0, cdisk, innerlabel), (rmid1, cring, "outer ring"))
    Bhalf = B_mT / (r / R_nm)^2                                   # field of one Φ₀ through r
    vlines!(ax1, Bhalf .* (0.5:1:last(Bs) / Bhalf), color = (c, 0.6), linestyle = :dot, linewidth = 1.5,
            label = "half-integer flux, $name middle")
end
lines!(ax1, Bs, getindex.(disk_gs, 4), color = cdisk, linewidth = 3.5,
       label = @sprintf("Δ₀   %s (%s), r = %g nm", innerlabel, mat_inner.name, rmid0))
lines!(ax1, Bs, getindex.(ring_gs, 4), color = cring, linewidth = 3.5,
       label = @sprintf("Δ₁   outer ring (%s), r = %g nm", mat_outer.name, rmid1))
for m in unique((mat_inner, mat_outer))
    hlines!(ax1, m.Δbulk_meV, color = :gray, linestyle = :dash, linewidth = 2, label = "bulk Δ $(m.name) = $(m.Δbulk_meV) meV")
end

ax2 = Axis(fig[2, 1], ylabel = "winding,  flux / Φ₀")
axB = Axis(fig[2, 1], xaxisposition = :top, xlabel = "B  (mT)")              # field axis on panel 2 (flux through r = R)
hideydecorations!(axB); hidespines!(axB); axB.xgridvisible = false; axB.ygridvisible = false
n0s, ns = getindex.(disk_gs, 1), getindex.(ring_gs, 1)
# Flux through the 2DEG at mid-junction, r = R + L/2 (the Φ of build), and the midpoint (n₀ + n)/2 of the windings.
# Their difference (Doppler shift) and the gap asymmetry Δ₁ − Δ₀ shift the soliton levels; panel 3 shows the best zero
# crossing they allow (one-kink theory for Δn = 1, two-kink theory for Δn = 2, below).
Φ2deg = Φs .* (1 + L_nm / (2R_nm))^2
midn  = [a ≥ 0 && b ≥ 0 ? (a + b) / 2 : NaN for (a, b) in zip(n0s, ns)]
# Δn = n − n₀ = Δn_target windows (both bodies superconducting), shaded in all panels; panels 3–4 cover Δn = 1 and 2
Δn_target = 2
Δn2 = [a ≥ 0 && b ≥ 0 && b - a == Δn_target for (a, b) in zip(n0s, ns)]
dΦ = step(fluxes)
ax3 = Axis(fig[3, 1], ylabel = "best zero crossing  (µeV)")
ax4 = Axis(fig[4, 1], xlabel = "Φ / Φ₀   (flux through r = R)", ylabel = "window in Vg  (meV)")
xscale(ax) = ax === ax1 ? B_mT : 1.0                              # panel (a) is in mT, panels 2–4 in Φ/Φ₀
for (k, i) in enumerate(findall(Δn2)), ax in (ax1, ax2, ax3, ax4)
    vspan!(ax, (Φs[i] - dΦ/2) * xscale(ax), (Φs[i] + dΦ/2) * xscale(ax), color = (:orange, 0.18),
           label = k == 1 ? "Δn = $Δn_target window" : nothing)
end
Δn1 = [a ≥ 0 && b ≥ 0 && b - a == 1 for (a, b) in zip(n0s, ns)]
for (k, i) in enumerate(findall(Δn1)), ax in (ax1, ax2, ax3, ax4)
    vspan!(ax, (Φs[i] - dΦ/2) * xscale(ax), (Φs[i] + dΦ/2) * xscale(ax), color = (:green, 0.18),
           label = k == 1 ? "Δn = 1 window" : nothing)
end
stairs!(ax2, Φs, round.(Φs), step = :center, color = :red, linestyle = :dash, linewidth = 1.5,
        label = "paper: n = round(Φ/Φ₀)")
scatterlines!(ax2, Φs, n0s, color = cdisk, markersize = 7, linewidth = 2.5, label = "n₀   $innerlabel")
scatterlines!(ax2, Φs, ns, color = cring, markersize = 7, linewidth = 2.5, label = "n    outer ring")
lines!(ax2, Φs, midn, color = :black, linestyle = :dot, linewidth = 2.5, label = "(n₀ + n)/2   midpoint")
lines!(ax2, Φs, Φ2deg, color = :black, linewidth = 2.5, label = "Φ₂DEG   flux at r = R + L/2")

# Panels 3 and 4: best zero crossing of the soliton level and its window, from the two-kink theory of
# notes/soliton_crossings.tex (Andreev approximation; Δn = n − n₀ = 1 further below). The two solitons sit at the kinks
# θ₁ = π/2 − φ/2, θ₂ = θ₁ + π of Re Δ = 2Δ̄ cos(θ + φ/2) (Δ̄ = (Δ₀+Δ₁)/2). Each level is shifted by
#     s_i = ħv_F(θ_i) q + (Δ₁ − Δ₀) e^{−ħv_F/8Δ̄R₂},   q = (Φ₂DEG − (n₀+n)/2)/2R₂,   R₂ = R + L/2
# (Doppler shift + gap asymmetry), and the two are coupled through both arcs of the ring,
#     d = |t_A − t_B e^{iχ}|,   t_{A,B} = √(√(ħv₁ ħv₂)·2Δ̄/πR₂) e^{−S_{A,B}},   S = ∫_arc |2Δ̄ cos(θ + φ/2)| R₂dθ / ħv_F(θ),
# with χ = ∮k_F dx − π(n₀+n)/2 the Fermi phase around the ring. The tracked level is ε_t(φ) = s̄ − √(Δs² + d²) and its
# crossing amplitude min(max ε_t, −min ε_t) over φ ∈ [0, π] is what level_gap (crossing_bands.jl) measures. χ advances
# by 2π every gate period δVg = 2π/|dχ/dVg| (a few % of µ), so the crossings come in windows of Vg. For every Δn = 2
# flux point and every µ of µ2deg_meVs the gate V(θ) = Vg(1 − cos θ)/2 is scanned over [Vg_frac_min µ, µ − µeff_min Δ̄]
# in steps of δVg/40: panel 3 shows the largest amplitude over µ and Vg (grey: the µ holding it), panel 4 the window
# holding it (at that µ): the contiguous range of Vg around Vg_best in which the level
# crosses zero (resolution δVg/40; cut at the ends of the scan), with the gate period δVg ≈ 2ħv_F/R₂ for scale. A window
# as long as δVg means the level crosses for any gate voltage nearby.
# Checked against hN2 (N = 500, µ = 6.5 meV): window positions to 0.003 µ, amplitudes to ~0.05 µeV.
# Δn = 1 (the paper's case, n₀ = 0, n = 1; San-Jose & Prada Eq. (3) + (A1)): Re Δ = 2Δ̄ cos((θ + φ)/2) changes sign
# once, at θ_k = π − φ, with slope Δ̄ (half that of a Δn = 2 kink). The single soliton has nothing to couple to (its
# tunnelling around the whole ring, ~e^{−(S_A+S_B)}, is neglected), so its levels are ±s with
#     s = ⟨ħv_F⟩ q + (Δ₁ − Δ₀) γ,   q = (Φ₂DEG − (n₀+n)/2)/2R₂,   ⟨f⟩ = ∫ f |ψ|² / ∫ |ψ|²,   γ = ⟨cos((θ − θ_k)/2)⟩,
# averaged over the paper's soliton envelope |ψ|² = exp(−(4 sin((θ − θ_k)/4))²/δϕ²), δϕ² = ħv_F(θ_k)/R₂Δ̄ (γ ≈ e^{−δϕ²/16}).
# A zero crossing wherever the Doppler shift and the gap asymmetry cancel. Without a gate s does not depend on φ (the
# paper's crossings are in Φ or Δ₁ − Δ₀); the gate makes ⟨ħv_F⟩ depend on the kink position, so s(φ) changes sign when
# −(Δ₁ − Δ₀)γ/q lies between its ungated (θ_k = 0) and gated (θ_k = π) values. The soliton is wide (δϕ ~ 1 rad for
# ξ ~ R), so the average matters: against hN2 (test.jl: R = 1 µm, Vg = 20 meV) it gets s to ~0.1 µeV and the crossing
# phase to the grid, where the kink-centre v_F overshoots s by 30%. No Fermi phase χ enters: the window opens at a
# threshold Vg and stays open, so there is no gate period for Δn = 1.
Δ0s, Δ1s = getindex.(disk_gs, 4), getindex.(ring_gs, 4)            # middle of each body (Δmiddle)
Δ0edge, Δ1edge = getindex.(disk_gs, 2), getindex.(ring_gs, 2)     # junction edge (Δjunction)
R2 = R_nm + L_nm / 2                                              # radius of the 2DEG, nm
# The formulas live in two_kink.jl (tk_levels2, tk_shift1, tk_amplitude, tk_period), with every parameter explicit, so
# the long gate scans run without global variables; r2 sets the dispersion (N2deg = 0: continuum).
include(joinpath(@__DIR__, "..", "..", "src", "two_kink.jl"))
r2 = (; R = R2, N = N2deg, m = m2deg, ħ2ome)

# Best crossing over µ ∈ µ2deg_meVs and the gate scan Vg ∈ [Vg_frac_min µ, µ − µeff_min Δ̄] (Δn = 1: from Vg = 0):
# best_crossing in two_kink.jl at every µ, the largest kept. best[i] = (amplitude, Vg at the best, width of the window of
# Vg holding it, gate period there, whether the window is cut by an end of the scan, µ at the best; meV).
# Threaded over the flux points (~4.5 s per µ and Δn = 2 flux point on one thread): start Julia with threads.
Δns  = [a ≥ 0 && b ≥ 0 ? b - a : -1 for (a, b) in zip(n0s, ns)]   # −1: a body is normal
ok3  = [Δn == 2 for Δn in Δns]                                   # only Δn = 2 is scanned (Δn = 1 not of interest now;
                                                                  # [Δn in (1, 2) for Δn in Δns] brings it back)
best = fill((NaN, NaN, NaN, NaN, false, NaN), length(Φs))
# Cache of the scan, one CSV per device, materials and scan settings (data/best_crossings_….csv), one row per scanned
# flux point. A row is reused if its windings and gaps (to 1e-6 meV) still match the Usadel ground state, so a changed
# device or a re-solved cache only recomputes what changed; recompute_best = true forces the whole scan.
recompute_best = false
matname(m) = replace(m.name, " " => "") * gaptag(m)
bestfile = data(@sprintf("best_crossings_R%g_w0%g_L%g_w%g_%s-%s_mu%g-%g-%d_vg%g_emin%g_N%d.csv", R_nm, w0_nm, L_nm, w_nm,
                         matname(mat_inner), matname(mat_outer), first(µ2deg_meVs), last(µ2deg_meVs), length(µ2deg_meVs),
                         Vg_frac_min, µeff_min, N2deg))
cached = Dict{Float64, Any}()
if !recompute_best && isfile(bestfile)
    for line in Iterators.drop(eachline(bestfile), 1)
        f = split(line, ',')
        Φ, n0c, nc, Δ0c, Δ1c = parse(Float64, f[1]), parse(Int, f[2]), parse(Int, f[3]), parse(Float64, f[4]), parse(Float64, f[5])
        A, Vg, w, P, µb = parse.(Float64, f[[6, 7, 8, 9, 11]])
        cached[round(Φ, digits = 4)] = (n0c, nc, Δ0c, Δ1c, (A, Vg, w, P, f[10] == "true", µb))
    end
end
hit(i) = (c = get(cached, round(Φs[i], digits = 4), nothing); c !== nothing && c[1] == n0s[i] && c[2] == ns[i] &&
         abs(c[3] - Δ0s[i]) < 1e-6 && abs(c[4] - Δ1s[i]) < 1e-6)
need = findall(ok3)
todo = filter(!hit, need)
for i in setdiff(need, todo); best[i] = cached[round(Φs[i], digits = 4)][5]; end
@printf("best crossings: %d flux points from %s, %d to compute\n", length(need) - length(todo), basename(bestfile), length(todo))
prog = Progress(length(todo); desc = "best crossings ", showspeed = true)
Threads.@threads for i in todo
    vmin = Δns[i] == 2 ? Vg_frac_min : 0.0
    cands = [(best_crossing(r2, µ, Δ0s[i], Δ1s[i], n0s[i], ns[i], Φ2deg[i]; µmin = µeff_min, Vgmin = vmin * µ)..., µ)
             for µ in µ2deg_meVs]
    best[i] = cands[argmax([isnan(c[1]) ? -Inf : c[1] for c in cands])]
    next!(prog)
end
if !isempty(todo)                                                 # rewrite the cache: all scanned flux points
    open(bestfile, "w") do io
        println(io, "Phi,n0,n,Delta0_meV,Delta1_meV,crossing_meV,Vg_meV,window_meV,period_meV,cut,mu_meV")
        for i in need
            A, Vg, w, P, c, µb = best[i]
            @printf(io, "%.4f,%d,%d,%.6f,%.6f,%.6e,%.6f,%.6f,%.6f,%s,%.4f\n", Φs[i], n0s[i], ns[i], Δ0s[i], Δ1s[i],
                    A, Vg, w, P, c, µb)
        end
    end
    println("best crossings saved to ", bestfile)
end
µbest = [b[1] > 0 ? b[6] : NaN for b in best]                     # µ at the best crossing, meV
ib_all = argmax([isnan(b[1]) ? -Inf : b[1] for b in best])
µ2deg_meV = isnan(best[ib_all][6]) ? first(µ2deg_meVs) : best[ib_all][6]   # µ of the overall best (saved for scripts)
Abest = [1e3 * b[1] for b in best]                                # µeV
wbest = [b[1] > 0 ? b[3] : NaN for b in best]                     # window in Vg, meV
Pbest = [b[1] > 0 ? b[4] : NaN for b in best]                     # gate period (Δn = 2 only), meV
for (dn, col, lab) in ((2, :black, "Δn = 2  (two kinks)"), (1, :darkgreen, "Δn = 1  (one kink)"))
    A = [Δns[i] == dn ? Abest[i] : NaN for i in eachindex(Φs)]
    any(isfinite, A) && scatterlines!(ax3, Φs, A, color = col, markersize = 8, linewidth = 2.5, label = lab)
end
text!(ax3, 0.01, 0.97, space = :relative, align = (:left, :top), fontsize = 15,
      text = @sprintf("Δn = 2: best over µ ∈ [%g, %g] meV and Vg ∈ [%gµ, µ − %gΔ̄]",
                      first(µ2deg_meVs), last(µ2deg_meVs), Vg_frac_min, µeff_min))
ax3r = Axis(fig[3, 1], yaxisposition = :right, ylabel = "µ at the best  (meV)")   # grey: the µ holding the best
hidexdecorations!(ax3r); hidespines!(ax3r); ax3r.xgridvisible = false; ax3r.ygridvisible = false
scatter!(ax3r, Φs, µbest, color = (:gray, 0.7), marker = :diamond, markersize = 7)
ylims!(ax3r, 0.9 * first(µ2deg_meVs), 1.05 * last(µ2deg_meVs)); linkxaxes!(ax3, ax3r)
iw = findall(isfinite, wbest)                                     # flux points with a crossing
cut = [b[5] for b in best]                                        # window cut by the end of the gate scan
for (dn, col) in ((2, :purple), (1, :darkgreen)), (iscut, α) in ((false, 0.8), (true, 0.3))
    sel = filter(i -> Δns[i] == dn && cut[i] == iscut, iw)
    isempty(sel) || barplot!(ax4, Φs[sel], wbest[sel], width = 0.8dΦ, color = (col, α),
                             label = "Δn = $dn window" * (iscut ? ",\ncut by the end\nof the gate scan" : ""))
end
iP = findall(isfinite, Pbest)
isempty(iP) || scatter!(ax4, Φs[iP], Pbest[iP], marker = :hline, markersize = 26, color = :black,
                        label = "gate period δVg\n(≈ 2ħvF / R₂, Δn = 2)")
ylims!(ax3, 0, nothing); ylims!(ax4, 0, nothing)

println(@sprintf("\nBest zero crossing of the soliton level (Δn = 1: one kink, Δn = 2: two kinks; µ ∈ [%g, %g] meV, Vg ∈ [%gµ, µ − %gΔ̄]):",
                 first(µ2deg_meVs), last(µ2deg_meVs), Vg_frac_min, µeff_min))
println("    Φ/Φ₀    B [mT]   n₀  n  Δn   crossing [µeV]   at µ [meV]   at Vg [meV]   Vg/µ    window [meV]   gate period [meV]")
for i in findall(ok3)
    A, Vg, w, P, c, µb = best[i]
    A > 0 ? @printf("  %6.3f  %7.3f   %2d %2d  %2d      %6.3f        %6.2f       %6.3f      %6.4f    %6.3f%s         %s\n",
                    Φs[i], Φs[i] * B_mT, n0s[i], ns[i], Δns[i], 1e3A, µb, Vg, Vg / µb, w, c ? "+" : " ",
                    isfinite(P) ? @sprintf("%6.3f", P) : "   —") :
            @printf("  %6.3f  %7.3f   %2d %2d  %2d      no crossing\n", Φs[i], Φs[i] * B_mT, n0s[i], ns[i], Δns[i])
end
any(ok3) ? println("  (+: window cut by the end of the gate scan, µ − µeff_min Δ̄)") : println("  no Δn = 2 flux points")
# Legends to the right of each panel, so they never cover the curves; panel letters top left
for (row, ax) in enumerate((ax1, ax2, ax3, ax4))
    Legend(fig[row, 2], ax, framevisible = false, labelsize = 16, patchsize = (28, 16), rowgap = 4,
           halign = :left, tellheight = false)
    Label(fig[row, 1, TopLeft()], "($('a' + row - 1))", fontsize = 22, font = :bold, padding = (0, 10, 6, 0))
end

linkxaxes!(ax2, ax3, ax4)
linkxaxes!(ax1, axB)                                               # panel 1 in mT, aligned with the B axis of panel 2
hidexdecorations!(ax2, grid = false); hidexdecorations!(ax3, grid = false)
xlims!(ax1, (-0.05 * last(Φs), 1.05 * last(Φs)) .* B_mT)
xlims!(ax2, -0.05 * last(Φs), 1.05 * last(Φs)); xlims!(axB, (-0.05 * last(Φs), 1.05 * last(Φs)) .* B_mT)
rowsize!(fig.layout, 2, Auto(0.85)); rowsize!(fig.layout, 3, Auto(0.75)); rowsize!(fig.layout, 4, Auto(0.45))
colgap!(fig.layout, 15); rowgap!(fig.layout, 12)

mattag = mat_inner == mat_outer == Al ? "" : "_$(mat_inner.name)$(gaptag(mat_inner))-$(mat_outer.name)$(gaptag(mat_outer))"   # Al/Al keeps the old names
save(figpath(isdisk ?
    @sprintf("corbino_order_parameters_R%g_L%g_w%g%s.png", R_nm, L_nm, w_nm, mattag) :
    @sprintf("corbino_order_parameters_R%g_w0%g_L%g_w%g%s.png", R_nm, w0_nm, L_nm, w_nm, mattag)), fig)
display(fig)

# The self-consistent setup of this run, for the scripts that build on it (flux_sweep_dn1.jl, …): device, materials,
# 2DEG, and per flux the ground-state windings and gaps (middle of each body; Δ0edge, Δ1edge at the junction) and the
# best crossing of panels 3–4 (amplitude, Vg, window, gate period, cut, µ; meV). µ2deg_meV: the µ of the overall best.
# Overwritten by every run.
jldsave(data("self_consistent_setup.jld2");
        R_nm, w0_nm, L_nm, w_nm, R2, mat_inner, mat_outer, T, µ2deg_meV, µ2deg_meVs = collect(µ2deg_meVs), m2deg, ħ2ome,
        µeff_min, Vg_frac_min, N2deg,
        Φs, B_mT, Φ2deg, n0s, ns, Δ0s, Δ1s, Δ0edge, Δ1edge, Δns, best)
println("setup saved to ", data("self_consistent_setup.jld2"))
