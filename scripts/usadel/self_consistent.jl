using CairoMakie, Printf, JLD2, ProgressMeter

# The Usadel solver (geometry, solve_body, Δjunction, …) lives in corbino_sc.jl, shared with junction_params
include(joinpath(@__DIR__, "..", "..", "src", "paths.jl"))   # figpath, datapath
include(joinpath(@__DIR__, "..", "..", "src", "usadel", "corbino_sc.jl"))
using .CorbinoSC: usadel_settings, geometry, solve_body, Δjunction, Δmiddle

# Self-consistent order parameters of the two superconductors of a Corbino Josephson junction
# (San-Jose & Prada, Phys. Rev. Research 8, 013076 (2026)) against the applied field B:
# an inner ring R − w0 ≤ r ≤ R and an outer ring R + L ≤ r ≤ R + L + w, thin superconducting films (field unscreened),
# separated by the 2DEG junction of length L, for the two starred devices of figures.jl (one figure column each).
# Δ₀, Δ₁ are |Δ| in the middle of each body (r = R − w0/2, R + L + w/2; Δmiddle), as in junction_params; the edge values
# facing the junction (Δjunction) are kept in the caches.
# Each superconductor is solved on its own with the radial Usadel functional of exercise6.jl, with its own material
# (bulk gap and coherence length), so the two bodies can be different superconductors.
# Flux convention: Φ is the flux through r = R, πR²B; the 2DEG at mid-junction sees Φ (1 + L/2R)².

# ── devices: the two starred setups of the summary (figures.jl, WIDE_SETUPS ceiling and ceiling1350) ────────────
# Inner ring R_nm − w0_nm ≤ r ≤ R_nm, junction L_nm, outer ring of width w_nm; the 2DEG radius is R_nm + L_nm/2.
# B_star: the field of the setup (window ceiling of its Δn = 2 window), marked in the figure.
STARS = [(; name = "R1050", R_nm = 1000.0, w0_nm = 150.0, L_nm = 100.0, w_nm = 300.0, B_star = 1.945),
         (; name = "R1350", R_nm = 1300.0, w0_nm = 150.0, L_nm = 100.0, w_nm = 275.0, B_star = 1.548)]
Bmax_mT = 2.5             # field range of the sweep, 0 … Bmax_mT
Δn_target = 2             # shaded with the Δn = 1 windows

# ── materials of the two bodies ─────────────────────────────────────────────────────────
# Δbulk_meV: bulk gap; ξ0_nm: ξ₀ = √(ħD/2πk_BT_c) of the film (the paper's ξ ≈ 100 nm). Both bodies are solved at the
# same reduced temperature T/T_c (below), deep in the low-T limit for either material.
Al = (; name = "Al", Δbulk_meV = 0.2, ξ0_nm = 60.0)
Pb = (; name = "Pb", Δbulk_meV = 1.3, ξ0_nm = 50.0)     # dirty-film ξ₀: an estimate, set it for your films
Althin = (; name = "Al thin", Δbulk_meV = 0.22, ξ0_nm = 55.0)   # thinner Al film: higher T_c, shorter ξ₀
Al24   = (; name = "Al 0.24", Δbulk_meV = 0.24, ξ0_nm = 55.0)   # still thinner Al: the strongest Δn = 2 candidate
                                                                # (test.jl; ξ₀ an estimate, as for the D0.24 ring cache)
mat_outer = Al       # outer ring (Δ₁)
mat_inner = Al24     # inner ring (Δ₀); Al24 + Al outer: the materials of the article device
# ── Usadel parameters (reduced units: energy δω = 2πT_c, length ξ₀, T in units of T_c) ──
T      = 0.1              # temperature in T_c
ωD     = 5.0              # Debye cutoff in δω
Δ0     = 0.2807           # bulk gap at this T, in δω
h      = 0.1              # target radial cell, in ξ₀
dΦ     = 0.01             # flux step, Φ/Φ₀ through r = R_nm (πR²B); the grid of each device reaches Bmax_mT

Φ₀ = 2.067833848e-15                                      # h/2e in Wb
us_inner = usadel_settings(; T, ωD, Δ0, h, mat_inner.Δbulk_meV)   # one δω in meV differs per material
us_outer = usadel_settings(; T, ωD, Δ0, h, mat_outer.Δbulk_meV)   # (the defaults of junction_params)

# --- geometry, cached branches -----------------------------------------------------
# Every branch (ground and metastable) of each body is saved in data/: columns body, winding n, flux Φ, |Δ| at the
# junction [meV], ΔΩ (free energy per area, reduced units), |Δ| in the middle [meV]. The inner body and the outer ring
# have separate cache files named after the parameters they depend on, so changing L_nm or w_nm only re-solves the outer
# ring, and w0_nm only the inner body. A body with a bulk gap other than Al's 0.2 meV gets _D<gap> in its file name.
# recompute = true forces a new solve.
recompute = false
ξi, ξo = mat_inner.ξ0_nm, mat_outer.ξ0_nm
gaptag(m) = m.Δbulk_meV == 0.2 ? "" : @sprintf("_D%g", m.Δbulk_meV)

# Geometry, flux grid and cache files of one device. B1: field of one Φ₀ through r = R_nm, in mT.
function device_files(d)
    (; R_nm, w0_nm, L_nm, w_nm) = d
    0 < w0_nm < R_nm || throw(ArgumentError("w0_nm = $w0_nm must be in (0, R_nm = $R_nm)"))
    B1 = Φ₀ / (π * (R_nm * 1e-9)^2) * 1e3
    fluxes = 0:dΦ:ceil(Bmax_mT / B1, digits = 1)
    # radii in units of each body's own ξ₀; the junction radius R_nm sets the flux convention for both
    inner_geo = geometry((R_nm - w0_nm) / ξi, R_nm / ξi, max(round(Int, w0_nm / ξi / h), 2), R_nm / ξi)
    ring_geo  = geometry((R_nm + L_nm) / ξo, (R_nm + L_nm + w_nm) / ξo, max(round(Int, w_nm / ξo / h), 2), R_nm / ξo)
    fluxtag = @sprintf("%g-%g", step(fluxes), last(fluxes))
    innerfile = datapath(@sprintf("corbino_inner_xi%g%s_R%g_w0%g_h%g_Phi%s.csv", ξi, gaptag(mat_inner), R_nm, w0_nm, h,
                                  fluxtag))
    ringfile  = datapath(@sprintf("corbino_ring_xi%g%s_R%g_L%g_w%g_h%g_Phi%s.csv", ξo, gaptag(mat_outer), R_nm, L_nm,
                                  w_nm, h, fluxtag))
    return (; d, B1, fluxes, inner_geo, ring_geo, innerfile, ringfile)
end

# a cache file is used only if it holds every flux of the grid and the mid-body gap column Delta_mid_meV
covers(path, fluxes) = occursin("Delta_mid_meV", first(eachline(path))) && issubset(round.(fluxes, digits = 4),
                        Set(round(parse(Float64, split(l, ',')[3]), digits = 4) for l in Iterators.drop(eachline(path), 1)))
function load_or_solve(name, geo, path, fluxes, us, mat)
    (recompute || !isfile(path) || !covers(path, fluxes)) || return path
    @printf("%s (%s): %.2f–%.2f ξ₀ (%d cells), %d fluxes, %d Matsubara frequencies → %s\n",
            name, mat.name, geo.Rin, geo.Rout, geo.N, length(fluxes), length(us.ωs), basename(path))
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

# Each body of each device is an independent solve: run them as parallel tasks (start Julia with -t 4)
devs = device_files.(STARS)
tasks = [Threads.@spawn load_or_solve(name, geo, path, v.fluxes, us, mat)
         for v in devs for (name, geo, path, us, mat) in (("inner", v.inner_geo, v.innerfile, us_inner, mat_inner),
                                                          ("ring", v.ring_geo, v.ringfile, us_outer, mat_outer))]
foreach(fetch, tasks)

# At each flux, the ground state of each body is the winding with the lowest ΔΩ < 0 (n = −1, Δ = 0: normal)
function ground_from_file(v)
    best = Dict{Tuple{String, Float64}, NTuple{4, Any}}()   # (body, Φ) => (n, Δ edge, Ω, Δ middle)
    for path in (v.innerfile, v.ringfile), line in Iterators.drop(eachline(path), 1)
        body, n, Φ, Δ, Ω, Δm = split(line, ',')
        k = (body, round(parse(Float64, Φ), digits = 4))
        n, Δ, Ω, Δm = parse(Int, n), parse(Float64, Δ), parse(Float64, Ω), parse(Float64, Δm)
        Ω < 0 && Ω < get(best, k, (0, 0.0, 0.0, 0.0))[3] && (best[k] = (n, Δ, Ω, Δm))
    end
    get_(body) = [get(best, (body, round(Φ, digits = 4)), (-1, 0.0, 0.0, 0.0)) for Φ in v.fluxes]
    return get_("inner"), get_("ring")
end

# --- figure: one column per device ----------------------------------------------------------
# (a) Little–Parks curves of |Δ| in the middle of each body against B; dotted: half-integer flux through the middle of
#     each body, r_mid = R − w0/2 and R + L + w/2, near its Little–Parks minima.
# (b) windings n₀, n against Φ/Φ₀ through r = R (B on top), with the flux through the 2DEG at mid-junction, r = R + L/2
#     (the Φ of build), and the midpoint (n₀ + n)/2: their difference (Doppler shift) and Δ₁ − Δ₀ shift the soliton levels.
# Shaded: the Δn = Δn_target and Δn = 1 windows (both bodies superconducting). Dashed black: the field of the setup.
cinner, cring = Makie.wong_colors()[1], Makie.wong_colors()[2]
fig = Figure(size = (1900, 850), fontsize = 18)
Label(fig[0, 1:2], @sprintf("%s inner ring (ξ₀ = %g nm)     junction  L = %g nm     %s outer ring (ξ₀ = %g nm)",
                            mat_inner.name, ξi, STARS[1].L_nm, mat_outer.name, ξo),
      font = :bold, fontsize = 18, tellwidth = false)
axes = map(enumerate(devs)) do (col, v)
    (; R_nm, w0_nm, L_nm, w_nm, B_star) = v.d
    B1, Φs = v.B1, collect(v.fluxes)
    inner_gs, ring_gs = ground_from_file(v)
    Bs = Φs .* B1
    ax1 = Axis(fig[1, col], ylabel = col == 1 ? "|Δ| in the middle  (meV)" : "", xlabel = "B  (mT)",
               title = @sprintf("2DEG radius R + L/2 = %g nm:  R = %g, w₀ = %g, w = %g nm,  B = %g mT",
                                R_nm + L_nm / 2, R_nm, w0_nm, w_nm, B_star), titlesize = 18)
    ax2 = Axis(fig[2, col], xlabel = "Φ / Φ₀   (flux through r = R)", ylabel = col == 1 ? "winding,  flux / Φ₀" : "")
    axB = Axis(fig[2, col], xaxisposition = :top, xlabel = "B  (mT)")
    hideydecorations!(axB); hidespines!(axB); axB.xgridvisible = false; axB.ygridvisible = false
    n0s, ns = getindex.(inner_gs, 1), getindex.(ring_gs, 1)
    xscale(ax) = ax === ax1 ? B1 : 1.0                             # panel (a) in mT, panel (b) in Φ/Φ₀
    for (Δn, c) in ((Δn_target, :orange), (1, :green))
        win = [a ≥ 0 && b ≥ 0 && b - a == Δn for (a, b) in zip(n0s, ns)]
        for (k, i) in enumerate(findall(win)), ax in (ax1, ax2)
            vspan!(ax, (Φs[i] - dΦ/2) * xscale(ax), (Φs[i] + dΦ/2) * xscale(ax), color = (c, 0.18),
                   label = k == 1 ? "Δn = $Δn window" : nothing)
        end
    end
    for ax in (ax1, ax2)
        vlines!(ax, B_star / B1 * xscale(ax), color = :black, linestyle = :dash, linewidth = 2, label = "field of the setup")
    end
    for (r, c, name) in ((R_nm - w0_nm / 2, cinner, "inner ring"), (R_nm + L_nm + w_nm / 2, cring, "outer ring"))
        Bhalf = B1 / (r / R_nm)^2                                  # field of one Φ₀ through r
        vlines!(ax1, Bhalf .* (0.5:1:last(Bs) / Bhalf), color = (c, 0.6), linestyle = :dot, linewidth = 1.5,
                label = "half-integer flux, $name middle")
    end
    lines!(ax1, Bs, getindex.(inner_gs, 4), color = cinner, linewidth = 3.5, label = "Δ₀   inner ring ($(mat_inner.name))")
    lines!(ax1, Bs, getindex.(ring_gs, 4), color = cring, linewidth = 3.5, label = "Δ₁   outer ring ($(mat_outer.name))")
    for m in unique((mat_inner, mat_outer))
        hlines!(ax1, m.Δbulk_meV, color = :gray, linestyle = :dash, linewidth = 2, label = "bulk Δ $(m.name) = $(m.Δbulk_meV) meV")
    end
    Φ2deg = Φs .* (1 + L_nm / (2R_nm))^2
    midn  = [a ≥ 0 && b ≥ 0 ? (a + b) / 2 : NaN for (a, b) in zip(n0s, ns)]
    scatterlines!(ax2, Φs, n0s, color = cinner, markersize = 5, linewidth = 2.5, label = "n₀   inner ring")
    scatterlines!(ax2, Φs, ns, color = cring, markersize = 5, linewidth = 2.5, label = "n    outer ring")
    lines!(ax2, Φs, midn, color = :black, linestyle = :dot, linewidth = 2.5, label = "(n₀ + n)/2   midpoint")
    lines!(ax2, Φs, Φ2deg, color = :black, linewidth = 2.5, label = "Φ₂DEG   flux at r = R + L/2")
    lim = (-0.03, 1.03) .* last(Φs)
    xlims!(ax1, lim .* B1); xlims!(ax2, lim...); xlims!(axB, lim .* B1)
    for (row, ax) in enumerate((ax1, ax2))
        Label(fig[row, col, TopLeft()], "($('a' + 2(row - 1) + col - 1))", fontsize = 22, font = :bold,
              padding = (0, 10, 6, 0))
    end
    (ax1, ax2)
end
# Legends to the right of the last column (the labels are the same in both columns)
for (row, ax) in enumerate(first(axes))
    Legend(fig[row, 3], ax, framevisible = false, labelsize = 16, patchsize = (28, 16), rowgap = 4,
           halign = :left, tellheight = false, merge = true)
end
colgap!(fig.layout, 15); rowgap!(fig.layout, 12)

save(figpath("corbino_order_parameters_stars.png"), fig)
display(fig)
