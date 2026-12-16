# Figures of the article: the soliton Andreev levels of a gated Corbino 2DEG ring between two Al rings, and the filled
# (excited) soliton, which a phase sweep at fixed parity carries along. One device for Figs. 1–4, FIG_DEVICE (the
# R = 1050 nm window-ceiling device of the summary, its star); the cases change only the flux, the gate harmonic m and
# (optionally) µ, Vg. Δ0, Δ1, the windings n0, n and the flux Φ come from the self-consistent rings (corbino_sc.jl).
#
#   include("scripts/figures.jl")                  loads everything and defines the figures, computes nothing
#   fig_flux(); fig_spectra(); fig_cpr()           Figs. 1–3
#   run_shapiro(); set FIG4_RUN; fig_shapiro()     Fig. 4 (the RCSJ maps are expensive, so they are saved runs)
#
#   Fig. 1 (2×1): self-consistent order parameters and the spectrum against flux (the setup sketches are drawn apart)
#   Fig. 2 (2×4): spectra of the four cases (Δn = 1, 2; gate harmonic m = 1, 2), empty (top) and filled (bottom) soliton
#   Fig. 3 (1×2): current–phase relations of all cases, filled (left) and empty (right)
#   Fig. 4:       Shapiro maps of Δn = 2, m = 1 and 2, filled and empty
using Revise                                    # setup.jl loads the project files with includet
include(joinpath(@__DIR__, "..", "src", "setup.jl"))

# ── device and cases ────────────────────────────────────────────────────────────────
# Inner Al ring (thinner film: Δbulk = 0.24 meV, ξ₀ = 55 nm, width w0) out to R_nm, the 2DEG junction of length L, an
# outer Al ring (0.20 meV, ξ₀ = 60 nm, width w). The gap asymmetry δΔ = Δ1 − Δ0 ≈ −40 µeV and the Doppler shift of
# Φ − n̄ (n̄ = (n0 + n)/2) set where the soliton levels sit. DEVICE is the base of the geometry scans of the summary
# section (R_nm, w_nm varied there); FIG_DEVICE the device of Figs. 1–4: R_nm = 1000 (2DEG ring R = 1050 nm), w = 300.
DEVICE = (; R_nm = 500, w0_nm = 150, L_nm = 100, w_nm = 50,
           inner = (; ξ0_nm = 55.0, Δbulk_meV = 0.24), outer = (; ξ0_nm = 60.0, Δbulk_meV = 0.2))
FIG_DEVICE = merge(DEVICE, (; R_nm = 1000, w_nm = 300))
# Lattice ring of hN2 at a fixed lattice constant A0 (N = 2πR/A0 sites: 1909 at R = 1050 nm); µ in units of 2t
A0 = 550 * 2sin(π / 1000)                                  # lattice constant of MODEL (nm); N scales with R
TWOT = base_params.ħ2ome / (base_params.m * A0^2)         # 2t = 98.17 meV at A0
MODEL = merge(base_params, (; N = 1000, µ = 10.0, λg = Inf))
FIG_MU = 0.30 * TWOT                                       # µ/2t = 0.30: 29.45 meV
# One field per winding difference, the window ceiling of each Δn: the largest |Φ − n̄| of its London window, just
# inside the lower edge (B = Bmin + 0.03 Φ₀/πR²). There the Doppler shift adds to δΔ, so the soliton levels stay far from
# zero over the whole cycle (no zero crossing; the far side of the summary):
#   Δn = 1: n0 = 2, n = 3 for B ≈ 1.156–1.482 mT  →  B = 1.174 mT, Φ − n̄ = −0.534
#   Δn = 2: n0 = 3, n = 5 for B ≈ 1.927–2.328 mT  →  B = 1.945 mT, Φ − n̄ = −0.742 (the star)
SETUPS = (
    dn1 = (; label = "\$\\Delta n = 1\$", B = 1.174, ΔN = 1),
    dn2 = (; label = "\$\\Delta n = 2\$", B = 1.945, ΔN = 2),
)
# Gate V_g(1 − cos mθ)/2 (m = mult) at the Andreev limit Vg = µ − 5Δ̄ (Vg/µ = 0.963) at µ = FIG_MU; a case may set its
# own µ, Vg (Vg = nothing: the Andreev limit). The soliton level (lowest above zero) over a cycle, µeV:
#   Δn = 1, m = 1: 56–96 (period 2π)      Δn = 1, m = 2: 63–88 (π)
#   Δn = 2, m = 1: 60–118, swing 58 at π, 2d₀ = 5.4 at φ = 0 (4π)      Δn = 2, m = 2: 65–111 (2π), the two soliton
#   levels nearly degenerate (both solitons see the same gate)
# Column order of Figs. 2 and 3.
CASES = [
    (; name = "dn1_m1", setup = :dn1, mult = 1),
    (; name = "dn1_m2", setup = :dn1, mult = 2),
    (; name = "dn2_m1", setup = :dn2, mult = 1),
    (; name = "dn2_m2", setup = :dn2, mult = 2),
]
GATES = unique([c.mult for c in CASES])

# Color per gate, linestyle per setup (Figs. 2 and 3)
case_color(c) = Makie.wong_colors()[findfirst(==(c.mult), GATES)]
case_linestyle(c) = (:solid, :dash, :dot, :dashdot)[findfirst(==(c.setup), keys(SETUPS))]
case_title(c) = Makie.LaTeXString(SETUPS[c.setup].label * ", " * gate_label(c.mult))

# Hamiltonian parameters of a case: MODEL, the gate, and R, Φ, Δ0, n0, Δ1, n of FIG_DEVICE at its setup's field
# (junction_params, cached on disk), as wide_params
function case_params(c)
    s = SETUPS[c.setup]
    p = merge(wide_params((; device = FIG_DEVICE, s.B, µ = get(c, :µ, FIG_MU), Vg = get(c, :Vg, nothing))), (; c.mult))
    p.n - p.n0 == s.ΔN || @warn "$(c.name) at B = $(s.B) mT has Δn = $(p.n - p.n0) (n0 = $(p.n0), n = $(p.n)), not $(s.ΔN)"
    return p
end

# Results of the expensive steps, per case and settings; emptied whenever this file is included again
CACHE = Dict{Any, Any}()

# ── Fig. 1: order parameters and spectrum against flux ─────────────────────────────────
# junction_params of FIG_DEVICE on the field grid Bs (Usadel, cached on disk): |Δ| in the middle of each ring and the
# windings n0, n against the flux Φ through the 2DEG ring (top); the BdG levels of hN2 with |ε| < elim at φ = 0 and π
# (bottom), at the gate and µ of the Δn = 2, m = 1 case (fixed Vg), so that only Δ0, Δ1, n0, n and Φ change. Shaded:
# the windows of the two fields of SETUPS, dashed: the fields. Data kept in data/fig1_flux.jld2 (with FIG1).
FIG1 = (; Bs = 0.0:0.01:2.5, elim = 0.3, nev = 40)
function flux_data(f = FIG1)
    get!(CACHE, (:flux, f)) do
        file = datapath("fig1_flux.jld2")
        if isfile(file)
            st = load(file)
            st["f"] == f && st["device"] == FIG_DEVICE && return st["d"]
        end
        prog = Progress(length(f.Bs); desc = "Usadel ")
        pts = map(f.Bs) do B
            sc = junction_params(B; FIG_DEVICE..., verbose = false); next!(prog); sc
        end
        p0 = case_params(CASES[findfirst(c -> c.setup == :dn2 && c.mult == 1, CASES)])
        h = build(; p0...).hN2
        solver = ES.ShiftInvert(ES.ArnoldiMethod(; nev = f.nev), 0)
        prog = Progress(length(pts); desc = "spectra ")
        E = map(pts) do sc
            e = [filter(x -> abs(x) < f.elim, real(energies(spectrum(h(; p0..., sc.Φ, sc.n0, sc.n, sc.Δ0, sc.Δ1, ϕ = φ);
                                                                     solver)))) for φ in (0.0, π)]
            next!(prog); e
        end
        d = (; Bs = collect(f.Bs), pts, E, µ = p0.µ, Vg = p0.Vg)
        jldsave(file; f, device = FIG_DEVICE, d)
        d
    end
end

function fig_flux(f = FIG1)
    d = flux_data(f)
    Φs = [p.Φ for p in d.pts]
    fig = Figure(size = (820, 860), fontsize = 15)
    for (row, (lab, w)) in enumerate((("inner n₀", [p.n0 for p in d.pts]), ("outer n", [p.n for p in d.pts])))
        axb = Axis(fig[row, 1]; ylabel = lab, ylabelrotation = 0)
        fluxoid_bar!(axb, Φs, w)
        hidexdecorations!(axb); hideydecorations!(axb; label = false); hidespines!(axb)
        limits!(axb, first(Φs), last(Φs), 0, 1)
        rowsize!(fig.layout, row, Fixed(22))
    end
    axΔ = Axis(fig[3, 1]; ylabel = "|Δ|  (µeV)", FI_AXIS...)
    axE = Axis(fig[4, 1]; xlabel = L"\Phi/\Phi_0 \text{ (2DEG ring)}", ylabel = "ε  (µeV)", FI_AXIS...)
    # windows of the fields of SETUPS (the points with that field's windings) and the fields
    for (k, s) in enumerate(values(SETUPS))
        i = argmin(abs.(d.Bs .- s.B))
        win = [j for j in eachindex(d.pts) if (d.pts[j].n0, d.pts[j].n) == (d.pts[i].n0, d.pts[i].n)]
        for ax in (axΔ, axE)
            vspan!(ax, Φs[first(win)], Φs[last(win)]; color = (Makie.wong_colors()[k + 3], 0.15))
            vlines!(ax, Φs[i]; color = Makie.wong_colors()[k + 3], linestyle = :dash, linewidth = 1.5)
        end
        text!(axΔ, (Φs[first(win)] + Φs[last(win)]) / 2, 0.02; space = :data, text = Makie.LaTeXString(s.label),
              align = (:center, :bottom), fontsize = 13)
    end
    lines!(axΔ, Φs, [1e3p.Δ0 for p in d.pts]; color = :black, linewidth = 2, label = "Δ₀ inner ring")
    lines!(axΔ, Φs, [1e3p.Δ1 for p in d.pts]; color = :gray50, linewidth = 2, linestyle = :dash, label = "Δ₁ outer ring")
    axislegend(axΔ; position = :lb, framevisible = false, labelsize = 12)
    ylims!(axΔ, 0, 260)
    cols = Makie.wong_colors()[[1, 2]]
    for (k, lab) in enumerate(("φ = 0", "φ = π"))
        x = reduce(vcat, [fill(Φs[j], length(d.E[j][k])) for j in eachindex(Φs)])
        y = 1e3 .* reduce(vcat, [d.E[j][k] for j in eachindex(Φs)])
        scatter!(axE, x, y; color = (cols[k], 0.7), markersize = 3, label = lab)
    end
    hlines!(axE, 0; color = :black, linewidth = 0.5)
    ylims!(axE, -1e3f.elim, 1e3f.elim)
    axislegend(axE; position = :lb, framevisible = true, labelsize = 12, markersize = 8)
    text!(axE, 0.99, 0.98; space = :relative, align = (:right, :top), fontsize = 12,
          text = @sprintf("gate cos θ, µ/2t = %.2f, Vg = %.2f meV", d.µ / TWOT, d.Vg))
    linkxaxes!(axΔ, axE); hidexdecorations!(axΔ; grid = false)
    xlims!(axE, first(Φs), last(Φs))
    panel_label!(fig, 3, 1, 1); panel_label!(fig, 4, 1, 2)
    rowgap!(fig.layout, 6)
    display(fig)
    save(figpath("fig1_flux.png"), fig; px_per_unit = 2)
    return fig
end

# ── Fig. 2: spectra, empty and filled soliton ───────────────────────────────────────
# Empty soliton: the ground state, every level below zero occupied, the soliton level ε (lowest above zero) empty.
# Filled soliton: one quasiparticle in the soliton level, ε occupied and its partner −ε emptied (F₁ = F₀ + 2ε, as
# Fig. 3), the parity of the ground state. The level never crosses zero, so the filled soliton is an excited state at
# every φ (prepared e.g. by a microwave pulse) that a phase sweep carries along: the soliton level is the diabatic level
# of its soliton (diabatic_branches), which runs through the φ = 0 crossing of Δn = 2, m = 1 (period 4π, a fast sweep).
# Bands of hN2 over one period 2πν of the soliton level (ν = odd_period_factor = Δn/m), shift-invert with the nev levels
# closest to ε = 0, l points per 2π (even, a multiple of every mult).
FIG2 = (; l = 240, nev = 40, elim = 0.25)
function spectrum_data(c; l = FIG2.l, nev = FIG2.nev)
    get!(CACHE, (c.name, :spectrum, l, nev)) do
        p = case_params(c)
        (; hN2) = build(; p...)
        ν = odd_period_factor(p)
        solver = ES.ShiftInvert(ES.ArnoldiMethod(; nev), 0)
        b = bands(hN2, tracked_phases(l, ν); mapping = φ -> ftuple(; p..., ϕ = φ), solver)
        dbr = diabatic_branches(hN2, p, l, solver; ν, from = :positive, εmax = 0.15, gapmax = 0.05)
        (; b, br = (; dbr.φ, dbr.ε, dbr.ψ, j = 0), ν, p)     # j = 0: not a subband of b
    end
end

function fig_spectra(cases = CASES; elim = FIG2.elim, kw...)
    datas = [spectrum_data(c; kw...) for c in cases]
    labels = [@sprintf("B = %.3f mT, Φ − n̄ = %+.2f", SETUPS[c.setup].B, dΦ_of(d.p)) for (c, d) in zip(cases, datas)]
    rows = [(; name = "Empty soliton", datas, filled = false, elim, labels),
            (; name = "Filled soliton", datas, filled = true, elim, labels)]
    return plot_soliton_protocol(rows, case_title.(cases); colors = case_color.(cases), panel_labels = true,
        savepath = figpath("fig2_spectra.png"))
end

# ── Fig. 3: current–phase relations ──────────────────────────────────────────────────
# Empty soliton I₀ = 2∂F₀/∂φ (F₀ = Σ_{ε<0} of hN2, dense, N points per 2π), filled soliton I₁ = I₀ + 4 dε/dφ with ε the
# soliton level of Fig. 2 (diabatic, nd points per 2π, period 2πν); soliton_cpr, kept in data/soliton_cpr_<name>.jld2
CPR_POINTS = (; N = 64, nd = 256)
function cpr_data(c; N = CPR_POINTS.N, nd = CPR_POINTS.nd)
    key = (c, FIG_DEVICE, SETUPS[c.setup], FIG_MU, N, nd)
    return soliton_cpr(case_params(c); key, file = datapath("soliton_cpr_$(c.name).jld2"), N, nd)
end

function fig_cpr(cases = CASES; kw...)
    nA = 1e9 * I_UNIT_A
    datas = map(cases) do c
        d = cpr_data(c; kw...)
        inA(t) = TabulatedCPR(nA .* t.I, t.period, t.offset)
        (; cpr1 = inA(d.t1), cpr0 = inA(d.t0), ν = odd_period_factor(case_params(c)))
    end
    return plot_cpr_parity(datas, case_title.(cases); colors = case_color.(cases), linestyles = case_linestyle.(cases),
        panel_labels = true, ylabel = "I  (nA)", savepath = figpath("fig3_cpr.png"))
end

# ── Fig. 4: Shapiro maps ─────────────────────────────────────────────────────────────
# run_shapiro computes the RSJ maps of the cases of one setup (columns: m = 1, 2; rows: filled I₁, empty I₀, the CPR
# tables of Fig. 3, each map in units of its own I_c) and saves them as a Shapiro run (shapiro_runs.jl); fig_shapiro only
# loads and plots a saved run. shapiro_setup: entry of shapiro_setups (setup.jl) for βc, scaling and bias; drive:
# FIG4_DRIVE (Ω = 0.1: the odd steps of the 4π branch narrower; they vanish below Ω ≈ 0.05, see SOLITON_SHAPIRO)
PARITY_ROWS = ["Filled soliton", "Empty soliton"]
FIG4_DRIVE = (; Ω = 0.1, idcs = range(-1.5, 1.5, 481), iacs = range(0, 1.5, 151))
FIG4_RUN = ""                                   # id of the saved run (printed by run_shapiro, or list_shapiro_runs())
FIG4_CUT = (; iac_cut = 0.2, idc_lims = nothing)   # line cut I_ac/I_c (one value or one per column), i_dc zoom

function run_shapiro(; setup = :dn2, shapiro_setup = 1, drive = FIG4_DRIVE, bias = nothing, label = "fig4_$(setup)")
    st = shapiro_setups[shapiro_setup]
    (; scaling, βc) = st
    bias = something(bias, st.bias)
    cases = filter(c -> c.setup == setup, CASES)
    common = (; drive, bias, βc, scaling, device)
    grid = reduce(hcat, map(cases) do c
        d = cpr_data(c)
        [(; parity = "filled", shapiro_from_cpr(d.t1, Float64[], d.Emin; common..., label = c.name * " filled")...),
         (; parity = "empty", shapiro_from_cpr(d.t0, d.F0, d.Emin; common..., label = c.name * " empty")...)]
    end)
    return save_shapiro_run(grid, PARITY_ROWS, [gate_label(c.mult) for c in cases]; label,
        meta = (; setup = SETUPS[setup], device = FIG_DEVICE, shapiro_setup, scaling, drive, bias, βc))
end

function fig_shapiro(run_id = FIG4_RUN; iac_cut = FIG4_CUT.iac_cut, idc_lims = FIG4_CUT.idc_lims)
    isempty(run_id) && error("no Shapiro run for Fig. 4: run_shapiro(), then set FIG4_RUN to the id it prints")
    run = load_shapiro_run(run_id)
    return plot_shapiro_grid(run.results, run.µs, run.Δns; iac_cut, idc_lims, shared_V = true, panel_labels = true,
        units = run.meta.scaling == :physical ? :physical : :normalized, savepath = figpath("fig4_shapiro.png"))
end

# ── documentation ────────────────────────────────────────────────────────────────────
# Bands of a case with the soliton level and its |ψ|² along the ring (soliton line, depleted regions)
fig_bands(c; elim = 0.25, kw...) = (d = spectrum_data(c; kw...);
    plot_bands_density_diabatic(d.b, [d.br], [case_color(c)], d.p; elim, panel_labels = true,
        savepath = figpath("bands_$(c.name).png")))

# ── widest soliton band without a zero crossing ─────────────────────────────────────
# Δn = 2, m = 1. Width W = ε(0) − ε(π) of the lowest soliton level (bandwidth_guide: W ≈ q ħv0 D(g) − tunnelling,
# D(g) = √(1 − g/2) − √(1 − g)): largest for the largest |q| (|Φ − m̄| → 1/2) at the largest gate g = Vg/µ, with q and
# δΔ = Δ1 − Δ0 of the same sign so that the level stays off zero for every φ (W does not depend on δΔ).
#   Radius: an hN2 scan at Φ − m̄ = −0.45, g ≤ 0.89 (µ = 10, a0 fixed) gives W ≈ 5, 10, 13, 14.2, 14.6, 14.5, 13.3 µeV
#     at R = 250, 350, 450, 500, 550, 650, 800 nm (tunnelling below, the 1/R Doppler budget above): R = 550, as DEVICE.
#   Flux: DEVICE's n0 = 1, n = 3 window only has Φ − m̄ ≈ −0.06 … +0.54 (the crossing side, q δΔ < 0). A 100 nm outer
#     ring opens n0 = 2, n = 4 from B ≈ 5.52 mT with Φ − m̄ = −0.46 at its edge. B = 5.56 mT: Φ − m̄ = −0.445,
#     δΔ = −38.9 µeV (junction_params).
#   Gate: W grows with g up to depletion (no resonances: d ≈ 5 µeV comes from the unequal arcs, not from χ); g = gmax
#     = 1 − 5Δ̄/µ ≈ 0.89, the Andreev limit µ − Vg ≈ 5Δ̄ of the guide. hN2: ε = 73.3 µeV at φ = 0, 59.0 at π.
# Optimal setup (bandwidth_guide T18 at µ/2t = 0.30, radius corrected with hN2): the guide's R_opt = 628 nm is too
#   small at κ = 2R/ξ ≈ 1.1 (its tunnelling term needs κ ≫ 1); hN2 at Φ − m̄ = −0.45, g ≤ gmax gives W = 16.6, 18.4,
#   20.0, 20.9, 20.9, 20.4 µeV at R = 550, 628, 700, 800, 900, 1000 nm. R = 850 nm: R_nm = 800, w0 = 150, L = 100,
#   w = 200 opens n0 = 2, n = 4 at B ≈ 2.315 mT; B = 2.33 mT: Φ − m̄ = −0.442, δΔ = −40.3 µeV. g = gmax = 0.963
#   (Vg = 28.35 meV): ε = 74.6 µeV at φ = 0, 54.4 at π, W = 20.3 µeV.
# Vg = nothing: g = gmax = 1 − 5Δ̄/µ (Vg = µ − 5Δ̄). diff: draw the panel I₁ − I₀
WIDE_SETUPS = (;
    w100 = (; device = merge(DEVICE, (; w_nm = 100)), B = 5.56, µ = 10.0, Vg = 8.9, file = "wide_band", diff = true),
    optimal = (; device = merge(DEVICE, (; R_nm = 800, w_nm = 200)), B = 2.33, µ = 0.30 * TWOT, Vg = nothing,
               file = "optimal_band", diff = false),
    # slower diabatic sweep: R_nm = 1000 (2DEG R = 1050 nm), w = 175 opens n0 = 3, n = 5 at B ≈ 2.10 mT (Φ − m̄ = −0.475
    # at the edge); B = 2.12 mT: Φ − m̄ = −0.449, δΔ = −40.1 µeV. Scan at fixed Φ − m̄ (µ/2t = 0.30, g = gmax): π swing
    # of the two same-chirality soliton levels 34 µeV, gap at φ = 0 (2d₀) 6.7 µeV, vs 39.5 and 12.7 µeV at R = 850.
    r1000 = (; device = merge(DEVICE, (; R_nm = 1000, w_nm = 175)), B = 2.12, µ = 0.30 * TWOT, Vg = nothing,
             file = "r1000_band", diff = false),
    # same device near the top of the n0 = 3, n = 5 window (n = 6 from ≈ 2.575 mT): Φ − m̄ = +0.254 against δΔ < 0, the
    # Doppler shift partly cancels the gap asymmetry (as fig2 c/k) and the levels come down towards zero without crossing:
    # + chirality levels 6.1 / 31.6 µeV at π (swing 25.5), 11.7 / 17.2 at φ = 0 (gap 5.5, the same as at 2.12 mT)
    r1000_low = (; device = merge(DEVICE, (; R_nm = 1000, w_nm = 175)), B = 2.54, µ = 0.30 * TWOT, Vg = nothing,
                 file = "r1000_low_band", diff = false),
    # fig2 c/k-like levels (just above zero, no crossing, nearly touching at φ = 0) with a larger swing. Design scan
    # (Δ0, Δ1 = 240, 200 µeV, g = gmax, Φ − m̄ > 0 set so the lower level sits 5 µeV above zero at π): the swing is set
    # by µ (11 / 22 / 24 / 25 µeV at µ/2t = 0.025 / 0.1 / 0.15 / 0.2, hardly by R); the gap at φ = 0 falls
    # exponentially with R and grows with µ; the Φ − m̄ needed grows with R. µ/2t = 0.15 at R = 1050 nm: Φ − m̄ = +0.375.
    # w = 100 puts that inside the n0 = 3, n = 5 window (Usadel: 2.26–2.69 mT); B = 2.61 mT: Φ − m̄ = +0.372, + levels
    # 4.95 / 28.96 µeV at π (swing 24.0), 13.01 / 14.16 at φ = 0 (gap 1.15, E* = 0.17 µeV)
    soft = (; device = merge(DEVICE, (; R_nm = 1000, w0_nm = 150, w_nm = 100)), B = 2.61, µ = 0.15 * TWOT,
            Vg = nothing, file = "soft_band", diff = false),
    # window ceiling at R = 1050 nm (tradeoff_data): of the Δn = 2 windows of w ≤ 300 nm, w = 300 (n0 = 3, n = 5,
    # London 1.927–2.328 mT) reaches the most negative Φ − m̄; B = 1.945 mT just inside its lower edge: Φ − m̄ = −0.742,
    # δΔ = −40.0 µeV, + levels 59.5 / 117.5 µeV at π (swing 58.0), 95.8 / 101.2 at φ = 0 (2d₀ 5.35, E* = 1.55 µeV)
    ceiling = (; device = merge(DEVICE, (; R_nm = 1000, w_nm = 300)), B = 1.945, µ = 0.30 * TWOT, Vg = nothing,
               file = "ceiling_band", diff = false),
    # window ceiling at R = 1350 nm: w = 275 (n0 = 4, n = 6, London 1.537–1.815 mT), B = 1.548 mT: Φ − m̄ = −0.714,
    # + levels 54.2 / 98.4 µeV at π (swing 44.2), 83.3 / 84.8 at φ = 0 (2d₀ 1.52, E* = 0.16 µeV)
    ceiling1350 = (; device = merge(DEVICE, (; R_nm = 1300, w_nm = 275)), B = 1.548, µ = 0.30 * TWOT, Vg = nothing,
                   file = "ceiling1350_band", diff = false))

function wide_params(s)
    sc = junction_params(s.B; s.device..., verbose = false)
    Vg = something(s.Vg, s.µ - 5 * (sc.Δ0 + sc.Δ1) / 2)
    return merge(MODEL, (; N = round(Int, 2π * sc.R / A0), s.µ, mult = 1, Vg), sc)
end

# F₀ (lower half of hN2) and the lowest positive level ε (band_level of spectrum_F0_tracked, period 2π here) on N_max
# points; filled soliton F₁ = F₀ + ε − (−ε) = F₀ + 2ε (ε filled, its partner −ε emptied: the parity of the ground
# state; filled_branch with the level above zero). CPR tables I = 2∂F/∂φ of both.
function wide_data(s; N_max = 256, nev = 40, tol = 1e-3)
    get!(CACHE, (:wide, s, N_max, nev)) do
        p = wide_params(s)
        (; hN2) = build(; p...)
        F0, ε, Emin = spectrum_F0_tracked(hN2, N_max, p; ν = 1, nev, tracking = :bands)
        φ0 = π / N_max
        cpr0 = cpr_table_checked(F0, 2π, tol; φ0, name = "F₀")
        cpr1 = cpr_table_checked(F0 .+ 2 .* ε, 2π, tol; φ0, name = "F₁")
        (; p, hN2, phases = tracked_phases(N_max, 1), F0, ε, Emin, cpr0, cpr1)
    end
end

# (a) bands of hN2 near zero, the soliton level ε and its partner −ε colored; (b) F₀ and F₁ = F₀ + 2ε; (c) I₀, I₁;
# (d, if diff) I₁ − I₀ = 4 dε/dφ. elim: energy window of (a) [meV]. Saved as figures/<s.file>.png
function fig_wide(s = WIDE_SETUPS.optimal; diff = s.diff, elim = 0.4, nφ = 121, kw...)
    d = wide_data(s; kw...)
    p = d.p
    solver = ES.ShiftInvert(ES.ArnoldiMethod(; nev = 16), 0)
    φs = range(0, 2π, nφ)
    E = [real(energies(spectrum(d.hN2(; p..., ϕ = φ); solver))) for φ in φs]
    col = Makie.wong_colors()[1]
    nc = diff ? 3 : 2
    fig = Figure(size = (diff ? 1250 : 900, 720), fontsize = 16)
    Label(fig[0, 1:nc], @sprintf("Δn = 2 (n0 = %d, n = %d), R = %g nm, B = %.2f mT, Φ − n̄ = %.3f, Δ0 = %.1f µeV, Δ1 = %.1f µeV,\nµ = %.2f meV (µ/2t = %.2f), Vg = %.2f meV (g = %.3f)",
        p.n0, p.n, p.R, s.B, p.Φ - (p.n0 + p.n) / 2, 1e3p.Δ0, 1e3p.Δ1, p.µ, p.µ / TWOT, p.Vg, p.Vg / p.µ); fontsize = 15)
    ax = Axis(fig[1:2, 1]; xlabel = L"\varphi", ylabel = "ε  (meV)", xticks = πhalf_ticks(2), title = "Bands")
    for (φ, e) in zip(φs, E)
        scatter!(ax, fill(φ, length(e)), e; color = :gray70, markersize = 3)
    end
    lines!(ax, d.phases, d.ε; color = col, linewidth = 2.5)
    lines!(ax, d.phases, -d.ε; color = col, linewidth = 2.5, linestyle = :dash)
    hlines!(ax, 0; color = :black, linewidth = 0.5)
    limits!(ax, 0, 2π, -elim, elim)
    W = 1e3 * (maximum(d.ε) - minimum(d.ε))
    text!(ax, 0.03, 0.03; space = :relative, fontsize = 13,
          text = @sprintf("ε: %.1f … %.1f µeV,  W = %.1f µeV", 1e3minimum(d.ε), 1e3maximum(d.ε), W))
    Fmin = minimum(d.F0)
    axF = Axis(fig[1, 2]; ylabel = FI_LABELS.F, title = "Free energy", FI_AXIS...)
    lines!(axF, d.phases, d.F0 .- Fmin; color = :black, linewidth = 2, label = "ground state F₀")
    lines!(axF, d.phases, d.F0 .+ 2 .* d.ε .- Fmin; color = col, linewidth = 2, linestyle = :dash,
           label = "filled soliton, F₀ + ε − (−ε)")
    axislegend(axF; position = :cb, labelsize = 11, framevisible = false)
    axI = Axis(fig[2, 2]; xlabel = L"\varphi", ylabel = FI_LABELS.I, xticks = πhalf_ticks(2), title = "Current", FI_AXIS...)
    φp = range(0, 2π, 400)
    I0, I1 = [cpr_value(φ, d.cpr0) for φ in φp], [cpr_value(φ, d.cpr1) for φ in φp]
    hlines!(axI, 0; color = :black, linewidth = 0.5)
    lines!(axI, φp, I0; color = :black, linewidth = 2)
    lines!(axI, φp, I1; color = col, linewidth = 2, linestyle = :dash)
    linkxaxes!(axF, axI); xlims!(axI, 0, 2π); hidexdecorations!(axF, grid = false)
    if diff
        axD = Axis(fig[1:2, 3]; xlabel = L"\varphi", ylabel = "I₁ − I₀ = 4 dε/dφ  (µeV)", xticks = πhalf_ticks(2),
                   title = "Soliton-level current", FI_AXIS...)
        hlines!(axD, 0; color = :black, linewidth = 0.5)
        lines!(axD, φp, 1e3 .* (I1 .- I0); color = col, linewidth = 2.5)
        xlims!(axD, 0, 2π)
    end
    for (k, (r, c)) in enumerate(((1, 1), (1, 2), (2, 2), (1, 3))[1:nc + 1])
        panel_label!(fig, r, c, k)
    end
    @printf("W = %.2f µeV, ε = %.2f … %.2f µeV; F₀ varies by %.4f meV; max|I₀| = %.4f, max|I₁ − I₀| = %.2f µeV\n",
            W, 1e3minimum(d.ε), 1e3maximum(d.ε), maximum(d.F0) - Fmin, maximum(abs, I0), 1e3maximum(abs, I1 .- I0))
    display(fig)
    save(figpath(s.file * ".png"), fig; px_per_unit = 2)
    return fig
end

# ── summary: soliton swing against the soliton crossing ──────────────────────────────────────
# Δn = 2, m = 1. The two positive soliton levels have the same chirality; their splitting at φ = π is the swing of the
# diabatic (4π) level, their splitting at φ = 0 (2d₀, the tunnel gap) the crossing a sweep must pass diabatically:
# P_diabatic = exp(−E*/ħφ̇), E* = π (2d₀)² / swing. low: the lower level (min over φ = 0, π), the distance from zero,
# the excitation energy of the soliton: a level near zero thermalises, so the swing is usable only up to low,
# usable swing = min(swing, low). The goal: the largest usable swing at the smallest 2d₀.
# The sign of Φ − m̄ against δΔ = Δ1 − Δ0 only shifts both levels (at the same R and µ the same swing and 2d₀:
# µ/2t = 0.3, R = 1350: 26.1 / 1.53 µeV at −0.442, 26.7 / 1.59 µeV at +0.353, 48 vs 5 µeV from zero): on the near
# side (Doppler shift against δΔ) low ≈ |δΔ| + c − 4S/3 falls with the swing, on the far side low ≈ |δΔ| + c + S/3
# rises with it (c ≈ 1 µeV at δΔ = −40): far side only; there the swing is all usable up to S ≈ 1.5 (|δΔ| + c).
# (a) bands of two window-ceiling setups, R = 1050 (WIDE_SETUPS.ceiling) and 1350 nm (WIDE_SETUPS.ceiling1350);
# (b) usable swing against 2d₀ along two far-side families of self-consistent devices (µ/2t = 0.30, g = gmax,
# R the 2DEG radius), the setups of (a) as stars:
#   window ceiling: the largest |Φ − m̄| a Δn = 2 window of this ring family reaches (outer width w ≤ 300 nm:
#                   Φ − m̄ ≈ −0.64 … −0.80), the field t.ceiling.margins inside the window edge; the swing goes as
#                   |Φ − m̄| / R, so this is the largest swing at each R
#   fixed Φ − m̄ = −0.442: reference, computed (d.far) but not drawn
#   µ, Vg/µ scan (gate_scan) of the star's device (R = 1050 nm), t.scan
# Every point is a device: inner ring and gap of DEVICE (w0 = 150, L = 100 nm), R_nm per point, the outer ring width
# w chosen (London windows, winding_windows) so that a Δn = 2 window holds the wanted Φ − m̄, then Δ0, Δ1, n0, n, Φ
# from Usadel (junction_params, as wide_params) and hN2 with them; points whose Usadel windings are not Δn = 2 or
# whose Φ − m̄ no window reaches are dropped
TRADEOFF = (; far = (; dΦ = -0.442, x = 0.30, R_nms = 400:100:1500),
            ceiling = (; x = 0.30, R_nms = 400:100:1500, ws = 50:25:300, margins = (0.03, 0.06)),
            scan = (; R_nms = 1000:1000, xs = 0.10:0.025:0.45, gs = 0.60:0.02:0.98))

# + chirality levels |ε| < εmax at φ (sorted): the two positive soliton levels first
function chiral_levels(h, J, p, φ; solver = ES.ShiftInvert(ES.ArnoldiMethod(; nev = 16), 0), εmax = 0.12)
    sp = spectrum(h(; p..., ϕ = φ); solver)
    ε, ψ = real(energies(sp)), states(sp)
    Jm = J(; p..., ϕ = φ)[()]
    return sort([ε[k] for k in eachindex(ε) if real(ψ[:, k]' * Jm * ψ[:, k]) > 0 && abs(ε[k]) < εmax])
end
# low, swing, 2d₀ [µeV] and E* [µeV] of p
function soliton_merit(h, J, p; εmax = 0.18)
    # ε > −0.1 meV: at large R a − chirality continuum level comes below εmax, and its partner (+ chirality,
    # ε ≈ −0.17 meV) would sort first; soliton levels just below zero (a zero crossing) are kept
    Lπ, L0 = (filter(>(-0.1), chiral_levels(h, J, p, φ; εmax)) for φ in (π, 0.0))
    swing, gap = Lπ[2] - Lπ[1], L0[2] - L0[1]
    # low: the lower level at π, or at φ = 0 if lower there (strong overlap; < 0 is a zero crossing)
    return (; low = 1e3min(Lπ[1], L0[1]), swing = 1e3swing, gap = 1e3gap, Es = 1e3π * gap^2 / swing)
end
# Outer ring widths w (and fields B) whose Δn = 2 London window holds Φ − m̄ = target with a margin tol on both sides,
# lowest field first
function window_candidates(R_nm, target; tol = 0.03, ws = 50:25:300, base = DEVICE)
    R = R_nm + base.L_nm / 2
    dB = tol * CorbinoSC.mT_nm² / R^2
    cands = NamedTuple[]
    for w in ws, win in winding_windows(; Δn = 2, Bmax_mT = 10.0, R_nm, base.w0_nm, base.L_nm, w_nm = w, verbose = false)
        B = (target + (win.n0 + win.n) / 2) * CorbinoSC.mT_nm² / R^2
        win.Bmin + dB ≤ B ≤ win.Bmax - dB && push!(cands, (; w, B, win.Bmin, win.Bmax))
    end
    return sort!(cands; by = c -> (c.B, c.w))
end
sc_tradeoff_params(R_nm, w, B, x) = wide_params((; device = merge(DEVICE, (; R_nm, w_nm = w)), B, µ = x * TWOT, Vg = nothing))
dΦ_of(p) = p.Φ - (p.n0 + p.n) / 2

# (µ, Vg) scan of a window-ceiling device (a row of tradeoff_data: R, w, B): the Usadel gaps and windings of the
# device kept (they do not depend on the 2DEG), hN2 rebuilt per µ (kF, v_F), the gate on a grid of g = Vg/µ up to
# the Andreev limit gmax = 1 − 5Δ̄/µ (µ − Vg ≥ 5Δ̄ at the gate maximum; larger g are dropped, as are points where the
# merit fails: fewer than two soliton levels below εmax)
function gate_scan(row; xs, gs)
    s = (; device = merge(DEVICE, (; R_nm = round(Int, row.R - DEVICE.L_nm / 2), w_nm = row.w)), row.B,
         µ = 0.30 * TWOT, Vg = nothing)
    p0 = wide_params(s); Δb = (p0.Δ0 + p0.Δ1) / 2
    out = NamedTuple[]
    for x in xs
        p1 = merge(p0, (; µ = x * TWOT))
        h = redirect_stdout(devnull) do; build(; p1...).hN2; end
        J = velocity_operator(h)
        for g in filter(≤(1 - 5Δb / p1.µ), gs)
            p = merge(p1, (; Vg = g * p1.µ))
            m = try soliton_merit(h, J, p; εmax = 0.3) catch; continue end
            push!(out, merge((; row.R, row.w, row.B, x, g), m))
        end
    end
    return out
end

# Kept on disk (data/soliton_tradeoff.jld2) with the settings t it was computed for: loaded when t matches, otherwise
# (or with recompute = true) computed again and the file overwritten. The stored data do not track code changes:
# pass recompute = true after changing the model, soliton_merit or the device construction
TRADEOFF_FILE = datapath("soliton_tradeoff.jld2")
function tradeoff_data(t = TRADEOFF; recompute = false)
    get!(CACHE, (:tradeoff, t)) do
        if !recompute && isfile(TRADEOFF_FILE)
            stored = load(TRADEOFF_FILE)
            st, sd = stored["t"], stored["d"]
            st == t && return sd
            if Base.structdiff(st, (; scan = 0)) == Base.structdiff(t, (; scan = 0))   # only the scan changed
                d = merge(sd, (; scan = scan_data(t, sd.ceiling)))
                jldsave(TRADEOFF_FILE; t, d)
                return d
            end
            @info "tradeoff_data: $TRADEOFF_FILE holds other settings, computing again"
        end
        d = compute_tradeoff(t)
        jldsave(TRADEOFF_FILE; t, d)
        d
    end
end

scan_data(t, ceiling) = reduce(vcat, [gate_scan(r; t.scan.xs, t.scan.gs) for r in ceiling
                                      if round(Int, r.R - DEVICE.L_nm / 2) in t.scan.R_nms]; init = NamedTuple[])

function compute_tradeoff(t)
    begin
        merit(p) = (h = build(; p...).hN2; soliton_merit(h, velocity_operator(h), p))
        row(p, w, B) = merge((; p.R, w, B, dΦ = dΦ_of(p), Δ0 = 1e3p.Δ0, Δ1 = 1e3p.Δ1), merit(p))
        # far: the field at Φ − m̄ = t.far.dΦ, first candidate whose Usadel windings agree
        function far_point(R_nm)
            for c in first(window_candidates(R_nm, t.far.dΦ), 4)
                p = sc_tradeoff_params(R_nm, c.w, c.B, t.far.x)
                p.n - p.n0 == 2 && abs(dΦ_of(p) - t.far.dΦ) < 0.03 && return row(p, c.w, c.B)
            end
            @warn "far: no self-consistent Δn = 2 point at R_nm = $R_nm"; return nothing
        end
        # window ceiling: the window with the most negative Φ − m̄ (London), the field just inside its lower edge;
        # εmax = 0.3 meV, the upper soliton level reaches 0.1–0.15 meV there
        function ceiling_point(R_nm)
            R = R_nm + DEVICE.L_nm / 2
            wins = [(; w, win.Bmin, lo = win.Bmin * R^2 / CorbinoSC.mT_nm² - (win.n0 + win.n) / 2) for w in t.ceiling.ws
                    for win in winding_windows(; Δn = 2, Bmax_mT = 10.0, R_nm, DEVICE.w0_nm, DEVICE.L_nm, w_nm = w,
                                               verbose = false)]
            for c in first(sort!(wins; by = c -> c.lo), 4), margin in t.ceiling.margins
                B = c.Bmin + margin * CorbinoSC.mT_nm² / R^2
                p = sc_tradeoff_params(R_nm, c.w, B, t.ceiling.x)
                p.n - p.n0 == 2 || continue
                h = build(; p...).hN2
                return merge((; p.R, c.w, B, dΦ = dΦ_of(p), Δ0 = 1e3p.Δ0, Δ1 = 1e3p.Δ1),
                             soliton_merit(h, velocity_operator(h), p; εmax = 0.3))
            end
            @warn "ceiling: no Usadel-confirmed Δn = 2 window edge at R_nm = $R_nm"; return nothing
        end
        ceiling = filter(!isnothing, [ceiling_point(R_nm) for R_nm in t.ceiling.R_nms])
        far = filter(!isnothing, [far_point(R_nm) for R_nm in t.far.R_nms])
        sc = map(s -> merit(wide_params(s)), (; ceiling = WIDE_SETUPS.ceiling, ceiling1350 = WIDE_SETUPS.ceiling1350))
        (; far, ceiling, sc, scan = scan_data(t, ceiling))
    end
end

# Supercurrent of the ground state and of the excited soliton of a setup (ħ = e = 1, code units meV; × I_UNIT_A for
# amperes): I₀ = 2∂F₀/∂φ, F₀ from the lower half of hN2 on N phases (dense; threaded when Julia has threads), and
# I₁ = I₀ + 4 dε/dφ, F₁ = F₀ + 2ε (as fig_wide) with ε the 4π diabatic soliton level (diabatic_branches, nd points over
# 4π), the state a fast sweep keeps. Returned on the nd midpoints φm of the diabatic grid. The raw F₀ and ε are kept
# on disk (data/soliton_currents.jld2) with (s, N, nd)
CURRENTS_FILE = datapath("soliton_currents.jld2")
soliton_currents(s; N = 64, nd = 256) = soliton_cpr(wide_params(s); key = (s, N, nd), file = CURRENTS_FILE, N, nd)

# I₀ and I₁ of the parameters p (any m, Δn): F₀ dense on N points per 2π, the soliton level ε = diabatic_branches
# (from the lowest above zero, period 2πν, ν = odd_period_factor(p)) on nd points per 2π; raw F₀, ε kept in file with key
function soliton_cpr(p; key, file, N = 64, nd = 256)
    raw = get!(CACHE, (:currents, key)) do
        if isfile(file)
            st = load(file)
            st["key"] == key && return st["raw"]
        end
        h = build(; p...).hN2
        φs = tracked_phases(N, 1)
        F0 = zeros(N)
        nb = LinearAlgebra.BLAS.get_num_threads()
        Threads.nthreads() > 1 && LinearAlgebra.BLAS.set_num_threads(1)
        try
            for batch in Iterators.partition(eachindex(φs), Threads.nthreads())
                Hs = [Hermitian(Matrix(h(; p..., ϕ = φs[k])(()))) for k in batch]   # Quantica: not thread-safe
                Threads.@threads for i in eachindex(Hs)
                    F0[batch[i]] = sum(eigvals(Hs[i], 1:size(Hs[i], 1) ÷ 2))
                end
            end
        finally
            LinearAlgebra.BLAS.set_num_threads(nb)
        end
        br = diabatic_branches(h, p, nd, ES.ShiftInvert(ES.ArnoldiMethod(; nev = 16), 0); ν = odd_period_factor(p),
                               from = :positive, εmax = 0.15, gapmax = 0.05)
        raw = (; F0, φd = collect(br.φ), εd = collect(br.ε))
        jldsave(file; key, raw)
        raw
    end
    t0 = cpr_table_checked(raw.F0, 2π, 1e-2; φ0 = π / N, name = "F₀")
    n = length(raw.φd); hd = raw.φd[2] - raw.φd[1]
    φm = raw.φd .+ hd / 2
    dI = [4 * (raw.εd[mod1(j + 1, n)] - raw.εd[j]) / hd for j in 1:n]     # periodic over 2πν
    I0 = [cpr_value(mod(φ, 2π), t0) for φ in φm]
    return (; φm, I0, I1 = I0 .+ dI, dI, Ic0 = cpr_max(t0), t0, F0 = raw.F0,
            t1 = TabulatedCPR(I0 .+ dI, n * hd, φm[1]), Emin = minimum(abs, raw.εd))
end

function fig_tradeoff(setups = (WIDE_SETUPS.ceiling, WIDE_SETUPS.ceiling1350); t = TRADEOFF, nφ = 241,
                      d = tradeoff_data(t))
    usable(r) = min(r.swing, r.low)
    solver = ES.ShiftInvert(ES.ArnoldiMethod(; nev = 16), 0)
    fig = Figure(size = (1400, 1150), fontsize = 16)
    # (a) bands of the two setups, one axis each (their levels overlap in energy): ε ≥ 0 only (the partners −ε mirror
    # them; both positive soliton levels have + chirality), the 4π diabatic level on top, swing at 3π and 2d₀ at 2π
    names = ("wide crossing", "narrow crossing")
    cols = Makie.wong_colors()[[1, 2]]
    ga = fig[1, 1] = GridLayout()
    axs = [Axis(ga[(3, 1)[k], 1]; xlabel = L"\varphi", ylabel = "ε  (µeV)", xticks = φ_ticks(2), yticks = 0:50:100, FI_AXIS...,
                title = k == 2 ? "Large swing ⇔ wide soliton crossing" : "") for k in 1:2]
    linkaxes!(axs...); hidexdecorations!(axs[2]; grid = false)   # narrow on top, wide at the bottom
    elems, labels = [], String[]
    for (k, (s, name, col, ax)) in enumerate(zip(setups, names, cols, axs))
        p = wide_params(s); h = build(; p...).hN2; J = velocity_operator(h)
        br = diabatic_branches(h, p, 256, solver; ν = 2, from = :positive, εmax = 0.15, gapmax = 0.05)
        m = soliton_merit(h, J, p)
        Lπ, L0 = (1e3 .* filter(>(0), chiral_levels(h, J, p, φ; εmax = 0.15)) for φ in (π, 0.0))  # upper ≤ 118 µeV
        for φ in range(0, 4π, nφ)
            ε = 1e3 .* filter(>(0), chiral_levels(h, J, p, φ; solver, εmax = 0.15))[1:2]
            scatter!(ax, fill(φ, 2), ε; color = (col, 0.45), markersize = 4)
        end
        lines!(ax, br.φ, 1e3 .* br.ε; color = col, linewidth = 2.5)
        hlines!(ax, 0; color = :black, linewidth = 0.5)
        hlines!(ax, Lπ[1]; color = col, linestyle = :dot, linewidth = 1)
        text!(ax, 4π, Lπ[1]; text = @sprintf("%.1f µeV from zero", Lπ[1]), align = (:right, :top), offset = (-4, -2),
              fontsize = 12, color = col)
        bracket!(ax, 3π, Lπ[1], 3π, Lπ[2]; text = "", orientation = :down, color = col)
        text!(ax, 3π + 0.3, (Lπ[1] + Lπ[2]) / 2; text = @sprintf("swing %.1f µeV", m.swing), align = (:left, :center),
              fontsize = 13, color = col)
        bracket!(ax, 2π, L0[1], 2π, L0[2]; text = "", orientation = :down, color = col)
        text!(ax, 2π, maximum(Lπ[1:2]) + 2;       # above the pair, over the bracket at 2π
              text = @sprintf("2d₀ = %.2g µeV, E* = %.2g µeV", m.gap, m.Es), align = (:center, :bottom),
              fontsize = 13, color = col)
        push!(elems, [MarkerElement(color = (col, 0.6), marker = :circle), LineElement(color = col, linewidth = 2.5)])
        push!(labels, @sprintf("%s: R = %g nm, w = %g nm, B = %.2f mT, Φ − n̄ = %+.2f, µ/2t = %.2f", name, p.R,
                               s.device.w_nm, s.B, dΦ_of(p), p.µ / TWOT))
    end
    limits!(axs[1], 0, 4π, -3, 132)
    # (c) supercurrent of the first setup: ground state I₀ (2π) and excited soliton I₁ (4π), in nA
    c = soliton_currents(setups[1])
    nA = 1e9 * I_UNIT_A
    axc = Axis(ga[2, 1]; xlabel = L"\varphi", ylabel = "I  (nA)", xticks = φ_ticks(2), FI_AXIS...)  # between the two band axes, over the blue (wide) bands
    linkxaxes!(axs[1], axc); hidexdecorations!(axc; grid = false)
    hlines!(axc, 0; color = :black, linewidth = 0.5)
    lines!(axc, c.φm, nA .* c.I0; color = :black, linewidth = 2, label = "I₀  ground state")
    lines!(axc, c.φm, nA .* c.I1; color = cols[1], linewidth = 2, linestyle = :dash,
           label = "I₁  excited soliton")
    # legend and note in the free upper area between π and 2π (I < 0 there)
    text!(axc, 0.39, 0.74; space = :relative, align = (:center, :top), fontsize = 12, color = cols[1],
          text = @sprintf("max |I₁ − I₀| = %.1f nA\n= %.1f %% of max I₀ = %.0f nA", nA * maximum(abs, c.dI),
                          100maximum(abs, c.dI) / c.Ic0, nA * c.Ic0))
    axislegend(axc; position = (0.39, 0.98), labelsize = 11, framevisible = false)
    limits!(axc, 0, 4π, -1.3nA * c.Ic0, 1.3nA * c.Ic0)
    Label(ga[2, 1, TopLeft()], "c"; fontsize = 18, font = :bold, halign = :right, padding = (0, 8, 4, 0))
    rowgap!(ga, 8)
    Legend(fig[2, 1], elems, labels; orientation = :vertical, framevisible = false, labelsize = 12)
    # (b) usable swing min(swing, low) against the crossing gap; where the distance from zero limits (low < swing) a
    # gray stalk up to the full swing (hollow marker), the part a thermalising soliton cannot use
    axb = Axis(fig[1, 2]; xlabel = "soliton crossing 2d₀ at φ = 0  (µeV)", xscale = log10, FI_AXIS...,
               ylabel = "usable swing  min(swing at π, distance from zero)  (µeV)",
               title = "Narrower crossing ⇒ smaller usable swing")
    cr = (40, 90); cm = :viridis
    xs = 10.0 .^ range(-2, 2, 100)
    for (i, Es) in enumerate((0.01, 0.1, 1.0, 10.0))      # E* = π gap² / swing (the full swing)
        lines!(axb, xs, π .* xs .^ 2 ./ Es; color = :gray70, linestyle = :dot)
        text!(axb, sqrt(132Es / π), 132; text = i == 1 ? "E* = $(Es) µeV" : "$(Es)", fontsize = 11, color = :gray45,
              align = (i == 1 ? :right : :center, :top), offset = (i == 1 ? -4 : 0, 0))
    end
    fams = [(d.ceiling, :utriangle, true)]   # d.far (fixed Φ − m̄) kept in the data, not drawn
    for (f, mk, main) in fams
        for r in filter(r -> r.low < r.swing, f)
            lines!(axb, [r.gap, r.gap], [r.low, r.swing]; color = :gray55, linewidth = 1)
            scatter!(axb, [r.gap], [r.swing]; marker = mk, markersize = 9, color = :transparent, strokewidth = 1,
                     strokecolor = :gray45)
        end
        lines!(axb, [r.gap for r in f], usable.(f); color = :gray40, linestyle = main ? :solid : :dot,
               linewidth = main ? 2 : 1)
        scatter!(axb, [r.gap for r in f], usable.(f); color = [r.low for r in f], colorrange = cr, colormap = cm,
                 marker = mk, markersize = 12, strokewidth = 0.5)
        main || continue
        for r in filter(r -> r.R ≤ 1150 || r === last(f), f)
            # above-left: the ceiling is the upper envelope, nothing is drawn there; below for R 950 (under the
            # star) and R 650 (next to R 750)
            below = r.R in (650, 950)
            text!(axb, r.gap, usable(r); text = @sprintf("R %g", r.R), fontsize = 11,
                  offset = below ? (0, -9) : (-5, 5), align = below ? (:center, :top) : (:right, :bottom))
        end
    end
    # µ, Vg/µ scan of the star's device (the R = 1050 nm window ceiling), every point small
    star_R = wide_params(setups[1]).R
    on_star(r) = isapprox(r.R, star_R; atol = 1)
    sc_pts = filter(on_star, d.scan)
    scatter!(axb, [r.gap for r in sc_pts], usable.(sc_pts); color = [r.low for r in sc_pts], colorrange = cr,
             colormap = cm, marker = :diamond, markersize = 6, alpha = 0.7)
    for (k, col) in zip((:ceiling, :ceiling1350), cols)     # the two setups of (a)
        r = d.sc[k]
        scatter!(axb, [r.gap], [usable(r)]; color = [r.low], colorrange = cr, colormap = cm, marker = :star5,
                 markersize = 24, strokewidth = 2.5, strokecolor = col)
    end
    # no sweep window where E* ≳ swing: a sweep fast enough to pass the crossing (ħφ̇ ≫ E*) is not slow against the
    # swing itself (ħφ̇ ≪ S); there the "swing" is the bonding/antibonding splitting of two overlapping solitons
    xb = 10.0 .^ range(log10(0.05), log10(100), 200)
    band!(axb, xb, fill(0.0, length(xb)), clamp.(sqrt(π) .* xb, 0, 200); color = (:gray, 0.18))
    text!(axb, 60, 1; text = "E* > swing:\nno sweep window", align = (:right, :bottom), fontsize = 13, color = :gray35)
    limits!(axb, 0.05, 100, 0, 135)
    Colorbar(fig[1, 3]; colorrange = cr, colormap = cm, label = "distance from zero  (µeV)")
    gm(mk; kw...) = MarkerElement(; marker = mk, color = :gray60, strokewidth = 0.5, markersize = 12, kw...)
    Legend(fig[2, 2],
           [[gm(:utriangle), LineElement(color = :gray40, linewidth = 2)],
            [LineElement(color = :gray55, points = Point2f[(0.5, 0), (0.5, 1)]),
             gm(:utriangle; color = :transparent, strokewidth = 1, strokecolor = :gray45, markersize = 9)],
            gm(:diamond; markersize = 8, strokewidth = 0),
            [gm(:star5; strokewidth = 2.5, strokecolor = c, markersize = 18) for c in cols]...],
           ["window ceiling: largest |Φ − n̄| of a Δn = 2 window (w ≤ 300 nm), µ/2t = $(t.ceiling.x)",
            "full swing where the distance from zero is smaller (not usable)",
            "µ, Vg scan of the R = $(round(Int, star_R)) nm device: µ/2t $(first(t.scan.xs))–$(last(t.scan.xs)), " *
            @sprintf("Vg/µ %.2f–%.2f", extrema(r -> r.g, sc_pts)...),
            ("$n (a)" for n in names)...]; orientation = :vertical, framevisible = false, labelsize = 12)
    panel_label!(fig, 1, 1, 1); panel_label!(fig, 1, 2, 2)
    colsize!(fig.layout, 1, Relative(0.5)); rowsize!(fig.layout, 1, Relative(0.8))
    display(fig)
    save(figpath("soliton_tradeoff.png"), fig; px_per_unit = 2)
    return fig
end

# Shapiro maps of one wide setup (Fig. 4 outline: excited and ground state of one device), from the CPR tables of
# soliton_currents: rows "excited soliton" (I₁ = I₀ + 4 dε/dφ, period 4π: the 4π diabatic level ε, passed
# diabatically through its crossing at φ = 0 mod 2π) and "ground state" (I₀, period 2π). Each map in units of its
# own I_c. shapiro_setup, drive, bias: as run_shapiro. Saves a Shapiro run and returns its id.
SOLITON_ROWS = ["Excited soliton (4π)", "Ground state"]
function run_shapiro_soliton(s = WIDE_SETUPS.ceiling; shapiro_setup = 1, drive = nothing, bias = nothing,
                             label = "soliton_" * s.file)
    st = shapiro_setups[shapiro_setup]
    (; scaling, βc) = st
    drive = something(drive, st.drive)
    bias = something(bias, st.bias)
    c = soliton_currents(s)
    common = (; drive, bias, βc, scaling, device)
    res = [(; parity = "excited", shapiro_from_cpr(c.t1, Float64[], c.Emin; common..., label = "excited soliton")...),
           (; parity = "ground", shapiro_from_cpr(c.t0, c.F0, c.Emin; common..., label = "ground state")...)]
    p = wide_params(s)
    col = @sprintf("R = %g nm, B = %.3g mT, Φ − n̄ = %+.2f", p.R, s.B, dΦ_of(p))
    return save_shapiro_run(reshape(res, 2, 1), SOLITON_ROWS, [col]; label,
        meta = (; setup = s, shapiro_setup, scaling, drive, bias, βc))
end

# Saved runs of the star (ceiling); odd steps of the 4π branch are suppressed below Ω ≈ I₄π/I_c ≈ 0.05 (at Ω = 0.5 the
# two maps are the same). hf = Ω · 2e I_c R ≈ Ω · 640 µeV at I_c = 320 nA, R = 1 kΩ: Ω = 0.1 → 64 µeV (no longer
# below the 59.5 µeV distance from zero; R ≲ 500 Ω gives ≲ 32 µeV), Ω = 0.02 → 13 µeV. E* = 1.5 µeV (diabatic).
#   Ω = 0.1:  odd steps narrower, even wider (drive (; Ω = 0.1, idcs = range(-1.5, 1.5, 481), iacs = range(0, 1.5, 151)),
#             3.5 min per map on 5 threads)
#   Ω = 0.02: odd steps gone at I_ac/I_c = 0.2 ("20261215-163149_soliton_ceiling_band_Omega0-02", idc_lims (0.7, 1.05),
#             drive (; Ω = 0.02, idcs = range(-1.2, 1.2, 481), iacs = range(0, 1.2, 121)), 13 min per map)
SOLITON_SHAPIRO = (; run = "20261215-181851_soliton_ceiling_band_Omega0-1", iac_cut = 0.2, idc_lims = (0.6, 1.5))
fig_shapiro_soliton(run_id = SOLITON_SHAPIRO.run; iac_cut = SOLITON_SHAPIRO.iac_cut, idc_lims = SOLITON_SHAPIRO.idc_lims,
                    file = "shapiro_soliton") =
    (run = load_shapiro_run(run_id);
     plot_shapiro_grid(run.results, run.µs, replace.(run.Δns, "m̄" => "n̄"); iac_cut, idc_lims, shared_V = true,
         panel_labels = true,
         units = run.meta.scaling == :physical ? :physical : :normalized, savepath = figpath(file * ".png")))

# Ground state (winding, |Δ| in the middle of the body) per flux through r = R from a Usadel cache file of
# self_consistent.jl: the lowest-energy winding at each flux (as flux_sweep.jl's ground)
function cached_ground(path)
    best = Dict{Float64, Tuple{Int, Float64, Float64}}()
    for line in Iterators.drop(eachline(path), 1)
        _, n, Φ, _, Ω, Δ = split(line, ',')
        k, n, Δ, Ω = round(parse(Float64, Φ), digits = 4), parse(Int, n), parse(Float64, Δ), parse(Float64, Ω)
        Ω < 0 && Ω < get(best, k, (0, 0.0, 0.0))[3] && (best[k] = (n, Δ, Ω))
    end
    return best
end

# junction_params of DEVICE on the flux grid of the Usadel caches, read instead of solved: (; B, p) per flux point
# with both bodies superconducting, p = (; R, Φ, Δ0, n0, Δ1, n) as junction_params returns it. The files must match
# DEVICE (materials, radii, widths); for another cached geometry pass its files and R_nm, L_nm.
function device_from_cache(; inner = "corbino_inner_xi55_D0.24_R500_w0150_h0.1_Phi0.01-3.csv",
                             outer = "corbino_ring_xi60_R500_L100_w50_h0.1_Phi0.01-3.csv",
                             R_nm = DEVICE.R_nm, L_nm = DEVICE.L_nm)
    gi, go = cached_ground(datapath(inner)), cached_ground(datapath(outer))
    R = R_nm + L_nm / 2
    map(sort(collect(intersect(keys(gi), keys(go))))) do Φd
        (n0, Δ0), (n, Δ1) = gi[Φd][1:2], go[Φd][1:2]
        (; B = Φd * CorbinoSC.mT_nm² / R_nm^2, p = (; R, Φ = Φd * (R / R_nm)^2, Δ0, n0, Δ1, n))
    end
end

# Free energy against flux without gate, empty and with the first excitation: F_e = Σ_{ε<0} ε of hN2 and
# F_f = F_e + min|ε| (the lowest Andreev level, the soliton level; free_energy_gap), over the Δn = ΔN window of DEVICE:
# self-consistent Δ0, Δ1, windings and Φ from the Usadel caches (device_from_cache, 0.01 Φ₀ grid), the flux points
# with Δn = ΔN. Vg = 0: the ring is uniform, so φ only moves the soliton and the spectrum does not depend on it (φ = 0).
# F_f − F_e = min|ε| is the cost of one quasiparticle. N: ring sites (hN2 is 2N × 2N; MODEL's N = 1000 is not needed
# for the free energy).
# Top: F_e and F_f relative to F_e at the first flux point (meV); bottom: their difference F_f − F_e = min|ε| (µeV).
function fig_flux_free_energy(; ΔN = 1, N = 500)
    rows = get!(CACHE, (:flux_free_energy, ΔN, N)) do
        pts = filter(d -> d.p.n - d.p.n0 == ΔN, device_from_cache())
        isempty(pts) && error("no flux point of the Usadel caches has Δn = $ΔN")
        par(d) = merge(MODEL, (; N, mult = 1, Vg = 0.0), d.p)
        h = build(; par(pts[1])...).hN2
        prog = Progress(length(pts); desc = "F(Φ) ", showspeed = true)
        map(pts) do d
            F, εmin = free_energy_gap(h(; par(d)..., ϕ = 0.0), solver)
            next!(prog)
            (; d.B, d.p.Φ, F, εmin)
        end
    end
    isempty(rows) && error("no field of Bs has Δn = $ΔN")
    Φs, Fe, εmin = getindex.(rows, :Φ), getindex.(rows, :F), getindex.(rows, :εmin)
    Ff = Fe .+ εmin
    fig = Figure(size = (800, 700), fontsize = 18)
    ax1 = Axis(fig[1, 1]; ylabel = L"F - F_e(\Phi_1) \text{ [meV]}",
               title = "Vg = 0, Δn = $ΔN  (B = $(round(rows[1].B; digits = 2))–$(round(rows[end].B; digits = 2)) mT)")
    lines!(ax1, Φs, Fe .- Fe[1]; label = "empty  F_e", linewidth = 2.5)
    lines!(ax1, Φs, Ff .- Fe[1]; label = "full  F_e + min|ε|", linewidth = 2.5, linestyle = :dash)
    axislegend(ax1; position = :lt)
    ax2 = Axis(fig[2, 1]; xlabel = L"\Phi / \Phi_0 \text{ (2DEG)}", ylabel = L"F_f - F_e \text{ [µeV]}")
    lines!(ax2, Φs, 1e3 .* εmin; color = :black, linewidth = 2.5)
    linkxaxes!(ax1, ax2)
    @printf("F_e varies by %.3f meV over the window; F_f − F_e = %.2f … %.2f µeV\n",
            maximum(Fe) - minimum(Fe), 1e3 * minimum(εmin), 1e3 * maximum(εmin))
    display(fig)
    save(figpath("flux_free_energy_dn$(ΔN).png"), fig; px_per_unit = 2)
    return fig
end

# Any saved Shapiro run (list_shapiro_runs() shows them all)
replot_shapiro(run_id; iac_cut = 1.0, kw...) = (run = load_shapiro_run(run_id);
    plot_shapiro_grid(run.results, run.µs, run.Δns; iac_cut, kw...))

function make_all_figures()
    fig_flux()
    fig_spectra()
    fig_cpr()
    isempty(FIG4_RUN) ? println("Fig. 4 skipped: run_shapiro(), then set FIG4_RUN") : fig_shapiro()
    println("figures saved in ", figpath(""))
end

# Running the file as a script makes all figures; include() in the REPL only loads
#if abspath(PROGRAM_FILE) == @__FILE__
#    make_all_figures()
#end
