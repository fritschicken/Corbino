# Figures of the article: filled and empty soliton at Δ0 ≠ Δ1, where the soliton level crosses zero energy, so the
# filled state is reached from the ground state by a phase sweep at fixed parity (definitions above plot_soliton_spectra
# in plots.jl). Δ0, Δ1, the windings n0, n and the flux Φ come from the self-consistent disk / rings (corbino_sc.jl).
#
#   include("scripts/figures.jl")                  loads everything and defines the figures, computes nothing
#   fig_spectra(); fig_cpr()                       Figs. 2 and 3
#   run_shapiro(); set FIG4_RUN; fig_shapiro()     Fig. 4 (the RCSJ maps are expensive, so they are saved runs)
#   julia --project -t auto scripts/figures.jl     all figures (Fig. 4 only if FIG4_RUN is set)
#
#   Fig. 1 (2×2): setup sketches, spectrum against flux, self-consistent order parameters against flux: not written yet
#   Fig. 2 (2×4): spectra of each case, filled (top) and empty (bottom) soliton
#   Fig. 3 (1×2): current–phase relations of all cases, filled (left) and empty (right)
#   Fig. 4:       Shapiro maps of the cases of one setup (Δn = 2, m = 1 and 2), filled and empty
using Revise                                    # setup.jl loads the project files with includet
include(joinpath(@__DIR__, "..", "src", "setup.jl"))

# ── cases ───────────────────────────────────────────────────────────────────────────
# One device, the self-consistent setup of self_consistent.jl: an inner Al ring with the larger gap (thinner film,
# Δbulk = 0.24 meV, ξ₀ ≈ 55 nm) and an outer Al ring (0.20 meV, ξ₀ = 60 nm), 2DEG at µ = 10 meV. Its gap asymmetry
# Δ1 − Δ0 ≈ −40 µeV is what the Doppler shift cancels (here Φ₂DEG > (n0 + n)/2, so the crossing needs Δ0 > Δ1).
# Two fields, one per winding difference, a little inside their windows (the best points sit at the winding switches):
#   Δn = 1: n0 = 1, n = 2 for B ≈ 2.55–4.21 mT  →  B = 4.160 mT (Φ = 1.58 Φ₀ through r = R)
#   Δn = 2: n0 = 1, n = 3 for B ≈ 4.24–5.50 mT  →  B = 5.397 mT (Φ = 2.05 Φ₀)
DEVICE = (; R_nm = 500, w0_nm = 150, L_nm = 100, w_nm = 50,
           inner = (; ξ0_nm = 55.0, Δbulk_meV = 0.24), outer = (; ξ0_nm = 60.0, Δbulk_meV = 0.2))
# The protocol: initialise at B0, where the soliton level never crosses zero (ground state: soliton empty; checked
# with hN2: the level stays at +22–32 µeV over the cycle for all four cases), then go to the crossing field B (B1):
# there the ground state at the initial phase has the level occupied, and it stays occupied as φ is swept. Both
# fields in the same winding window, so the windings do not change.
SETUPS = (
    dn1 = (; label = "\$\\Delta n = 1\$", B = 4.160, B0 = 3.5, ΔN = 1),
    dn2 = (; label = "\$\\Delta n = 2\$", B = 5.397, B0 = 4.5, ΔN = 2),
)
# Hamiltonian parameters shared by all cases (R, Φ, Δ0, n0, Δ1, n come from the setup)
MODEL = merge(base_params, (; N = 1000, µ = 10.0, λg = Inf))
# Low-µ point of the protocol: the crossing field B1 with µ lowered and the gate at Vg = µ − µeff_min Δ̄ (never
# depleted). At µ = 2.5 the Doppler shift can no longer cancel the gap asymmetry anywhere in the winding window, so the
# soliton level never crosses zero there (checked with hN2 for all four cases), while the gate still swings it by
# ~10 µeV. The protocol only changes µ (and Vg): start at low µ (soliton empty), fill it through the zero crossing at
# µ = 10, come back to low µ with it filled. The tunnel splitting of the two solitons drops from ≈ 11 µeV (µ = 10) to
# ≈ 0.3 µeV (µ = 2.5), so a phase sweep at low µ passes it diabatically and the occupied level follows its soliton.
# µeff_min = 2: the gated side left at ≈ 0.44 meV, a strong v_F contrast, so the two Δn = 2 soliton levels split widely
# (the split is ≈ q·Δv_F; q cannot grow at low µ without the level crossing zero again)
LOW_MU = (; µ = 2.5, µeff_min = 2.0)

# Gate profiles V_g(1 − cos mθ)/2 (m = mult). Vg is the best gate of each case at its field, from the two-kink theory
# (two_kink.jl, lattice N = 1000) for Δn = 1 and Δn = 2, m = 1; for Δn = 2, m = 2 the point-kink theory overestimates
# the swing (the two gated regions are about as narrow as the soliton), so its field and gate come from an hN2 scan:
# B = 5.15 mT (a case may set its own B, overriding the setup's), Vg = 8.8 meV. Crossings in hN2 ≈ 15, 7, 9, 10 µeV.
# Column order of Fig. 2.
CASES = [
    (; name = "dn1_m1", setup = :dn1, gate = (; mult = 1, Vg = 8.728)),
    (; name = "dn1_m2", setup = :dn1, gate = (; mult = 2, Vg = 8.577)),
    (; name = "dn2_m1", setup = :dn2, gate = (; mult = 1, Vg = 8.642)),
    (; name = "dn2_m2", setup = :dn2, gate = (; mult = 2, Vg = 8.8), B = 5.15),
]
GATES = unique([c.gate.mult for c in CASES])

# Color per gate, linestyle per setup (Figs. 2 and 3)
case_color(c) = Makie.wong_colors()[findfirst(==(c.gate.mult), GATES)]
case_linestyle(c) = (:solid, :dash, :dot, :dashdot)[findfirst(==(c.setup), keys(SETUPS))]
case_title(c) = Makie.LaTeXString(SETUPS[c.setup].label * ", " * gate_label(c.gate.mult))

# Hamiltonian parameters of a case: model, gate, and R, Φ, Δ0, n0, Δ1, n of its setup (junction_params, cached), at the
# crossing field (field = :B1, the case's own B if it has one, else the setup's), the initial field (field = :B0), or
# the crossing field with µ and Vg lowered (field = :low, LOW_MU)
case_field(c, field = :B1) = field == :B0 ? SETUPS[c.setup].B0 : get(c, :B, SETUPS[c.setup].B)
function case_params(c; field = :B1)
    s = SETUPS[c.setup]
    B = case_field(c, field)
    sc = junction_params(B; DEVICE..., verbose = false)
    sc.n - sc.n0 == s.ΔN || @warn "$(c.name) at B = $B mT has Δn = $(sc.n - sc.n0) (n0 = $(sc.n0), n = $(sc.n)), not $(s.ΔN)"
    p = merge(MODEL, c.gate, sc)
    field == :low || return p
    return merge(p, (; LOW_MU.µ, Vg = LOW_MU.µ - LOW_MU.µeff_min * (p.Δ0 + p.Δ1) / 2))
end

# Results of the expensive steps, per case and settings; emptied whenever this file is included again
CACHE = Dict{Any, Any}()

# ── Fig. 2: spectra, empty soliton (initial field) and filled soliton (crossing field) ──
# Bands of hN2 over one period 2πν of the filled branch (ν = odd_period_factor = Δn/m: 4π for m = 1, 2π for m = 2 at
# Δn = 2; π for m = 2 at Δn = 1),
# shift-invert with the nev levels closest to ε = 0, and the soliton level straight from the bands (band_level: the
# subband lowest above zero at φ = π/l, followed through the zero crossings). l: points per 2π (even, a multiple of
# every mult)
# filled: which level is the soliton level br: false the lowest above zero at the initial phase (the empty soliton, or
# at low µ the excited filled one), true at B1 the highest below zero there (filled through the crossing)
function spectrum_data(c; field = :B1, filled = field == :B1, l = 600, nev = 50)
    get!(CACHE, (c.name, :spectrum, field, filled, l, nev)) do
        p = case_params(c; field)
        (; hN2) = build(; p...)
        ν = odd_period_factor(p)
        solver = ES.ShiftInvert(ES.ArnoldiMethod(; nev), 0)
        b = bands(hN2, tracked_phases(l, ν); mapping = φ -> ftuple(; p..., ϕ = φ), solver)
        # the soliton level: at B1 the one below zero at the initial phase; otherwise the lowest one above zero, and
        # at low µ (empty or filled alike) following its soliton (diabatic_branches) where that differs from the band,
        # i.e. where the solitons end on inequivalent positions after 2π (ν > 1: Δn = 2, m = 1)
        br = if field == :low && ν > 1
            dbr = diabatic_branches(hN2, p, l, solver; ν, from = :positive)
            (; dbr.φ, dbr.ε, j = 0)                  # not a subband of b: no subband is replaced by it
        else
            band_level(b, π / l; from = field == :B1 ? :negative : :positive)
        end
        (; b, br, ν, p)
    end
end

# The three stages of the protocol (plot_soliton_protocol; levels colored where occupied, the occupation fixed at the
# initial phase): empty soliton at (B1, low µ), filled through the zero crossing at (B1, µ = 10), and back at
# (B1, low µ) with the soliton filled, an excited state that follows its soliton. Rows 1 and 3 have the same spectrum
# and the same soliton level; only its occupation differs. elim: energy window [meV] per row (rows 1 and 3 wide enough
# to show the first other levels, at ≈ 0.15–0.26 meV for µ = 2.5).
function fig_spectra(cases = CASES; elim = (0.3, 0.05, 0.3), kw...)
    lab(c, field) = field == :low ? @sprintf("B = %.2f mT, µ = %g meV", case_field(c, field), LOW_MU.µ) :
                                    @sprintf("B = %.2f mT, µ = %g meV", case_field(c, field), MODEL.µ)
    stages = (("Empty soliton", :low, false), ("Filled soliton (crossing)", :B1, true),
              ("Filled soliton (excited)", :low, true))
    rows = [(; name, datas = [spectrum_data(c; field, filled, kw...) for c in cases], filled, elim = elim[i],
              labels = [lab(c, field) for c in cases])
            for (i, (name, field, filled)) in enumerate(stages)]
    return plot_soliton_protocol(rows, case_title.(cases); colors = case_color.(cases), panel_labels = true,
        savepath = figpath("fig2_spectra.png"))
end

# ── Fig. 3: current–phase relations ──────────────────────────────────────────────────
# F_e (lower half of hN2) and F_f = F_e + |εt| − εt (filled_branch) on N_max points per 2π, CPR tables I = 2∂F/∂φ (free_energy_current_data):
# the empty soliton F_e at the initial field B0, the filled soliton F_f at the crossing field B1, as in Fig. 2
CPR_SETTINGS = (; N0 = 16, N_max = 256, tol_cpr = 1e-3, nev = 40, tracking = :bands)   # εt of F_f: band_level, as Fig. 2

function cpr_data(c; field = :B1, cpr_settings = CPR_SETTINGS)
    get!(CACHE, (c.name, :cpr, field, cpr_settings)) do
        p = case_params(c; field)
        (; hN2) = build(; p...)
        # p.seed is the disorder seed (used by build); the keyword seed of free_energy_current_data is the tracked level
        free_energy_current_data(hN2, (; Δn = p.n - p.n0); cpr_settings, Base.structdiff(p, NamedTuple{(:seed,)})...,
            seed = 0)
    end
end

function fig_cpr(cases = CASES; kw...)
    datas = map(cases) do c                     # filled panel from B1, empty panel from B0
        d1, d0 = cpr_data(c; field = :B1, kw...), cpr_data(c; field = :B0, kw...)
        (; cpr1 = d1.cpr1, cpr0 = d0.cpr0, ν = max(d1.ν, d0.ν))
    end
    return plot_cpr_parity(datas, case_title.(cases); colors = case_color.(cases), linestyles = case_linestyle.(cases),
        panel_labels = true, savepath = figpath("fig3_cpr.png"))
end

# ── Fig. 4: Shapiro maps ─────────────────────────────────────────────────────────────
# run_shapiro computes the RCSJ maps of all cases of one setup (columns: m = 1, 2; rows: filled soliton at B1, empty
# soliton at B0) with shapiro_parity_cases and saves them as a Shapiro run (shapiro_runs.jl); fig_shapiro only loads
# and plots a saved run.
# shapiro_setup: entry of shapiro_setups (setup.jl); drive, bias: replace its drive / bias
PARITY_ROWS = ["Filled soliton", "Empty soliton"]
SHAPIRO_CPR = (; CPR_SETTINGS..., Ic_tol = 1e-5)
FIG4_RUN = ""                                   # id of the saved run (printed by run_shapiro, or list_shapiro_runs())
FIG4_CUT = (; iac_cut = 1.0, idc_lims = nothing)   # line cut I_ac/I_c (one value or one per column), i_dc zoom

function run_shapiro(; setup = :dn2, shapiro_setup = 1, drive = nothing, bias = nothing,
                     cpr_settings = SHAPIRO_CPR, label = "fig4_$(setup)")
    st = shapiro_setups[shapiro_setup]
    (; scaling, βc) = st
    drive = something(drive, st.drive)
    bias = something(bias, st.bias)
    cases = filter(c -> c.setup == setup, CASES)
    params = [(; B1 = case_params(c; field = :B1), B0 = case_params(c; field = :B0)) for c in cases]
    grid = reduce(hcat, map(cases, params) do c, ps
        common = (; cpr_settings, drive, bias, βc, scaling, device)
        odd = only(shapiro_parity_cases(build(; ps.B1...).hN2, ps.B1; common..., label = c.name * " B1", parities = ("odd",)))
        even = only(shapiro_parity_cases(build(; ps.B0...).hN2, ps.B0; common..., label = c.name * " B0", parities = ("even",)))
        [odd, even]                             # rows as PARITY_ROWS: filled (filled_branch at B1), empty (F_e at B0)
    end)
    return save_shapiro_run(grid, PARITY_ROWS, [gate_label(c.gate.mult) for c in cases]; label,
        meta = (; params, setup = SETUPS[setup], device = DEVICE, shapiro_setup, scaling, drive, bias, βc, cpr_settings))
end

function fig_shapiro(run_id = FIG4_RUN; iac_cut = FIG4_CUT.iac_cut, idc_lims = FIG4_CUT.idc_lims)
    isempty(run_id) && error("no Shapiro run for Fig. 4: run_shapiro(), then set FIG4_RUN to the id it prints")
    run = load_shapiro_run(run_id)
    return plot_shapiro_grid(run.results, run.µs, run.Δns; iac_cut, idc_lims, shared_V = false, panel_labels = true,
        units = run.meta.scaling == :physical ? :physical : :normalized, savepath = figpath("fig4_shapiro.png"))
end

# ── documentation ────────────────────────────────────────────────────────────────────
# Bands of a case with the tracked soliton level and its |ψ|² along the ring (soliton line, depleted regions)
fig_bands(c; elim = 0.25, kw...) = (d = spectrum_data(c; kw...);
    plot_bands_density_diabatic(d.b, [d.br], [case_color(c)], d.p; elim, panel_labels = true,
        savepath = figpath("bands_$(c.name).png")))

# As fig_bands, but the soliton level is tracked through the band connectivity (band_level, a subband of b) instead of
# diabatic_branches: plot_bands_density. Starts below zero at B1, above zero otherwise (as spectrum_data).
function fig_bands_subband(c; field = :B1, elim = 0.25, l = 600, kw...)
    d = spectrum_data(c; field, l, kw...)
    j = band_level(d.b, π / l; from = field == :B1 ? :negative : :positive).j
    return plot_bands_density(d.b, [j], [case_color(c)], c.gate.mult; elim, params = d.p, panel_labels = true,
        savepath = figpath("bands_subband_$(c.name)_$(field).png"))
end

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
# DEVICE (materials, radii, widths).
function device_from_cache(; inner = "corbino_inner_xi55_D0.24_R500_w0150_h0.1_Phi0.01-3.csv",
                             outer = "corbino_ring_xi60_R500_L100_w50_h0.1_Phi0.01-3.csv")
    gi, go = cached_ground(datapath(inner)), cached_ground(datapath(outer))
    (; R_nm, L_nm) = DEVICE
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
    fig_spectra()
    fig_cpr()
    isempty(FIG4_RUN) ? println("Fig. 4 skipped: run_shapiro(), then set FIG4_RUN") : fig_shapiro()
    println("figures saved in ", figpath(""))
end

# Running the file as a script makes all figures; include() in the REPL only loads
#if abspath(PROGRAM_FILE) == @__FILE__
#    make_all_figures()
#end
