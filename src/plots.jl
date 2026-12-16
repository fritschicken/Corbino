# All figures' plotting functions. Loaded by project.jl; needs Makie and the functions of project.jl.

# ---------------------------------------------------------------------
# BdG spectrum against flux, with fluxoid winding bars
# ---------------------------------------------------------------------
function flux_grid(nmax, npoints, area_ratio; δn = 1e-6)
    jumps = sort(unique(filter(x -> 0 < x < nmax,
        [[k + 0.5 for k in 0:ceil(Int, nmax)]; [(k + 0.5) / area_ratio for k in 0:ceil(Int, nmax * area_ratio)]])))
    edges = [0.0; jumps; nmax]
    segments = [range(edges[k] + (k > 1 ? δn : 0.0), edges[k+1] - (k < length(edges) - 1 ? δn : 0.0),
        length = max(2, round(Int, npoints * (edges[k+1] - edges[k]) / nmax))) for k in 1:length(edges)-1]
    return reduce(vcat, segments), jumps, segments
end

# Fluxoid quanta bars: winding of each pairing term (Δ0 ↔ n0, Δ1 ↔ n) at each flux
function fluxoid_bar!(ax, xs, windings)
    edges = [first(xs); [(xs[i] + xs[i+1]) / 2 for i in 1:length(xs)-1 if windings[i] != windings[i+1]]; last(xs)]
    starts = [1; [i + 1 for i in 1:length(xs)-1 if windings[i] != windings[i+1]]]
    for (k, i) in enumerate(starts)
        w = windings[i]
        poly!(ax, Rect(edges[k], 0, edges[k+1] - edges[k], 1),
            color = (Makie.wong_colors()[mod1(w + 1, 7)], 0.6), strokecolor = :black, strokewidth = 1)
        text!(ax, (edges[k] + edges[k+1]) / 2, 0.5, text = string(w), align = (:center, :center), fontsize = 12)
    end
end

function plot_flux_spectrum(hN2; nmax = 2.0, npoints = 150, area_ratio = 0.5, nev = 40,
        solver = ES.ShiftInvert(ES.ArnoldiMethod(nev = 4 + nev), 0), savepath = nothing, params...)
    pp = NamedTuple(params)
    Δsum = get(() -> pp.Δ, pp, :Δ0) + get(() -> pp.Δ, pp, :Δ1)          # axis unit Δ0 + Δ1 (each defaults to Δ, as in the Hamiltonian)
    ns, jumps, _ = flux_grid(nmax, npoints, area_ratio)
    b = bands(hN2, ns; mapping = n -> ftuple(; params..., n, n0 = n * area_ratio), solver)

    fig = Figure(size = (600, 550))
    bar_specs = (("Inner ring", round.(Int, ns .* area_ratio)),
                 ("Outer ring", round.(Int, ns)))
    bar_axes = map(enumerate(bar_specs)) do (row, (label, windings))
        axb = Axis(fig[row, 1], ylabel = label, ylabelrotation = 0)
        fluxoid_bar!(axb, ns, windings)
        hidexdecorations!(axb)
        hideydecorations!(axb, label = false)
        hidespines!(axb)
        limits!(axb, 0, nmax, 0, 1)
        rowsize!(fig.layout, row, Fixed(22))
        axb
    end

    # BdG spectrum vs flux (style of figure 2(c) in arXiv_2506.15502/figures.jl)
    ax = Axis(fig[3, 1];
        xlabel = L"\Phi/\Phi_0", ylabel = L"\epsilon/(\Delta_0+\Delta_1)",
        yticks = (range(-Δsum, Δsum, 3), ["-1", "0", "1"]),
        limits = ((0, nmax), (-1.25Δsum, 1.25Δsum)), xgridvisible = false,
        xlabelsize = 16, ylabelsize = 16)
    qplot!(b; color = (ψ, ϵ, ϕs) -> ifelse(abs(ϵ) < 0.12, 0, 1), colormap = ColorScheme([colorant"red", colorant"grey"]), hide = :nodes)
    vlines!(ax, jumps; color = :gray, linewidth = 0.5)
    foreach(axb -> linkxaxes!(ax, axb), bar_axes)
    rowgap!(fig.layout, 4)
    display(fig)
    savepath === nothing || save(savepath, fig)
    return (; fig, ns, b, jumps)
end

# As plot_flux_spectrum, but on self-consistent points instead of the windings of flux_grid: pts is a vector of
# (; p = (; Φ, Δ0, n0, Δ1, n)) (e.g. device_from_cache() in figures.jl), the flux through the 2DEG, gaps and windings at
# each point; params: the other parameters of hN2. One spectrum per point (the nev levels nearest zero), red within
# 0.12 meV of zero; winding bars of the inner (n0) and outer (n) condensate; ε in units of Δ0 + Δ1 at the first point.
function plot_flux_spectrum_sc(hN2, pts; nev = 40, solver = ES.ShiftInvert(ES.ArnoldiMethod(nev = 4 + nev), 0),
        savepath = nothing, params...)
    Φs = [d.p.Φ for d in pts]
    Δsum = pts[1].p.Δ0 + pts[1].p.Δ1
    fig = Figure(size = (600, 550))
    bar_specs = (("Inner ring", [d.p.n0 for d in pts]), ("Outer ring", [d.p.n for d in pts]))
    bar_axes = map(enumerate(bar_specs)) do (row, (label, windings))
        axb = Axis(fig[row, 1], ylabel = label, ylabelrotation = 0)
        fluxoid_bar!(axb, Φs, windings)
        hidexdecorations!(axb)
        hideydecorations!(axb, label = false)
        hidespines!(axb)
        limits!(axb, 0, last(Φs), 0, 1)
        rowsize!(fig.layout, row, Fixed(22))
        axb
    end

    ax = Axis(fig[3, 1];
        xlabel = L"\Phi/\Phi_0", ylabel = L"\epsilon/(\Delta_0+\Delta_1)",
        yticks = (range(-Δsum, Δsum, 3), ["-1", "0", "1"]),
        limits = ((0, last(Φs)), (-1.25Δsum, 1.25Δsum)), xgridvisible = false,
        xlabelsize = 16, ylabelsize = 16)
    # the same energies in meV on the right
    axr = Axis(fig[3, 1]; yaxisposition = :right, ylabel = L"\epsilon \text{ [meV]}", ylabelsize = 16,
        limits = ((0, last(Φs)), (-1.25Δsum, 1.25Δsum)), xgridvisible = false, ygridvisible = false)
    hidexdecorations!(axr); hidespines!(axr)
    linkaxes!(ax, axr)
    prog = Progress(length(pts); desc = "spectra ")
    for d in pts
        ε = real(energies(spectrum(hN2(; params..., d.p.Φ, d.p.n0, d.p.n, d.p.Δ0, d.p.Δ1); solver)))
        scatter!(ax, fill(d.p.Φ, length(ε)), ε; color = ifelse.(abs.(ε) .< 0.12, :red, :grey), markersize = 3)
        next!(prog)
    end
    jumps = [(Φs[i] + Φs[i+1]) / 2 for i in 1:length(pts)-1
             if (pts[i].p.n0, pts[i].p.n) != (pts[i+1].p.n0, pts[i+1].p.n)]
    vlines!(ax, jumps; color = :gray, linewidth = 0.5)
    foreach(axb -> linkxaxes!(ax, axb), bar_axes)
    rowgap!(fig.layout, 4)
    display(fig)
    savepath === nothing || save(savepath, fig)
    return (; fig, jumps)
end

# ---------------------------------------------------------------------
# Free energy, CPR and Fourier-harmonic figures
# ---------------------------------------------------------------------
# Ground state F₀ (even) and F₀ + εt (odd: one quasiparticle in the diabatic level that starts on the (seed+1)-th lowest
# positive level, followed along its soliton by spectrum_F0_tracked), not the naive F₀ + min|ε| at each ϕ
function fourier_analysis(hN2;
        npoints = 128, max_harmonics = 12, seed = 0,
        savepath = figpath("fourier_"), params...)

    N = npoints
    phases = tracked_phases(N)   # same grid as spectrum_F0_tracked
    parameter_values = (; params...)

    println("Calculating free energy across $(N) phase points...")
    println("System parameters:")
    show(stdout, MIME"text/plain"(), parameter_values)
    println("\nFourier settings: npoints = $npoints, max_harmonics = $max_harmonics, seed = $seed")
    F_vals, E_vals, Emin = spectrum_F0_tracked(hN2, N, parameter_values; seed)

    I_numeric, I_recon, A0, A_k, B_k, I_sin, I_cos, I_amp = fourier(F_vals, phases, max_harmonics, N)
    I_numeric2, I_recon2, A02, A_k2, B_k2, I_sin2, I_cos2, I_amp2 = fourier(F_vals .+ E_vals, phases, max_harmonics, N)

    # ---------------------------------------------------------
    # Visualization Dashboard
    # ---------------------------------------------------------
    even_color, odd_color = :royalblue, :darkorange
    phase_ticks = (0:π/2:2π, ["0", "π/2", "π", "3π/2", "2π"])
    tickfmt = values -> [@sprintf("%.3g", value) for value in values]

    F_mean = sum(F_vals) / length(F_vals)
    fig = Figure(size = (1100, 650), fontsize = 14)

    ax1 = Axis(fig[1, 1],
        ylabel = "Free energy F [meV]",
        title = "Free energy and Josephson current",
        xticks = phase_ticks,
        ytickformat = tickfmt)
    lines!(ax1, phases, F_vals .- F_mean; color = even_color, linewidth = 2.5)
    lines!(ax1, phases, F_vals .+ E_vals .- F_mean; color = odd_color, linewidth = 2.5)
    hidexdecorations!(ax1, grid = false)

    ax2 = Axis(fig[2, 1],
        xlabel = "Phase difference ϕ",
        ylabel = "Current I [meV]",
        xticks = phase_ticks,
        ytickformat = tickfmt)
    hlines!(ax2, 0; color = (:black, 0.3), linewidth = 1)
    lines!(ax2, phases, I_numeric; color = even_color, linewidth = 2.5)
    lines!(ax2, phases, I_numeric2; color = odd_color, linewidth = 2.5)
    linkxaxes!(ax1, ax2)
    xlims!(ax2, 0, 2π)
    rowgap!(fig.layout, 1, 8)

    ax3 = Axis(fig[1:2, 2],
        xlabel = "Harmonic order k",
        ylabel = "Current amplitude |Iₖ| [meV]",
        yscale = log10,
        title = "Current harmonic amplitudes",
        xticks = 1:max_harmonics,
        xgridvisible = false)
    harmonics = 1:max_harmonics
    amps = max.(vcat(I_amp, I_amp2), 1e-12)
    barplot!(ax3, vcat(harmonics, harmonics), amps;
        dodge = vcat(fill(1, max_harmonics), fill(2, max_harmonics)),
        color = vcat(fill(even_color, max_harmonics), fill(odd_color, max_harmonics)),
        fillto = minimum(amps) / 2, gap = 0.25)

    Legend(fig[3, 1:2],
        [LineElement(color = even_color, linewidth = 3), LineElement(color = odd_color, linewidth = 3)],
        ["Ground state", "Filled soliton"];
        orientation = :horizontal, framevisible = false)
    colsize!(fig.layout, 1, Relative(0.55))

    display(fig)

    return (; fig, phases, F_vals, E_vals, Emin, I_numeric, I_numeric2, I_recon, A0, A_k, B_k,
        I_sin, I_cos, I_amp, I_amp2, params = parameter_values,
    )
end

# Ground state F₀ and filled soliton F₁ = F₀ + |εt| − εt (filled_branch in project.jl), both from the same
# dense spectrum. Currents from the tabulated CPR of each (finite differences, interpolated). Single case (Δn, Vg, …), no normalization.
# The filled branch has period 2πν, ν = odd_period_factor (the period of the soliton level), F₀ the period 2πνF,
# νF = free_energy_period (ν is a multiple of it); everything is over 0 … 2πν
function free_energy_current_data(hN2, case; n0 = 0, cpr_settings, seed = 0, nplot = 400, params...)
    (; N_max) = cpr_settings
    tol = get(cpr_settings, :tol_cpr, 1e-3)

    overrides = Base.structdiff(case, NamedTuple{(:Δn,)})
    p = (; params..., overrides..., n0, n = n0 + case.Δn)
    ν, νF = odd_period_factor(p), free_energy_period(p)
    phases = tracked_phases(N_max, ν)   # same grid as spectrum_F0_tracked
    φ0 = first(phases)
    φplot = range(0, 2π * ν, length = round(Int, ν * nplot))
    F_vals, εt, _ = spectrum_F0_tracked(hN2, N_max, p; seed, ν, nev = get(cpr_settings, :nev, 40),
                                        tracking = get(cpr_settings, :tracking, :diabatic))
    F1_vals = filled_branch(F_vals, εt)
    cpr0 = cpr_table_checked(F_vals[1:round(Int, νF * N_max)], 2π * νF, tol; φ0, name = "F₀")   # one period of F₀
    cpr1 = cpr_table_checked(F1_vals, 2π * ν, tol; φ0, name = "F₁")
    I_vals = [cpr_value(φ, cpr0) for φ in φplot]
    I1_vals = [cpr_value(φ, cpr1) for φ in φplot]
    return (; phases, φplot, F_vals, F1_vals, I_vals, I1_vals, cpr0, cpr1, ν, νF)
end

# F on the grid (wrapped periodically on both ends, so it spans 0 … 2πν on the shifted grid) into axF and I from the
# CPR tables into axI; ground state solid, first excited dashed
function free_energy_current_lines!(axF, axI, d; color = Makie.wong_colors()[1])
    closed(v) = [last(v); v; first(v)]
    φF = [last(d.phases) - 2π * d.ν; d.phases; first(d.phases) + 2π * d.ν]
    Fmin = minimum(d.F_vals)
    lines!(axF, φF, closed(d.F_vals .- Fmin); color, linewidth = 2)
    lines!(axF, φF, closed(d.F1_vals .- Fmin); color, linewidth = 2, linestyle = :dash)
    hlines!(axI, 0; color = :black, linewidth = 0.5)
    lines!(axI, d.φplot, d.I_vals; color, linewidth = 2)
    lines!(axI, d.φplot, d.I1_vals; color, linewidth = 2, linestyle = :dash)
    linkxaxes!(axF, axI)
    xlims!(axI, 0, 2π * d.ν)
    hidexdecorations!(axF, grid = false)
end

parity_legend!(pos) = Legend(pos,
    [LineElement(; color = :black, linewidth = 2), LineElement(; color = :black, linewidth = 2, linestyle = :dash)],
    ["Ground state", "Filled soliton"]; orientation = :horizontal, labelsize = 11, framevisible = false)

# x ticks of a 0 … 2πν axis: every π/2 up to 2π, every π beyond
φ_ticks(ν) = ν ≤ 1 ? πhalf_ticks(2ν) : πticks(2ν)

FI_LABELS = (; F = L"F - F_\text{min} \text{ [meV]}", I = L"I \text{ [meV]}")
FI_AXIS = (; xlabelsize = 16, ylabelsize = 16, xgridvisible = false)

function plot_free_energy_current(hN2, case; savepath = nothing, kw...)
    d = free_energy_current_data(hN2, case; kw...)
    fig = Figure(size = (600, 600))
    ax1 = Axis(fig[1, 1]; ylabel = FI_LABELS.F, FI_AXIS...)
    ax2 = Axis(fig[2, 1]; xlabel = L"\varphi", ylabel = FI_LABELS.I, xticks = πhalf_ticks(2d.ν), FI_AXIS...)
    free_energy_current_lines!(ax1, ax2, d)
    parity_legend!(fig[3, 1])
    rowgap!(fig.layout, 5)
    display(fig)
    savepath === nothing || save(savepath, fig)
    return (; fig, d...)
end

# F and I of several cases side by side, one column each (own φ range 0 … 2πν), from free_energy_current_data
function plot_free_energy_current_cases(datas, titles; panel_labels = false, savepath = nothing)
    n = length(datas)
    fig = Figure(size = (380n + 90, 560))
    for (j, (d, title)) in enumerate(zip(datas, titles))
        axF = Axis(fig[1, j]; title, ylabel = j == 1 ? FI_LABELS.F : "", FI_AXIS...)
        axI = Axis(fig[2, j]; xlabel = L"\varphi", ylabel = j == 1 ? FI_LABELS.I : "", xticks = φ_ticks(d.ν), FI_AXIS...)
        free_energy_current_lines!(axF, axI, d; color = Makie.wong_colors()[j])
        if panel_labels
            panel_label!(fig, 1, j, j)
            panel_label!(fig, 2, j, n + j)
        end
    end
    parity_legend!(fig[3, 1:n])
    rowgap!(fig.layout, 5)
    display(fig)
    savepath === nothing || save(savepath, fig; px_per_unit = 2)
    return fig
end

# x ticks at multiples of π/2 from 0 to nπ: "0", "π/2", "π", "3π/2", "2π", …
πhalf_ticks(n) = (m = round(Int, 2n);
    (π/2 .* (0:m), [k == 0 ? "0" : k == 1 ? "π/2" : k == 2 ? "π" : iseven(k) ? "$(k ÷ 2)π" : "$(k)π/2" for k in 0:m]))
# x ticks at multiples of π from 0 to nπ: "0", "π", "2π", …
πticks(n) = (m = round(Int, n); (π .* (0:m), [k == 0 ? "0" : k == 1 ? "π" : "$(k)π" for k in 0:m]))

# Panel label "a", "b", … (k = 1, 2, …) in the top-left corner of the layout cell fig[r, c]
panel_label!(fig, r, c, k; fontsize = 18) = Label(fig[r, c, TopLeft()], "$('a' + k - 1)"; fontsize,
    font = :bold, halign = :right, padding = (0, 8, 4, 0))

# Gate profile V_g cos(mult θ) (θ = position angle around the ring; φ is the phase difference) as a LaTeX string,
# for titles and Shapiro grid labels: cos(θ), cos(2θ), …
gate_label(mult) = mult == 1 ? "\$V_g \\propto \\cos(\\theta)\$" : "\$V_g \\propto \\cos($(mult)\\theta)\$"

# ---------------------------------------------------------------------
# Bands against ϕ with tracked subbands and their |ψ|² along the ring (from test.jl)
# ---------------------------------------------------------------------
# Index of the subband of b that holds the lowest positive level at φ
# subband of b closest below zero at φ
function highest_negative_subband(b, φ)
    εmax(x) = maximum(filter(<(0), real.(Quantica.energy.(Quantica.vertices(x)))); init = -Inf)
    s = b[(φ, :)]
    return argmax(k -> εmax(s[k]), eachindex(s))
end

function lowest_positive_subband(b, φ)
    εmin(x) = minimum(filter(>(0), real.(Quantica.energy.(Quantica.vertices(x)))); init = Inf)
    s = b[(φ, :)]
    return argmin(k -> εmin(s[k]), eachindex(s))
end

# The soliton level from the bands, without diabatic tracking: the subband of b that is lowest above zero at φ1 (the
# first phase of the mesh), followed by the band connectivity of bands, which goes straight through the zero
# crossings (there it meets a level of the other chirality, which it does not couple to). (; φ, ε) sorted by φ, one
# value per phase of the mesh; j is the index of the subband in subbands(b).
# from = :negative: start instead on the subband highest below zero at φ1.
function band_level(b, φ1; from = :positive)
    j = from == :negative ? highest_negative_subband(b, φ1) : lowest_positive_subband(b, φ1)
    φ, ε = subband_line(Quantica.subbands(b)[j])
    return (; φ, ε, j)
end

# A subband of a 1D band as a line: phases and energies of its vertices, sorted by phase
function subband_line(sb)
    vs = Quantica.vertices(sb)
    φ = [Quantica.base_coordinates(v)[1] for v in vs]
    ε = real.(Quantica.energy.(vs))
    o = sortperm(φ)
    return φ[o], ε[o]
end

# Zero-crossing excursions of the soliton level of h at params p: bands over φ ∈ [0, π] (l points per 2π), the subband
# lowest above zero at the first phase, and its two excursions max ε, −min ε through zero, sorted, meV ((0, 0) if it
# does not change sign).
# weak = min: the weaker parity's margin (how good the crossing is; what two_kink.jl's theory gives). Relaxing into
#   the ground state on that side prepares the wrong parity with probability ≈ exp(−weak/kT).
# strong = max: the excited-state energy reached by relaxing on the weak side and moving φ to the other (parity
#   conserved); the largest reachable.
function level_excursions(h, p, l, solver)
    b = bands(h, tracked_phases(l, 1/2); mapping = φ -> ftuple(; p..., ϕ = φ), solver, showprogress = false)
    j = lowest_positive_subband(b, π / l)
    ε = real.(Quantica.energy.(Quantica.vertices(Quantica.subbands(b)[j])))
    minimum(ε) < 0 < maximum(ε) || return (; weak = 0.0, strong = 0.0)
    return (; weak = min(-minimum(ε), maximum(ε)), strong = max(-minimum(ε), maximum(ε)))
end

# Zero-crossing amplitude min(max ε, −min ε) of the soliton level (the weak excursion of level_excursions), meV
level_gap(h, p, l, solver) = level_excursions(h, p, l, solver).weak

# Angular velocity operator of h: the hoppings (with their flux phases) times i (r × dr), the bond component along the
# ring, and τz, so that the electron and hole parts add (Quantica's current(h) is the charge current, in which they
# cancel for the nearly neutral soliton levels). Its sign in an eigenstate is the chirality: which way the
# quasiparticle runs around the ring. Orbitals (e, h) per site, as hN2.
velocity_operator(h) = hamiltonian(h, @onsite!(o -> zero(o)),
    @hopping!((t, r, dr) -> im * (r[1] * dr[2] - r[2] * dr[1]) * SA[1 0; 0 -1] * t))

# Soliton levels at φ = 0 and φ = πνF (νF = free_energy_period(p)), the two symmetric points of the spectrum: every
# phase where a soliton sits on a gate extremum, where its level is extremal, is equivalent to one of them. At each
# phase the 2Δn levels nearest zero, Δn of each chirality (a ± pair per soliton; the other chirality mirrors this one),
# are labelled by the sign of J = velocity_operator(h). Levels of one chirality are paired between the two phases in
# energy order (same-chirality levels anticross, so their order is kept). Per pair k (meV):
#   ε0[k], επ[k]: the level at 0 and at πνF;  diff = επ − ε0;
#   crossing[k] = min(|ε0|, |επ|) if the level changes sign between them, else 0.
# The solver needs nev ≥ 2Δn. NaN everywhere if the 2Δn levels do not split Δn : Δn by chirality.
function soliton_crossings(h, p, solver; J = velocity_operator(h))
    Δn = abs(winding_difference(p))
    levels = map((0.0, π * free_energy_period(p))) do φ
        sp = spectrum(h(; p..., ϕ = φ); solver)
        ε, ψ = real(energies(sp)), states(sp)
        o = sortperm(abs.(ε))[1:2Δn]
        Jm = J(; p..., ϕ = φ)[()]
        χ = [real(ψ[:, k]' * Jm * ψ[:, k]) > 0 for k in o]
        sort(ε[o][χ])
    end
    ε0, επ = levels
    if length(ε0) != Δn || length(επ) != Δn
        nan = fill(NaN, Δn)
        return (; ε0 = nan, επ = nan, diff = nan, crossing = nan)
    end
    crossing = [a * b < 0 ? min(abs(a), abs(b)) : 0.0 for (a, b) in zip(ε0, επ)]
    return (; ε0, επ, diff = επ .- ε0, crossing)
end

# First excited band of h at params p, at φ = 0 and φ = πνF (the phases of soliton_crossings): the lowest positive
# level, a soliton level (one of the 2Δn nearest zero). Unlike soliton_crossings it is not followed by chirality: at
# each phase it is whichever soliton level is lowest above zero, so ε(πνF) − ε(0) is the change of the excitation
# energy. (; ε0, επ, diff = επ − ε0) in meV, χ0, χπ: its chirality (sign of J = velocity_operator(h)) at each phase
# (χ0 ≠ χπ: a different soliton level at the two phases), and zero_crossing: whether a level crosses zero between the
# two phases, i.e. the level of positive chirality nearest zero changes sign (the other chirality mirrors it). Unlike
# the crossing of soliton_crossings, levels of opposite chirality crossing each other (two solitons) do not count:
# there the 2Δn levels nearest zero by |ε| are a different set at the two phases. The solver needs nev ≥ 2Δn.
function excited_level(h, p, solver; J = velocity_operator(h))
    ε0, χ0, s0, επ, χπ, sπ = mapreduce((a, b) -> (a..., b...), (0.0, π * free_energy_period(p))) do φ
        sp = spectrum(h(; p..., ϕ = φ); solver)
        ε, ψ = real(energies(sp)), states(sp)
        Jm = J(; p..., ϕ = φ)[()]
        χ = [sign(real(ψ[:, i]' * Jm * ψ[:, i])) for i in eachindex(ε)]
        k = argmin(i -> ε[i] > 0 ? ε[i] : Inf, eachindex(ε))
        kp = argmin(i -> χ[i] > 0 ? abs(ε[i]) : Inf, eachindex(ε))
        (ε[k], χ[k], sign(ε[kp]))
    end
    return (; ε0, επ, diff = επ - ε0, χ0, χπ, zero_crossing = s0 != sπ)
end

# |ψ|² per site from BdG states (norb orbitals per site: 2 = e↑, h↓ for hN2; 4 = e↑, e↓, h↑, h↓ for hN), one column per state
site_density(ψs, norb = 2) = dropdims(sum(reshape(abs2.(ψs), norb, :, size(ψs, 2)), dims = 1), dims = 1)

# |ψ|² per site along subband j of b, read from its band vertices (summed over the degenerate states), sorted by φ
function subband_density(b, j)
    vs = Quantica.vertices(Quantica.subbands(b)[j])
    φ = [Quantica.base_coordinates(v)[1] for v in vs]
    ρ = reduce(hcat, [vec(sum(site_density(Quantica.states(v)), dims = 2)) / Quantica.degeneracy(v) for v in vs])
    p = sortperm(φ)
    return φ[p], ρ[:, p]
end

# Depleted (forbidden) regions of the gated ring: intervals (θa, θb) ⊂ [0, 2π] of the position angle θ where
# µ_eff = µN − V_gate(θ) < 0 (no low-energy states), sampled on npts angles (an interval through θ = 0 comes out as two)
function forbidden_intervals(p; npts = 3600)
    (; R, Vg, mult) = p
    λg = get(p, :λg, Inf)
    µN = get(p, :µN, p.µ)
    θs = range(0, 2π, length = npts + 1)
    bad = [µN - gate_potential(R * SA[cos(θ), sin(θ)], Vg, mult, λg) < 0 for θ in θs]
    intervals = Tuple{Float64,Float64}[]
    k = 1
    while k ≤ length(θs)
        if bad[k]
            j = k
            while j < length(θs) && bad[j+1]
                j += 1
            end
            push!(intervals, (θs[k], θs[j]))
            k = j + 1
        else
            k += 1
        end
    end
    return intervals
end

# Zeros of Δ(θ) = Δ0 e^{i n0 θ} + Δ1 e^{i(ϕ + n θ)} (exact for Δ0 = Δ1, else the minima of |Δ|): (n − n0) θ = π − ϕ mod 2π,
# i.e. the soliton positions, as curves (ϕ, θ ∈ [0, 2π)) on ϕs (one per zero), broken by a NaN where a curve wraps
function delta_zero_angles(p, φs)
    Δn = round(Int, get(p, :n, 1)) - round(Int, get(p, :n0, 0))
    Δn == 0 && return Tuple{Vector{Float64},Vector{Float64}}[]
    return map(0:abs(Δn)-1) do m
        φout, θout = Float64[], Float64[]
        for (k, φ) in enumerate(φs)
            θ = mod((π - φ + 2π * m) / Δn, 2π)
            k > 1 && abs(θ - θout[end]) > π && (push!(φout, NaN); push!(θout, NaN))
            push!(φout, φ); push!(θout, θ)
        end
        (φout, θout)
    end
end

# Bands of b against ϕ (gray) with the subbands js highlighted in colors, and next to it |ψ|² per site of those subbands
# along ϕ against the position angle θ = 2πn/N of site n (overlaid, each colormap fading to transparent at zero density).
# ϕ axis over the phase mesh of b (0 … 2πν for b on tracked_phases(l, ν)), energy window ±elim
# params (the model parameters) → on the density panel: zeros of Δ (soliton positions, dashed) and the depleted regions
# µN − V_gate(θ) < 0 (light-yellow bands)
function plot_bands_density(b, js, colors, mult; elim = 0.5, params = nothing, panel_labels = false, savepath = nothing)
    φlast = maximum(sb -> maximum(first(subband_line(sb))), Quantica.subbands(b))
    φmax = π * ceil(φlast / π)   # the mesh ends half a step short of the multiple of π
    fig = Figure(size = (1200, 520))
    Label(fig[0, 1:2+length(js)], Makie.LaTeXString(gate_label(mult)); fontsize = 20)
    common = (; xlabel = L"\varphi", xlabelsize = 18, ylabelsize = 18, titlesize = 20, xticks = πticks(round(Int, φmax / π)))

    ax = Axis(fig[1, 1]; ylabel = L"\varepsilon \text{ [meV]}", common...)
    plotbands!(ax, b; color = :gray75, hide = :nodes)
    for (j, c) in zip(js, colors)
        plotbands!(ax, b[[j]]; color = c, size = 3, hide = :nodes, alpha = 0.6, linestyle = :dashdot)
    end
    limits!(ax, 0, φmax, -elim, elim)

    ax2 = Axis(fig[1, 2]; ylabel = L"\theta", title = L"|\psi|^2", yticks = πhalf_ticks(2), common...)
    for (i, (j, c)) in enumerate(zip(js, colors))
        φ, ρ = subband_density(b, j)
        N = size(ρ, 1)
        hm = heatmap!(ax2, φ, 2π .* (0:N-1) ./ N, permutedims(ρ); colormap = [(c, 0.0), (c, 1.0)])
        Colorbar(fig[1, 2+i], hm)
    end
    if params !== nothing
        for (θa, θb) in forbidden_intervals(params)
            hspan!(ax2, θa, θb; color = (:yellow, 0.25))
        end
        for (φy, θ) in delta_zero_angles(params, range(0, φmax, 2001))
            lines!(ax2, φy, θ; color = :black, linestyle = :dash, linewidth = 1.5)
        end
    end
    limits!(ax2, 0, φmax, 0, 2π)
    colsize!(fig.layout, 1, Relative(0.4))
    panel_labels && (panel_label!(fig, 1, 1, 1); panel_label!(fig, 1, 2, 2))
    display(fig)
    savepath === nothing || save(savepath, fig; px_per_unit = 2)
    return fig
end

# As plot_bands_density, but the highlighted levels are diabatic branches (outputs of diabatic_branches, one per color)
# instead of subbands of b; b only gives the gray bands. p: the model parameters (soliton lines, depleted regions).
# ϕ axis over the tracked range of the branches.
# show_mixed: dots on the steps where the tracked state came from a cluster of > 1 level
function plot_bands_density_diabatic(b, branches, colors, p; elim = 0.5, show_mixed = false, panel_labels = false,
                                     savepath = nothing)
    φmax = maximum(br -> length(br.φ) * (br.φ[2] - br.φ[1]), branches)   # tracked range
    fig = Figure(size = (1200, 520))
    Label(fig[0, 1:2+length(branches)], Makie.LaTeXString(gate_label(p.mult)); fontsize = 20)
    common = (; xlabel = L"\varphi", xlabelsize = 18, ylabelsize = 18, titlesize = 20, xticks = πticks(round(Int, φmax / π)))

    ax = Axis(fig[1, 1]; ylabel = L"\varepsilon \text{ [meV]}", common...)
    plotbands!(ax, b; color = :gray75, hide = :nodes)
    for (br, c) in zip(branches, colors)
        lines!(ax, br.φ, br.ε; color = c, linewidth = 3)
        show_mixed && scatter!(ax, br.φ[br.mixed], br.ε[br.mixed]; color = c, markersize = 5)
    end
    limits!(ax, 0, φmax, -elim, elim)

    ax2 = Axis(fig[1, 2]; ylabel = L"\theta", title = L"|\psi|^2", yticks = πhalf_ticks(2), common...)
    for (i, (br, c)) in enumerate(zip(branches, colors))
        ρ = site_density(br.ψ)
        N = size(ρ, 1)
        hm = heatmap!(ax2, br.φ, 2π .* (0:N-1) ./ N, permutedims(ρ); colormap = [(c, 0.0), (c, 1.0)])
        Colorbar(fig[1, 2+i], hm)
    end
    for (θa, θb) in forbidden_intervals(p)
        hspan!(ax2, θa, θb; color = (:yellow, 0.25))
    end
    for (φy, θ) in delta_zero_angles(p, range(0, φmax, 2001))
        lines!(ax2, φy, θ; color = :black, linestyle = :dash, linewidth = 1.5)
    end
    limits!(ax2, 0, φmax, 0, 2π)
    colsize!(fig.layout, 1, Relative(0.4))
    panel_labels && (panel_label!(fig, 1, 1, 1); panel_label!(fig, 1, 2, 2))
    display(fig)
    savepath === nothing || save(savepath, fig; px_per_unit = 2)
    return fig
end

# ---------------------------------------------------------------------
# Shapiro grid figure (results of shapiro_case / shapiro_parity_cases)
# ---------------------------------------------------------------------
# Number formatted for LaTeX, e.g. 7.4e-11 → 7.4 \times 10^{-11}
function latex_num(x; digits = 3)
    str = @sprintf("%.*g", digits, x)
    m = match(r"^(-?[\d.]+)e([+-])0*(\d+)$", str)
    m === nothing && return str
    return string(m[1], " \\times 10^{", m[2] == "-" ? "-" : "", m[3], "}")
end

# A Shapiro result restricted to lo ≤ i_dc ≤ hi (normalized units): idcs, V and hysteresis rows, and the dV/dI rows
# between the kept bias points
function crop_idc(r, (lo, hi))
    sel = findfirst(≥(lo), r.idcs):findlast(≤(hi), r.idcs)
    length(sel) ≥ 2 || throw(ArgumentError("idc_lims = ($lo, $hi) keeps fewer than two i_dc points"))
    dsel = first(sel):last(sel)-1
    return merge(r, (; idcs = r.idcs[sel], V_up = r.V_up[sel, :], V_down = r.V_down[sel, :], hyst = r.hyst[sel, :],
        dVdI_up = r.dVdI_up[dsel, :], dVdI_down = r.dVdI_down[dsel, :]))
end

# Shapiro grid, µN rows × Δn columns (rows / columns can instead be named by strings, e.g. ["even", "odd"]):
#   dV/dI maps of the up (switching) sweep, i_dc horizontal, i_ac vertical
#   hysteresis maps |V_up − V_down| (only if any case is hysteretic)
#   line cuts V/(hf/2e) = ⟨v⟩/Ω against i_dc at iac_cut, all µN of a Δn in one panel (opacity cut_alpha, so overlaps show)
# units = :normalized → currents in units of each case's I_c
# units = :physical   → currents in µA (i × I_c) on shared axes (one sample, one microwave power); iac_cut in µA
# idc_lims = (lo, hi) → zoom: only i_dc in [lo, hi] (plotted units) is shown, also in the cuts
# iac_cut: one value, or one per column
# shared_V = false → each column has its own V/(hf/2e) range in the cuts (columns with different Ω)
# panel_labels = true → a), b), … row by row (maps, then cuts)
function plot_shapiro_grid(results, µs, Δns; iac_cut = 1.0, units = :normalized, colorrange = (0, 2),
        colormap = :Blues, cut_alpha = 0.7, idc_lims = nothing, shared_V = true, panel_labels = false, savepath = nothing)
    µs, Δns = [µs...], [Δns...]
    results = reshape(results, length(µs), length(Δns))
    physical = units == :physical
    scale(r) = physical ? 1e6 * r.Ic_A : 1.0                           # normalized i → plotted current
    idc_lims === nothing || (results = map(r -> crop_idc(r, idc_lims ./ scale(r)), results))
    nr, nc = size(results)
    cuts = iac_cut isa Number ? fill(iac_cut, nc) : collect(iac_cut)
    length(cuts) == nc || throw(ArgumentError("iac_cut needs one value or one per column ($nc)"))
    jac = [argmin(abs.(results[i, j].iacs .* scale(results[i, j]) .- cuts[j])) for i in 1:nr, j in 1:nc]  # cut column of each case
    w_up(k) = results[k].V_up[:, jac[k]] ./ results[k].Ω
    w_dn(k) = results[k].V_down[:, jac[k]] ./ results[k].Ω
    colors = Makie.wong_colors()                                      # fixed order: µN index → color
    hysteretic = any(r -> maximum(r.hyst) > 1e-3 * r.Ω, results)
    nmap = hysteretic ? 2nr : nr
    # V/(hf/2e) range of the cases ks: major ticks every 1 (labels thinned for wide ranges), minor grid at 0.5
    function V_range(ks)
        Vmax = ceil(maximum(k -> max(maximum(w_up(k)), maximum(w_dn(k))), ks))
        Vmin = min(0.0, floor(minimum(k -> min(minimum(w_up(k)), minimum(w_dn(k))), ks)))
        Vlab = max(1, ceil(Int, (Vmax - Vmin) / 12))
        return Vmin, Vmax, (Vmin:Vmax, [rem(round(Int, k), Vlab) == 0 ? @sprintf("%d", k) : "" for k in Vmin:Vmax])
    end
    V_ranges = shared_V ? fill(V_range(eachindex(results)), nc) : [V_range(LinearIndices(results)[:, j]) for j in 1:nc]
    tex(str) = Makie.LaTeXString(str)
    Idc_label, Iac_label = physical ? (L"I_\text{dc} \; [\mu\text{A}]", L"I_\text{ac} \; [\mu\text{A}]") :
        (L"I_\text{dc}/I_c", L"I_\text{ac}/I_c")
    V_label = L"V/(hf/2e)"
    rowlabel(µ) = µ isa AbstractString ? µ : @sprintf("\$\\mu_N = %s\$ meV", latex_num(µ))   # rows: µN values or names
    collabel(Δn) = Δn isa AbstractString ? Δn : @sprintf("\$\\Delta n = %g\$", Δn)        # columns: Δn values or names

    fig = with_theme(theme_latexfonts(); fontsize = 15,
            Axis = (; xgridvisible = false, ygridvisible = false, xticksmirrored = true, yticksmirrored = true,
                xtickalign = 1, ytickalign = 1, xminorticksvisible = true, yminorticksvisible = true, xminortickalign = 1,
                yminortickalign = 1, titlefont = :regular, titlesize = 15)) do
        fig = Figure(size = (400 * nc + 110, 300 * nmap + 380), figure_padding = (10, 15, 10, 10))
        # Ω and βc differ per case with scaling = :physical: in the header only if common to all cases, else per map
        (; Ω, βc) = first(results)
        common_Ω = all(r -> r.Ω == Ω, results)
        common_βc = all(r -> r.βc == βc, results)
        header = "RCSJ Shapiro response" #*
#            (common_Ω ? @sprintf(",  \$\\Omega = %s\$", latex_num(Ω)) : "") *
#            (common_βc ? @sprintf(",  \$\\beta_c = %s\$", latex_num(βc)) : "")
        Label(fig[0, 1:nc], tex(header); fontsize = 17, tellwidth = false)
        hm = hh = nothing
        map_axes = Axis[]
        cut_axes = Axis[]
        for (j, Δn) in enumerate(Δns)
            for (i, µ) in enumerate(µs)
                r = results[i, j]
                sc = scale(r)
                idc_mid = (r.idcs[1:end-1] .+ r.idcs[2:end]) ./ 2
                # physical I_c (the normalized one is always 1)
                tag = rowlabel(µ) * @sprintf(",  \$I_c = %s\$ nA", latex_num(1e9 * r.Ic_A)) *
                    (common_Ω ? "" : @sprintf(",  \$\\Omega = %s\$", latex_num(r.Ω))) *
                    (common_βc ? "" : @sprintf(",  \$\\beta_c = %s\$", latex_num(r.βc))) * (r.noise ? "  (noise)" : "")
                ax = Axis(fig[i, j]; title = tex(tag), titlealign = :left,
                    xlabel = i == nr && !hysteretic ? Idc_label : "", ylabel = j == 1 ? Iac_label : "",
                    xticklabelsvisible = i == nr && !hysteretic, yticklabelsvisible = j == 1)
                # x = idc, y = iac (dVdI_up is idc × iac, as heatmap! expects)
                hm = heatmap!(ax, idc_mid .* sc, r.iacs .* sc, r.dVdI_up; colorrange, colormap,
                    highclip = Makie.to_colormap(colormap)[end])
                hlines!(ax, r.iacs[jac[i, j]] * sc; color = colors[i], linestyle = :dash, linewidth = 1.5)
                push!(map_axes, ax)
                if hysteretic
                    axh = Axis(fig[nr + i, j]; xlabel = i == nr ? Idc_label : "", ylabel = j == 1 ? Iac_label : "",
                        xticklabelsvisible = i == nr, yticklabelsvisible = j == 1)
                    hh = heatmap!(axh, r.idcs .* sc, r.iacs .* sc, r.hyst ./ r.Ω; colormap = :magma)
                    text!(axh, 0.03, 0.97; text = tex(rowlabel(µ)), space = :relative,
                        align = (:left, :top), color = :white, fontsize = 12)
                    push!(map_axes, axh)
                end
            end
            Label(fig[1, j, Top()], tex(collabel(Δn)); fontsize = 17, padding = (0, 0, 28, 0))
            Vmin, Vmax, vticks = V_ranges[j]
            Vlabels = j == 1 || !shared_V

            # line cuts: all µN for this Δn in one panel
            axc = Axis(fig[nmap + 1, j]; xlabel = Idc_label, ylabel = Vlabels ? V_label : "",
                yticks = vticks, yminorticks = Vmin:0.5:Vmax, yticklabelsvisible = Vlabels,
                ygridvisible = true, ygridcolor = (:black, 0.15), yminorgridvisible = true, yminorgridcolor = (:black, 0.06))
            for (i, µ) in enumerate(µs)
                r = results[i, j]
                k = LinearIndices(results)[i, j]
                idcs = r.idcs .* scale(r)
                lines!(axc, idcs, w_up(k); color = (colors[i], hysteretic ? 0.5 : cut_alpha), linewidth = 2.5)
                # down sweep thin and opaque on top of the translucent up sweep, so it stays visible where they overlap
                hysteretic && lines!(axc, idcs, w_dn(k); color = colors[i], linewidth = 1.3, linestyle = :dash)
            end
            xlims!(axc, extrema(results[1, j].idcs .* scale(results[1, j]))...)
            ylims!(axc, Vmin - 0.1, Vmax + 0.1)
            push!(cut_axes, axc)
        end
        linkaxes!(map_axes...)
        shared_V && linkaxes!(cut_axes...)
        if panel_labels
            for row in 1:nmap+1, j in 1:nc
                panel_label!(fig, row, j, (row - 1) * nc + j)
            end
        end

        Colorbar(fig[1:nr, nc + 1], hm; label = L"\mathrm{d}V/\mathrm{d}I \; [R]", width = 12, ticksize = 4)
        hysteretic && Colorbar(fig[nr+1:2nr, nc + 1], hh; label = L"|V_\uparrow - V_\downarrow| / (hf/2e)", width = 12, ticksize = 4)
        # legend below: µN identity (only if > 1) plus sweep direction (only if hysteretic)
        entries, labels = Any[], Any[]
        if nr > 1
            append!(entries, [LineElement(color = colors[i], linewidth = 2) for i in 1:nr])
            append!(labels, [tex(rowlabel(µ)) for µ in µs])
        end
        if hysteretic
            append!(entries, [LineElement(color = (:gray30, 0.5), linewidth = 2.5), LineElement(color = :gray30, linewidth = 1.3, linestyle = :dash)])
            append!(labels, ["sweep up (switching)", "sweep down (retrapping)"])
        end
        # line cut label: one over all columns if they share the cut, else one per column
        cut_text(ks) = (c = unique(round.([results[k].iacs[jac[k]] * scale(results[k]) for k in ks]; sigdigits = 3));
            physical ? @sprintf("line cut at \$I_\\text{ac} = %s\\;\\mu\$A", join(latex_num.(c), ", ")) :
            @sprintf("line cut at \$I_\\text{ac}/I_c = %s\$", join(latex_num.(c), ", ")))
        label_spans = allequal(cuts) ? [1:nc] : [j:j for j in 1:nc]
        for js in label_spans
            Label(fig[nmap + 1, js, Top()], tex(cut_text(vec(LinearIndices(results)[:, js])));
                padding = (0, 0, 6, 0), fontsize = 14, halign = :left, tellwidth = false)
        end
        isempty(entries) || Legend(fig[nmap + 2, 1:nc], entries, labels; orientation = :horizontal,
            framevisible = false, labelsize = 13, tellheight = true, tellwidth = false)
        rowsize!(fig.layout, nmap + 1, Relative(0.8 / (nmap + 1)))
        rowgap!(fig.layout, 8)
        colgap!(fig.layout, 32)
        rowgap!(fig.layout, nmap, 16)
        fig
    end

    display(fig)
    savepath === nothing || save(savepath, fig; px_per_unit = 2)
    return fig
end

# ---------------------------------------------------------------------
# Filled / empty soliton: spectra grid (Fig. 2) and current–phase relations (Fig. 3)
# ---------------------------------------------------------------------
# Branches. F_e = sum of the lower half of the hN2 levels (spectrum_F0_tracked), the ground state; F_f =
# filled_branch(F_e, εt) = F_e + |εt| − εt (project.jl), with εt the tracked level, lowest above zero at the initial
# phase. The spectrum of hN2 is symmetric: the filled soliton level s = −εt and εt cross zero together, without
# coupling, so a phase sweep keeps their occupations:
#   empty soliton  F_e: used where the level does not cross zero (B0), the ground state
#   filled soliton F_f: the ground state where s < 0, s filled and its partner emptied (2|s| above it) where s > 0

# (φa, φb) intervals of the uniform grid φ (spacing h) where mask is true, each widened by h/2 on both sides
function mask_intervals(φ, mask)
    h = φ[2] - φ[1]
    out = Tuple{Float64,Float64}[]
    k = 1
    while k ≤ length(mask)
        if mask[k]
            j = k
            while j < length(mask) && mask[j+1]
                j += 1
            end
            push!(out, (φ[k] - h/2, φ[j] + h/2))
            k = j + 1
        else
            k += 1
        end
    end
    return out
end

# One column per case (datas[j] = (; b, br, ν): bands of hN2 over 0 … 2πν and the tracked soliton level), rows filled
# (top) and empty (bottom) soliton. Gray: BdG bands; colored: the tracked level εt, solid where it is occupied (filled
# row) and dashed where it is empty (empty row). Shaded: the phases where that row's state is not the ground state
# (filled: εt > 0, empty: εt < 0), reached from the ground state by a phase sweep at fixed parity through εt = 0.
# colors, linestyles: per column (the level of the filled row is always solid, of the empty row always dashed)
# occupied = true: every level drawn by its occupation in that row's state, in the column color where occupied and gray
# where empty: the levels below zero, plus the soliton level in the filled row over the whole cycle (and without it in
# the empty row, also where it is below zero). The two rows then differ by one line, the soliton level (thick). Needs
# d.br.j, the index of the tracked subband (band_level). elim: one window, or (filled row, empty row).
function plot_soliton_spectra(datas, titles; colors = Makie.wong_colors(), elim = 0.25, panel_labels = false,
                              shade = true, occupied = false, savepath = nothing)
    nc = length(datas)
    rows = (("Filled soliton", :solid, ε -> ε .> 0), ("Empty soliton", :dash, ε -> ε .< 0))
    fig = Figure(size = (290nc + 110, 600))
    for (j, (d, title)) in enumerate(zip(datas, titles)), (i, (rowname, ls, excited)) in enumerate(rows)
        ax = Axis(fig[i, j]; title = i == 1 ? title : "", xlabel = i == 2 ? L"\varphi" : "",
            ylabel = j == 1 ? L"\varepsilon \text{ [meV]}" : "", xticks = φ_ticks(d.ν), xticklabelsvisible = i == 2,
            yticklabelsvisible = j == 1, FI_AXIS...)
        if shade                                    # the phases where this row's state is the excited one
            for (a, b) in mask_intervals(d.br.φ, excited(d.br.ε))
                vspan!(ax, a, b; color = (:gray, 0.15))
            end
        end
        if occupied
            cocc, cemp = Makie.to_color((colors[j], 0.75)), Makie.to_color(:gray75)
            for (k, sb) in enumerate(Quantica.subbands(d.b))
                k == d.br.j && continue
                φk, εk = subband_line(sb)
                lines!(ax, φk, εk; color = [e < 0 ? cocc : cemp for e in εk], linewidth = 1.5)
            end
            hlines!(ax, 0; color = :black, linewidth = 0.5)
            lines!(ax, d.br.φ, d.br.ε; color = i == 1 ? colors[j] : :gray55, linewidth = 3, linestyle = ls)
        else
            plotbands!(ax, d.b; color = :gray75, hide = :nodes)
            hlines!(ax, 0; color = :black, linewidth = 0.5)
            lines!(ax, d.br.φ, d.br.ε; color = colors[j], linewidth = 3, linestyle = ls)
        end
        el = elim isa Number ? elim : elim[i]          # one window for both rows, or one per row
        limits!(ax, 0, 2π * d.ν, -el, el)
        j == nc && Label(fig[i, nc + 1], rowname; rotation = -π/2, tellheight = false, fontsize = 15)
        panel_labels && panel_label!(fig, i, j, (i - 1) * nc + j)
    end
    elems, labs = occupied ?
        ([LineElement(color = colors[1], linewidth = 3), LineElement(color = :gray55, linewidth = 3, linestyle = :dash),
          LineElement(color = (colors[1], 0.75), linewidth = 1.5), LineElement(color = :gray75, linewidth = 1.5)],
         ["soliton level, occupied", "soliton level, empty", "occupied level", "empty level"]) :
        ([LineElement(color = :black, linewidth = 3), LineElement(color = :black, linewidth = 3, linestyle = :dash),
          PolyElement(color = (:gray, 0.15))][1:(shade ? 3 : 2)],
         ["soliton level occupied", "soliton level empty", "excited state (reached at fixed parity)"][1:(shade ? 3 : 2)])
    Legend(fig[3, 1:nc], elems, labs;
        orientation = :horizontal, framevisible = false, labelsize = 12)
    rowgap!(fig.layout, 6)
    display(fig)
    savepath === nothing || save(savepath, fig; px_per_unit = 2)
    return fig
end

# The subband of b that is the particle–hole mirror −ε of the level br (same phases), or 0 if there is none (e.g. br a
# diabatic level that runs along several subbands)
function partner_subband(b, br; atol = 1e-6)
    for (k, sb) in enumerate(Quantica.subbands(b))
        k == br.j && continue
        φk, εk = subband_line(sb)
        length(φk) == length(br.φ) && isapprox(φk, br.φ) && maximum(abs.(εk .+ br.ε)) < atol && return k
    end
    return 0
end

# One panel of the protocol figure: every level of d (bands b, soliton level br = band_level with its subband index j)
# drawn by its occupation, in color where occupied and gray where empty. The occupation is fixed at the initial phase
# (the first phase of the mesh), where the system is prepared in its ground state: a level is occupied if it is below
# zero there, and stays so over the whole cycle (the zero crossings are between levels of opposite chirality, which do
# not hybridize). So a level that starts above zero stays empty even where it dips below zero. Thin lines: the other
# levels; thick: the soliton level and its chiral partner −εt, colored solid if occupied, dark gray dashed if empty.
# The partner (the mirror level of opposite chirality, an independent mode of hN2) crosses zero together with the
# soliton level and does not couple to it, so the crossing keeps both occupations: with the soliton level filled
# through the crossing, the partner is empty, and stays so at low µ. Hence its occupation is the opposite of filled.
function soliton_occupation_panel!(ax, d, color; filled)
    cocc, cemp = Makie.to_color((color, 0.75)), Makie.to_color(:gray75)
    jp = partner_subband(d.b, d.br)
    for (k, sb) in enumerate(Quantica.subbands(d.b))
        (k == d.br.j || k == jp) && continue
        φk, εk = subband_line(sb)
        lines!(ax, φk, εk; color = first(εk) < 0 ? cocc : cemp, linewidth = 1.5)
    end
    hlines!(ax, 0; color = :black, linewidth = 0.5)
    # the soliton level εt and its chiral (particle–hole) partner −εt, thick, with opposite occupations: colored solid
    # where occupied, dark gray dashed where empty. Each over a mask of what lies under it, so the subbands it runs
    # along (with j = 0, a diabatic level, none is skipped) do not show through the gaps of a dashed line
    for (ε, occ) in ((-d.br.ε, !filled), (d.br.ε, filled))
        lines!(ax, d.br.φ, ε; color = ax.backgroundcolor[], linewidth = 3)
        lines!(ax, d.br.φ, ε; color = occ ? color : :gray35, linewidth = 3, linestyle = occ ? :solid : :dash)
    end
end

# The protocol, one column per case and one row per stage: rows = [(; name, datas, filled, elim, labels), …] with
# datas[j] = (; b, br, ν) of column j (bands, soliton level br with its subband index j, 0 if br is not a subband),
# filled: the soliton level occupied, elim: energy window [meV], labels[j]: text in the panel (e.g. the field). E.g.
#   empty soliton at the initial field B0, where the soliton level never crosses zero (br: lowest level above zero);
#   filled soliton at the crossing field B1 (br: highest level below zero at the initial phase, band_level with
#   from = :negative), occupied over the whole cycle (protected crossing), an excited state where it is above zero;
#   filled soliton after lowering µ, where the solitons barely tunnel: br the diabatic level that follows its soliton.
function plot_soliton_protocol(rows, titles; colors = Makie.wong_colors(), panel_labels = false, savepath = nothing)
    nc, nr = length(titles), length(rows)
    fig = Figure(size = (290nc + 110, 290nr + 40))
    for (i, row) in enumerate(rows), j in 1:nc
        d = row.datas[j]
        ax = Axis(fig[i, j]; title = i == 1 ? titles[j] : "", xlabel = i == nr ? L"\varphi" : "",
            ylabel = j == 1 ? L"\varepsilon \text{ [meV]}" : "", xticks = φ_ticks(d.ν), xticklabelsvisible = i == nr,
            yticklabelsvisible = j == 1, FI_AXIS...)
        soliton_occupation_panel!(ax, d, colors[j]; row.filled)
        limits!(ax, 0, 2π * d.ν, -row.elim, row.elim)
        text!(ax, 0.97, 0.96; text = row.labels[j], space = :relative, align = (:right, :top), fontsize = 12)
        j == nc && Label(fig[i, nc + 1], row.name; rotation = -π/2, tellheight = false, fontsize = 14)
        panel_labels && panel_label!(fig, i, j, (i - 1) * nc + j)
    end
    Legend(fig[nr + 1, 1:nc],
        [LineElement(color = colors[1], linewidth = 3), LineElement(color = :gray35, linewidth = 3, linestyle = :dash),
         LineElement(color = (colors[1], 0.75), linewidth = 1.5), LineElement(color = :gray75, linewidth = 1.5)],
        ["soliton level / partner, occupied", "soliton level / partner, empty", "occupied level", "empty level"];
        orientation = :horizontal, framevisible = false, labelsize = 12)
    rowgap!(fig.layout, 6)
    display(fig)
    savepath === nothing || save(savepath, fig; px_per_unit = 2)
    return fig
end

# Current–phase relations of all cases, filled soliton (left) and empty soliton (right), from the CPR tables of
# free_energy_current_data (cpr1: F_f, cpr0: F_e), on a common φ axis 0 … 2πνmax (shorter periods repeat).
# One color / linestyle / label per case
function plot_cpr_parity(datas, labels; colors = Makie.wong_colors(), linestyles = fill(:solid, length(datas)),
                         nplot = 800, panel_labels = false, ylabel = FI_LABELS.I, savepath = nothing)
    νmax = maximum(d -> d.ν, datas)
    φs = range(0, 2π * νmax, length = round(Int, nplot * νmax) + 1)
    fig = Figure(size = (950, 430))
    axes = map(enumerate((("Filled soliton", :cpr1), ("Empty soliton", :cpr0)))) do (k, (title, table))
        ax = Axis(fig[1, k]; title, xlabel = L"\varphi", ylabel = k == 1 ? ylabel : "", xticks = φ_ticks(νmax),
            FI_AXIS...)
        hlines!(ax, 0; color = :black, linewidth = 0.5)
        for (d, c, ls, lab) in zip(datas, colors, linestyles, labels)
            t = getproperty(d, table)
            lines!(ax, φs, [cpr_value(φ, t) for φ in φs]; color = c, linestyle = ls, linewidth = 2, label = lab)
        end
        xlims!(ax, 0, 2π * νmax)
        panel_labels && panel_label!(fig, 1, k, k)
        ax
    end
    linkyaxes!(axes...)
    Legend(fig[2, 1:2], first(axes); orientation = :horizontal, framevisible = false, labelsize = 12, nbanks = 2)
    display(fig)
    savepath === nothing || save(savepath, fig; px_per_unit = 2)
    return fig
end
