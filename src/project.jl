# Physics and computation: free energy, tabulated CPR, Shapiro cases (Fourier harmonics only for detailed_fourier_analysis).
# Packages and code.jl are loaded by setup.jl; this file loads the dynamics, plotting and run-storage files.
includet("./dynamics/rcsj.jl")         # RSJ/RCSJ dynamics
includet("./plots.jl")                 # spectrum, F(ϕ)/CPR/harmonic and Shapiro grid figures
includet("./dynamics/shapiro_runs.jl") # saving / loading Shapiro runs
includet("./diabatic.jl")              # tracking of the Andreev levels: adiabatic, diabatic (parallel transport, GMH)
includet("./usadel/corbino_sc.jl")     # self-consistent Δ0, Δ1 and windings of the disk and ring (Usadel), junction_params
using .CorbinoSC: junction_params, winding_estimate, winding_windows

# h_inst is the spin-reduced hN2 (one of the two identical spin blocks, basis (c↑, c↓†)). The full BdG spectrum is
# hN2 ∪ -hN2 and Tr hN2 = 0, so F = ½ Σ_{ε<0, full} ε = Σ_{ε<0, hN2} ε (twice ½ Σ over hN2 alone)
function free_energy(h_inst, solver)
    sp = spectrum(h_inst; solver = solver)
    return sum(filter(<(0), real(energies(sp))))
end

# Free energy (as in free_energy) and the lowest |ε| of the same spectrum (smallest Andreev level at this φ)
function free_energy_gap(h_inst, solver)
    ε = real(energies(spectrum(h_inst; solver = solver)))
    return sum(filter(<(0), ε)), minimum(abs, ε)
end

# F(ϕ) on the periodic grid ϕ_j = phases[1] + 2πj/N: F(ϕ) = A0 + ∑ [ A_k cos(kϕ) + B_k sin(kϕ) ] and the current
# I(ϕ) = 2 ∂F/∂ϕ = ∑ [ I_k^(s) sin(kϕ) + I_k^(c) cos(kϕ) ] (ħ = e = 1), harmonics from current_harmonics,
# so I_k^(s) = -2k A_k and I_k^(c) = 2k B_k
function fourier(F_vals, phases, max_harmonics, N)
    max_harmonics ≤ (N - 1) ÷ 2 || throw(ArgumentError(
        "max_harmonics = $max_harmonics needs at least $(2max_harmonics + 1) phase points (have N = $N)"))
    A0 = sum(F_vals) / N
    I_sin, I_cos = current_harmonics(F_vals; φ0 = first(phases))
    I_sin, I_cos = I_sin[1:max_harmonics], I_cos[1:max_harmonics]
    A_k = -I_sin ./ (2 .* (1:max_harmonics))
    B_k = I_cos ./ (2 .* (1:max_harmonics))
    I_amp = sqrt.(I_sin.^2 .+ I_cos.^2)

    # Current evaluated from reconstructed Fourier components
    I_recon = zeros(Float64, N)
    for k in 1:max_harmonics
        I_recon .+= I_sin[k] .* sin.(k .* phases) .+ I_cos[k] .* cos.(k .* phases)
    end

    # Numerical central difference derivative of F (for cross-validation)
    Δϕ = 2π / N
    I_numeric = zeros(Float64, N)
    for i in 1:N
        ip = mod1(i + 1, N)
        im = mod1(i - 1, N)
        I_numeric[i] = 2.0 * (F_vals[ip] - F_vals[im]) / (2.0 * Δϕ)
    end
    return I_numeric, I_recon, A0, A_k, B_k, I_sin, I_cos, I_amp
end

# Phase grid of the tracked spectrum: N points per 2π over 2πν, shifted by half a step, φ_k = 2π(k + ½)/N.
# With N even no φ is a multiple of π, where levels of the two gate-separated halves of the ring are exactly
# degenerate (θ → -θ symmetry of hN2) and `bands` would merge them into one subband
# ν may be a fraction of a period (e.g. 1//2), as long as νN is an integer.
tracked_phases(N, ν = 1) = (isinteger(ν * N) || throw(ArgumentError("ν N = $(ν * N) must be an integer"));
    2π .* ((0:round(Int, ν * N)-1) .+ 1/2) ./ N)

# Winding difference Δn = n − n0 of the two condensates: the number of solitons (zeros of Δ) around the ring
winding_difference(p) = round(Int, get(p, :n, 1)) - round(Int, get(p, :n0, 0))

# Periods in units of 2π (exact rationals), from the symmetry of hN2 (kinetic, pairing and gate cos mθ, m = mult; no
# spin–orbit or disorder) under a rotation of the ring by 2π/m: Δ₀e^{in₀θ} + Δ₁e^{i(nθ+φ)} only gains the global
# phase e^{2πin₀/m}, so the rotation acts as φ → φ + 2πΔn/m. Hence
#   free energy   νF = gcd(m, Δn)/m: its harmonics e^{ikφ} need kΔn ∈ mℤ (angular momentum kΔn from the gate);
#   soliton level νs = Δn/m = νF · Δn/gcd(m, Δn): followed along its soliton (diabatic), it is back on an equivalent
#                 position of the gate when the soliton has moved 2π/m, i.e. after φ → φ + 2πΔn/m.
# E.g. Δn = 1: νF = νs = 1 (m = 1), 1/2 (m = 2); Δn = 2: νF = 1, νs = 2 (m = 1), νF = νs = 1 (m = 2). Δn = 0: 1.
# odd_period_factor is νs, the period of the filled branch (it follows the soliton level); a multiple of νF.
free_energy_period(p) = gcd(get(p, :mult, 1), abs(winding_difference(p))) // get(p, :mult, 1)
odd_period_factor(p) = (Δn = abs(winding_difference(p)); Δn == 0 ? 1//1 : Δn // get(p, :mult, 1))

# On φ_j = 2π(j + ½)/N, j = 0 … νN-1 (tracked_phases; N even and a multiple of mult, N points per 2π, period 2πν, ν a
# multiple of νF = free_energy_period(case), e.g. ν = odd_period_factor(case)):
#   F₀ = Σ_{ε<0} ε of hN2 (both spin blocks, see free_energy) and min|ε| from the lower half of the spectrum (eigvals
#   with irange 1:n÷2, no eigenvectors, one φ at a time), on one period [0, 2πνF) only and repeated, since H is
#   exactly periodic in ϕ with 2πνF up to a rotation of the ring;
#   εt, the soliton level on the nev levels closest to ε = 0. tracking = :diabatic: the diabatic level that starts on
#   the (seed+1)-th lowest positive level at φ = π/N, followed along its soliton by parallel transport
#   (diabatic_branches in diabatic.jl; diabatic: its keywords gapmax, εmax, η); tracking = :bands: the subband of
#   bands that is lowest positive at φ = π/N, followed by the band connectivity (band_level in plots.jl; seed unused).
# Returns F₀, εt and the smallest Andreev level min_φ min|ε| [meV]
function spectrum_F0_tracked(hN2, N, case; seed = 0, ν = 1, nev = 40, diabatic = (;), tracking = :diabatic)
    iseven(N) || throw(ArgumentError("N = $N must be even, so the shifted grid avoids the degenerate points φ = mπ"))
    νF = free_energy_period(case)
    isinteger(ν / νF) || throw(ArgumentError("ν = $ν must be a multiple of the free-energy period νF = $νF"))
    phases = tracked_phases(N, νF)                           # one period of F₀
    NF = length(phases)
    F0 = zeros(NF); Emins = zeros(NF)
    prog = Progress(NF; desc = "F₀ (lower half)      ")
    for k in 1:NF
        H = Hermitian(Matrix(hN2(; case..., ϕ = phases[k])(())))
        ε = eigvals(H, 1:size(H, 1)÷2)
        F0[k] = sum(ε)
        Emins[k] = abs(ε[end])
        next!(prog)
    end
    solver = ES.ShiftInvert(ES.ArnoldiMethod(; nev), 0.0)
    εt = if tracking == :bands
        b = bands(hN2, tracked_phases(N, ν); mapping = φ -> ftuple(; case..., ϕ = φ), solver, showprogress = false)
        bl = band_level(b, π / N)
        length(bl.ε) == ν * N || error("band_level: $(length(bl.ε)) phases, expected $(ν * N)")
        bl.ε
    else
        diabatic_branches(hN2, case, N, solver; seed, ν, diabatic...).ε
    end
    return repeat(F0, round(Int, ν / νF)), εt, minimum(Emins)
end

# ---------------------------------------------------------
# Shapiro steps: CPR of the ring → RSJ/RCSJ dynamics (rcsj.jl), T = 0
# ---------------------------------------------------------

# F(φ) and the lowest |ε| (smallest Andreev level) on the periodic grid φ = 2πj/N.
# Needs the full spectrum (ES.LinearAlgebra()), never shift-invert.
function sample_F(hN2, N, params; showprogress = true)
    case, solver = params
    prog = Progress(N; desc = @sprintf("CPR N = %-4d ", N), enabled = showprogress)
    FE = [(x = free_energy_gap(hN2(; case..., ϕ = 2π * j / N), solver); next!(prog); x) for j in 0:N-1]
    return first.(FE), last.(FE)
end

# N → 2N by inserting the midpoints
function refine_F(hN2, F_old, E_old, params; showprogress = true)
    N = length(F_old)
    case, solver = params
    prog = Progress(N; desc = @sprintf("CPR N = %-4d ", 2N), enabled = showprogress)
    FE = [(x = free_energy_gap(hN2(; case..., ϕ = 2π * (j + 1/2) / N), solver); next!(prog); x) for j in 0:N-1]
    interleave(old, new) = collect(Iterators.flatten(zip(old, new)))
    return interleave(F_old, first.(FE)), interleave(E_old, last.(FE))
end

# Current harmonics of F on the periodic grid φ_j = φ0 + 2πj/N (φ0 = π/N for tracked_phases)
function current_harmonics(F; φ0 = 0.0)
    N = length(F)
    kmax = div(N-1,2)
    I_sin = Vector{Float64}(undef, kmax)
    I_cos = Vector{Float64}(undef, kmax)
    for k in 1:kmax
        a = b = 0.0
        for j in 0:N-1
            s, c = sincos(2π * mod(k * j, N) / N + k * φ0)
            a += F[j+1] * c
            b += F[j+1] * s
        end
        I_sin[k] = -4k * a / N
        I_cos[k] =  4k * b / N
    end
    return I_sin, I_cos
end

# Tabulated CPR (rcsj.jl TabulatedCPR) from F on the periodic grid φ_j = φ0 + period·j/N, j = 0 … N-1
# (φ0 = 0 for sample_F, π/N for tracked_phases):
# I = 2∂F/∂φ by central differences at the midpoints φ_{j+1/2} (second order there), linearly interpolated.
# Kinks of F (jumps of I, e.g. at zero-energy crossings) stay sharp, where a truncated Fourier series rings.
function cpr_table(F, period = 2π; φ0 = 0.0)
    N = length(F)
    h = period / N
    return TabulatedCPR([2 * (F[mod1(j + 1, N)] - F[j]) / h for j in 1:N], period, φ0 + h / 2)
end

# Resolution change between a table and a coarser one: mean |I − I_old| over the points of t, relative to max|I|
cpr_change(t, t_old) =
    sum(i -> abs(t.I[i] - cpr_value(t.offset + (i - 1) * t.period / length(t.I), t_old)), eachindex(t.I)) /
    (length(t.I) * cpr_max(t))

# Table from all points of F (one period), checked against the table from every other point
function cpr_table_checked(F, period, tol; φ0 = 0.0, name = "CPR")
    iseven(length(F)) || throw(ArgumentError("need an even number of points"))
    t = cpr_table(F, period; φ0)
    change = cpr_change(t, cpr_table(F[1:2:end], period; φ0))
    change > tol && @warn @sprintf("%s table not converged: halving the grid changes I by %.2g of I_c on average (tol_cpr = %g): increase N_max",
        name, change, tol)
    return t
end

# Returns the tabulated CPR (code units), F(φ) and the smallest Andreev level min_φ min|ε| [meV]. The grid is doubled
# N = N0, 2N0, … ≤ N_max (each doubling computes only the new midpoints, refine_F) until the table changes by less
# than tol (mean |ΔI| / I_c, cpr_change)
function converged_cpr(hN2, params, N0, N_max, tol; showprogress = true)
    F, E = sample_F(hN2, N0, params; showprogress)
    t = cpr_table(F)
    converged = false
    while 2 * length(F) <= N_max
        F, E = refine_F(hN2, F, E, params; showprogress)
        t_old, t = t, cpr_table(F)
        if cpr_change(t, t_old) < tol
            converged = true
            break
        end
    end
    converged || @warn @sprintf("CPR table not converged at N = %d (tol_cpr = %g): increase N_max", length(F), tol)
    return t, F, minimum(E)
end

# One microscopic case p (all Hamiltonian parameters): converged CPR (computed once), then the Shapiro map.
#   scaling = :fixed     βc, drive.Ω, drive.idcs, drive.iacs are used as given (normalized units)
#   scaling = :physical  βc and Ω follow from this case's own I_c and device = (; R, C, f);
#                        drive = (; Idcs_uA, Iacs_uA) in µA, converted to this case's normalized i
# adiabatic_ratio: warn if hf > adiabatic_ratio × smallest Andreev level (equilibrium-CPR assumption)
# cpr_settings: N0, N_max, Ic_tol, and optionally tol_cpr (default 1e-3, see converged_cpr)
function shapiro_case(hN2, p, solver; cpr_settings, kw...)
    (; N0, N_max, Ic_tol) = cpr_settings
    t, F, Emin = converged_cpr(hN2, (p, solver), N0, N_max, get(cpr_settings, :tol_cpr, 1e-3))
    return shapiro_from_cpr(t, F, Emin; Ic_tol, kw...)
end

# Filled-soliton branch from F₀ (lower half of hN2, the ground state) and the tracked level εt of spectrum_F0_tracked
# (lowest above zero at the initial phase). The soliton level that is filled there is its chiral partner s = −εt (the
# spectrum of hN2 is symmetric): s and εt cross zero together and do not couple, so a phase sweep keeps s filled and εt
# empty. With F_rest the sea without this pair, F₀ = F_rest − |s| and the filled branch is
#   F_f = F_rest + s = F₀ + |s| + s = F₀ + |εt| − εt:
# the ground state where s < 0, two quasiparticles above it (s filled, its partner emptied: 2|s|) where s > 0.
# Same fermion parity as the ground state, smooth through the crossing.
filled_branch(F0, εt) = F0 .+ abs.(εt) .- εt

# Ground state F₀ ("even") and filled soliton (filled_branch, "odd" for historical reasons: it has the parity of the
# ground state) of one microscopic case p, both CPRs from the same dense spectrum (spectrum_F0_tracked), then a Shapiro
# map for each. Returns [even, odd] (parities: only those of ("even", "odd") listed, in that order).
# The filled branch has period 2πν, ν = odd_period_factor(p); F₀ has period 2πνF, νF = free_energy_period(p) (its first
# νF·N_max points)
function shapiro_parity_cases(hN2, p; cpr_settings, seed = 0, label = "", parities = ("even", "odd"), kw...)
    (; N_max, Ic_tol) = cpr_settings
    tol = get(cpr_settings, :tol_cpr, 1e-3)
    ν = odd_period_factor(p)
    F0, εt, Emin = spectrum_F0_tracked(hN2, N_max, p; seed, ν, nev = get(cpr_settings, :nev, 40),
                                       tracking = get(cpr_settings, :tracking, :diabatic))
    νF = free_energy_period(p)
    branches = filter(x -> x[1] in parities,
                      (("even", F0[1:round(Int, νF * N_max)], νF), ("odd", filled_branch(F0, εt), ν)))
    return map(branches) do (parity, F, νF)
        t = cpr_table_checked(F, 2π * νF, tol; φ0 = π / N_max, name = "F_" * parity)   # tracked_phases grid
        r = shapiro_from_cpr(t, F, Emin; Ic_tol, label = strip(label * " " * parity), kw...)
        (; parity, r...)
    end |> collect
end

# Shapiro map from a tabulated CPR t (code units, period 2π or 4π); F and Emin are only stored / used for the
# adiabaticity check
function shapiro_from_cpr(t::TabulatedCPR, F, Emin; drive, bias, βc = 0.0, scaling = :fixed, device = nothing,
        adiabatic_ratio = 0.5, label = "", Ic_tol = 1e-6)
    Ic = cpr_max(t)
    Ic > 0 || throw(ArgumentError("CPR is identically zero"))
    Ic < Ic_tol && @warn @sprintf("I_c = %.2g is numerical noise, the normalized CPR is meaningless", Ic)
    cpr = TabulatedCPR(t.I ./ Ic, t.period, t.offset)
    Ic_A = Ic * I_UNIT_A
    if scaling == :physical
        u = print_rcsj_units(label, Ic; device...)
        (; βc, Ω) = u
        idcs = drive.Idcs_uA ./ (1e6 * Ic_A)
        iacs = drive.Iacs_uA ./ (1e6 * Ic_A)
        println(@sprintf("    smallest Andreev level min|ε| = %.3g meV, hf = %.3g meV", Emin, u.hf_meV))
        u.hf_meV > adiabatic_ratio * Emin && @warn @sprintf(
            "%s: hf = %.3g meV is not well below the smallest Andreev level %.3g meV: the equilibrium (adiabatic) CPR is questionable",
            label, u.hf_meV, Emin)
    elseif scaling == :fixed
        (; Ω, idcs, iacs) = drive
        println(@sprintf("%s: Ic = %.3g (code units) = %.3g nA, βc = %g, Ω = %g", label, Ic, Ic_A * 1e9, βc, Ω))
    else
        throw(ArgumentError("scaling must be :fixed or :physical"))
    end
    m = shapiro_map(cpr; Ω, βc, idcs, iacs, bias...)
    return (; F, cpr, Ic, Ic_A, Emin, noise = Ic < Ic_tol, scaling, m...)
end
