# Physics and computation: phase grids, periods, tabulated CPR, Shapiro map from a CPR.
# Packages and code.jl are loaded by setup.jl; this file loads the dynamics, plotting and run-storage files.
includet("./dynamics/rcsj.jl")         # RSJ/RCSJ dynamics
includet("./plots.jl")                 # spectrum, CPR and Shapiro grid figures
includet("./dynamics/shapiro_runs.jl") # saving / loading Shapiro runs
includet("./diabatic.jl")              # tracking of the Andreev levels: adiabatic, diabatic (parallel transport, GMH)
includet("./usadel/corbino_sc.jl")     # self-consistent Δ0, Δ1 and windings of the disk and ring (Usadel), junction_params
using .CorbinoSC: junction_params, winding_estimate, winding_windows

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

# ---------------------------------------------------------
# Shapiro steps: CPR of the ring → RSJ/RCSJ dynamics (rcsj.jl), T = 0
# ---------------------------------------------------------

# Tabulated CPR (rcsj.jl TabulatedCPR) from F on the periodic grid φ_j = φ0 + period·j/N, j = 0 … N-1
# (φ0 = π/N for tracked_phases):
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
