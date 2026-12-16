# Self-consistent order parameters of the two superconductors of a Corbino Josephson junction
# (San-Jose & Prada, Phys. Rev. Research 8, 013076 (2026)): an inner disk 0 ≤ r ≤ R (or inner ring R − w0 ≤ r ≤ R)
# and an outer ring R + L ≤ r ≤ R + L + w, thin Al films (field unscreened), separated by the 2DEG junction of length L.
# Each superconductor is solved on its own with the radial Usadel functional of exercise6.jl, in reduced units:
# energy δω = 2πT_c, length ξ₀, T in units of T_c. Flux convention: Φ is the flux through the disk, πR²B.
# Used by self_consistent.jl (flux sweeps, Little–Parks figure) and junction_params (build() parameters at one field B).
module CorbinoSC

using Optim, Printf, LinearAlgebra, Serialization

export usadel_settings, geometry, solve_body, Δjunction, Δmiddle, junction_params, winding_estimate, winding_windows

const Φ₀ = 2.067833848e-15     # h/2e in Wb

matsubara(T, mmax) = vec([(m+1/2) * T for m in 0:mmax])

λN₀(T, mmax) = 1 / (log(T) + sum(1/(m + 1/2) for m in 0:mmax))

# T in T_c, Debye cutoff ωD and bulk gap Δ0 at this T in δω, target radial cell h in ξ₀; Δbulk_meV, the bulk gap in meV,
# sets the energy unit meV = one δω in meV
function usadel_settings(; T = 0.1, ωD = 5.0, Δ0 = 0.2807, h = 0.1, Δbulk_meV = 0.2)
    mmax = floor(Int, ωD / T - 1/2)
    return (; T, ωD, Δ0, h, ωs = matsubara(T, mmax), λ = λN₀(T, mmax), meV = Δbulk_meV / Δ0)
end

# ── radial grid ─────────────────────────────────────────────────────────────────────
# g_i at the cell centres r̃_i, D, F, E on the inner faces r̃_{i+1/2}; F = E = 0 on both edges.
# Rj is the junction radius: the flux Φ is the flux through r = Rj for every body.
function geometry(Rin, Rout, N, Rj)
    h  = (Rout - Rin)/N
    r  = collect(Rin .+ ((1:N) .- 1/2) .* h)
    rh = collect(Rin .+ (1:N-1) .* h)
    return (; r, rh, h, N, Rin, Rout, Rj, area = π * (Rout^2 - Rin^2))
end

gap(g, p) = p.λ * p.T * vec(sum(2g ./ (1 .+ abs2.(g)), dims=2))       # Δ̃_i, one per radius

function faces(g, h)
    u  = abs2.(g)
    D  = diff(g, dims=1) ./ h
    uh = (u[1:end-1, :] .+ u[2:end, :]) ./ 2
    return D, uh
end

# Ω̃_n − Ω̃_N (the constant normal-state part of −2ω/(1+u) is dropped, see exercise6.jl)
function Ω(g, p)
    (; T, ωs, λ, n, f, r, rh, h) = p
    u     = abs2.(g)
    Δ     = gap(g, p)
    D, uh = faces(g, h)
    kin   = (n .- f) .^ 2 ./ r .^ 2
    site  = sum(r .* h .* (-abs2.(Δ) ./ (2λ) .+
                           T .* vec(sum(kin .* u ./ (1 .+ u) .^ 2 .+ 2ωs' .* u ./ (1 .+ u), dims=2))))
    grad  = T * sum(rh .* h .* abs2.(D) ./ (1 .+ uh) .^ 2)
    return 2π * (site + grad)
end

# R_i, the Usadel equation on the grid:  ∂Ω̃/∂g*_{i,ω} = 2π T̃ r̃_i h R_{i,ω}
function residual(g, p)
    (; ωs, n, f, r, rh, h) = p
    u     = abs2.(g)
    Δ     = gap(g, p)
    D, uh = faces(g, h)
    F     = rh .* D ./ (1 .+ uh) .^ 2
    E     = rh .* abs2.(D) ./ (1 .+ uh) .^ 3
    z     = zeros(1, size(g, 2))
    Fp, Fm, Ep, Em = [F; z], [z; F], [E; z], [z; E]
    kin   = (n .- f) .^ 2 ./ r .^ 2
    return @. -(Fp - Fm) / (r * h) - g / r * (Ep + Em) +
              kin * g * (1 - u) / (1 + u)^3 +
              (2ωs' * g + conj(Δ) * g^2 - Δ) / (1 + u)^2
end

pack(g) = [vec(real(g)); vec(imag(g))]
unpack(x, N) = (k = length(x) ÷ 2; reshape(complex.(x[1:k], x[k+1:end]), N, :))
gradient_x(g, p) = (G = 2π * p.T .* p.r .* p.h .* residual(g, p); [vec(2 .* real.(G)); vec(2 .* imag.(G))])

function minimize(p, gstart)
    obj(x)      = Ω(unpack(x, p.N), p)
    grad!(G, x) = (G .= gradient_x(unpack(x, p.N), p))
    res = optimize(obj, grad!, pack(gstart), LBFGS(), Optim.Options(g_tol = 1e-9, iterations = 20_000))
    return (; g = unpack(Optim.minimizer(res), p.N), Ω = Optim.minimum(res), res)
end

# winding n at flux Φ through r = Rj: enclosed flux f_i = Φ (r̃_i/Rj)²
params(geo, n, Φ, us) = (; geo.r, geo.rh, geo.h, geo.N, us.T, us.ωs, us.λ, n, f = Φ .* (geo.r ./ geo.Rj) .^ 2)

function solve_at(geo, n, Φ, gstart, us)
    p   = params(geo, n, Φ, us)
    sol = minimize(p, gstart)
    Δ   = gap(sol.g, p)
    return (; n, Φ, g = sol.g, Δ, ΔΩ = sol.Ω / geo.area,
              normal = maximum(abs, Δ) < 1e-3us.Δ0,
              resid  = maximum(abs, residual(sol.g, p)),
              conv   = Optim.converged(sol.res))
end

# uniform bulk solution g_ω = Δ0 / (ω + √(ω² + Δ0²)) on every cell
bulk_start(geo, us) = complex.(repeat(transpose(us.Δ0 ./ (us.ωs .+ sqrt.(us.ωs .^ 2 .+ us.Δ0^2))), geo.N, 1))

# branch of winding n: superconducting flux window, by continuation (see exercise6.jl)
function branch(geo, n, guni, fluxes, us)
    out, gprev = [], guni
    for Φ in fluxes
        r = solve_at(geo, n, Φ, gprev, us)
        if r.normal
            isempty(out) ? continue : break
        end
        push!(out, r); gprev = r.g
    end
    return out
end

# every winding n = 0, 1, … that is superconducting somewhere in fluxes, and the ground state at each flux
function solve_body(name, geo, fluxes, us)
    guni = bulk_start(geo, us)
    branches = Dict{Int, Vector{Any}}()
    for n in Iterators.countfrom(0)
        t = @elapsed b = branch(geo, n, guni, fluxes, us)
        isempty(b) && break
        branches[n] = b
        # stop once winding n is the ground state at no flux: higher windings cost even more in this flux window
        lower = [s for m in 0:n-1 for s in branches[m]]
        wins  = any(r -> r.ΔΩ < 0 && all(s -> abs(s.Φ - r.Φ) > 1e-9 || s.ΔΩ > r.ΔΩ, lower), b)
        @printf("%s  n = %d: superconducting for Φ/Φ₀ ∈ [%.2f, %.2f]   max|R| = %.1e   all conv = %s   (%.0f s)\n",
                name, n, first(b).Φ, last(b).Φ, maximum(r -> r.resid, b), all(r -> r.conv, b), t)
        n > 0 && !wins && break
    end
    allstates = [r for b in values(branches) for r in b]
    ground = map(fluxes) do Φ
        cands = [r for r in allstates if abs(r.Φ - Φ) < 1e-9 && r.ΔΩ < 0]
        isempty(cands) ? (; n = -1, Φ, ΔΩ = 0.0, normal = true) : cands[argmin([r.ΔΩ for r in cands])]
    end
    return (; geo, branches, ground)
end

# |Δ| at the junction (in meV): the edge facing the junction, i.e. the last cell of the inner body (disk or inner ring,
# outer edge at r = Rj = R), the first cell of the outer ring (r = R + L)
Δjunction(geo, r, us) = r.normal ? 0.0 : us.meV * abs(geo.Rout ≤ geo.Rj * (1 + 1e-12) ? r.Δ[end] : r.Δ[1])

# |Δ| in the middle of the body (in meV): the cell closest to r = (Rin + Rout)/2 (R/2 for the solid disk)
Δmiddle(geo, r, us) = r.normal ? 0.0 : us.meV * abs(r.Δ[argmin(abs.(geo.r .- (geo.Rin + geo.Rout) / 2))])

# Ground state of one body at the single flux Φ: every winding n = 0 … nmax solved from the bulk start (no continuation),
# the lowest ΔΩ < 0 wins; none → normal (n = -1). nmax: one above the flux through the outer edge
function ground_at(geo, Φ, us; nmax = ceil(Int, Φ * (geo.Rout / geo.Rj)^2) + 1)
    guni = bulk_start(geo, us)
    best = (; n = -1, Φ, ΔΩ = 0.0, normal = true, resid = 0.0, conv = true)
    for n in 0:nmax
        r = solve_at(geo, n, Φ, guni, us)
        !r.normal && r.ΔΩ < best.ΔΩ && (best = r)
    end
    return best
end

# ── build() parameters at one field ─────────────────────────────────────────────────
# junction_params results, kept on disk (data/junction_cache.jls) across sessions: loaded on the first call, written
# after every new solve. Delete the file (or pass recompute = true) after changing the Usadel solver or its settings
const JUNCTION_CACHE = Dict{Any, Any}()
const JUNCTION_FILE = joinpath(dirname(dirname(@__DIR__)), "data", "junction_cache.jls")
const JUNCTION_LOADED = Ref(false)
function load_junction_cache!()
    JUNCTION_LOADED[] && return
    isfile(JUNCTION_FILE) && merge!(JUNCTION_CACHE, deserialize(JUNCTION_FILE))
    JUNCTION_LOADED[] = true
end
function save_junction_cache()
    tmp = JUNCTION_FILE * ".tmp"
    serialize(tmp, JUNCTION_CACHE); mv(tmp, JUNCTION_FILE; force = true)
end

# Parameters of build() for the 2DEG ring at the applied field B [mT]: the inner body (outer radius R_nm, width w0_nm:
# an inner ring R_nm − w0_nm … R_nm, a solid disk for w0_nm = R_nm, the default) and the outer ring
# (R_nm + L_nm … R_nm + L_nm + w_nm), Al films with coherence length ξ0_nm, are solved self-consistently at this field,
# each in its ground-state winding (usadel: keywords of usadel_settings). inner / outer give a body its own material,
# overriding ξ0_nm and usadel.Δbulk_meV, e.g. outer = (; ξ0_nm = 55.0, Δbulk_meV = 0.22) (the material tuples of
# self_consistent.jl work as they are). Returns (; R, Φ, Δ0, n0, Δ1, n):
#   R = R_nm + L_nm/2 [nm]   radius of the 2DEG ring, at mid-junction
#   Φ = πR²B / Φ₀            Peierls flux through the 2DEG ring
#   Δ0, n0                   |Δ| in the middle of the inner body [meV] (Δmiddle) and its winding
#   Δ1, n                    |Δ| in the middle of the outer ring [meV] (Δmiddle) and its winding
# A normal body gets Δ = 0 (and winding 0), with a warning. Results are cached per argument set, on disk across
# sessions (JUNCTION_FILE); recompute = true solves again
function junction_params(B_mT; R_nm = 700.0, w0_nm = R_nm, L_nm = 100.0, w_nm = 100.0, ξ0_nm = 60.0, usadel = (;),
        inner = (;), outer = (;), recompute = false, verbose = true)
    B_mT ≥ 0 || throw(ArgumentError("B_mT = $B_mT: only B ≥ 0 is implemented"))
    0 < w0_nm ≤ R_nm || throw(ArgumentError("w0_nm = $w0_nm: the inner ring width must be in (0, R_nm = $R_nm]"))
    key = (float(B_mT), float(R_nm), float(w0_nm), float(L_nm), float(w_nm), float(ξ0_nm), NamedTuple(usadel),
           NamedTuple(inner), NamedTuple(outer))
    load_junction_cache!()
    recompute || haskey(JUNCTION_CACHE, key) && return JUNCTION_CACHE[key]
    # coherence length [nm] and Usadel settings of each body (radii in units of its own ξ₀)
    material(m) = (get(m, :ξ0_nm, ξ0_nm),
                   usadel_settings(; usadel..., (haskey(m, :Δbulk_meV) ? (; m.Δbulk_meV) : (;))...))
    (ξi, us_i), (ξo, us_o) = material(inner), material(outer)
    inner_geo = geometry((R_nm - w0_nm) / ξi, R_nm / ξi, max(round(Int, w0_nm / ξi / us_i.h), 2), R_nm / ξi)
    outer_geo = geometry((R_nm + L_nm) / ξo, (R_nm + L_nm + w_nm) / ξo, max(round(Int, w_nm / ξo / us_o.h), 2), R_nm / ξo)
    Φdisk = B_mT * 1e-3 * π * (R_nm * 1e-9)^2 / Φ₀
    t0 = time()
    inner = ground_at(inner_geo, Φdisk, us_i)
    outer = ground_at(outer_geo, Φdisk, us_o)
    for (name, s) in ((w0_nm < R_nm ? "inner ring" : "disk", inner), ("outer ring", outer))
        s.normal && @warn @sprintf("%s is normal at B = %g mT (Φ = %.3f Φ₀ through r = R): Δ = 0", name, B_mT, Φdisk)
        s.normal || s.conv || @warn @sprintf("%s: Usadel minimization not converged (max|R| = %.1e)", name, s.resid)
    end
    R = R_nm + L_nm / 2
    p = (; R, Φ = Φdisk * (R / R_nm)^2,
           Δ0 = Δmiddle(inner_geo, inner, us_i), n0 = max(inner.n, 0),       # |Δ| in the middle of each body
           Δ1 = Δmiddle(outer_geo, outer, us_o), n = max(outer.n, 0))
    verbose && @printf("B = %g mT: Φ = %.4f Φ₀ through the 2DEG (R = %g nm);  Δ0 = %.6f meV, n0 = %d;  Δ1 = %.6f meV, n = %d   (%.0f s)\n",
        B_mT, p.Φ, R, p.Δ0, p.n0, p.Δ1, p.n, time() - t0)
    JUNCTION_CACHE[key] = p
    save_junction_cache()
    return p
end

# ── windings from the geometry alone (thin-ring London estimate) ────────────────────
# A ring r₁ ≤ r ≤ r₂ with fluxoid n and uniform |Δ| has kinetic energy ∝ ∫ (n − B πr²/Φ₀)² dr/r, minimal at
#   n = round(B πa²/Φ₀),   a² = (r₂² − r₁²) / (2 ln(r₂/r₁))    (effective radius, ≈ mean radius for a thin ring)
# so n switches n−1 → n at B πa²/Φ₀ = n − 1/2, and Δn = n − n0 ∈ {⌊N⌋, ⌈N⌉} with N = B π(a₁² − a₀²)/Φ₀, the flux
# quanta between the two rings. Reproduces the Usadel switching fields to ~0.01 mT for 100 nm rings at ξ0 = 60 nm.
# The solid disk (w0_nm = R_nm) has no such estimate: its n0 = 0 is assumed up to the first (giant-)vortex entry
# Bentry_mT, which must come from the Usadel solver (e.g. Φ ≈ 1.7 Φ₀ through R for R/ξ0 ≈ 12); above it n0 = missing.
# Bc_mT: field where the wider ring goes normal, depairing ħDq²/2 = Δ₀₀/2 of a strip of width w in a perpendicular
# field, B_c = √(12Δ₀₀/δω) Φ₀ / (2π w ξ0) ≈ 0.29 Φ₀/(w ξ0): a rough upper bound (vortices enter rings wider than ~2ξ0)
const mT_nm² = Φ₀ * 1e21 / π            # B [mT] · πa² [nm²] / Φ₀ = B a² / mT_nm²

effective_radius(r1, r2) = r1 ≤ 0 ? NaN : sqrt((r2^2 - r1^2) / (2 * log(r2 / r1)))

function ring_radii(; R_nm = 700.0, w0_nm = R_nm, L_nm = 100.0, w_nm = 100.0)
    0 < w0_nm ≤ R_nm || throw(ArgumentError("w0_nm = $w0_nm: the inner ring width must be in (0, R_nm = $R_nm]"))
    return (; a0 = effective_radius(R_nm - w0_nm, R_nm), a1 = effective_radius(R_nm + L_nm, R_nm + L_nm + w_nm),
              disk = w0_nm == R_nm)
end

critical_field(w_nm, ξ0_nm; Δ0 = usadel_settings().Δ0) = sqrt(12Δ0) / 2π * Φ₀ / (w_nm * ξ0_nm * 1e-18) * 1e3

# Windings at the field B [mT] from the radii only (instant). Returns (; B, a0, a1, n0, n, Δn, N, Bc_mT, Δn_max):
# a0, a1 effective radii [nm], N the flux quanta between them, Δn_max ≈ N at Bc_mT (missing for the disk)
function winding_estimate(B_mT; R_nm = 700.0, w0_nm = R_nm, L_nm = 100.0, w_nm = 100.0, ξ0_nm = 60.0,
                          Bentry_mT = Inf)
    (; a0, a1, disk) = ring_radii(; R_nm, w0_nm, L_nm, w_nm)
    n = round(Int, B_mT * a1^2 / mT_nm²)
    n0 = disk ? (B_mT < Bentry_mT ? 0 : missing) : round(Int, B_mT * a0^2 / mT_nm²)
    aeff0 = disk ? 0.0 : a0                 # the vortex-free disk: no flux pinned inside
    Bc_mT = critical_field(max(disk ? 0.0 : w0_nm, w_nm), ξ0_nm)
    return (; B = B_mT, a0, a1, n0, n, Δn = n - n0, N = B_mT * (a1^2 - aeff0^2) / mT_nm²,
              Bc_mT, Δn_max = disk ? missing : Bc_mT * (a1^2 - aeff0^2) / mT_nm²)
end

# Field windows 0 ≤ B ≤ Bmax_mT of constant (n0, n) with n − n0 = Δn (nothing: all windows), from the switching fields
# B = (k − 1/2) mT_nm² / a² of each ring. Returns a vector of (; Bmin, Bmax, n0, n); verbose prints them
function winding_windows(; Δn = 2, Bmax_mT = 10.0, R_nm = 700.0, w0_nm = R_nm, L_nm = 100.0, w_nm = 100.0,
                         ξ0_nm = 60.0, Bentry_mT = Inf, verbose = true)
    (; a0, a1, disk) = ring_radii(; R_nm, w0_nm, L_nm, w_nm)
    switches(a) = [(k - 0.5) * mT_nm² / a^2 for k in 1:ceil(Int, Bmax_mT * a^2 / mT_nm² + 0.5)]
    edges = sort(unique(filter(≤(Bmax_mT), vcat(0.0, switches(a1), disk ? [Bentry_mT] : switches(a0), Bmax_mT))))
    est(B) = winding_estimate(B; R_nm, w0_nm, L_nm, w_nm, ξ0_nm, Bentry_mT)
    wins = NamedTuple[]
    for (lo, hi) in zip(edges[1:end-1], edges[2:end])
        hi > lo || continue
        e = est((lo + hi) / 2)
        (Δn === nothing || isequal(e.Δn, Δn)) && push!(wins, (; Bmin = lo, Bmax = hi, e.n0, e.n))
    end
    if verbose
        Bc = critical_field(max(disk ? 0.0 : w0_nm, w_nm), ξ0_nm)
        disk ? @printf("disk: n0 = 0 below Bentry_mT = %g;  a1 = %.1f nm, n ≈ %.4f B/mT;  B_c ≈ %.0f mT\n",
                       Bentry_mT, a1, a1^2 / mT_nm², Bc) :
               @printf("a0 = %.1f nm, a1 = %.1f nm;  N = %.4f B/mT flux quanta between the rings;  B_c ≈ %.0f mT (Δn_max ≈ %.0f)\n",
                       a0, a1, (a1^2 - a0^2) / mT_nm², Bc, Bc * (a1^2 - a0^2) / mT_nm²)
        isempty(wins) && println("no window with Δn = $Δn below $Bmax_mT mT")
        for w in wins
            @printf("  %6.3f – %6.3f mT   n0 = %s, n = %d\n", w.Bmin, w.Bmax, w.n0, w.n)
        end
    end
    return wins
end

end # module
