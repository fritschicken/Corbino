# Tracking of the Andreev (soliton) levels along φ: adiabatic, or diabatic by parallel transport through the
# near-degenerate clusters (default, used by the figures) or by generalized Mulliken–Hush localization.
# Loaded by project.jl; uses tracked_phases and winding_difference from there.

# Cluster label per level (same order as ε): consecutive sorted levels ≤ gapmax apart share a label (only |ε| ≤ εmax,
# and never across ε = 0 unless across_zero = true), as in localize_clusters.
# localize_clusters must not cross zero (its position operator cannot tell a level from its particle–hole partner at the
# same place). For parallel transport, diabatic_branches(...; across_zero) chooses:
#   false     clusters stop at zero. Whenever another soliton's level crosses zero it leaves the tracked state's cluster and
#             its admixture is projected out (a step in ε_t of order c²/δ, c its tunnel coupling, δ the level distance).
#   true      clusters cross zero, so the state is also carried diabatically through a particle–hole anticrossing at zero
#             and ε_t can change sign where the spectrum is gapped (a fake crossing, e.g. mult = 1 at B = 11.89 mT, gap
#             0.24 µeV).
#   :continuity (default) clusters cross zero, but a level is only allowed if it is on the side of zero of the level
#             holding the tracked state, or if it continues (largest eigenstate overlap with the previous step) a level
#             that was allowed. A level that crosses zero exactly stays in (no step in ε_t, e.g. mult = 1 at
#             B = 11.875 mT), while at a gapped anticrossing at zero no eigenstate changes sign, so the tracked state
#             cannot slide into the levels on the other side (its own particle–hole partner, or that of another soliton):
#             no fake crossing.
function cluster_labels(ε; gapmax, εmax = Inf, across_zero = false)
    p = sortperm(ε)
    joinable(a, b) = b - a ≤ gapmax && abs(a) ≤ εmax && abs(b) ≤ εmax && (across_zero || sign(a) == sign(b))
    cid = zeros(Int, length(ε))
    c = 1
    for m in eachindex(p)
        m > 1 && !joinable(ε[p[m-1]], ε[p[m]]) && (c += 1)
        cid[p[m]] = c
    end
    return cid
end

# Localized basis of the near-degenerate clusters of one spectrum (default `localize` of diabatic_branches).
# Levels are sorted and grouped into clusters wherever consecutive levels are ≤ gapmax apart (only levels with
# |ε| ≤ εmax, never across ε = 0). Within a cluster any rotation of the eigenvectors is an eigenbasis up to the
# splitting, and diagonalization returns the hybrids of the tunnel-coupled solitons; instead the cluster is rotated to
# the eigenbasis of the projected position operator F = f(θ) (diagonal, f(θ_site) on every orbital of a site):
# generalized Mulliken–Hush. With f = cis, Resta's periodic position operator e^{iθ}, F takes a distinct value at every
# point of the ring, so it is diagonal in the localized basis {A, B, …} with distinct entries e^{iθ_A}, e^{iθ_B}, …
# whenever the solitons are at different θ. (Any real periodic f, e.g. sin θ, takes each value at least twice and fails
# for the pairs it cannot tell apart, e.g. mirror pairs about θ = π/2.)
# X is then not Hermitian, but nearly normal for well localized states: its Schur vectors (M = U T U', U unitary,
# T upper triangular with the e^{iθ_a} on the diagonal) are orthonormal by construction and agree with its
# eigenvectors up to the tiny non-normality (soliton tail overlaps).
# F cannot tell apart states at the same place (±ε particle-hole partners, excited levels of one soliton): those would
# come out arbitrarily mixed. Hence no cluster crosses ε = 0, and the cluster is rotated to the eigenbasis of
#     M = X + (η/gapmax)·D,   X = Ψ'FΨ (projected position),  D = diag(ε) (H in the cluster)
# i.e. H plus a fictitious tilt (gapmax/η)·f(θ). Pairs with a tiny splitting t (tunnel-coupled solitons) localize as long
# as η·t/gapmax ≪ Δx; same-place levels with spacing Δε stay energy eigenstates as long as η·Δε/gapmax ≫ |X_12|.
# Energies are the diabatic ⟨χ|H|χ⟩.
# Returns the energies, states (columns) and, per state, the size of its cluster (1: plain eigenstate).
function localize_clusters(ε, ψ, F; gapmax, εmax = Inf, η = 0.5)
    p = sortperm(ε)
    ε, ψ = ε[p], ψ[:, p]
    εd, χ = copy(ε), copy(ψ)
    csize = ones(Int, length(ε))
    cid = cluster_labels(ε; gapmax, εmax)
    for c in unique(cid)
        r = findall(==(c), cid)                               # contiguous, ε is sorted
        length(r) > 1 || continue
        M = ψ[:, r]' * (F * ψ[:, r]) + (η / gapmax) * Diagonal(ε[r])
        U = eltype(F) <: Real ? eigvecs(Hermitian(M)) : schur(M).Z   # unitary Schur vectors, M = U T U'
        χ[:, r] = ψ[:, r] * U
        εd[r] = vec(sum(abs2.(U) .* ε[r], dims = 1))           # ⟨χ_a|H|χ_a⟩ = Σᵢ |U_ia|² εᵢ
        csize[r] .= length(r)
    end
    return εd, χ, csize
end

# Alternative cluster rotation to localize_clusters (same arguments and output): joint approximate diagonalization of
# the Hermitian parts X = (Z + Z')/2, Y = (Z − Z')/2i of Z = Ψ'FΨ (cos θ and sin θ for f = cis) and of η/gapmax·D by
# Jacobi rotations (Cardoso–Souloumiac).
function jacobi_angles(ε, ψ, F; gapmax, εmax = Inf, η = 0.5)
    p = sortperm(ε)
    ε, ψ = ε[p], ψ[:, p]
    εd, χ = copy(ε), copy(ψ)
    csize = ones(Int, length(ε))
    h(A, p, q) = [real(A[p,p] - A[q,q]), 2real(A[p,q]), 2imag(A[p,q])]
    cid = cluster_labels(ε; gapmax, εmax)
    for cl in unique(cid)
        r = findall(==(cl), cid)                              # contiguous, ε is sorted
        k = length(r)
        k > 1 || continue
        Z = ψ[:, r]' * (F * ψ[:, r])
        X = (Z + Z') ./ 2
        Y = (Z - Z') ./ 2im
        D = Matrix{ComplexF64}(η / gapmax .* Diagonal(ε[r]))
        V = Matrix{ComplexF64}(I, k, k)
        for sweep in 1:50
            rotated = false
            for a in 1:k-1, b in a+1:k
                G = sum(h(A, a, b) * h(A, a, b)' for A in (X, Y, D))
                x, y, z = eigvecs(Symmetric(G))[:, end]
                x < 0 && ((x, y, z) = (-x, -y, -z))
                c = sqrt((1 + x) / 2)
                s = (y - im * z) / sqrt(2(1 + x))
                abs(s) < 1e-12 && continue
                rotated = true
                R = [c -conj(s); s c]
                for A in (X, Y, D)
                    A[:, [a, b]] = A[:, [a, b]] * R
                    A[[a, b], :] = R' * A[[a, b], :]
                end
                V[:, [a, b]] = V[:, [a, b]] * R
            end
            rotated || break
        end
        χ[:, r] = ψ[:, r] * V
        εd[r] = vec(sum(abs2.(V) .* ε[r], dims = 1))           # ⟨χ_a|H|χ_a⟩ = Σᵢ |V_ia|² εᵢ
        csize[r] .= k
    end
    return εd, χ, csize
end

# Position operator f(θ) of the ring of hφ (default Resta's e^{iθ}), on states with norb orbitals per site
function ring_position_operator(hφ, norb; f = cis)
    θ = [atan(r[2], r[1]) for r in sites(lattice(hφ))]
    return Diagonal(repeat(f.(θ), inner = norb))
end

# Spectra (energies, states) of hφ(; p..., ϕ = φ) on the l points tracked_phases(l) of [0, 2π), for
# diabatic_branches(...; spectra) (compute once, track several seeds)
function tracked_spectra(hφ, p, l, solver)
    prog = Progress(l; desc = "spectra ")
    sps = [(sp = spectrum(hφ(; p..., ϕ = φ); solver); next!(prog); sp) for φ in tracked_phases(l)]
    return [real(energies(sp)) for sp in sps], [states(sp) for sp in sps]
end

# Tracks one level along φ by max overlap with the state of the previous step.
# Spectra are computed on l points of [0, 2π) (half-step shifted, no φ a multiple of π; l even and a multiple of mult)
# and reused: H(φ + 2π) = H(φ) exactly, while after 2π/mult the spectrum repeats but the states are rotated around the
# ring, so overlaps across that seam would be meaningless.
# seed: start on the (seed+1)-th lowest positive level at φ = π/l (from = :negative: the (seed+1)-th highest negative).
# ν: tracked range 2πν, default one period 2πΔn/mult of the diabatic level (spectra are reused, any ν costs no extra
#    diagonalizations; ν·l must be an integer).
# diabatic = false: on the eigenstates (adiabatic), stays on its branch at avoided crossings.
# diabatic = true:  through near-degenerate clusters (levels ≤ gapmax apart, |ε| ≤ εmax), with `method`
#   :transport  (default, used by the figures) parallel transport: the new state is the previous one projected onto the
#               span of the cluster holding its largest overlap, so it stays on its soliton through the anticrossings
#               with the other solitons, whatever their positions. Energy: the diabatic
#               ⟨v|H|v⟩ = Σ |⟨ψᵢ|v⟩|² εᵢ / Σ |⟨ψᵢ|v⟩|² over the cluster.
#               History dependent; f, η and localize only localize the starting cluster at φ = π/l.
#   :gmh        generalized Mulliken–Hush: every spectrum is rotated to the localized basis of `localize` with
#               f (default cis = e^{iθ}: distinct on any two solitons at different θ; a real f such as sin fails for
#               its mirror pairs), then tracked by max overlap. Local in φ.
#   across_zero: false, true or :continuity (default), see cluster_labels.
#   relocalize: (transport, default true) after each projection the state is replaced by the localized state of its
#               (allowed) cluster (eigenbasis of Ψ'FΨ + η/gapmax·D, as localize_clusters) with the largest overlap, if
#               that overlap is ≥ relocalize_min (default 0.75). Without it, a mixture picked up where several levels
#               meet (all levels within gapmax, e.g. ≲ 1 µeV spectra with gapmax = 5 µeV) is carried along for good, and
#               ε_t is a weighted average of levels, far from all of them (B = 11.875 mT, Vg = 1, mult = 1). The
#               threshold keeps the eigenstates where the solitons stay hybridized, e.g. the symmetric pair of mult = 2
#               (overlap 1/2 with either localized state), whose localized states would average bonding and antibonding.
#   η: weight of H against f in the cluster rotation (separates levels at the same place).
#   localize: the cluster rotation, localize_clusters (Schur vectors of Ψ'FΨ + η/gapmax·D) or jacobi_angles (joint
#             diagonalization of cos θ, sin θ and η/gapmax·D, Cardoso–Souloumiac).
#   gapmax must be well above the tunnel splittings and below the spacing to unrelated levels; keep εmax below the
#   quasi-continuum.
# Returns (; φ, ε, ψ, εk, mixed): φ = tracked_phases(l, ν), the tracked energies and states (columns), all energies on
# [0, 2π), and mixed[step] = the tracked state came from a cluster of > 1 level.
pairing_max(p) = (Δ = get(p, :Δ, 0.23); max(abs(get(p, :Δ0, Δ)), abs(get(p, :Δ1, Δ))))   # defaults as in build

function diabatic_branches(hφ, p, l, solver; seed = 0, ν = winding_difference(p) / p.mult, edge = 4,
                           diabatic = true, method = :transport, gapmax = 0.02, εmax = pairing_max(p),
                           f = cis, η = 0.5, localize = localize_clusters, across_zero = :continuity,
                           relocalize = true, relocalize_min = 0.75, from = :positive,
                           spectra = tracked_spectra(hφ, p, l, solver))
    iseven(l) && l % p.mult == 0 || throw(ArgumentError("l = $l must be even and a multiple of mult = $(p.mult)"))
    method in (:transport, :gmh) || throw(ArgumentError("method = $method must be :transport or :gmh"))
    across_zero in (false, true, :continuity) ||
        throw(ArgumentError("across_zero = $across_zero must be false, true or :continuity"))
    norb = size(spectra[2][1], 1) ÷ length(sites(lattice(hφ)))
    nsteps = round(Int, ν * l)
    nsteps ≈ ν * l || throw(ArgumentError("ν l = $(ν * l) must be an integer"))
    εk, ψk = spectra
    length(εk) == l || throw(ArgumentError("spectra has $(length(εk)) points, expected l = $l (tracked_phases(l))"))
    φs = tracked_phases(l)                                   # 2π(k + ½)/l, k = 0 … l-1
    transport = diabatic && method === :transport

    # basis to track on (εt, ψt) and starting state: localized basis of the first spectrum (diabatic) or eigenstates
    csizes = [ones(Int, length(ε)) for ε in εk]
    diabatic && (F = ring_position_operator(hφ, norb; f))
    if transport
        εt, ψt = εk, ψk
        cids = [cluster_labels(ε; gapmax, εmax, across_zero = across_zero !== false) for ε in εk]   # see cluster_labels
        ε1, ψ1, _ = localize(εk[1], ψk[1], F; gapmax, εmax, η)
    elseif diabatic                                          # :gmh
        loc = [localize(εk[k], ψk[k], F; gapmax, εmax, η) for k in 1:l]
        εt, ψt, csizes = first.(loc), getindex.(loc, 2), last.(loc)
        ε1, ψ1 = εt[1], ψt[1]
    else
        εt, ψt = εk, ψk
        ε1, ψ1 = εk[1], ψk[1]
    end
    from in (:positive, :negative) || throw(ArgumentError("from = $from must be :positive or :negative"))
    pos = findall(from === :positive ? >(0) : <(0), ε1)
    length(pos) > seed || throw(ArgumentError("only $(length(pos)) $from levels at φ = $(φs[1]), seed = $seed"))
    v = ψ1[:, pos[sortperm(ε1[pos]; rev = from === :negative)[seed+1]]]   # reference state

    εs = zeros(nsteps)
    ψs = zeros(ComplexF64, length(v), nsteps)
    mixed = falses(nsteps)
    continuity = transport && across_zero === :continuity
    relocalize = transport && relocalize
    allowed, ψprev = falses(0), ψk[1]                        # :continuity: allowed levels of the previous step
    for step in 1:nsteps
        k = mod1(step, l)
        ε, ψ = εt[k], ψt[k]
        a = ψ' * v                                           # amplitudes on the eigenstates
        j = argmax(abs2.(a))
        (ε[j] ≥ partialsort(ε, length(ε) - edge) || ε[j] ≤ partialsort(ε, edge + 1)) &&
            @warn "tracked level ε = $(ε[j]) at the edge of the solver window at φ = $(φs[k]): increase nev"
        r = transport ? findall(==(cids[k][j]), cids[k]) : [j]
        if continuity                                        # allowed levels, see cluster_labels
            pred = step == 1 ? nothing : [argmax(abs2.(ψprev' * ψ[:, i])) for i in eachindex(ε)]
            allowed = [sign(ε[i]) == sign(ε[j]) || (pred !== nothing && allowed[pred[i]]) for i in eachindex(ε)]
            r = filter(i -> allowed[i], r)
            ψprev = ψ
        end
        w = sum(abs2, a[r])                                  # weight kept by the projection
        w < 0.5 && @warn "weak overlap $w at φ = $(φs[k]): refine the grid here (or check gapmax)"
        u = a[r] / sqrt(w)                                   # tracked state on the eigenstates r
        if relocalize && length(r) > 1
            # localized basis of the allowed cluster (as localize_clusters); its state closest to the transported one
            # replaces it if the transported state is mostly that state (overlap ≥ relocalize_min)
            M = ψ[:, r]' * (F * ψ[:, r]) + (η / gapmax) * Diagonal(ε[r])
            U = eltype(F) <: Real ? eigvecs(Hermitian(M)) : schur(M).Z
            o = abs2.(U' * u)
            m = argmax(o)
            o[m] ≥ relocalize_min && (u = U[:, m])
        end
        v = ψ[:, r] * u
        εs[step] = sum(abs2.(u) .* ε[r])
        ψs[:, step] = v
        mixed[step] = transport ? length(r) > 1 : csizes[k][j] > 1
    end
    return (; φ = tracked_phases(l, ν), ε = εs, ψ = ψs, εk, mixed)
end
