include("setup.jl")

# Localized basis of the near-degenerate clusters of one spectrum. Levels are sorted and grouped into clusters wherever
# consecutive levels are ≤ gapmax apart (only levels with |ε| ≤ εmax, never across ε = 0). Within a cluster any rotation
# of the eigenvectors is an eigenbasis up to the splitting, and diagonalization returns the hybrids of the tunnel-coupled
# solitons; instead the cluster is rotated to the eigenbasis of the projected position operator F = f(θ) (diagonal,
# f(θ_site) on every orbital of a site): generalized Mulliken–Hush. Use f = cis, Resta's periodic position operator
# e^{iθ}: it takes a distinct value at every point of the ring, so F is diagonal in the localized basis {A, B, …} with
# distinct entries e^{iθ_A}, e^{iθ_B}, … whenever the solitons are at different θ. (Any real periodic f, e.g. sin θ,
# takes each value at least twice and fails for the pairs it cannot tell apart, e.g. mirror pairs about θ = π/2.)
# X is then not Hermitian, but nearly normal for well localized states: its Schur vectors (M = U T U', U unitary,
# T upper triangular with the e^{iθ_a} on the diagonal) are orthonormal by construction and agree with its
# eigenvectors up to the tiny non-normality (soliton tail overlaps).
# F cannot tell apart states at the same place (±ε particle-hole partners, excited levels of one soliton): those would
# come out arbitrarily mixed. Hence no cluster crosses ε = 0, and the cluster is rotated to the eigenbasis of
#     M = X + (η/gapmax)·D,   X = Ψ'FΨ (projected position),  D = diag(ε) (H in the cluster)
# i.e. H plus a fictitious tilt (gapmax/η)·f(θ). Pairs with a tiny splitting t (tunnel-coupled solitons) localize as long
# as η·t/gapmax ≪ Δx; same-place levels with spacing Δε stay energy eigenstates as long as η·Δε/gapmax ≫ |X_12|.
# Smooth in φ (no threshold). Energies are the diabatic ⟨χ|H|χ⟩.
# Returns the energies, states (columns) and, per state, the size of its cluster (1: plain eigenstate).
function localize_clusters(ε, ψ, F; gapmax, εmax = Inf, η = 0.5)
    p = sortperm(ε)
    ε, ψ = ε[p], ψ[:, p]
    εd, χ = copy(ε), copy(ψ)
    csize = ones(Int, length(ε))
    joinable(a, b) = b - a ≤ gapmax && abs(a) ≤ εmax && abs(b) ≤ εmax && sign(a) == sign(b)
    i = 1
    while i ≤ length(ε)
        j = i
        while j < length(ε) && joinable(ε[j], ε[j+1])
            j += 1
        end
        if j > i
            r = i:j
            M = ψ[:, r]' * (F * ψ[:, r]) + (η / gapmax) * Diagonal(ε[r])
            if eltype(F) <: Real
                U = eigvecs(Hermitian(M))
            else
                U = schur(M).Z                                # unitary Schur vectors, M = U T U'
            end
            χ[:, r] = ψ[:, r] * U
            εd[r] = vec(sum(abs2.(U) .* ε[r], dims = 1))       # ⟨χ_a|H|χ_a⟩ = Σᵢ |U_ia|² εᵢ
            csize[r] .= length(r)
        end
        i = j + 1
    end
    return εd, χ, csize
end

function jacobi_angles(ε, ψ, F; gapmax, εmax = Inf, η = 0.5)
    p = sortperm(ε)
    ε, ψ = ε[p], ψ[:, p]
    εd, χ = copy(ε), copy(ψ)
    csize = ones(Int, length(ε))
    joinable(a, b) = b - a ≤ gapmax && abs(a) ≤ εmax && abs(b) ≤ εmax && sign(a) == sign(b)
    h(A, p, q) = [real(A[p,p] - A[q,q]), 2real(A[p,q]), 2imag(A[p,q])]
    i = 1
    while i ≤ length(ε)
        j = i
        while j < length(ε) && joinable(ε[j], ε[j+1])
            j += 1
        end
        if j > i
            r = i:j
            k = j-i+1
            Z = ψ[:, r]' * (F * ψ[:, r])
            X = (Z+Z')./2
            Y = (Z-Z')./2im
            D = Matrix{ComplexF64}(η / gapmax .* Diagonal(ε[r]))
            V = Matrix{ComplexF64}(I,k,k)
            for sweep in 1:50
                rotated = false
                for a in 1:k-1, b in a+1:k
                    G = sum(h(A, a, b) * h(A, a, b)' for A in (X, Y, D))
                    x, y, z = eigvecs(Symmetric(G))[:,end]
                    x < 0 && ((x, y, z) = (-x, -y, -z))
                    c = sqrt((1 + x) / 2)
                    s = (y - im*z) / sqrt(2(1 + x))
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
            εd[r] = vec(sum(abs2.(V) .* ε[r], dims = 1))       # ⟨χ_a|H|χ_a⟩ = Σᵢ |V_ia|² εᵢ
            csize[r] .= k
        end
        i = j + 1
    end
    return εd, χ, csize
end



# Cluster label per level (same order as ε): consecutive sorted levels ≤ gapmax apart share a label (only |ε| ≤ εmax,
# never across ε = 0), as in localize_clusters.
function cluster_labels(ε; gapmax, εmax = Inf)
    p = sortperm(ε)
    joinable(a, b) = b - a ≤ gapmax && abs(a) ≤ εmax && abs(b) ≤ εmax && sign(a) == sign(b)
    cid = zeros(Int, length(ε))
    c = 1
    for m in eachindex(p)
        m > 1 && !joinable(ε[p[m-1]], ε[p[m]]) && (c += 1)
        cid[p[m]] = c
    end
    return cid
end

# Spectra (energies, states) on the l points tracked_phases(l) of [0, 2π), for diabatic_branches(...; spectra)
function tracked_spectra(hφ, p, l, solver)
    prog = Progress(l; desc = "spectra ")
    sps = [(sp = spectrum(hφ(; p..., ϕ = φ); solver); next!(prog); sp) for φ in tracked_phases(l)]
    return [real(energies(sp)) for sp in sps], [states(sp) for sp in sps]
end



# Tracks one level along φ by max overlap with the state of the previous step, over its period 2π n/mult.
# Spectra are computed on l points of [0, 2π) (half-step shifted, no φ a multiple of π; l even and a multiple of mult)
# and reused: H(φ + 2π) = H(φ) exactly, while after 2π/mult the spectrum repeats but the states are rotated around the
# ring, so overlaps across that seam would be meaningless.
# seed: start on the (seed+1)-th lowest positive level at φ = π/l.
# Returns (; φ, ε, ψ, εk, mixed): φ grid of the period, the tracked energies and states (columns), all spectra on [0, 2π).
# diabatic = false: on the eigenstates (adiabatic), stays on its branch at avoided crossings.
# diabatic = true:  through near-degenerate clusters (levels ≤ gapmax apart, |ε| ≤ εmax), with `method`
#   :transport  parallel transport: the new state is the previous one projected onto the span of the cluster holding
#               its largest overlap, so it stays on its soliton through the anticrossings with the other solitons,
#               whatever their positions. Energy: ⟨v|H|v⟩ = Σ |⟨ψᵢ|v⟩|² εᵢ / Σ |⟨ψᵢ|v⟩|² over the cluster.
#               History dependent; f and η only localize the starting cluster (localize_clusters at φ = π/l).
#   :gmh        generalized Mulliken–Hush: every spectrum is rotated to the localized basis of localize_clusters with
#               f (default cis = e^{iθ}, i: distinct on any two solitons at different θ; a
#               real f such as sin fails for its mirror pairs), then tracked by max overlap. Local in φ.
#               η: weight of H against f in the cluster rotation (separates levels at the same place).
#               localize: the cluster rotation, localize_clusters (Schur vectors of Ψ'FΨ + η/gapmax·D) or
#               jacobi_angles (joint diagonalization of cos θ, sin θ and η/gapmax·D, Cardoso–Souloumiac).
#                   gapmax must be well above the tunnel splittings and below the spacing to unrelated levels; keep
#                   εmax below the quasi-continuum. `mixed[step]` marks steps where the tracked state came from a
#                   cluster of > 1 level.
# periods: number of periods 2π n/mult to follow (spectra are reused, so this costs no extra diagonalizations).
function diabatic_branches(hφ, p, l, solver; seed = 0, edge = 4,
                          diabatic = false, method = :transport, gapmax = Inf, εmax = Inf,
                          f = cis, η = 0.5, localize = localize_clusters, periods = 1,
                          spectra = tracked_spectra(hφ, p, l, solver))
    n, mult = round(Int, p.n), p.mult
    iseven(l) && l % mult == 0 || throw(ArgumentError("l = $l must be even and a multiple of mult = $mult"))
    method in (:transport, :gmh) || throw(ArgumentError("method = $method must be :transport or :gmh"))
    transport = diabatic && method === :transport
    φs = tracked_phases(l)                                   # 2π(k + ½)/l, k = 0 … l-1
    εk, ψk = spectra

    # basis to track on (εt, ψt) and starting state: localized basis of the first spectrum (diabatic) or eigenstates
    csizes = [ones(Int, length(ε)) for ε in εk]
    if diabatic
        θ = [atan(r[2], r[1]) for r in sites(lattice(hφ))]
        F = Diagonal(repeat(f.(θ), inner = size(ψk[1], 1) ÷ length(θ)))
    end
    if transport
        εt, ψt = εk, ψk
        cids = [cluster_labels(ε; gapmax, εmax) for ε in εk]
        ε1, ψ1, _ = localize(εk[1], ψk[1], F; gapmax, εmax, η)
    elseif diabatic                                          # :gmh
        loc = [localize(εk[k], ψk[k], F; gapmax, εmax, η) for k in 1:l]
        εt, ψt, csizes = first.(loc), getindex.(loc, 2), last.(loc)
        ε1, ψ1 = εt[1], ψt[1]
    else
        εt, ψt = εk, ψk
        ε1, ψ1 = εk[1], ψk[1]
    end
    pos = findall(>(0), ε1)
    v = ψ1[:, pos[sortperm(ε1[pos])[seed+1]]]                # reference state

    nsteps = periods * l * n ÷ mult
    εs = zeros(nsteps)
    ψs = zeros(ComplexF64, length(v), nsteps)
    mixed = falses(nsteps)
    for step in 1:nsteps
        k = mod1(step, l)
        ε, ψ = εt[k], ψt[k]
        a = ψ' * v                                           # amplitudes on the eigenstates
        j = argmax(abs2.(a))
        (ε[j] ≥ partialsort(ε, length(ε) - edge) || ε[j] ≤ partialsort(ε, edge + 1)) &&
            @warn "tracked level ε = $(ε[j]) at the edge of the solver window at φ = $(φs[k]): increase nev"
        r = transport ? findall(==(cids[k][j]), cids[k]) : [j]
        w = sum(abs2, a[r])                                  # weight kept by the projection
        w < 0.5 && @warn "weak overlap $w at φ = $(φs[k]): refine the grid here (or check gapmax)"
        v = length(r) == 1 ? ψ[:, j] : ψ[:, r] * a[r] / sqrt(w)
        ψs[:, step] = v
        εs[step] = sum(abs2.(a[r]) .* ε[r]) / w
        mixed[step] = transport ? length(r) > 1 : csizes[k][j] > 1
    end
    return (; φ = tracked_phases(l, periods * n / mult), ε = εs, ψ = ψs, εk, mixed)
end

function lowest_positive_subband(b, φ, n = 1)
    s = b[(φ, :)]
    levels = [(ε, k) for k in eachindex(s) for v in Quantica.vertices(s[k]) for ε in (real(Quantica.energy(v)),) if ε > 0]
    length(levels) ≥ n || throw(ArgumentError("only $(length(levels)) positive levels at φ = $φ, asked for n = $n"))
    return last(partialsort(levels, n))
end


# As plot_bands_density, but the highlighted levels are branches of diabatic_branches instead of subbands of b:
# branches is a collection of its outputs, one per color; b only gives the gray bands. p: the model parameters
# (φ axis over the tracked period 2π n/mult, soliton lines, depleted regions).
# show_mixed: dots on the steps where the tracked state came from a rotated (localized) cluster
function plot_bands_density_diabatic(b, branches, colors, p; elim = 0.5, show_mixed = false, panel_labels = false,
                                     savepath = nothing)
    mult, params = p.mult, p
    φmax = maximum(br -> length(br.φ) * (br.φ[2] - br.φ[1]), branches)   # tracked range (any number of periods)
    fig = Figure(size = (1200, 520))
    Label(fig[0, 1:2+length(branches)], Makie.LaTeXString(gate_label(mult)); fontsize = 20)
    common = (; xlabel = L"\varphi", xlabelsize = 18, ylabelsize = 18, titlesize = 20, xticks = πticks(round(Int, φmax / π)))

    # each branch sorted by φ
    sorted = [(; br.φ, br.ε, ρ = site_density(br.ψ), br.mixed) for br in branches]

    ax = Axis(fig[1, 1]; ylabel = L"\varepsilon \text{ [meV]}", common...)
    plotbands!(ax, b; color = :gray75, hide = :nodes)
    for (br, c) in zip(sorted, colors)
        lines!(ax, br.φ, br.ε; color = c, linewidth = 3)
        show_mixed && scatter!(ax, br.φ[br.mixed], br.ε[br.mixed]; color = c, markersize = 5)
    end
    limits!(ax, 0, φmax, -elim, elim)

    ax2 = Axis(fig[1, 2]; ylabel = L"\theta", title = L"|\psi|^2", yticks = πhalf_ticks(2), common...)
    for (i, (br, c)) in enumerate(zip(sorted, colors))
        φ, ρ = br.φ, br.ρ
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

p = merge(base_params, (; R = 500, N = 500, µ = 0.4 ,n=3 ,Δ = 0.2, Vg = 0.1, mult = 2, λg = Inf))
n = round(Int, p.n)

period = n/p.mult


l = 200n*p.mult
nev = 40
solver = ES.ShiftInvert(ES.ArnoldiMethod(nev = nev), 0)
(; hN2, ϵ1, t) = build(; p...);
phis = range(0, period *2π, length = l+1)[1:l] .+ period*π/l
b = bands(hN2, phis; mapping = φ -> ftuple(;p..., ϕ = φ), solver=solver)
ind = Int(lowest_positive_subband(b, phis[1]))
js = ind:ind+n-1
plot_bands_density(b, js, Makie.wong_colors()[2:1+length(js)], p.mult; params = p, panel_labels = true)
qplot(b;hide=:nodes)
# Diabatization methods on the same spectra (computed once): GMH with Resta's e^{iθ}, its cluster rotation by Schur
# vectors (localize_clusters) or by Jacobi joint diagonalization (jacobi_angles), and parallel transport (cross-check)
spectra = tracked_spectra(hN2, p, l, solver)
variants = (; gmh_schur  = (; method = :gmh, f = cis, localize = localize_clusters),
              gmh_jacobi = (; method = :gmh, f = cis, localize = jacobi_angles),
              transport  = (; method = :transport))
times = Dict{Symbol,Float64}()
brs_all = map(keys(variants), values(variants)) do name, m
    t = @elapsed brs = [diabatic_branches(hN2, p, l, solver; diabatic = true, gapmax = 0.02, εmax = abs(p.Δ),
                                          seed = s, periods = 1, spectra, m...) for s in 0:n-1]
    times[name] = t
    brs
end |> x -> NamedTuple{keys(variants)}(Tuple(x))
figs = map(brs_all) do brs
    plot_bands_density_diabatic(b, brs, Makie.wong_colors()[1:length(brs)], p; panel_labels = true, elim = 0.2)
end

# 1) agreement between methods: worst overlap |⟨ψ_a|ψ_c⟩|² of the tracked states over all steps, each branch of A
#    paired with the branch of C it overlaps most at the first step (a seed can start on another soliton).
#    ≈ 1: same soliton everywhere; ≈ 0 somewhere: one of the two jumped to another soliton.
stepoverlap(a, c) = vec(abs2.(sum(conj.(a.ψ) .* c.ψ, dims = 1)))
worst_overlap(A, C) = minimum(a -> minimum(stepoverlap(a, C[argmax(i -> stepoverlap(a, C[i])[1], eachindex(C))])), A)
vnames = collect(keys(variants))
agreement = [worst_overlap(brs_all[a], brs_all[c]) for a in vnames, c in vnames]

# 2) localization of the tracked states, Resta: z = ⟨ψ|e^{iθ}|ψ⟩, |z| ≈ 1 - σ²/2 for a soliton of angular width σ,
#    ≈ 0 for a state spread over the ring. Worst (smallest) |z| over all branches and steps.
θsite = [atan(r[2], r[1]) for r in sites(lattice(hN2))]
resta(br) = abs.(transpose(cis.(θsite)) * site_density(br.ψ))
worst_resta = map(brs -> minimum(minimum(resta(br)) for br in brs), brs_all)

# 3) energies: largest difference of the tracked energies to gmh_schur (branches paired as in 1)
pair(a, C) = C[argmax(i -> stepoverlap(a, C[i])[1], eachindex(C))]
Δε = map(brs -> maximum(maximum(abs.(br.ε .- pair(br, brs_all.gmh_schur).ε)) for br in brs), brs_all)

println("worst overlap between methods (rows/cols: ", join(vnames, ", "), "):")
show(stdout, MIME"text/plain"(), round.(agreement, digits = 6)); println()
for name in vnames
    @printf("%-11s  time %6.1f s   worst Resta |z| %.4f   max |Δε| vs gmh_schur %.2e meV\n",
            name, times[name], worst_resta[name], Δε[name])
end
#=
shapiro_setup = 1
(; scaling, βc, iac_cut, drive, bias) = shapiro_setups[shapiro_setup]
case = (; Δn = params.n)
drive = (; Ω = 0.2, idcs = range(-2, 2, 401), iacs = range(0, 3, 301))
bias = (; nper_skip_min = 5, nper_avg = 30)
cpr_settings = (; N0 = 16, N_max = 256, tol_cpr = 1e-3, nev = 40)
shapiro_cpr  = (; cpr_settings..., Ic_tol = 1e-5)
n0 = 0
p_shapiro = (; params..., Base.structdiff(case, NamedTuple{(:Δn,)})..., n0, n = n0 + case.Δn)
shapiro_label = @sprintf("Δn = %g, Vg = %g meV", case.Δn, p_shapiro.Vg)
println("RCSJ Shapiro maps, even and odd parity, for ", shapiro_label, " ...")
shapiro_results = [(; case, r...) for r in
    shapiro_parity_cases(hN2, p_shapiro; cpr_settings = shapiro_cpr, φsel = π/2, drive, bias, βc, scaling, device,
        label = shapiro_label)]
rows = ["Even parity", "Odd parity"]
cols = [params.mult == 1 ? "\$V_g \\propto \\cos\\theta\$" : "\$V_g \\propto \\cos($(params.mult)\\theta)\$"]
run_id = save_shapiro_run(shapiro_results, rows, cols; label = "test_setup$(shapiro_setup)",
    meta = (; params, case, setup = shapiro_setup, scaling, drive, bias, βc, cpr_settings = shapiro_cpr, device))
plot_shapiro_grid(shapiro_results, rows, cols; iac_cut,
    units = scaling == :physical ? :physical : :normalized,
    savepath = figpath("shapiro_parity_$(run_id).png"))
=#
println("done")