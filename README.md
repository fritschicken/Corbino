# Corbino

Soliton Andreev levels in a gated Corbino Josephson junction: a 2DEG ring between an inner and an outer Al ring, with a winding difference Δn between the two condensates (Δn solitons around the ring) and a gate V_g(1 − cos mθ)/2 along it. The order parameters and windings come from a self-consistent Usadel solution of the two rings. The project follows the soliton levels against the phase φ, the empty (ground state) and filled (excited) soliton, their current–phase relations, and the Shapiro steps they give in an RSJ model.

The work builds on the model and code of [arXiv:2506.15502](https://arxiv.org/abs/2506.15502), *Solitonic Andreev spin qubits from Andreev states in Corbino Josephson junctions*.

## Contents

`src/` holds the code that is loaded (never run on its own); `scripts/` holds what you run.

| File | What it does |
|---|---|
| `src/setup.jl` | Entry point of every script: packages, the arXiv:2506.15502 code (`build`, hN2), `project.jl`, `base_params`, `solver`, the Shapiro setups (`shapiro_setups`, `device`) |
| `src/paths.jl` | `figpath`, `datapath`: the `figures/` and `data/` folders, the same from every file |
| `src/project.jl` | Phase grids (`tracked_phases`), periods (`odd_period_factor`), tabulated CPR from F (`cpr_table_checked`), Shapiro map from a CPR (`shapiro_from_cpr`); loads the files below |
| `src/diabatic.jl` | Tracking of the soliton levels along φ, diabatic by parallel transport (`diabatic_branches`): the level that follows its soliton through the crossings (the 4π level of Δn = 2, m = 1) |
| `src/plots.jl` | Plot helpers: winding bars, spectrum against flux, bands with the tracked level and its \|ψ\|², the empty/filled spectra (Fig. 2), CPRs (Fig. 3), Shapiro grids (Fig. 4), ticks and panel labels |
| `src/usadel/corbino_sc.jl` | Module `CorbinoSC`: radial Usadel solver for Δ0, Δ1 and the windings against the field; `junction_params(B)` (cached on disk in `data/junction_cache.jls`), `winding_windows` |
| `src/dynamics/rcsj.jl` | RSJ/RCSJ dynamics at T = 0 driven by a tabulated CPR (`shapiro_map`), physical units (`I_UNIT_A`) |
| `src/dynamics/shapiro_runs.jl` | Saving, loading and listing Shapiro runs (`data/shapiro_runs/`) |
| `scripts/figures.jl` | All figures (below) |
| `scripts/usadel/self_consistent.jl` | Usadel field sweep of the two starred devices (R + L/2 = 1050 and 1350 nm): Little–Parks curves of Δ0, Δ1 and the windings, Δn windows, the field of each setup (`figures/corbino_order_parameters_stars.png`); caches in `data/corbino_*.csv` |
| `scripts/crossings/crossing_pairs.jl` | Zero crossings: µ/2t × Vg/µ map from the soliton levels at φ = 0 and πν, on a geometry tuned for crossings (R = 550 nm, Δn = 2, Δ0 = Δ1 + 40 µeV, Φ = 2.48): per soliton pair, the crossing min(\|ε(0)\|, \|ε(πν)\|) and ε(πν) − ε(0) (`figures/crossing_pairs.png`) |
| `scripts/crossings/crossing_excited.jl` | High swing: µ/2t × Vg/µ map of the first excited level on the best device (R = 1050 nm, Δn = 2, m = 1, N = 1200): ε(0) and ε(πν) − ε(0), zero crossings grey (`figures/crossing_excited.png`) |
| `scripts/dynamics/time_evo.jl` | Time evolution of one quasiparticle under a phase sweep (adiabatic against Landau–Zener, 2π against 4π) |
| `scripts/scratch/test.jl`, `tabel.jl` | Exploratory: the optimal-geometry search, free energy against flux on the cached R = 300/500 nm devices; the table of periods ν(Δn, m) |

## Figures (`scripts/figures.jl`)

One device for the article figures, `FIG_DEVICE`: inner Al ring (Δbulk = 0.24 meV, ξ₀ = 55 nm), 2DEG ring with `R_nm = 1000`, outer Al ring (0.20 meV, ξ₀ = 60 nm) of width `w_nm = 300`, µ/2t = 0.30 and the gate at Vg = µ − 5Δ̄ (Vg/µ = 0.963). Each winding difference sits at the window ceiling (largest |Φ − n̄| of its window), where the soliton levels stay far from zero: Δn = 1 at B = 1.174 mT, Δn = 2 at B = 1.945 mT. The four cases (`CASES`) are Δn = 1, 2 with m = 1, 2.

| Function | Figure |
|---|---|
| `fig_flux()` | Fig. 1: windings, Δ0 and Δ1, and the levels at φ = 0, π against flux (`figures/fig1_flux.png`) |
| `fig_spectra()` | Fig. 2: bands of the four cases, empty soliton (ground state) and filled soliton (soliton level occupied, its partner emptied) |
| `fig_cpr()` | Fig. 3: I₀ (empty) and I₁ = I₀ + 4 dε/dφ (filled), in nA |
| `run_shapiro()`, `fig_shapiro(id)` | Fig. 4: Shapiro maps of Δn = 2, m = 1 and 2, filled and empty (set `FIG4_RUN` to the saved run) |
| `fig_tradeoff()` | Summary: usable swing against the soliton crossing 2d₀ over geometries (window ceiling), with the bands and currents of the starred device |
| `run_shapiro_soliton()`, `fig_shapiro_soliton()` | Shapiro maps of the starred device, excited soliton (4π) and ground state |

Expensive steps are kept in `data/`: `junction_cache.jls` (Usadel), `soliton_tradeoff.jld2`, `soliton_currents.jld2`, `soliton_cpr_<case>.jld2`, `fig1_flux.jld2`, and the Shapiro runs in `data/shapiro_runs/` (with `index.csv`). Delete a file to recompute it.

## Overview

Usable swing of the soliton level against the soliton crossing 2d₀ over the window-ceiling devices, with the bands and currents of the starred device (R = 1050 nm); `fig_tradeoff()`

![Overview](figures/soliton_tradeoff.png)

## Requirements

The Hamiltonian (`build`, `ES`, etc.) comes from the arXiv:2506.15502 code. Clone that repo **next to** this one:

```
parent/
├── Quartets/            ← this repo
└── arXiv_2506.15502/    ← git clone https://github.com/pablosanjose/arXiv_2506.15502
```

Julia 1.13 (the `Manifest.toml` was generated with it; older versions may need `] resolve`). To install the packages, run this from this folder:

```
julia --project
] instantiate
```

`Revise` is included because the files are loaded with `includet`.

## Usage

```julia
include("scripts/figures.jl")     # loads everything, computes nothing
fig_flux(); fig_spectra(); fig_cpr()
id = run_shapiro()                # saves a run; then FIG4_RUN = id; fig_shapiro()
```

Start Julia with threads (`julia --project -t 5`): the dense spectra of Fig. 3 and the Shapiro maps run in parallel.

Saved Shapiro runs:

```julia
list_shapiro_runs()
run = load_shapiro_run("20261215-181851_soliton_ceiling_band_Omega0-1")
plot_shapiro_grid(run.results, run.µs, run.Δns; iac_cut = 0.2)
```
