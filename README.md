# Corbino

Numerical study of Corbino Josephson junctions: a ring-shaped normal region with induced superconductivity and fluxoids. It covers the flux spectrum, the free energy and current–phase relation, Fourier harmonics of the CPR, and Shapiro steps from an RCSJ model driven by the computed CPR.

The work builds on the model and code of [arXiv:2506.15502](https://arxiv.org/abs/2506.15502), *Solitonic Andreev spin qubits from Andreev states in Corbino Josephson junctions*.

![Shapiro maps of the even and odd fermion parity](figures/shapiro_parity_20261103-170959_parity_setup1.png)

## Contents

`src/` holds the code that is loaded (never run on its own); `scripts/` holds what you run. Every script loads `src/setup.jl` (or, for the Usadel script, only the solver), so they work from any folder.

| File | What it does |
|---|---|
| `src/setup.jl` | Entry point of every script: packages, the arXiv:2506.15502 code, `project.jl`, `base_params`, `solver`, and the Shapiro setups (`shapiro_setups`, `device`) |
| `src/paths.jl` | `figpath`, `datapath`: the `figures/` and `data/` folders of the repo, the same from every file |
| `src/project.jl` | Physics and computation: free energy, Fourier/CPR harmonics, even/odd parity CPRs, Shapiro cases; loads the files below |
| `src/plots.jl` | Plotting functions: flux spectrum, free energy and CPR, bands with the tracked level and its `\|ψ\|²` (`plot_bands_density`, `plot_bands_density_diabatic`), soliton spectra, Shapiro grids |
| `src/diabatic.jl` | Tracking of the Andreev (soliton) levels along `φ`: adiabatic, or diabatic by parallel transport (`diabatic_branches`) |
| `src/two_kink.jl` | Soliton levels in the Andreev approximation, with every parameter explicit |
| `src/usadel/corbino_sc.jl` | Module `CorbinoSC`: radial Usadel solver for the self-consistent `Δ0`, `Δ1` and windings of the inner and outer superconductor against the field (`junction_params`) |
| `src/dynamics/rcsj.jl` | RSJ/RCSJ dynamics at T = 0 (needs only the normalized CPR, not Quantica); physical units |
| `src/dynamics/shapiro_runs.jl` | Saving, loading and combining Shapiro runs |
| `scripts/figures.jl` | The article figures (`fig_spectra`, `fig_cpr`, `fig_shapiro`, `make_all_figures`), plus `fig_bands` (diabatic tracking) and `fig_bands_subband` (band connectivity) per case. The cases are set in `CASES`, on the self-consistent device `DEVICE` |
| `scripts/usadel/self_consistent.jl` | Field sweep of the device with the Usadel solver: Little–Parks curves, windings, best soliton crossings; caches in `data/` |
| `scripts/crossings/` | Zero crossings of the soliton level: bands, cuts, level drop, comparison with `two_kink.jl` |
| `scripts/flux/` | The soliton level against the field, from the self-consistent gaps (`Δn = 1` and `Δn = 2`) |
| `scripts/dynamics/time_evo.jl` | Time evolution under a phase sweep (Landau–Zener) |
| `scripts/scratch/test.jl` | Exploratory |
| `figures/` | Generated figures (not tracked) |
| `data/` | Usadel caches, `self_consistent_setup.jld2`, saved Shapiro runs in `data/shapiro_runs/` (not tracked) |

Main functions:

- `detailed_fourier_analysis`, `sweep_vg_mu_harmonic_amplitudes`: harmonics of the free energy `F(ϕ)`; the Fourier figure shows the ground state and the filled soliton (`F + E`)
- `plot_flux_spectrum`: BdG spectrum against flux, with fluxoid winding bars
- `spectrum_F0_tracked`: one dense spectrum over `ϕ`, giving the ground-state `F₀`, the tracked level `εt` (lowest positive at `φsel`, followed through the band connectivity) and the smallest Andreev level
- `plot_free_energy_current`: `F(ϕ)` and the supercurrent of one case, even (`F₀`) and odd (`F₀ + εt`) fermion parity, in meV; `plot_free_energy_current_cases` puts several cases side by side (data from `free_energy_current_data`)
- `plot_bands_density`: bands against `ϕ` with highlighted subbands and their `|ψ|²` per site
- `converged_cpr`, `converged_harmonics`: CPR harmonics converged by doubling the number of `ϕ` points (both use `doubling_harmonics`); `converged_cpr` computes the new points at each doubling, `converged_harmonics` subsamples a grid it already has
- `shapiro_case`: CPR of one case, then its Shapiro map; `scaling = :fixed` (given `βc`, `Ω`) or `:physical` (`βc`, `Ω` from the case's own `I_c` and `device = (; R, C, f)`, currents in µA)
- `shapiro_parity_cases`: Shapiro maps of the even and odd parity of one case, both CPRs from the same dense spectrum
- `shapiro_map`, `plot_shapiro_grid`: Shapiro maps of `βc φ̈ + φ̇ + I_s(φ)/I_c = i_dc + i_ac sin(Ωτ)` (`βc = 0` is plain RSJ), swept outward from `i_dc = 0` (switching) and back inward (retrapping); dV/dI and hysteresis maps, line cuts in units of `hf/2e`. Rows and columns are µN and Δn values, or any text labels (e.g. parity, gate profile)
- `stroboscopic` (`src/dynamics/rcsj.jl`): `φ mod 2π` once per drive period, to spot chaotic regions
- `save_shapiro_run`, `load_shapiro_run`, `list_shapiro_runs`, `combine_shapiro_runs`: store runs as JLD2 files in `data/shapiro_runs/`, with an `index.csv`, so they can be plotted again without recomputing

## Requirements

The Hamiltonian (`build`, `ES`, etc.) comes from the arXiv:2506.15502 code. Clone that repo **next to** this one:

```
parent/
├── Quartets/            ← this repo
└── arXiv_2506.15502/    ← git clone https://github.com/pablosanjose/arXiv_2506.15502
```

Julia 1.13 (the `Manifest.toml` was generated with it; older versions may need `] resolve`). The exact package versions, including those needed by the arXiv code, are recorded in `Project.toml` and `Manifest.toml`. To install them, run this from this folder:

```
julia --project
] instantiate
```

`Revise` is included because the files are loaded with `includet`.

## Usage

To make all article figures in `figures/`:

```
julia --project -t auto scripts/figures.jl
```

or `include("scripts/figures.jl")` in the REPL. After that each figure can be redone on its own, e.g. `fig_bands(CASES[2])`, `fig_bands_subband(CASES[1])` or `fig_spectra()`; `replot_shapiro("20261103-170959_parity_setup1")` replots any saved run.

`base_params`, `solver` and the Shapiro setups are shared in `src/setup.jl`. New Shapiro runs are made with `shapiro_parity_cases` (even/odd parity of one case) or `shapiro_case` (ground-state CPR), saved with `save_shapiro_run` (see `run_shapiro` in `scripts/figures.jl`). Each picks one of the setups in `shapiro_setups`:

1. RSJ baseline: `βc = 0`, `Ω = 0.5`
2. Capacitive control: `βc = 2.78`, `Ω = 1.8` (Kautz 1996, Fig. 13a), to tell capacitive half-integer steps from CPR ones
3. Physical scaling: one device (`R`, `C`, `f`), so every case gets its own `βc` and `Ω` from its `I_c`; plots in µA and `hf/2e`

Start Julia with threads (`julia --project -t auto`): the maps run in parallel over `I_ac`. 

To reload saved Shapiro runs without recomputing:

```julia
list_shapiro_runs()
run = load_shapiro_run("20261103-170959_parity_setup1")
plot_shapiro_grid(run.results, run.µs, run.Δns; iac_cut = 1.0)   # units = :physical for setup 3
```
