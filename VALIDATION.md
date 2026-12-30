<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Waves with a known answer

A run can end without a warning and still be wrong. Compare it with a wave whose answer comes from somewhere else: from a formula, from another program, from exact rational or symbolic algebra, or from a printed table.

## A check to run yourself

Bona and Chen (1998, Physica D 116, p. 218, Table 5) collided two equal solitary waves in the `:bbm` Boussinesq system. Waves of height 0.3875 rose to 0.8382 depths, matching reflection at a vertical wall.

```julia
using DispersiveWaterWaves, WaterWaveBase
p = Boussinesq(PeriodicBoxDomain(100.0, 1025; depth=1), :bbm)
wave, speed = solitary_wave(p, 0.3875; center=25)
w = between_walls(p, wave)
run = evolve!(w, p, 25.0; saveat=20:0.02:25)
highest = maximum(s -> surface_elevation(p, s, 50.0), run.samples)
@assert isapprox(highest, 0.8382; atol=1e-4)
highest
```

The library gives 0.8383. Lengths are in depths, and 0.3875 is the height of the incident wave well before reflection.

## What the tests compare

| Quantity | Answer from elsewhere | Acceptance rule by observable |
|---|---|---|
| Motion of a rough surface in every flat-bed equation | Independent program with distinct grids and integrators ([answers.toml](test/answers.toml)) | 10⁻¹² (field infinity norm) |
| Speed of solitary waves and periodic trains | Newton continuation and exact formulas | 10⁻¹⁴ (relative speed) |
| Elevation of Serre solitary waves and trains | 256-bit elliptic and transformed quadratures ([answers.toml](test/answers.toml)) | 10⁻⁹ / 10⁻¹³ (profile error) |
| Three published `:bbm` wall climbs | Bona and Chen (1998), Table 5 | 10⁻⁴ (published four-digit climbs) |
| KdV overtaking phase shift | Exact two-soliton analytical formula ([meetings.jl](test/meetings.jl)) | 10⁻⁶ (asymptotic shift) |
| Conserved volume, momentum, circulation, and energy | Zero rate of change in 106-bit arithmetic | 10⁻¹⁷ (Double64 invariant drift) |
| Extended 1D/2D `gSGN`, Whitham hierarchy, and community models | Exact dispersion, Gardner/KP/CH exact waves, conservation, restarts, 4 precisions | 10⁻¹⁴ (dispersion) to 10⁻⁹ (nonlinear propagation & periodic KP lump) |
| Deep-water `gKG`/`dSGN`, `cosh`, variable-bed `MSV`/`FNWD`/multilayer, breaking | Corrected Sherman–Morrison `D̂`, translation-invariant `msv_steady_flow`, `PreissmannBox`, `subsurface_velocity`, `well_posedness_monitor`, extreme scales | 10⁻¹² (identities, steady heads & multi-symplectic defects) to 4 × 10⁻⁶ (coarse-grid relaxation convergence) |
| Chebyshev ultraspherical, Compact FD, and SBP-SAT FD | Exact polynomial differentiation, `O(1)` Neumann conditioning (7.16 to 7.27), discrete SBP identity, split-form energy conservation | 10⁻¹² (operators & invariants) to 3 × 10⁻⁷ (finite-mesh dispersive evolution) |
| Well-balanced 1D/2D finite volumes | Lake-at-rest over steps and dry islands, strict positivity `H ⩾ 0`, Ritter/Stoker/Thacker exact solutions, MUSCL/UNO/CWENO orders | 10⁻¹⁴ (lake-at-rest & mass conservation), 2nd/3rd-order smooth convergence |
| Breaking on a shoal | The [shoaling calculation](docs/examples/tut_breaking.jl) compares three onset rules and two closures against a control on the same mesh. | The volume change stays below 10⁻¹³. For the default eddy closure on the two finest grids the first sampled positions differ by less than 2 cm and the energy losses by less than 0.8 percentage points. |
| CG, DG (`:ldg`, `:dgsem`, `:hdg`), Bloch dispersion, and open boundaries | Matrix-matched Bloch branches across all discretisations, moving-bed volume conservation, active wavemaker, EHD pressure, backward-wave PML guard | 10⁻¹² (Bloch matrices, mass & smooth linear propagation) to 2 × 10⁻⁸ (nonlinear Galerkin energy drift on coarse meshes) |

## Symbolic verification

Three standalone SymPy scripts in `docs/verify/` verify the analytical derivations and published literature corrections in exact rational arithmetic: `docs/verify/ladder.py` (dispersion ladder, `gSGN(β₁, β₂)` optimality, Rankine–Hugoniot head loss, solitary waves, and errata in Whitham 1974, Marchant and Smyth 1990, Kichenassamy and Olver 1992, Dutykh and Clamond 2016, Dutykh et al. 2017, and Clamond et al. 2024), `docs/verify/law.py` (universal third-order wall-climb theorem across all two-way systems), and `docs/verify/climb.py` (Mirie and Su third-order wall-climb correction).

## Results

On 30 December 2026 all 6,999 checks passed for DispersiveWaterWaves v0.1.1 with WaterWaveBase v0.1.3 on both Julia 1.13.6 and Julia 1.10.14. Each run used one thread on Linux x86-64. The library exposes 122 public names and has no method ambiguities.

| Groups | Checks (Julia 1.13.6 and 1.10.14) |
| --- | --- |
| `readers` (ExplicitImports, help & doctests, README/AGENTS/llms, 17 examples and seven tutorials, Aqua) | 100 |
| `waves`, `meetings`, `balances`, `symmetries`, `forcing`, `precision` | 265 |
| `solver`, `regime`, `arrays`, `laws`, `ladder` | 512 |
| `steady`, `guards`, `numbers`, `manual` | 240 |
| `spectral_extended`, `deep_and_variable_bed` | 1,789 |
| `discretizations_cheb_fd`, `discretizations_fv`, `discretizations_cg_dg_bc` | 4,093 |
| **Total** | **6,999** |
