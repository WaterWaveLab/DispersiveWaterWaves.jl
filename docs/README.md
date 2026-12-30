<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Read and repeat the examples

Start in the DispersiveWaterWaves directory. Clone [WaterWaveDocs](https://github.com/WaterWaveLab/WaterWaveDocs) and export `TOOL` with its absolute path. The build uses GNU Make, Julia, Documenter 1.20.0, Pandoc 3.7.0.2 and Typst 0.15.1.

## Build the book and the pages

Prepare the two projects once for each Julia version.

```sh
julia --startup-file=no --project="$TOOL" -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=. -e '
  using Pkg
  Pkg.Registry.add("General")
  Pkg.Registry.add(Pkg.RegistrySpec(
      url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
  Pkg.instantiate()'
make docs
make check
```

Open [the book](build/manual.pdf) or [the first page](build/index.html). Each HTML page has a Markdown counterpart. The build runs each program in `docs/examples` in its own Julia process. Both editions share those programs and their results, the saved figures and numbers, `notation.json` and `refs.bib`. The descriptions of the public functions come from Julia help.

## Repeat the measurements

The programs in `docs/measure` write the tables in `docs/data`. Run all of them with eight threads on Julia 1.11 or later, or name some.

```sh
make measure
make measure PARTS="wall grid"
make figures
```

The parts are `wall`, `shapes`, `limits`, `overtaking`, `meeting`, `profiles`, `bore`, `grid`, `passes`, `drift`, `checks`, `methods`, `humps`, `ladder`, `front`, `tut_wall`, `tut_digits`, `tut_equation`, `tut_front`, `tut_discretizations` and `tut_2d_deep_whitham`. The part `humps` compares every equation with the full ones on sixteen waves and measures the price of an evaluation. The part `ladder` does the same for small waves, solitary waves, the climb at a wall and trains. The part `checks` measures both velocity searches, the residual of the periodic difference equations, the travelling trains, the gauge between nodes and time reversal. It compares the transformed quadrature with the original angle at 256 bits. Most take less than a minute, the bores and the comparison of methods several. Two large tables, `reflection.csv` and `overtaking_field.csv`, are not kept with the sources. Run the parts `wall` and `overtaking` once before `make figures`, which needs Python with NumPy and Matplotlib and uses the supplied house style.

The tables `full_solitary.csv`, `full_profiles.csv`, `full_trains.csv` and `full_humps.csv` come from independent programs for the full equations. A second program, written apart, repeats the last one within 4 × 10⁻⁸ depths. The table `published_wall.csv` repeats the values of two papers, named in its first line.

## Reproduce the tutorial figures

Run `make measure PARTS="wall overtaking"` once and then `make figures`. The [trajectory program](plots/trajectories.jl) uses the initial data and checks from the [worked examples](examples/). The [flume calculation](plots/grids.jl) uses the same pulse with six spatial discretisations. These programs write intermediate tables in `docs/data/frames/`. The [plotting program](plots/tutorials.py) reads the same saved states for the animations and their printed frames. It needs Python 3.11 or later and Pillow in addition to NumPy and Matplotlib and uses gifsicle for compression when available.

## Run the tutorials

The command `make tutorials` runs each `docs/examples/tut_*.jl` alone. Lines of `##` separate the parts that stand on the page and in the book.

## Check the symbolic proofs and errata

The program `docs/verify/law.py` checks the three terms of the climb for every system in exact arithmetic. Run it, `python3 docs/verify/climb.py`, and `python3 docs/verify/ladder.py` with SymPy and Python assertions enabled. The second program uses rational polynomials to check the two residuals, the incoming waves and the cubic maximum. The third verifies the published errata recorded across the ladder, variable-bed, deep-water, and multi-discretisation chapters. It substitutes the printed and corrected fields of Mirie and Su into their mass and momentum equations. For the lag it subtracts the translated free elevation and velocity through degree three and checks both operator identities of the linearised problem. For equal waves it checks the logarithmic primitive at fourth order and the coefficient at the maximum. These are checks of a formal expansion.

The seven entries in `climb_euler.csv` come from a separate calculation of the full Euler equations with a mirror wave in conformal coordinates. The last columns give absolute changes in climb over depth on doubling the grid and tightening the time tolerance. The largest changes were below 0.00004 and 0.0000000001 respectively. These are convergence checks, so the last digits kept for plotting need not be accurate. At half depth the reported estimate is 1.2383935, against 1.238393437483 on the finer grid.

Run `make measure PARTS=profiles` to repeat the head-on picture from the meeting example. The wake at time 208 uses the stored profile of the overtaking calculation, on the interval from −45 to −24 in the moving frame. To check that interval, repeat the classical run with 801 points and `rtol=1e-8` in place of 1601 and `1e-9`.
