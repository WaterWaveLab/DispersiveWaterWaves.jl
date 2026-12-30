# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
TOOL ?= $(if $(wildcard ../WaterWaveDocs/build.jl),$(abspath ../WaterWaveDocs),$(error Set TOOL to the absolute path of WaterWaveDocs))
JULIA ?= julia
PYTHON ?= python3
export JULIA_LOAD_PATH := @:@stdlib
export OMP_NUM_THREADS = 1
export OPENBLAS_NUM_THREADS = 1
export MKL_NUM_THREADS = 1
export JULIA_NUM_THREADS = 1
export RAYON_NUM_THREADS = 1
PAGES = index tutorial-wall tutorial-digits tutorial-equation tutorial-front tutorial-discretizations tutorial-2d-deep-whitham tutorial-breaking models wall waves meetings bore state accuracy losses equations trust extended-models deep-variable-bed discretizations boundaries problems reference
.NOTPARALLEL:
.PHONY: docs check tutorials measure figures
docs check:
	$(JULIA) --startup-file=no -O0 --project="$(TOOL)" "$(TOOL)/build.jl" $@ $(PAGES)
tutorials:
	@set -e; for file in docs/examples/tut_*.jl; do echo "$$file"; $(JULIA) --startup-file=no --project=. "$$file"; done
measure:
	$(JULIA) --startup-file=no --threads=8 --project=. docs/measure.jl $(PARTS)
figures:
	$(PYTHON) -B docs/plots/draw.py
	$(JULIA) --startup-file=no -O1 --project=. docs/plots/trajectories.jl
	$(PYTHON) -B docs/plots/tutorials.py
