.PHONY: \
	install install-local install-auto install-generic install-camphor install-camphor-local \
	install-camphor-fast install-camphor-fast-local \
	install-intel install-intel-local \
	build check run \
	static-check source-text-check python-lint python-format python-format-check python-type-check \
	schema-check schema-sync \
	test-config-contract \
	test test-l0 test-l1 test-l2 test-full test-physics-release \
	test-fortran test-fortran-light test-fortran-contract test-fortran-release-correctness \
	test-fortran-far-correction test-fortran-benchmark \
	benchmark-field-kernel \
	test-field-kernel-cache \
	test-python test-python-native test-validation-workflow test-quick test-ci test-local \
	build-kernel \
	fmt-fortran fmt-check-fortran install-hooks \
	build-mpi run-mpi test-mpi test-mpi-periodic-cache \
	docs-deps docs-starlight docs-manuscript docs-fortran docs-python docs-pages docs-clean

.NOTPARALLEL: test test-l0 test-l1 test-l2 test-full test-quick test-ci test-local \
	test-fortran test-fortran-light test-fortran-contract test-fortran-release-correctness \
	test-fortran-far-correction test-fortran-benchmark \
	test-field-kernel-cache test-python-native \
	test-mpi test-mpi-periodic-cache test-config-contract

.DEFAULT_GOAL := install

PYTHON ?= $(shell if command -v python >/dev/null 2>&1; then echo python; \
	elif command -v python3.11 >/dev/null 2>&1; then echo python3.11; \
	elif command -v python3.12 >/dev/null 2>&1; then echo python3.12; \
	else echo python3; fi)
FPM ?= fpm
BUILD_SH ?= ./build.sh
FORD ?= $(PYTHON) -m ford
FORD_CONFIG ?= preprocessor = "$(PYTHON) -W ignore::RuntimeWarning -m pcpp.pcmd -D__GFORTRAN__ --passthru-comments"
SPHINX ?= $(PYTHON) -m sphinx
PROFILE ?= release
CONFIG ?= beach.toml
OPENMP_FLAG ?= -fopenmp
GFORTRAN_FAST_FLAGS = -march=native -funroll-loops -fno-math-errno -fno-signed-zeros -fno-trapping-math \
	-fassociative-math -freciprocal-math -ffp-contract=fast -fno-finite-math-only
GFORTRAN_AVX2_FLAGS := $(shell printf 'end\n' | $(or $(FPM_FC),gfortran) -mavx2 -mfma -mprefer-vector-width=256 \
	-mno-avx256-split-unaligned-load -mno-avx256-split-unaligned-store -fsyntax-only -x f95 - >/dev/null 2>&1 \
	&& echo "-mavx2 -mfma -mprefer-vector-width=256 -mno-avx256-split-unaligned-load -mno-avx256-split-unaligned-store")
RELEASE_OPT_FLAGS ?= $(if $(filter ifort ifx mpiifort mpiifx,$(notdir $(FPM_FC))),,$(strip $(GFORTRAN_FAST_FLAGS) $(GFORTRAN_AVX2_FLAGS)))
INTEL_TEST_QUIET_FLAG = $(if $(filter ifort ifx mpiifort mpiifx,$(notdir $(FPM_FC))),-check noarg_temp_created)
FORTRAN_TEST_FLAGS ?= $(strip $(OPENMP_FLAG) $(INTEL_TEST_QUIET_FLAG))
# Paths under `ruff format` and import sorting. The rollout is staged (see
# docs/developer/Workflow.md); keep the list equal to the per-file-ignores
# negation in pyproject.toml.
PYTHON_FORMAT_PATHS = beach/native beach/plot beach/tooling beach/facade.py
VERSION_MODE ?=
BUILD_VERSION_MODE ?= $(if $(VERSION_MODE),$(VERSION_MODE),git)
CHECK_VERSION_MODE ?= $(if $(VERSION_MODE),$(VERSION_MODE),dev)
RUN_VERSION_MODE ?= $(if $(VERSION_MODE),$(VERSION_MODE),dev)
SCHEMA_CANONICAL ?= schemas/beach.schema.json
SCHEMA_COPIES ?= \
	beach/config/schemas/beach.schema.json \
	plugins/beach-context/references/schemas/beach.schema.json
SCHEMAS ?= $(SCHEMA_CANONICAL) $(SCHEMA_COPIES)
PHYSICS_RELEASE_MANIFEST ?= build/physics-release/manifest.txt
FORTRAN_L1_TARGETS ?= \
	test_version \
	test_app_config_parser \
	test_physics_config_types \
	test_charge_ledger \
	test_surface_current_model \
	test_zhao_outflow_refresh \
	test_fixed_reservoir_coupling \
	test_field_line_closure \
	test_sun_schedule \
	test_secondary_emission_yield \
	test_simulator_secondary_emission \
	test_panel_moments \
	test_panel_kernel \
	test_finite \
	test_near_field_single_kernels \
	test_panel_geometry_near \
	test_periodic2_cache_codec \
	test_regularized_qr \
	test_periodic_zero_mode \
	test_periodic_nonzero_reference \
	test_periodic_nonzero_upper_vacuum \
	test_periodic_shell_mean \
	test_coulomb_fmm_core_periodic \
	test_laplace_derivatives \
	test_m2l_order4_kernel \
	test_electrostatic_snapshot \
	test_boundary \
	test_external_boundary_contract \
	test_irradiation_cell_contract \
	test_restart \
	test_reservoir_injection \
	test_dynamics_basic \
	test_particle_stepper \
	test_dynamics_field_solver \
	test_surface_models \
	test_templates_importers_runtime \
	test_simulator_loop \
	test_surface_charge_closure \
	test_simulator_failure_context \
	test_soft_discard \
	test_injection_sampling \
	test_performance_profile \
	test_output_writer_io \
	test_counter_rng \
	test_particle_pool \
	test_step_growth
FORTRAN_L2_TARGETS ?= \
	test_crossflow_closure \
	test_field_kernel_c \
	test_periodic_zero_mode_c \
	test_dynamics_fmm \
	test_coulomb_fmm_core_basic \
	test_coulomb_fmm_core_panel \
	test_dynamics_panel_fmm
FORTRAN_RELEASE_CONVERGENCE_TARGETS ?= \
	test_dynamics_basic \
	test_coulomb_fmm_core_panel
FORTRAN_FAR_CORRECTION_TARGETS ?= \
	test_surface_models_periodic \
	test_periodic2_operator_cache \
	test_periodic2_infinite_operator \
	test_periodic2_length_scale \
	test_upper_fourier_switch \
	test_periodic2_cached_snapshot \
	test_periodic2_adaptive_batch
FORTRAN_BENCHMARK_TARGETS ?= \
	benchmark_periodic2_runtime \
	benchmark_laplace_derivatives
FIELD_KERNEL_BENCHMARK_TARGET_COUNT ?= 2048
KERNEL_FC ?= gfortran
KERNEL_LIB ?= build/libbeach_field_kernel.so
# The kernel takes only what its beach_* entry points need: [export] in the same archive refers to MPI.
NM ?= nm
# Internal procedures passed as arguments need trampolines. On the stack they mark the shared library as needing an
# executable stack, which newer glibc refuses to dlopen; gfortran >= 14 can place them on the heap instead.
KERNEL_TRAMPOLINE_FLAG := $(shell printf 'end\n' | $(KERNEL_FC) -ftrampoline-impl=heap -fsyntax-only -x f95 - >/dev/null 2>&1 && echo -ftrampoline-impl=heap)
KERNEL_FPM_FLAG ?= $(strip $(OPENMP_FLAG) $(RELEASE_OPT_FLAGS) -fPIC $(KERNEL_TRAMPOLINE_FLAG))
INSTALL_PROFILE ?= auto
FPRETTIFY ?= fprettify
PRE_COMMIT ?= pre-commit
DOCS_PROJECT_FILE ?= ford.md
DOCS_OUTPUT_DIR ?= build/ford-docs
DOCS_PYTHON_SOURCE_DIR ?= docs/python-api
DOCS_PYTHON_OUTPUT_DIR ?= build/python-api
DOCS_SITE_DIR ?= docs-site
DOCS_SITE_OUTPUT_DIR ?= build/starlight-site
DOCS_SITE_FORTRAN_DIR ?= $(DOCS_SITE_OUTPUT_DIR)/fortran
DOCS_SITE_PYTHON_DIR ?= $(DOCS_SITE_OUTPUT_DIR)/python
FORTRAN_DEP_MAP_MD ?= docs/developer/FortranDependencyMap.md
FORTRAN_DEP_MAP_DOT ?= build/fortran_module_dependencies.dot
FORTRAN_DEP_MAP_SVG ?= docs/media/fortran_module_dependencies.svg

MPI_FC ?= mpiifx
MPI_OPENMP_FLAG ?= -qopenmp
MPI_CPP_FLAG ?= -fpp -DUSE_MPI
MPI_TEST_QUIET_FLAG = $(if $(filter ifort ifx mpiifort mpiifx,$(notdir $(MPI_FC))),-check noarg_temp_created)
MPI_TEST_FLAGS ?= $(strip $(MPI_CPP_FLAG) $(MPI_OPENMP_FLAG) $(MPI_TEST_QUIET_FLAG))
MPI_NP ?= 2
MPI_RUNNER ?= mpirun -n $(MPI_NP)

define run_fortran_targets
	@BEACH_VERSION_MODE=$(CHECK_VERSION_MODE) FPM=$(FPM) FPM_ACTION=$(3) FPM_TARGET_KIND=$(4) \
		FPM_PROFILE=$(2) \
		FPM_FFLAGS="$(if $(filter release,$(2)),$(OPENMP_FLAG),$(FORTRAN_TEST_FLAGS))" \
		BUILD_SH="$(BUILD_SH)" \
		tools/run_fortran_targets.sh $(1)
endef

install:
	BUILD_PROFILE=$(INSTALL_PROFILE) ./install.sh

install-local:
	BUILD_PROFILE=$(INSTALL_PROFILE) PREFIX=$(PWD)/.local ./install.sh

install-auto:
	BUILD_PROFILE=auto ./install.sh

install-generic:
	BUILD_PROFILE=generic ./install.sh

install-camphor:
	BUILD_PROFILE=camphor ./install.sh

install-camphor-local:
	BUILD_PROFILE=camphor PREFIX=$(PWD)/.local-intel ./install.sh

install-camphor-fast:
	BUILD_PROFILE=camphor-fast ./install.sh

install-camphor-fast-local:
	BUILD_PROFILE=camphor-fast PREFIX=$(PWD)/.local-intel-fast ./install.sh

install-intel:
	$(MAKE) install-camphor

install-intel-local:
	$(MAKE) install-camphor-local

build:
	BEACH_VERSION_MODE=$(BUILD_VERSION_MODE) FPM=$(FPM) FPM_ACTION=build \
		FPM_PROFILE=$(PROFILE) FPM_FFLAGS="$(strip $(OPENMP_FLAG) $(if $(filter release,$(PROFILE)),$(RELEASE_OPT_FLAGS)))" $(BUILD_SH)

check:
	BEACH_VERSION_MODE=$(CHECK_VERSION_MODE) FPM=$(FPM) FPM_ACTION=build \
		FPM_PROFILE=debug FPM_FFLAGS="$(OPENMP_FLAG)" $(BUILD_SH)

build-kernel:
	BEACH_VERSION_MODE=$(BUILD_VERSION_MODE) FPM=$(FPM) FPM_ACTION=build \
		FPM_PROFILE=$(PROFILE) FPM_FC="$(KERNEL_FC)" FPM_FFLAGS="$(KERNEL_FPM_FLAG)" \
		FPM_CFLAGS="$(FPM_CFLAGS) -fPIC" FPM_CXXFLAGS="$(FPM_CXXFLAGS) -fPIC" $(BUILD_SH)
	@set -eu; \
	targets=$$(BEACH_VERSION_MODE=$(BUILD_VERSION_MODE) FPM=$(FPM) FPM_ACTION=build \
		FPM_PROFILE=$(PROFILE) FPM_FC="$(KERNEL_FC)" FPM_FFLAGS="$(KERNEL_FPM_FLAG)" \
		FPM_CFLAGS="$(FPM_CFLAGS) -fPIC" FPM_CXXFLAGS="$(FPM_CXXFLAGS) -fPIC" $(BUILD_SH) --list 2>&1) || \
		{ printf '%s\n' "$$targets" >&2; exit 1; }; \
	lib=$$(printf '%s\n' "$$targets" | awk '$$NF ~ /\/beach_fortran\/libbeach_fortran[.]a$$/ {print $$NF}'); \
	if [ ! -f "$$lib" ]; then echo "fpm did not identify one built BEACH archive for this configuration." >&2; exit 1; fi; \
	entries=$$($(NM) -g --defined-only "$$lib" 2>/dev/null | awk '$$3 ~ /^beach_/ {print "-Wl,-u," $$3}'); \
	if [ -z "$$entries" ]; then echo "$$lib has no beach_* entry points." >&2; exit 1; fi; \
	mkdir -p "$$(dirname "$(KERNEL_LIB)")"; \
	$(KERNEL_FC) -shared -o "$(KERNEL_LIB)" $$entries "$$lib" $(OPENMP_FLAG) -lstdc++; \
	echo "built $(KERNEL_LIB)"

run:
	BEACH_VERSION_MODE=$(RUN_VERSION_MODE) FPM=$(FPM) FPM_ACTION=run \
		FPM_PROFILE=$(PROFILE) FPM_FFLAGS="$(strip $(OPENMP_FLAG) $(if $(filter release,$(PROFILE)),$(RELEASE_OPT_FLAGS)))" $(BUILD_SH) --target beach -- $(CONFIG)

static-check: source-text-check
	git diff --check

source-text-check:
	$(PYTHON) tools/check_source_text.py

python-lint: python-format-check
	$(PYTHON) -m ruff check .

python-format:
	$(PYTHON) -m ruff check --select I --fix $(PYTHON_FORMAT_PATHS)
	$(PYTHON) -m ruff format $(PYTHON_FORMAT_PATHS)

python-format-check:
	$(PYTHON) -m ruff format --check $(PYTHON_FORMAT_PATHS)

python-type-check:
	$(PYTHON) -m mypy

schema-check:
	@set -eu; \
	for schema in $(SCHEMAS); do \
		echo "==> validate $$schema"; \
		$(PYTHON) -m json.tool "$$schema" >/dev/null; \
	done; \
	for schema in $(SCHEMA_COPIES); do \
		echo "==> compare $$schema"; \
		cmp "$(SCHEMA_CANONICAL)" "$$schema" >/dev/null || { \
			echo "$$schema must match $(SCHEMA_CANONICAL) byte-for-byte" >&2; \
			exit 1; \
		}; \
	done
	$(PYTHON) tools/check_config_schema.py

schema-sync:
	@set -eu; for schema in $(SCHEMA_COPIES); do cp "$(SCHEMA_CANONICAL)" "$$schema"; done

test-l0: static-check python-lint python-type-check schema-check check

test: test-l1

test-l1: test-l0 test-python test-fortran-light

test-l2: test-l1 test-fortran-contract test-config-contract test-python-native

test-config-contract:
	BEACH_VERSION_MODE=$(CHECK_VERSION_MODE) FPM=$(FPM) FPM_ACTION=run \
		FPM_PROFILE=debug FPM_FFLAGS="$(FORTRAN_TEST_FLAGS)" $(BUILD_SH) \
		--target beach --runner "$(PYTHON) tools/run_config_contracts.py"

test-physics-release:
	tools/run_physics_release_gate.sh --manifest "$(PHYSICS_RELEASE_MANIFEST)"

test-full:
	BEACH_VERSION_MODE=$(CHECK_VERSION_MODE) FPM=$(FPM) FPM_ACTION=test \
		FPM_PROFILE=debug FPM_FFLAGS="$(FORTRAN_TEST_FLAGS)" $(BUILD_SH)

test-fortran: test-fortran-light

test-fortran-light:
	$(call run_fortran_targets,$(FORTRAN_L1_TARGETS),debug,test)

test-fortran-contract:
	$(call run_fortran_targets,$(FORTRAN_L2_TARGETS),debug,test)

test-fortran-release-correctness:
	$(call run_fortran_targets,$(FORTRAN_RELEASE_CONVERGENCE_TARGETS),debug,test)

test-fortran-far-correction:
	$(call run_fortran_targets,$(FORTRAN_FAR_CORRECTION_TARGETS),debug,test)

test-fortran-benchmark:
	$(call run_fortran_targets,$(FORTRAN_BENCHMARK_TARGETS),release,run,example)

benchmark-field-kernel:
	BEACH_VERSION_MODE=$(RUN_VERSION_MODE) FPM_ACTION=run FPM_PROFILE=release \
		FPM_FFLAGS="$(OPENMP_FLAG)" $(BUILD_SH) --example benchmark_field_kernel_runtime -- \
		$(CONFIG) $(FIELD_KERNEL_BENCHMARK_TARGET_COUNT)

test-field-kernel-cache: export BEACH_RUN_FIELD_KERNEL_CACHE_TESTS=1
test-field-kernel-cache: build-kernel
	$(call run_fortran_targets,test_periodic2_cached_snapshot,debug,test)
	BEACH_FIELD_KERNEL_LIB="$(abspath $(KERNEL_LIB))" \
		$(PYTHON) -m pytest -q -m 'field_kernel_cache'

PYTEST_NATIVE_GATES = native or config_native or field_kernel_cache

test-python:
	$(PYTHON) -m pytest -q -m '(not workflow or smoke) and not ($(PYTEST_NATIVE_GATES))'

test-validation-workflow:
	$(PYTHON) -m pytest -q -m 'workflow and not ($(PYTEST_NATIVE_GATES))'

test-python-native: build-kernel
	BEACH_FIELD_KERNEL_LIB="$(abspath $(KERNEL_LIB))" \
		$(PYTHON) -m pytest -q -m 'native and not field_kernel_cache'

test-quick: test-l1

test-ci: test-l2

test-local: test-l1

fmt-fortran:
	find src app tests/fortran -type f \( -name '*.f90' -o -name '*.F90' \) -exec $(FPRETTIFY) -i 2 {} +

fmt-check-fortran:
	find src app tests/fortran -type f \( -name '*.f90' -o -name '*.F90' \) -exec $(FPRETTIFY) -i 2 --silent {} +
	git diff --exit-code -- src app tests/fortran

install-hooks:
	$(PRE_COMMIT) install

build-mpi:
	BEACH_VERSION_MODE=$(BUILD_VERSION_MODE) FPM=$(FPM) FPM_ACTION=build \
		FPM_PROFILE=$(PROFILE) FPM_FC=$(MPI_FC) FPM_FFLAGS="$(MPI_CPP_FLAG) $(MPI_OPENMP_FLAG)" $(BUILD_SH)

run-mpi:
	BEACH_VERSION_MODE=$(RUN_VERSION_MODE) FPM=$(FPM) FPM_ACTION=run \
		FPM_PROFILE=$(PROFILE) FPM_FC=$(MPI_FC) FPM_FFLAGS="$(MPI_CPP_FLAG) $(MPI_OPENMP_FLAG)" \
		$(BUILD_SH) --target beach --runner "$(MPI_RUNNER)" -- $(CONFIG)

test-mpi:
	BEACH_TEST_MPI_RANKS=$(MPI_NP) BEACH_VERSION_MODE=$(CHECK_VERSION_MODE) FPM=$(FPM) FPM_ACTION=test \
		FPM_PROFILE=debug FPM_FC=$(MPI_FC) FPM_FFLAGS="$(MPI_TEST_FLAGS)" \
		$(BUILD_SH) --target test_mpi_hybrid --runner "$(MPI_RUNNER)"
	BEACH_VERSION_MODE=$(CHECK_VERSION_MODE) FPM=$(FPM) FPM_ACTION=test \
		FPM_PROFILE=debug FPM_FC=$(MPI_FC) FPM_FFLAGS="$(MPI_TEST_FLAGS)" \
		$(BUILD_SH) --target test_data_export_mpi --runner "$(MPI_RUNNER)"

test-mpi-periodic-cache:
	BEACH_VERSION_MODE=$(CHECK_VERSION_MODE) FPM=$(FPM) FPM_ACTION=test \
		FPM_PROFILE=debug FPM_FC=$(MPI_FC) FPM_FFLAGS="$(MPI_TEST_FLAGS)" \
		$(BUILD_SH) --target test_periodic2_operator_cache_mpi --runner "$(MPI_RUNNER)"

docs-deps:
	npm --prefix $(DOCS_SITE_DIR) ci

docs-starlight:
	$(PYTHON) tools/generate_fortran_dependency_report.py \
		--markdown $(FORTRAN_DEP_MAP_MD) \
		--dot $(FORTRAN_DEP_MAP_DOT) \
		--svg $(FORTRAN_DEP_MAP_SVG)
	$(PYTHON) tools/sync_starlight_docs.py
	$(PYTHON) tools/manuscript_to_starlight.py
	npm --prefix $(DOCS_SITE_DIR) run build

# Theory pages, figures, and the PDF generated from docs/manuscript (needs XeLaTeX, pdftocairo, pandoc 3).
docs-manuscript:
	$(PYTHON) tools/manuscript_to_starlight.py

docs-fortran:
	$(PYTHON) tools/generate_fortran_dependency_report.py \
		--markdown $(FORTRAN_DEP_MAP_MD) \
		--dot $(FORTRAN_DEP_MAP_DOT) \
		--svg $(FORTRAN_DEP_MAP_SVG)
	$(FORD) $(DOCS_PROJECT_FILE) --output_dir $(DOCS_OUTPUT_DIR) --config '$(FORD_CONFIG)'

docs-python:
	$(SPHINX) -b html -W --keep-going $(DOCS_PYTHON_SOURCE_DIR) $(DOCS_PYTHON_OUTPUT_DIR)

docs-pages: docs-fortran docs-python
	$(PYTHON) tools/sync_starlight_docs.py
	$(PYTHON) tools/manuscript_to_starlight.py
	npm --prefix $(DOCS_SITE_DIR) run build
	rm -rf $(DOCS_SITE_FORTRAN_DIR)
	mkdir -p $(DOCS_SITE_FORTRAN_DIR)
	cp -a $(DOCS_OUTPUT_DIR)/. $(DOCS_SITE_FORTRAN_DIR)/
	rm -rf $(DOCS_SITE_PYTHON_DIR)
	mkdir -p $(DOCS_SITE_PYTHON_DIR)
	cp -a $(DOCS_PYTHON_OUTPUT_DIR)/. $(DOCS_SITE_PYTHON_DIR)/

docs-clean:
	rm -rf $(DOCS_OUTPUT_DIR) $(DOCS_PYTHON_OUTPUT_DIR) $(DOCS_SITE_OUTPUT_DIR) \
		$(DOCS_SITE_DIR)/src/content/docs \
		$(DOCS_SITE_DIR)/public/images \
		$(DOCS_SITE_DIR)/public/media \
		$(DOCS_SITE_DIR)/public/manuscript \
		build/manuscript-site
