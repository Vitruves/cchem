# Convenience Makefile wrapper around CMake for cchem.
#
#   make              optimized Release build (default)
#   make help         list all targets
#   make test         build and run the CTest suite
#   make pycchem      install Python bindings and run pytest
#   make install      install to PREFIX (default: CMake's default prefix)
#
# Overridable variables:
#   BUILD=build       build directory
#   PREFIX=/usr/local install prefix (for `make install`)
#   JOBS=8            parallel build jobs (default: detected core count)
#   PYTHON=python3    Python interpreter (for `make pycchem`)

BUILD  ?= build
JOBS   ?= $(shell getconf _NPROCESSORS_ONLN 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 4)
CMAKE  ?= cmake
CTEST  ?= ctest
PYTHON ?= python3

CONFIGURE = $(CMAKE) -B $(BUILD)
BUILDCMD  = $(CMAKE) --build $(BUILD) -j $(JOBS)

.DEFAULT_GOAL := release

.PHONY: help release debug asan portable minimal test pycchem install clean

help:              ## list available targets
	@echo "cchem — CMake convenience Makefile"
	@echo
	@grep -E '^[a-z][a-zA-Z0-9_-]*:.*##' $(MAKEFILE_LIST) \
		| sed -E 's/^([a-zA-Z0-9_-]+):.*## (.*)/\1|\2/' \
		| awk -F'|' '{printf "  \033[1m%-12s\033[0m %s\n", $$1, $$2}'
	@echo
	@echo "Variables: BUILD=$(BUILD) PREFIX=<prefix> JOBS=$(JOBS) PYTHON=$(PYTHON)"

release:           ## optimized Release build with -march=native (default)
	$(CONFIGURE) -DCMAKE_BUILD_TYPE=Release
	$(BUILDCMD)

portable:          ## optimized Release build for distribution (ENABLE_NATIVE_ARCH=OFF)
	$(CONFIGURE) -DCMAKE_BUILD_TYPE=Release -DENABLE_NATIVE_ARCH=OFF
	$(BUILDCMD)

minimal:           ## Release build without Cairo/libjpeg depiction (WITH_CAIRO=OFF)
	$(CONFIGURE) -DCMAKE_BUILD_TYPE=Release -DWITH_CAIRO=OFF
	$(BUILDCMD)

debug:             ## Debug build (-g -O0)
	$(CONFIGURE) -DCMAKE_BUILD_TYPE=Debug
	$(BUILDCMD)

asan:              ## Debug build with AddressSanitizer + UBSan
	$(CONFIGURE) -DCMAKE_BUILD_TYPE=Debug -DENABLE_SANITIZERS=ON
	$(BUILDCMD)

test: release      ## build and run the CTest suite
	$(CTEST) --test-dir $(BUILD) --output-on-failure -j $(JOBS)

pycchem:           ## build/install pycchem and run pytest
	$(PYTHON) -m pip install "./pycchem[qsar,dev]"
	$(PYTHON) -m pytest -q pycchem/tests

install: release   ## install cchem CLI, headers, and licenses to PREFIX
	$(CMAKE) --install $(BUILD)$(if $(PREFIX), --prefix $(PREFIX),)

clean:             ## remove the build directory
	rm -rf $(BUILD)
