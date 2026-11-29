#!/usr/bin/env bash
# Builds and runs the two consumers of examples/downstream, the files the guide
# quotes, against an installed meshsearch wheel, with no network access for
# either build:
#
# - cmake/, a plain CMake project given -Dmeshsearch_DIR from
#   python -m meshsearch --cmake-dir;
# - python/, a scikit-build-core package whose nanobind module links
#   meshsearch::meshsearch, with meshsearch as a build requirement, built in
#   an isolated environment where find_package finds the wheel through
#   site-packages.
#
# The consumers' files hold nothing but what a user writes. This script adds
# the determinism cases to each build through determinism.cmake, given as
# CMAKE_PROJECT_INCLUDE, and compares them with tests/determinism_hashes.json;
# check_flags.py reads each build's compile commands for the flags the results
# depend on, which the hashes cannot show. Each consumer's own program is run
# as well, and the package's results are compared with meshsearch's module.
# The compiler is CMake's default, or $CXX.
#
# Usage: run.sh PYTHON WHEELHOUSE WORKDIR
#   PYTHON      the python of a venv with the meshsearch wheel installed
#   WHEELHOUSE  a directory with that wheel and with scikit-build-core,
#               nanobind and their dependencies as wheels; pip installs from
#               it and nothing else
#   WORKDIR     a new directory for the builds

set -euo pipefail

PYTHON=$1
WHEELHOUSE=$(cd "$2" && pwd)
WORK=$3
HERE=$(cd "$(dirname "$0")" && pwd)
CONSUMERS="$HERE/../../examples/downstream"
REFERENCE="$HERE/../determinism_hashes.json"
INJECT="$HERE/determinism.cmake"
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)

echo "== CMake consumer"
cmake_dir=$("$PYTHON" -m meshsearch --cmake-dir)
cmake -S "$CONSUMERS/cmake" -B "$WORK/cmake" \
  -DCMAKE_BUILD_TYPE=Release \
  -Dmeshsearch_DIR="$cmake_dir" \
  -DCMAKE_PROJECT_INCLUDE="$INJECT" \
  -DFETCHCONTENT_FULLY_DISCONNECTED=ON \
  -DCMAKE_EXPORT_COMPILE_COMMANDS=ON \
  -DCMAKE_COMPILE_WARNING_AS_ERROR=ON | tee "$WORK/cmake.log"
grep -qF "from $cmake_dir" "$WORK/cmake.log"
cmake --build "$WORK/cmake"
"$WORK/cmake/neighbours"
"$WORK/cmake/determinism" "$REFERENCE"
"$PYTHON" "$HERE/check_flags.py" "$WORK/cmake/compile_commands.json"

echo "== scikit-build-core consumer"
# scikit-build-core searches the interpreter's own site-packages before the
# isolated build environment's, so a meshsearch installed where pip runs would
# be found first. pip runs from a venv without meshsearch, so the wheel found
# is the build requirement pip installed in the isolated environment. The
# generator is named so that scikit-build-core asks for no ninja wheel.
"$PYTHON" -m venv "$WORK/build-venv"
CMAKE_GENERATOR="Unix Makefiles" "$WORK/build-venv/bin/python" -m pip wheel "$CONSUMERS/python" -v \
  --no-index --find-links "$WHEELHOUSE" --no-deps \
  --wheel-dir "$WORK/python-dist" \
  -C build-dir="$WORK/python-build" \
  -C cmake.define.CMAKE_PROJECT_INCLUDE="$INJECT" \
  -C cmake.define.FETCHCONTENT_FULLY_DISCONNECTED=ON \
  -C cmake.define.CMAKE_EXPORT_COMPILE_COMMANDS=ON \
  -C cmake.define.CMAKE_COMPILE_WARNING_AS_ERROR=ON 2>&1 | tee "$WORK/python.log"
# Found in the isolated build environment's site-packages, not in a venv.
found=$(grep -oE "meshsearch [0-9.]+ from .*/site-packages/meshsearch/cmake" "$WORK/python.log")
echo "$found"
if echo "$found" | grep -qF -e "$cmake_dir" -e "$WORK/build-venv"; then
  echo "found in a venv, not in the isolated build environment"
  exit 1
fi
"$PYTHON" -m pip install --no-index --no-deps --force-reinstall "$WORK"/python-dist/paircount-*.whl
(cd "$WORK" && "$PYTHON" "$HERE/python/check.py" "$REFERENCE")
"$PYTHON" "$HERE/check_flags.py" "$WORK/python-build/compile_commands.json"

echo "== both consumers match the reference"
