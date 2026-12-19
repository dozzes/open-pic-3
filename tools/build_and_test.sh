#!/usr/bin/env bash
# Builds OpenPIC in Release and runs the C++ test suite on Linux.
#
# Usage, from any directory:
#     tools/build_and_test.sh
#
# Results: build/bin/Release/open-pic and build-tests/bin/Release/openpic_tests.
set -euo pipefail
cd "$(dirname "$0")/.."

for tool in cmake ctest c++; do
    command -v "$tool" >/dev/null || {
        echo "error: $tool not found; install build-essential and cmake." >&2
        exit 1
    }
done

# build/ holds the serial open-pic that the verification tools use; MPI builds
# go to build-mpi/. A build/ once configured with MPI keeps that in its cache,
# builds only open-pic_mpi and leaves an old open-pic next to it, so MPI is
# switched off here on every run.
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DOPENPIC_ENABLE_MPI=OFF
cmake --build build -j

cmake -S . -B build-tests -DCMAKE_BUILD_TYPE=Release -DOPENPIC_ENABLE_MPI=OFF -DOPENPIC_BUILD_TESTS=ON
cmake --build build-tests -j --target openpic_tests
ctest --test-dir build-tests --output-on-failure

echo "All tests passed."
