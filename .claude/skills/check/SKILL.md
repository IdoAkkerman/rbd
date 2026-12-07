---
name: check
description: Full verification of the rbd code before calling a change done - builds and runs ctest with and without preCICE, with address/UB sanitizers, and with strict warnings, then reports a short summary. Use after code changes, or when the user asks to check, verify or test everything.
---

# Full verification of rbd

Run all four configurations from the repository root, in the build
directories `build-check/*` (ignored by git). Configure once; later runs only
rebuild. Run independent configurations in parallel where possible.

```sh
# 1. With preCICE: all tests, including coupling_2d and coupling_3d.
#    Uses $PRECICE_DIR when set, otherwise a system preCICE.
cmake -S . -B build-check/precice ${PRECICE_DIR:+-DPRECICE_DIR=$PRECICE_DIR}
cmake --build build-check/precice -j 8
(cd build-check/precice && ctest -j 4 --output-on-failure)

# 2. Without preCICE: the library and the other tests must still build and pass
cmake -S . -B build-check/no-precice -DCMAKE_DISABLE_FIND_PACKAGE_precice=ON
cmake --build build-check/no-precice -j 8
(cd build-check/no-precice && ctest -j 4 --output-on-failure)

# 3. Debug with address and undefined-behaviour sanitizers (also enables
#    Eigen's bounds checks)
cmake -S . -B build-check/sanitize -DCMAKE_BUILD_TYPE=Debug \
      -DCMAKE_DISABLE_FIND_PACKAGE_precice=ON \
      -DCMAKE_CXX_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=undefined"
cmake --build build-check/sanitize -j 8
(cd build-check/sanitize && ctest -j 4 --output-on-failure)

# 4. Strict warnings: the build must print no warnings
cmake -S . -B build-check/warnings ${PRECICE_DIR:+-DPRECICE_DIR=$PRECICE_DIR} \
      -DCMAKE_CXX_FLAGS="-Wall -Wextra -Wpedantic -Wshadow"
cmake --build build-check/warnings -j 8 2>&1 | grep -E "warning:" || echo "no warnings"
```

If configuration 1 reports that preCICE was not found, say so: the coupling
tests then did not run.

Report one line per configuration (tests passed / failed, warnings), and for
any failure the relevant output. Do not change code or references to make a
check pass without telling the user why it failed.
