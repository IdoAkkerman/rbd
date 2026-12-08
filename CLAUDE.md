# rbd: rigid body dynamics adapter for preCICE

Rigid body solver (2D/3D) as a C++ library (`namespace rbd`) plus a preCICE
adapter for partitioned fluid-structure interaction. Method, input format and
conventions: README.md. The method is also documented at the top of
src/rigid_body.hpp.

## Layout

- `src/`: library `linalg`, `io`, `state`, `rigid_body`; adapter
  `precice_rbd.cpp`; tests `test_exact`, `test_input`, `test_rbd`,
  `test_coupling`
- `examples/`: regression inputs with a stored `"ref_condition"`, and
  `update_references.py`
- `examples/coupling/`: coupled 2D/3D setup with a dummy fluid (ctest
  `coupling_2d`, `coupling_3d`)

## Build and test

    mkdir build && cd build && cmake .. [-DPRECICE_DIR=...] && make && ctest

Without preCICE the library and all tests except `coupling_*` still build.
A change is done when ctest passes with and without preCICE; `/check` runs the
full verification.

## Rules

- Library code does not print, exit or read files implicitly: it returns
  results (e.g. `IterationInfo`) or throws (`std::invalid_argument` for invalid
  input, naming the json key). Printing and policy (tolerances, retries)
  belong to the programs (`precice_rbd`, `test_*`).
- Naming: PascalCase functions and types, camelCase variables, one underscore
  only as a subscript (`state_old`, `Cr_body`), a trailing underscore only for
  constructor parameters that would shadow a member. Streams are the first
  parameter. File names use underscores. American spelling ("center"), and
  "world axes" / "body axes".
- Conventions: `R` maps body -> world axes; angles are `[roll, pitch, yaw]`
  with `R = Rz(yaw) Ry(pitch) Rx(roll)`; rotations are positive
  counter-clockwise. Do not change these silently.
- Every input key is validated with `CheckKeys`; a new key needs a test in
  `test_input`, a renamed key an entry in the `renamed` map.
- New physics needs a test against an exact solution in `test_exact`, not only
  a regression reference.
- Regression references (`examples/*.json`) are regenerated only for an
  understood, explained change in results, never to make a failing test pass:
  use `/update-references`.
- Keep README.md (Method, Input, Conventions) in sync with the code.
