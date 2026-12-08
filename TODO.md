# TODO

Ideas that are not planned yet. Each item states why it is postponed and when
to pick it up; the instruction below it can be given to Claude as is.

## Finish the code review

**Why:** the review of 2026-12-08 covered `io`, `linalg`, `state`,
`rigid_body` and `precice_rbd`. The tests were not reviewed yet, and
`ComputeMotion` deserves a second, more thorough look: it is the core of the
method and was only checked at the level of "is the physics and numerics
sound".

**Instruction (tests):**

> Let's review the test programs, one file at a time: src/test_exact.cpp,
> src/test_input.cpp, src/test_rbd.cpp and src/test_coupling.cpp. I will ask
> questions and may make requests: do not execute the requests, but collect
> them so that everything can be done in one go at the end. For each file,
> also tell me whether the tests cover what they should (CLAUDE.md: new physics
> needs a test against an exact solution, every input key a test in
> test_input), and point out gaps, duplicated code and tests that could pass
> while the code is wrong.

**Instruction (ComputeMotion):**

> Do a thorough second review of RigidBody::ComputeMotion
> (src/rigid_body.cpp) against the method described at the top of
> src/rigid_body.hpp and in README.md (Method). Derive the discrete equations
> from the code line by line and check them against the trapezoidal rule and
> the Cayley update: signs, factors 1/2 and dt, which quantities are evaluated
> at the old and which at the new state, and the order of the updates inside
> the fixed-point iteration. Check the convergence criterion and what state is
> left behind when the iteration does not converge. Check the cached
> translational system (dt_A) for stale data. Report findings ranked by
> severity, with the line numbers, and do not change code without asking.

## Split RigidBody into a physical model and an integrator

**Why:** `RigidBody` now does three jobs: the physical model (mass, inertia,
damping, stiffness), the time integration (`ComputeMotion`, the cached
translational system, the time step control) and the state management (old,
new and checkpoint states). Separating the model from the method makes the
body immutable after construction and allows comparing integrators on the same
body.

**Postponed because:** the class is still small and has one purpose, the split
changes about 50 call sites, and "a rigid body that you step forward" is the
most intuitive model for students. Pick it up when there is a concrete need:
a second integrator, or several bodies sharing properties.

**Instruction:**

> Split `RigidBody` (src/rigid_body.hpp/.cpp) into two classes:
> 1. `RigidBody`: only the physical model, constant after construction: `m`,
>    `I0`, `Ct`, `Kt`, `Cr`, `Cr_body`, `Kr`, `Kr_body`, and the functions of
>    the orientation `Inertia(R)`, `RotationalDamping(R)` and
>    `RotationalStiffness(R)`.
> 2. An integrator class (propose a name) that refers to a `RigidBody` and
>    owns the time integration and the states: `ComputeMotion`, the cached
>    `A_old`/`invA_new` for `dt_A`, the time step control (`dt_max`,
>    `maxRotationPerStep`, `MaxTimeStep`), `state_old`, `state_new`,
>    `state_checkpoint`, `AcceptTimeStep`, `SaveCheckpoint`/`LoadCheckpoint` and
>    the state getters.
>
> Before writing code, propose the interface and how the input is read: decide
> with me whether the input format stays the same (the time step keys stay in
> the `"rigid_body"` block, read by the integrator) or changes (then add the
> keys to the `renamed` map and a test in `test_input`). Results must not
> change: the regression references stay as they are. Update the adapter, all
> tests, README.md and CLAUDE.md, and finish with `/check`.
