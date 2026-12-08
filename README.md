# rbd: rigid body dynamics adapter for preCICE

`rbd` computes the motion of a single rigid body in 2D or 3D under applied
forces and moments, with linear springs and dampers. It is meant for
partitioned fluid-structure interaction (FSI): the adapter `precice_rbd`
couples the rigid body to a flow solver through [preCICE](https://precice.org).
The solver is also a small C++ library (`rbd`), which can be used on its own.

Repository layout:

| Directory           | Contents                                                     |
|---------------------|--------------------------------------------------------------|
| `src/`              | the library (`linalg`, `io`, `state`, `rigid_body`), the adapter `precice_rbd.cpp` and the test programs `test_*.cpp` |
| `examples/`         | input files of the regression tests                          |
| `examples/coupling` | a coupled 2D and 3D setup with a dummy fluid (also a test)   |

## Method

The motion of the body is that of its center of mass (displacement `x`,
velocity `v`) and its orientation (rotation matrix `R`, angular velocity `w`).
In world axes:

    translation:  m dv/dt + Ct v + Kt x = F,          dx/dt = v
    rotation:     d(I w)/dt + C(R) w + K(R) rv = M,   dR/dt = Skew(w) R

with

- `I = R I0 R^T`: the inertia in the current configuration, from the inertia
  `I0` in body axes;
- `C(R) = Cr + R Cr_body R^T` and `K(R) = Kr + R Kr_body R^T`: rotational
  damping and stiffness, given in world axes (`Cr`, `Kr`) and/or in body axes
  (`Cr_body`, `Kr_body`);
- `rv`: the rotation vector (axis times angle) of `R`, i.e. the rotation from
  the reference configuration;
- `F`, `M`: the applied force and moment;
- `Skew(w) a = w x a`.

In 2D the rotation is a single angle about z, and `I`, `C`, `K`, `w` and `M`
are scalars.

Time integration from `t` to `t + dt`:

- **Translation:** Crank-Nicolson (trapezoidal rule), solved as one linear
  system for the new velocity and displacement. For a constant force, a free
  body is integrated exactly.
- **Rotation:** the angular momentum balance with the trapezoidal rule, and
  the Cayley form of the trapezoidal rule for `R`,
  `R_new = (1 - dt/2 Q)^-1 (1 + dt/2 Q) R_old` with
  `Q = Skew((w_old + w_new)/2)`, which keeps `R` exactly orthogonal. Because
  `I`, `C`, `K` and the moment of the forces depend on the new `R`, each step
  is a fixed-point iteration on `R`. Without moments and damping, the angular
  momentum `I w` is conserved to round-off.
- Loads are averaged over the time step (trapezoidal rule). The moment of a
  force acting at a point of the body is evaluated in the rotated
  configuration.
- Both parts are second-order accurate in `dt`. The time step is limited by
  `dt` and `max_rotation_per_step` (see Input).

Assumptions: the body is rigid; `x`, `v` and the moments refer to the center
of mass; springs and dampers are linear. A force keeps its direction in world
axes during a time step, while its point of application turns with the body.

Limitations of the rotational spring and the rotation iteration:

- **Large rotations.** A rotational spring gives the moment `-K rv`, with `rv`
  the rotation vector. This is the usual model, exact for small rotations, and
  for any rotation when the stiffness is the same about all axes (`K = k 1`).
  For large rotations with different stiffness about different axes, `-K rv`
  is not exactly the derivative of the spring energy `1/2 rv^T K rv`, so the
  spring then does not exactly conserve energy.
- **Half a turn.** The rotation vector jumps when the body passes half a turn
  (angle in [0, pi] in 3D, (-pi, pi] in 2D). A spring then pulls the body back
  the shortest way, so its moment changes direction suddenly at +-180
  degrees; near that point the rotation iteration may need smaller time
  steps.
- **Convergence of the iteration.** Each step solves for the new `R` by
  fixed-point iteration. It converges when the step is small compared to the
  rotation and the spring, roughly `dt |w| < 1` and `dt^2 K/I < 1`.
  `max_rotation_per_step` takes care of the first; for the second, a very
  stiff rotational spring can still make the adapter halve the time step
  (see Running the adapter).

## Requirements

- a C++17 compiler (tested: GCC 12, Clang 14)
- CMake 3.14 or newer
- [Eigen](https://eigen.tuxfamily.org) 3.3 or newer (header only)
- [nlohmann/json](https://github.com/nlohmann/json) 3.10 or newer (header only;
  downloaded automatically when not installed)
- [preCICE](https://precice.org) 3, for the adapter only

On Debian/Ubuntu:

```sh
sudo apt-get install cmake libeigen3-dev nlohmann-json3-dev
```

preCICE can be installed from the Debian/Ubuntu packages released by preCICE,
via Spack, or from source: see <https://precice.org/installation-overview>.
Eigen is also a build requirement of preCICE.

## Building and testing

```sh
mkdir build && cd build
cmake .. [-DPRECICE_DIR=<preCICE installation>] [-DCMAKE_BUILD_TYPE=Debug]
make
ctest
make install          # installs precice_rbd; set -DCMAKE_INSTALL_PREFIX=...
```

- The default build type is `Release`.
- preCICE is only needed for the adapter. Without it, the library and the
  tests are still built. When `PRECICE_DIR` is given, exactly that
  installation is used, and it is required.

Tests (`ctest`):

| Test                         | What it checks                                                 |
|------------------------------|----------------------------------------------------------------|
| `exact`                      | comparison with analytical solutions, convergence order, conventions |
| `input`                      | detection of invalid input: unknown, misspelled, renamed and unused keys, wrong sizes and types |
| `rbd_2d`, `rbd_matrix`, `rbd_angles`, `rbd_radians` | regression: the examples, compared with their stored `ref_condition` |
| `coupling_2d`, `coupling_3d` | (only with preCICE) the adapter coupled to a dummy fluid, compared with a stand-alone integration |

The regression tests run `test_rbd`, which integrates the body of an input
file for 200 steps with the force `F = [1, 2, ...]` and moment
`M = [1, 2, ...]`:

```sh
test_rbd [-v] rbFile
```

It prints one line (or a table of differences on failure); `-v` prints the
state after every step. Without a `ref_condition` in the file, it prints the
final state in json, to be stored as reference. The history is written to
`output.txt`, one row per step, with the columns named in its first line:
`t dt x_i v_i angle_rad_i R_ij w_i` (angles in radians, see Conventions).

## Input

Input files are json. All quantities are in consistent units (e.g. SI).
Matrices are given row by row, `[[a, b], [c, d]]`, or as a flat square array
`[a, b, c, d]`. A minimal 3D example:

```json
{
   "rigid_body": {
      "dimension": 3,
      "mass": 1000.0,
      "I0": [[100, 0, 0],
             [0, 200, 0],
             [0, 0, 250]],
      "Kr_body": [[5000, 0, 0],
                  [0, 8000, 0],
                  [0, 0, 0]],
      "dt": 0.01,
      "initial_condition": {
         "angles_deg": [5, 0, 30]
      }
   }
}
```

`"rigid_body"`:

| Key                     | Required | Size (2D / 3D) | Meaning                                              |
|-------------------------|----------|----------------|------------------------------------------------------|
| `dimension`             | yes      |                | 2 or 3                                               |
| `mass`                  | yes      |                | mass (> 0)                                           |
| `I0`                    | yes      | 1x1 / 3x3      | inertia about the center of mass, body axes (symmetric positive definite) |
| `Ct`, `Kt`              | no       | 2x2 / 3x3      | translational damping and stiffness, world axes      |
| `Cr`, `Kr`              | no       | 1x1 / 3x3      | rotational damping and stiffness, world axes         |
| `Cr_body`, `Kr_body`    | no       | 1x1 / 3x3      | rotational damping and stiffness, body axes          |
| `dt`                    | no       |                | largest time step (default: 9999999, i.e. no limit)  |
| `max_rotation_per_step` | no       |                | largest rotation in one time step (default: 0.5 rad) |
| `initial_condition`     | no       |                | initial state, see below (default: at rest, not rotated) |

A state (`"initial_condition"`, `"ref_condition"`):

| Key          | Size (2D / 3D) | Meaning                                                  |
|--------------|----------------|----------------------------------------------------------|
| `t`          |                | time (default 0)                                         |
| `x`, `v`     | 2 / 3          | displacement and velocity of the center of mass          |
| `w`          | 1 / 3          | angular velocity, world axes                             |
| `angles_rad` | 1 / 3          | orientation as angles in radians: 2D angle, 3D `[roll, pitch, yaw]` (see Conventions) |
| `angles_deg` | 1 / 3          | as `angles_rad`, in degrees                              |
| `R`          | 2x2 / 3x3      | orientation as rotation matrix (replaced by the nearest rotation) |

Give the orientation at most once; without it, the body is not rotated.
Unknown or misspelled keys are an error, with a suggestion for likely typos.
Keys renamed in this version (`radians` -> `angles_rad`, `theta_max` ->
`max_rotation_per_step`) are reported with their new name.

### Conventions

- **Axes:** any right-handed set of world axes. The code does not assume a
  vertical direction: gravity, if needed, is part of the applied force.
  Maritime and aerospace codes usually use North-East-Down (x forward,
  y starboard, z down).
- **Body and world axes:** `R` maps body axes to world axes: a vector `X` in
  body axes is `R X` in world axes. `I0`, `Cr_body` and `Kr_body` are given in
  body axes and turn with the body (e.g. hydrodynamic damping, hydrostatic
  restoring moment); `Ct`, `Kt`, `Cr` and `Kr` act in world axes (e.g. a
  mooring line or a bearing).
- **Rotations** are positive counter-clockwise about their axis (right-hand
  rule); in 2D a single angle about z.
- **Angles (3D):** `[roll, pitch, yaw]` = `[phi, theta, psi]` in the standard
  aerospace / maritime convention (ISO, SNAME, Fossen):

      R = Rz(psi) Ry(theta) Rx(phi)

  i.e. starting from the world axes: yaw about z, then pitch about the new
  y axis, then roll about the new x axis. With North-East-Down axes this gives
  the usual signs: positive roll = starboard down, positive pitch = bow up,
  positive yaw = bow to starboard. (With z up, positive pitch is bow down.)
  The output angles (`angles_rad`, `angle_rad_i`) use the same convention, in
  radians, with pitch in [-pi/2, pi/2]; they are derived from `R` and are
  output only.
- **Rotation vector** (the springs `Kr`, `Kr_body`, and the coupling data
  `Rotations`): the axis times the angle of the rotation from the reference
  configuration. It has no order convention. Its angle is in [0, pi] (3D) or
  (-pi, pi] (2D), so it jumps when the body passes half a turn.

## Running the adapter

```sh
precice_rbd rbFile preciceConfigFile participantName meshName
```

The adapter accesses the received mesh `meshName` of the flow solver directly
(`api-access="true"` in the preCICE configuration), see `examples/coupling`.
Next to the `"rigid_body"` block, `rbFile` can contain an optional
`"coupling"` block:

```json
"coupling": {
   "center": [0, 0, 0],
   "read":   ["Forces", "Moments"],
   "write":  ["Displacements", "Velocities", "Rotations", "AngularVelocities"],
   "output": "rbd_output.txt",
   "rotation_tolerance": 1e-10
}
```

| Key                  | Default            | Meaning                                                    |
|----------------------|--------------------|------------------------------------------------------------|
| `center`             | origin             | center of mass in the reference configuration (see below)  |
| `read`               | `["Forces"]`       | data read from preCICE                                     |
| `write`              | `["Displacements"]`| data written to preCICE                                    |
| `output`             | `rbd_output.txt`   | output file with the motion of the body (see below)        |
| `rotation_tolerance` | `1e-10`            | largest allowed deviation of `R` from a rotation (see below) |

| Data                | Direction | Type (2D / 3D)  | Meaning (per vertex)                     |
|---------------------|-----------|-----------------|------------------------------------------|
| `Forces`            | read      | vector / vector | nodal force, summed to force and moment  |
| `Moments`           | read      | scalar / vector | nodal moment, summed                     |
| `Displacements`     | write     | vector / vector | rigid body displacement of the vertex    |
| `Velocities`        | write     | vector / vector | rigid body velocity of the vertex        |
| `Rotations`         | write     | scalar / vector | rotation vector of the body (jumps at half a turn, see Conventions) |
| `AngularVelocities` | write     | scalar / vector | angular velocity of the body             |

- `center` is the **center of mass** in the reference configuration (default:
  the origin). The equations of motion hold about this point and `x` is its
  displacement, so another point (e.g. a hinge) gives wrong dynamics.
- The mesh coordinates, as the flow solver defines them, are taken as the
  **reference configuration** (`R = 1`, `x = 0`), also when
  `initial_condition` starts the body rotated or displaced. The displacement
  written for a vertex at `X` (relative to `center`) is `R X - X + x`.
- By default the adapter reads `Forces` and writes `Displacements`. All listed
  data must be configured on the mesh in the preCICE configuration.
- Implicit coupling and subcycling are supported. The loads are read at the
  start and the end of each time step.
- If a time step does not converge, it is retried with half the time step (up
  to 5 times); if that fails too, the adapter stops with an error message.
- After each accepted step, the adapter checks that `R` is still a rotation.
  If `|R R^T - 1|` exceeds `rotation_tolerance`, it replaces `R` by the
  nearest rotation and prints a warning. Normally `R` stays a rotation up to
  round-off, far below the default tolerance.
- **Output:** at start-up the adapter prints the rigid body properties. The
  file `output` gets one row per accepted time step (also subcycled and halved
  steps, never rejected coupling iterations), with the columns of `test_rbd`'s
  `output.txt`, followed by the force `F_i` and the moment `M_i` at the end of
  the step (world axes) and the number of rotation iterations. The file is
  flushed after every row. At the end, the final state is written as json to
  the same name with extension `.json` (e.g. `rbd_output.json`); it can be
  used as `initial_condition` to restart a run.
- **Implicit coupling with a real flow solver** usually needs acceleration in
  the preCICE configuration (e.g. `<acceleration:IQN-ILS>`), especially for a
  light body (large added mass). The example in `examples/coupling` has none:
  it is fine for its dummy fluid only. Note that reaching `max-iterations`
  is not an error in preCICE: it moves on to the next time window with a
  warning in its log. The adapter cannot detect this, and its output file
  only shows accepted steps.

**Parallel runs:** the adapter is serial (one process). It can be coupled to a
parallel flow solver: preCICE handles the communication with all of its
processes. The cost per time step is linear in the number of coupling vertices,
plus a few small (at most 6x6) linear solves.
