# rbd - Rigid body dynamics adaptor for precice




## Installation

cmake <SOURCE_DIR> [-DPRECICE_DIR=<PRECICE_DIR>] [-DCMAKE_BUILD_TYPE=Debug]

The default build type is Release. preCICE is only needed for the adapter
`precice_rbd`: without it, the library and the tests are still built. When
`PRECICE_DIR` is given, that preCICE installation is required.


### preCICE

Version 3 is needed. Install it from the Debian/Ubuntu packages released by
preCICE, via Spack, or from source: see
https://precice.org/installation-overview

### Eigen and nlohmann/json (header only)

sudo apt-get install libeigen3-dev nlohmann-json3-dev

Eigen is also a build requirement of preCICE. If nlohmann/json is not
installed, CMake downloads it automatically (FetchContent).

## Testing

make && ctest

- `exact`: comparison with analytical solutions
- `input`: detection of unknown, misspelled and unused input keys
- `rbd_*`: the examples, compared with their stored `ref_condition`
- `coupling_2d`, `coupling_3d` (only when preCICE is found): the adapter
  coupled to a dummy fluid participant, compared with a stand-alone
  integration. `examples/coupling` doubles as an example of a coupled setup.

## Input

All quantities are in consistent units (e.g. SI). Matrices are given row by
row, `[[a, b], [c, d]]`, or as a flat square array `[a, b, c, d]`.

`"rigid_body"`:

| Key                 | Required | Size (2D / 3D) | Meaning                                         |
|---------------------|----------|----------------|-------------------------------------------------|
| `dimension`         | yes      |                | 2 or 3                                          |
| `mass`              | yes      |                | mass (> 0)                                      |
| `I0`                | yes      | 1x1 / 3x3      | inertia about the centre of mass, body axes (SPD) |
| `Ct`, `Kt`          | no       | 2x2 / 3x3      | translational damping and stiffness             |
| `Cr`, `Kr`          | no       | 1x1 / 3x3      | rotational damping and stiffness, global axes   |
| `Cr_body`, `Kr_body`| no       | 1x1 / 3x3      | rotational damping and stiffness, body axes     |
| `dt`                | no       |                | maximum time step (default: no limit)           |
| `theta_max`         | no       |                | maximum rotation per time step (default 0.5 rad) |
| `initial_condition` | no       |                | initial state, see below (default: at rest)     |

A state (`"initial_condition"`, `"ref_condition"`):

| Key          | Size (2D / 3D) | Meaning                                              |
|--------------|----------------|------------------------------------------------------|
| `t`          |                | time (default 0)                                     |
| `x`, `v`     | 2 / 3          | displacement and velocity of the centre of mass      |
| `w`          | 1 / 3          | angular velocity (global axes)                       |
| `radians`    | 1 / 3          | rotation: 2D angle, 3D [roll, pitch, yaw] (see below) |
| `angles_deg` | 1 / 3          | as `radians`, in degrees                             |
| `R`          | 2x2 / 3x3      | rotation matrix (replaced by the nearest rotation)   |

Positive angles and moments are counter-clockwise (right-handed). Give the
rotation at most once; without it the body is not rotated.

### Conventions

- **Axes:** any right-handed set of axes. The code does not assume a vertical
  direction; gravity, if needed, is part of the applied force. Maritime and
  aerospace codes usually use North-East-Down (x forward, y starboard, z down).
- **Rotation matrix:** `R` maps body axes to world axes: a vector `X` in body
  axes is `R X` in world axes. `I0`, `Cr_body` and `Kr_body` are given in body
  axes.
- **Angles (3D):** `[roll, pitch, yaw]` = `[phi, theta, psi]` in the standard
  aerospace / maritime convention (ISO, SNAME, Fossen):

      R = Rz(psi) Ry(theta) Rx(phi)

  i.e. starting from the world axes: yaw about z, then pitch about the new y
  axis, then roll about the new x axis. All rotations are positive
  counter-clockwise about their axis (right-hand rule). With North-East-Down
  axes this gives the usual signs: positive roll = starboard down, positive
  pitch = bow up, positive yaw = bow to starboard. (With z up, positive pitch
  is bow down.) The output angles `theta` use the same convention, with pitch
  in [-90, 90] degrees.
- **2D:** a single angle about z, positive counter-clockwise.
- **Rotation vector** (data `Rotations`, and the springs `Kr`, `Kr_body`): axis
  times angle of the rotation from the reference configuration, which has no
  order convention.

Matrices in `"rigid_body"` act in global axes (`Ct`, `Kt`, `Cr`, `Kr`), except
the inertia `I0`, the rotational damping `Cr_body` and the rotational stiffness
`Kr_body`, which are given in body axes and turn with the body (e.g.
hydrodynamic damping, hydrostatic restoring moment). Global and body versions
may be combined: the total damping is `Cr + R Cr_body R^T`, the total
stiffness `Kr + R Kr_body R^T`. Rotational springs act on the rotation vector
(axis times angle) relative to the reference configuration.

Unknown or misspelled keys are an error (with a suggestion for likely typos),
as is specifying the rotation of a state more than once. The `theta` angles in
the output are derived from `R` and are not an input.

## Running

precice_rbd rbFile configFile solverName meshName

The adapter accesses the received mesh `meshName` directly (`api-access="true"`
in the preCICE configuration). Next to the `"rigid_body"` block, `rbFile` can
contain an optional `"coupling"` block:

    "coupling": {
      "center": [0, 0, 0],
      "read":   ["Forces", "Moments"],
      "write":  ["Displacements", "Velocities", "Rotations", "AngularVelocities"]
    }

| Data              | Direction | Type (2D / 3D)  | Meaning (per vertex)                 |
|-------------------|-----------|-----------------|--------------------------------------|
| Forces            | read      | vector / vector | nodal force, summed to force and moment |
| Moments           | read      | scalar / vector | nodal moment, summed                 |
| Displacements     | write     | vector / vector | rigid body displacement of the vertex |
| Velocities        | write     | vector / vector | rigid body velocity of the vertex    |
| Rotations         | write     | scalar / vector | rotation vector of the body          |
| AngularVelocities | write     | scalar / vector | angular velocity of the body         |

`center` is the **centre of mass** in the reference configuration (default:
the origin). The equations of motion hold about this point and `x` is its
displacement, so another point (e.g. a hinge) gives wrong dynamics. Default:
read `Forces`, write `Displacements`. All listed data must be configured on the
mesh in the preCICE configuration.


