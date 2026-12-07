# rbd - Rigid body dynamics adaptor for precice




## Installation

cmake <SOURCE_DIR> [-DPRECICE_DIR=<PRECICE_DIR>] [-DCMAKE_BUILD_TYPE=Debug]

The default build type is Release. preCICE is only needed for the adapter
`precice_rbd`: without it, the library and the tests are still built. When
`PRECICE_DIR` is given, that preCICE installation is required.


### Precice 

Install via Spack 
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

## Input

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

`center` is the centre of rotation in the reference configuration. Default:
read `Forces`, write `Displacements`. All listed data must be configured on the
mesh in the preCICE configuration.


