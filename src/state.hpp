/*
* RBD: rigid body dynamics adapter for preCICE
* Copyright (C) 2025  I.Akkerman@tudelft.nl
*
* This program is free software: you can redistribute it and/or modify
* it under the terms of the GNU General Public License as published by
* the Free Software Foundation, either version 3 of the License, or
* (at your option) any later version.
*
* This program is distributed in the hope that it will be useful,
* but WITHOUT ANY WARRANTY; without even the implied warranty of
* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
* GNU General Public License for more details.
*
* You should have received a copy of the GNU General Public License
* along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/
#ifndef RBD_STATE_HPP
#define RBD_STATE_HPP

#include <iostream>
#include <string>

#include "io.hpp"

namespace rbd
{

//=========================================================
// Conversion between angles and the rotation matrix R
// (convention: see state.cpp and the README)
//   2D: [angle]               counter-clockwise about z
//   3D: [roll, pitch, yaw]    R = Rz(yaw) Ry(pitch) Rx(roll)
//=========================================================
Matrix RotationFromAngles(const Vector &angles);
Vector AnglesFromRotation(const Matrix &R);

//=========================================================
// State of a rigid body at one instant in time. All vectors are in
// world axes. In 2D, rdim = 1 and w, angles, I have one component.
//=========================================================
class State
{
public:
   int dim = 0;        // Spatial dimension: 2 or 3
   int rdim = 0;       // Rotational dimension: 1 (2D) or 3 (3D)
   double t = 0.0;     // Time
   Vector x, v;        // Displacement and velocity of the center of mass
   Matrix R;           // Rotation matrix, body -> world axes (dim x dim)
   Vector angles;      // Angles of R, for output only (see AnglesFromRotation)
   Vector w;           // Angular velocity
   Matrix I;           // Inertia in the current configuration: R I0 R^T

   State() = default;
   explicit State(int dim_);

   // At rest at the origin, not rotated, for the given dimension
   void Initialize(int dimension);
   // Set I from the inertia in body axes I0, for the current R
   void SetInertiaTensor(const Matrix &I0);
   // R orthogonal and det(R) = 1, within tol
   bool CheckRotation(double tol = 1e-12) const;

   // Read the state from the json object `data`; `context` names it in
   // error messages
   void Read(const Json &data, const std::string &context = "state");
   // Read the state from the block `block` of a json file; returns false
   // if the file has no such block
   bool ReadFile(const std::string &fileName, const std::string &block);

   // A string would silently convert to a json *string* value: use ReadFile
   void Read(const char *, const std::string & = "") = delete;
   void Read(const std::string &, const std::string & = "") = delete;

   // Output: readable, as json (a state block for an input file), and
   // as one row of a table (the column names are given by PrintHeader)
   void PrettyPrint(std::ostream &out = std::cout) const;
   void PrintJson(std::ostream &out = std::cout) const;
   void PrintHeader(std::ostream &out) const;
   void PrintRow(std::ostream &out, double dt) const;
};

//=========================================================
// Difference between two states, per quantity (absolute, in the
// units of the quantity). The rotation is compared by the angle
// of the rotation from a.R to b.R, |RotationVector(a.R^T b.R)|:
// a physical measure without the singularities of Euler angles.
// Throws if the states differ in dimension.
//=========================================================
struct StateDifference
{
   double t, x, v, w, angle;
};

StateDifference Difference(const State &a, const State &b);

} // namespace rbd

#endif
