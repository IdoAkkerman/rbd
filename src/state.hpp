/*
* RBD Rigid body dynamics adaptor for precice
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

Matrix GetRotation(const Vector &rad);
Vector GetRotation(const Matrix &R);

//=========================================================
// State of a rigid body at one instant in time
//=========================================================
class State
{
public:
   int dim = 0, rdim = 0;
   double t = 0.0;
   Vector x,v;     // Displacement & Velocity;
   Matrix R;       // Rotation matrix
   Vector theta;   // Rotation angles, derived from R (see GetRotation)
   Vector w;       // Angular velocity
   Matrix I;       // Inertia tensor in the current configuration (rdim x rdim)

   State() = default;
   explicit State(int dim);

   void Initialize(int dim_);
   void SetInertiaTensor(const Matrix &I0);
   bool CheckRotation(double tol = 1e-12) const;   // R orthogonal, det(R) = 1

   // Read the state from the json object `data`; `context` names it in
   // error messages
   void Read(const Json &data, const std::string &context = "state");
   // Read the state from the block `block` of a json file; returns false
   // if the file has no such block
   bool ReadFile(const std::string &fileName, const std::string &block);

   // A string would silently convert to a json *string* value: use ReadFile
   void Read(const char *, const std::string & = "") = delete;
   void Read(const std::string &, const std::string & = "") = delete;

   void PrettyPrint(std::ostream &out = std::cout) const;
   void PrintJson(std::ostream &out = std::cout) const;
   void PrintHeader(std::ostream &out) const;
   void Print(double dt, std::ostream &out) const;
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

#endif
