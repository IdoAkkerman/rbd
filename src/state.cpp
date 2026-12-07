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

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "state.hpp"

namespace rbd
{

//=========================================================
// Convert angles to a rotation matrix R (body -> world: a vector
// X in body axes is R X in world axes). Rotations are active:
// a positive angle turns counter-clockwise about the axis.
//
//   2D: [angle] about z
//   3D: [roll, pitch, yaw] = [phi, theta, psi], the standard
//       aerospace / maritime convention (ISO, SNAME, Fossen):
//          R = Rz(psi) Ry(theta) Rx(phi)
//       i.e. starting from the world axes: yaw about z, then pitch
//       about the new y axis, then roll about the newest x axis.
//
// AnglesFromRotation(R) is the inverse of RotationFromAngles, with
// roll and yaw in (-pi, pi] and pitch in [-pi/2, pi/2].
//=========================================================
Matrix RotationFromAngles(const Vector &angles)
{
   Matrix R;
   if (angles.size() == 1)
   {
      R.setZero(2,2);
      R(0,0) = std::cos(angles[0]);
      R(0,1) = -std::sin(angles[0]);
      R(1,0) = -R(0,1);
      R(1,1) = R(0,0);
   }
   else if (angles.size() == 3)
   {
      const double roll = angles[0], pitch = angles[1], yaw = angles[2];
      R = (Eigen::AngleAxisd(yaw,   Eigen::Vector3d::UnitZ()) *
           Eigen::AngleAxisd(pitch, Eigen::Vector3d::UnitY()) *
           Eigen::AngleAxisd(roll,  Eigen::Vector3d::UnitX())).toRotationMatrix();
   }
   else
   {
      throw std::invalid_argument("RotationFromAngles: " + std::to_string(angles.size()) +
                                  " angles given, expected 1 (2D) or 3 (3D)");
   }
   return R;
}

Vector AnglesFromRotation(const Matrix &R)
{
   int dim = R.rows();
   Vector angles((dim*(dim-1))/2);
   if (dim == 2)
   {
      angles[0] = std::atan2(R(1,0), R(0,0));
   }
   else if (dim == 3)
   {
      // R = Rz(psi) Ry(theta) Rx(phi):
      //   R(2,0) = -sin(theta),  R(2,1) / R(2,2) = tan(phi),  R(1,0) / R(0,0) = tan(psi)
      // Clamp: rounding can push |R(2,0)| just above 1 at 90 degrees pitch
      angles[0] = std::atan2(R(2,1), R(2,2));
      angles[1] = -std::asin(std::clamp(R(2,0), -1.0, 1.0));
      angles[2] = std::atan2(R(1,0), R(0,0));
   }
   else
   {
      throw std::invalid_argument("AnglesFromRotation: matrix of size " + std::to_string(dim));
   }
   return angles;
}


//=========================================================
// State
//=========================================================
State::State(int dim_)
{
   Initialize(dim_);
}

void State::Initialize(int dimension)
{
   dim = dimension;
   rdim = (dim*(dim-1))/2;
   t = 0.0;
   x.setZero(dim);
   v.setZero(dim);
   w.setZero(rdim);
   angles.setZero(rdim);
   R.setIdentity(dim, dim);
   I.setZero(rdim, rdim);
}

void State::SetInertiaTensor(const Matrix &I0)
{
   if (I0.rows() != rdim || I0.cols() != rdim)
   {
      throw std::invalid_argument("SetInertiaTensor: I0 should be " +
                                  std::to_string(rdim) + "x" + std::to_string(rdim));
   }
   I = (dim == 2) ? I0 : Matrix(R*I0*R.transpose());
}

bool State::CheckRotation(double tol) const
{
   // R R^T = 1 and det(R) = +1
   const double norm = (R*R.transpose() - Matrix::Identity(dim, dim)).norm();
   return (norm < tol) && (std::fabs(R.determinant() - 1.0) < tol);
}

StateDifference Difference(const State &a, const State &b)
{
   if (a.dim != b.dim)
   {
      throw std::invalid_argument("Difference: states differ in dimension");
   }
   StateDifference d;
   d.t = std::fabs(a.t - b.t);
   d.x = (a.x - b.x).norm();
   d.v = (a.v - b.v).norm();
   d.w = (a.w - b.w).norm();
   d.angle = RotationVector(a.R.transpose()*b.R).norm();
   return d;
}

bool State::ReadFile(const std::string &fileName, const std::string &block)
{
   const Json data = ReadJsonFile(fileName);
   if (!data.contains(block)) { return false; }
   Read(data.at(block), block);
   return true;
}

void State::Read(const Json &data, const std::string &context)
{
   CheckKeys(data, {"t", "x", "v", "w", "angles_deg", "angles_rad", "R"}, context,
             {{"radians", "angles_rad"}});

   // The rotation can be specified in one way only
   const int nRotations = data.contains("angles_deg") + data.contains("angles_rad") +
                          data.contains("R");
   if (nRotations > 1)
   {
      throw std::invalid_argument("\"" + context + "\" specifies the rotation more "
                                  "than once: use one of angles_deg, radians, R");
   }

   // Size checks with a clear message
   auto checkSize = [&](const char *key, Eigen::Index size, Eigen::Index expected)
   {
      if (size != expected)
      {
         throw std::invalid_argument("\"" + context + "/" + key + "\" has " +
                                     std::to_string(size) + " components, expected " +
                                     std::to_string(expected));
      }
   };

   // Read state data -- zero if not defined
   t = 0.0;
   ReadOptional(data, "t", t, context);
   if (!std::isfinite(t)) { throw std::invalid_argument("\"" + context + "/t\" is not finite"); }

   // Displacement
   ReadOptional(data, "x", x, context);
   checkSize("x", x.size(), dim);

   // Velocity
   ReadOptional(data, "v", v, context);
   checkSize("v", v.size(), dim);

   // Angular Velocity
   ReadOptional(data, "w", w, context);
   checkSize("w", w.size(), rdim);

   // Rotation matrix
   if (data.contains("angles_deg"))
   {
      ReadOptional(data, "angles_deg", angles, context);
      checkSize("angles_deg", angles.size(), rdim);
      angles *= EIGEN_PI/180;

      R = RotationFromAngles(angles);
   }
   else if (data.contains("angles_rad"))
   {
      ReadOptional(data, "angles_rad", angles, context);
      checkSize("angles_rad", angles.size(), rdim);
      R = RotationFromAngles(angles);
   }
   else if (data.contains("R"))
   {
      ReadOptional(data, "R", R, context);
      checkSize("R", R.rows(), dim);
      checkSize("R", R.cols(), dim);

      // Accept a rotation given with limited precision, and replace it by
      // the nearest rotation, so the simulation starts orthonormal
      const double error = (R.transpose()*R - Matrix::Identity(dim, dim)).norm();
      if (!(error < 1e-4) || !(R.determinant() > 0))
      {
         throw std::invalid_argument("\"" + context + "/R\" is not a rotation matrix (|R^T R - 1| = " +
                                     std::to_string(error) + ", det(R) = " +
                                     std::to_string(R.determinant()) + ")");
      }
      R = NearestRotation(R);
      angles = AnglesFromRotation(R);
   }
   else
   {
      angles.setZero(rdim);
      R.setIdentity(dim, dim);
   }
}

void State::PrettyPrint(std::ostream &out) const
{
   out<<"t = "<<t<<std::endl;
   PrintVector(out, x, "x");
   PrintVector(out, v, "v");

   PrintVector(out, angles, "angles");
   PrintMatrix(out, R, "R");
   PrintVector(out, w, "w");
}

void State::PrintJson(std::ostream &out) const
{
   Json jv;
   jv["t"] = t;
   jv["x"] = x;
   jv["v"] = v;
   jv["R"] = R;
   jv["w"] = w;

   // dump() writes doubles with round-trip precision
   out<<jv.dump(3)<<std::endl;
}

void State::PrintHeader( std::ostream &out) const
{
   int ii = 0;
   out<<"#"<<ii++<<":t "<<ii++<<":dt ";
   for (int i = 0; i < dim; i++)  { out<<ii++<<":x_"<<i<<" "; }
   for (int i = 0; i < dim; i++)  { out<<ii++<<":v_"<<i<<" "; }

   for (int i = 0; i < rdim; i++)  { out<<ii++<<":angle_"<<i<<" "; }
   for (int i = 0; i < dim; i++)
   {
      for (int j = 0; j < dim; j++) { out<<ii++<<":R_"<<i<<j<<" "; }
   }
   for (int i = 0; i < rdim; i++)   { out<<ii++<<":w_"<<i<<" "; }
   out<<std::endl;
}

void State::PrintRow(std::ostream &out, double dt) const
{
   out<<t<<" "<<dt;
   for (int i = 0; i < dim; i++) { out<<" "<<x[i]; }
   for (int i = 0; i < dim; i++) { out<<" "<<v[i]; }

   for (int i = 0; i < rdim; i++)  { out<<" "<<angles[i]; }
   for (int i = 0; i < dim; i++)
   {
      for (int j = 0; j < dim; j++) { out<<" "<<R(i,j); }
   }
   for (int i = 0; i < rdim; i++)  { out<<" "<<w[i]; }
   out<<std::endl;
}

} // namespace rbd
