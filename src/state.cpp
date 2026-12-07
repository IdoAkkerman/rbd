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

#include <cmath>
#include <stdexcept>

#include "state.hpp"

//=========================================================
// Convert the angles to a rotation matrix
//   2D: counter-clockwise angle
//   3D: Tait-Bryan angles [a, b, c], R = Rx(a) Ry(b) Rz(c)
// GetRotation(R) is the inverse of GetRotation(angles)
// (in 3D for |b| < pi/2).
//=========================================================
Matrix GetRotation(const Vector &rad)
{
   Matrix R;
   if (rad.size() == 1)
   {
      R.setZero(2,2);
      R(0,0) = cos(rad[0]);
      R(0,1) = -sin(rad[0]);
      R(1,0) = -R(0,1);
      R(1,1) = R(0,0);
   }
   else if (rad.size() == 3)
   {
      Matrix Zgamma, Ybeta, Xalpha;

      Xalpha.setZero(3,3);
      Xalpha(0,0) = 1.0;
      Xalpha(1,1) = cos(rad[0]);
      Xalpha(1,2) = -sin(rad[0]);
      Xalpha(2,1) = -Xalpha(1,2);
      Xalpha(2,2) = Xalpha(1,1);

      Ybeta.setZero(3,3);
      Ybeta(0,0) = cos(rad[1]);
      Ybeta(0,2) = sin(rad[1]);  // Flipped!!
      Ybeta(1,1) = 1.0;
      Ybeta(2,0) = -Ybeta(0,2);
      Ybeta(2,2) = Ybeta(0,0);

      Zgamma.setZero(3,3);
      Zgamma(0,0) = cos(rad[2]);
      Zgamma(0,1) = -sin(rad[2]);
      Zgamma(1,0) = -Zgamma(0,1);
      Zgamma(1,1) = Zgamma(0,0);
      Zgamma(2,2) = 1.0;

      R = Xalpha*Ybeta*Zgamma;
   }
   else
   {
      throw std::invalid_argument("GetRotation: " + std::to_string(rad.size()) +
                                  " angles given, expected 1 (2D) or 3 (3D)");
   }
   return R;
}

Vector GetRotation(const Matrix &R)
{
   int dim = R.rows();
   Vector theta((dim*(dim-1))/2);
   if (dim == 2)
   {
      theta[0] = std::atan2(R(1,0), R(0,0));
   }
   else if (dim == 3)
   {
      theta[0] = atan2(-R(1,2),R(2,2));
      theta[1] = asin(R(0,2));
      theta[2] = atan2(-R(0,1),R(0,0));
   }
   else
   {
      throw std::invalid_argument("GetRotation: matrix of size " + std::to_string(dim));
   }
   return theta;
}


//=========================================================
// Define the rigid body class
//=========================================================
State::State(int dim_)
{
   Initialize(dim_);
}

void State::Initialize(int dim_)
{
   dim = dim_;
   rdim = (dim*(dim-1))/2;
   t = 0.0;
   x.setZero(dim);
   v.setZero(dim);
   w.setZero(rdim);
   theta.setZero(rdim);
   R.setIdentity(dim, dim);
   I.setZero(dim, dim);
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
   Matrix RRt = R*R.transpose();
   double norm = (RRt - Matrix::Identity(dim, dim)).norm();
   bool ok = (norm < tol) && (std::fabs(R.determinant() - 1.0) < tol);
   if (!ok)
   {
      std::cout<<" |R R^T - 1| = " << norm<<", det(R) = "<<R.determinant()<<std::endl;
      std::cout<<" R = "; PrintMatrix(std::cout, R);
   }
   return ok;
}

bool State::Equal(const State &org, double tol) const
{
   if (dim != org.dim)
   {
      throw std::invalid_argument("State::Equal: states differ in dimension");
   }
   double dt = t - org.t;
   Vector dx = x - org.x;
   Vector dv = v - org.v;
   Vector dtheta = theta - org.theta;
   Matrix dR = R - org.R;
   Vector dw = w - org.w;

   // Squared norms, as on main
   bool check = (std::fabs(dt) < tol) &&
                (dx.squaredNorm() < tol) &&
                (dv.squaredNorm() < tol) &&
                (dtheta.squaredNorm() < tol) &&
                (dR.squaredNorm() < tol) &&
                (dw.squaredNorm() < tol);

   if (!check)
   {
      std::cout<<"dt = "<<dt<<std::endl;
      PrintVector(std::cout, dx, "dx");
      PrintVector(std::cout, dv, "dv");
      PrintVector(std::cout, dtheta, "dtheta");
      PrintMatrix(std::cout, dR, "dR");
      PrintVector(std::cout, dw, "dw");
   }

   return check;
}

bool State::Read(std::string fileName, std::string stateName)
{
   Json data = ReadJsonFile(fileName);
   if (!data.contains(stateName))
   {
      std::cout<<"Could not find "<<stateName<<" in file "<<fileName<<"\n";
      return false;
   } 
   Read(data.at(stateName), stateName);
   return true;
}

void State::Read(const Json &data, const std::string &context)
{
   CheckKeys(data, {"t", "x", "v", "w", "angles_deg", "radians", "R"}, context);

   // The rotation can be specified in one way only
   const int nRotations = data.contains("angles_deg") + data.contains("radians") +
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
   t = data.value("t", 0.0);
   if (!std::isfinite(t)) { throw std::invalid_argument("\"" + context + "/t\" is not finite"); }

   // Displacement
   ReadJson(data, "x", x);
   checkSize("x", x.size(), dim);

   // Velocity
   ReadJson(data, "v", v);
   checkSize("v", v.size(), dim);

   // Angular Velocity
   ReadJson(data, "w", w);
   checkSize("w", w.size(), rdim);

   // Rotation matrix
   if (data.contains("angles_deg"))
   {
      ReadJson(data,"angles_deg",theta);
      checkSize("angles_deg", theta.size(), rdim);
      theta *= M_PI/180;

      R = GetRotation(theta);
   }
   else if (data.contains("radians"))
   {
      ReadJson(data,"radians", theta);
      checkSize("radians", theta.size(), rdim);
      R = GetRotation(theta);
   }
   else if (data.contains("R"))
   {
      ReadJson(data,"R", R);
      checkSize("R", R.rows(), dim);
      checkSize("R", R.cols(), dim);
      if (!CheckRotation(1e-6))
      {
         throw std::invalid_argument("\"" + context + "/R\" is not a rotation matrix");
      }
      theta = GetRotation(R);
   }
   else
   {
      theta.setZero(rdim);
      R.setIdentity(dim, dim);
   }
}

void State::PrettyPrint(std::ostream &out) const
{
   out<<"t = "<<t<<std::endl;
   PrintVector(out, x, "x");
   PrintVector(out, v, "v");

   PrintVector(out, theta, "theta");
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

   for (int i = 0; i < rdim; i++)  { out<<ii++<<":theta_"<<i<<" "; }
   for (int i = 0; i < dim; i++)
   {
      for (int j = 0; j < dim; j++) { out<<ii++<<":R_"<<i<<j<<" "; }
   }
   for (int i = 0; i < rdim; i++)   { out<<ii++<<":w_"<<i<<" "; }
   out<<std::endl;
}

void State::Print(double dt, std::ostream &out) const
{
   out<<t<<" "<<dt;
   for (int i = 0; i < dim; i++) { out<<" "<<x[i]; }
   for (int i = 0; i < dim; i++) { out<<" "<<v[i]; }

   for (int i = 0; i < rdim; i++)  { out<<" "<<theta[i]; }
   for (int i = 0; i < dim; i++)
   {
      for (int j = 0; j < dim; j++) { out<<" "<<R(i,j); }
   }
   for (int i = 0; i < rdim; i++)  { out<<" "<<w[i]; }
   out<<std::endl;
}

