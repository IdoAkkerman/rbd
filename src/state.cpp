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

#include <assert.h>
#include <cmath>
#include <fstream>

#include "state.hpp"

//=========================================================
// Convert the angles to a rotation matrix
// Using the Tait-Bryan version of the Euler-angels
// Specifically the nautical or Cardan angles
//=========================================================
Matrix GetRotation(const Vector &rad)
{
   Matrix R;
   if (rad.size() == 1)
   {
      Resize(2,R);
      R(0,0) = cos(rad[0]);
      R(0,1) = -sin(rad[0]);
      R(1,0) = -R(0,1);
      R(1,1) = R(0,0);
   }
   else if (rad.size() == 3)
   {
      Matrix Zgamma, Ybeta, Xalpha;

      Resize(3, Xalpha);
      Xalpha(0,0) = 1.0;
      Xalpha(1,1) = cos(rad[0]);
      Xalpha(1,2) = -sin(rad[0]);
      Xalpha(2,1) = -Xalpha(1,2);
      Xalpha(2,2) = Xalpha(1,1);

      Resize(3, Ybeta );
      Ybeta(0,0) = cos(rad[1]);
      Ybeta(0,2) = sin(rad[1]);  // Flipped!!
      Ybeta(1,1) = 1.0;
      Ybeta(2,0) = -Ybeta(0,2);
      Ybeta(2,2) = Ybeta(0,0);

      Resize(3, Zgamma);
      Zgamma(0,0) = cos(rad[2]);
      Zgamma(0,1) = -sin(rad[2]);
      Zgamma(1,0) = -Zgamma(0,1);
      Zgamma(1,1) = Zgamma(0,0);
      Zgamma(2,2) = 1.0;

      R = Xalpha*Ybeta*Zgamma;
   }
   else
   {
      std::cout<<"Wrong number of angles specified";
      abort();
   }
   return R;
}

Vector GetRotation(const Matrix &R)
{
   int dim = R.size1();
   Vector theta((dim*(dim-1))/2);
   if (dim == 2)
   {
      theta[0] = atan(-R(1,0)/R(1,1));
   }
   else if (dim == 3)
   {
      theta[0] = atan2(-R(1,2),R(2,2));
      theta[1] = asin(R(0,2));
      theta[2] = atan2(-R(0,1),R(0,0));
      if (fabs(theta[1]) > 1.5) { std::cout<<" "<<std::endl; }
   }
   else
   {
      abort();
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

State::State(const State &org)
{
   dim = org.dim;
   rdim = org.rdim;
   t = org.t;
   x = org.x;
   v = org.v;
   theta = org.theta;
   R = org.R;
   w = org.w;
   I = org.I;
}

void State::Initialize(int dim_)
{
   dim = dim_;
   rdim = (dim*(dim-1))/2;
   t = 0.0;
   Resize(dim, x);
   Resize(dim, v);
   Resize(rdim, w);
   Resize(rdim, theta);
   Identity(dim, R);
   Resize(dim, I);
}

void State::SetInertiaTensor(Matrix &I0)
{
   assert(I0.size1() == rdim);

   if (dim == 2)
   {
      I = I0;
   }
   else if (dim == 3)
   {
      I = R*I0*trans(R);
   }
   else
   {
      abort();
   }
}

void State::CheckRotation(double tol) const
{
   // Check rotation matrix
   Matrix id = R*trans(R);
   for (int i = 0; id.size1(); i++)
   {
      id(i,i) -= 1.0;
   }
   double Norm = FNorm(id);
   if (Norm > tol)
   {
      std::cout<<" Norm = " << Norm<<std::endl;
      std::cout<<" R = "; PrintMatrix(std::cout, R);
      Matrix id = R*trans(R);
      std::cout<<" R*R^t = "; PrintMatrix(std::cout, id);
   }
   assert(Norm < tol);
}

bool State::Equal(const State &org, double tol) const
{
   assert(dim == org.dim);
   assert(rdim == org.rdim);
   double dt = t - org.t;
   Vector dx = x - org.x;
   Vector dv = v - org.v;
   Vector dtheta = theta - org.theta;
   Matrix dR = R - org.R;
   Vector dw = w - org.w;

   bool check = (fabs(dt) < tol) &&
                (Norm(dx) < tol) &&
                (Norm(dv) < tol) &&
                (Norm(dtheta) < tol) &&
                (FNorm(dR) < tol) &&
                (Norm(dw) < tol);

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
   std::ifstream file(fileName.c_str(), std::ifstream::binary);
   if (!file)
   {
      std::cout<<"File "<<fileName<<" could not be opened!\n";
      return false;
   }

   std::string  input(std::istreambuf_iterator<char>(file), {});
   JsonValue data = boost::json::parse(input);
   if (!data.as_object().if_contains(stateName))
   {
      std::cout<<"Could not find "<<stateName<<" in file "<<fileName<<"\n";
      return false;
   } 
   Read(data.at(stateName));
   return true;
}

void State::Read(JsonValue &data)
{
   // Read state data -- zero if not defined
   t = data.at("t").as_double();

   // Displacement
   ReadJson(data, "x", x);

   // Velocity
   ReadJson(data, "v", v);

   // Angular Velocity
   ReadJson(data, "w", w);

   // Rotation matrix
   if (data.as_object().if_contains("angles_deg"))
   {
      ReadJson(data,"angles_deg",theta);
      assert(theta.size() == rdim);
      for (double &d: theta)
      {
         d *= M_PI/180;
      }

      R = GetRotation(theta);
   }
   else if (data.as_object().if_contains("radians"))
   {
      ReadJson(data,"radians", theta);
      assert(theta.size()  == rdim);
      R = GetRotation(theta);
   }
   else if (data.as_object().if_contains("R"))
   {
      ReadJson(data,"R", R);
      assert(R.size1() == dim);
      theta = GetRotation(R);
   }
   else
   {
      Resize(dim, theta);
      Identity(dim, R);
   }

   // Rotation angles
   ReadJson(data, "theta", theta);
};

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
   JsonValue jv;
  /* TBD  jv["t"] = t;

   //  Json::json j;// = x;

   jv["x"] = to_json(x);
   jv["v"] = to_json(v);

   jv["theta"] = to_json(theta);
   jv["R"] = to_json(R);
   jv["w"] = to_json(w);*/

   out<<jv<<std::endl;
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

