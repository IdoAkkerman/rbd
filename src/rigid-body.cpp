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
#include <iostream>
#include <stdexcept>
#include <string>

#include "state.hpp"
#include "rigid-body.hpp"

//=========================================================
// Load
//=========================================================
Load::Load(int dim)
{
   const int rdim = (dim*(dim-1))/2;
   F.setZero(dim);
   M.setZero(rdim);
   B.setZero(dim, dim);
}

Load::Load(const Vector &F_, const Vector &M_) : Load(static_cast<int>(F_.size()))
{
   F = F_;
   M = M_;
}

Vector Load::Moment(const Matrix &R) const
{
   return M + Axial(B*R.transpose() - R*B.transpose());
}

//=========================================================
// Input checks
//=========================================================
namespace
{
void Require(bool ok, const std::string &msg)
{
   if (!ok) { throw std::invalid_argument("rigid_body: " + msg); }
}

std::string Size(int n) { return std::to_string(n) + "x" + std::to_string(n); }

// Read an optional n x n matrix (zero if absent)
void ReadSquare(const Json &data, const char *key, int n, Matrix &A)
{
   A.setZero(n, n);
   ReadJson(data, key, A);
   Require(A.rows() == n && A.cols() == n,
           std::string(key) + " should be " + Size(n));
   Require(A.allFinite(), std::string(key) + " is not finite");
}

// Read an optional positive number
double ReadPositive(const Json &data, const char *key, double def)
{
   const double value = data.value(key, def);
   Require(std::isfinite(value) && value > 0, std::string(key) + " should be positive");
   return value;
}
}

//=========================================================
// Defacto Constructor
//=========================================================
void RigidBody::Construct(const Json &data)
{
   CheckKeys(data, {"dimension", "mass", "Ct", "Kt", "I0", "Cr", "Cr_body", "Kr", "Kr_body",
                    "dt", "theta_max", "initial_condition"}, "rigid_body");

   // Read object data
   Require(data.contains("dimension") && data.at("dimension").is_number_integer(),
           "dimension (2 or 3) is required");
   dim = data.at("dimension").get<int>();
   Require(dim == 2 || dim == 3, "dimension should be 2 or 3");
   rdim = (dim*(dim-1))/2;

   // Translational parameters
   Require(data.contains("mass"), "mass is required");
   m = ReadPositive(data, "mass", 0.0);

   ReadSquare(data, "Ct", dim, Ct);
   ReadSquare(data, "Kt", dim, Kt);

   // Rotational parameters
   Require(data.contains("I0"), "I0 is required");
   ReadSquare(data, "I0", rdim, I0);
   Require(isSPD(I0), "I0 should be symmetric positive definite");

   // Rotational damping: in global axes (Cr) and/or in body axes (Cr_body)
   ReadSquare(data, "Cr", rdim, Cr);
   ReadSquare(data, "Cr_body", rdim, Cr_body);

   // Rotational stiffness, acting on the rotation vector
   // in global axes (Kr) and/or in body axes (Kr_body)
   hasKr = data.contains("Kr") || data.contains("Kr_body");
   ReadSquare(data, "Kr", rdim, Kr);
   ReadSquare(data, "Kr_body", rdim, Kr_body);

   // Integration parameters
   dt_max    = ReadPositive(data, "dt", 9999999.0);
   theta_max = ReadPositive(data, "theta_max", 0.5);

   // Initialize states
   state_new.Initialize(dim);
   state_old.Initialize(dim);

   if (data.contains("initial_condition"))
   {
      state_old.Read(data.at("initial_condition"), "initial_condition");
   }
   state_old.SetInertiaTensor(I0);

}

// Constructor
RigidBody::RigidBody(std::string fileName, std::string rbName)
{
   Construct(ReadJsonFile(fileName).at(rbName));
}

// Constructor
RigidBody::RigidBody(std::string fileName)
{
   Construct(ReadJsonFile(fileName));
}

// Constructor
RigidBody::RigidBody(const Json &data)
{
   Construct(data);
}

// Print
void RigidBody::Print(std::ostream &out)
{
   // Object data
   out<<"Dimension = "<<dim<<std::endl;
   out<<"Mass = "<<m<<std::endl;
   PrintMatrix(out, Ct, "Ct");
   PrintMatrix(out, Kt, "Kt");

   PrintMatrix(out, I0, "I0");
   PrintMatrix(out, Cr, "Cr");
   PrintMatrix(out, Cr_body, "Cr_body");
   PrintMatrix(out, Kr, "Kr");
   PrintMatrix(out, Kr_body, "Kr_body");
}

Matrix RigidBody::Damping(const Matrix &R) const
{
   // In 2D the rotation is about the fixed z-axis: both are the same
   if (dim == 2) { return Cr + Cr_body; }
   return Cr + R*Cr_body*R.transpose();
}

Matrix RigidBody::Stiffness(const Matrix &R) const
{
   // In 2D the rotation is about the fixed z-axis: both are the same
   if (dim == 2) { return Kr + Kr_body; }
   return Kr + R*Kr_body*R.transpose();
}

double RigidBody::GetTimeStep()
{
   return std::fmin(dt_max, theta_max/std::sqrt(state_old.w.squaredNorm() + 1e-24));
};

// Time integration routine, constant load
bool RigidBody::ComputeMotion(double dt, const Vector &F, const Vector &M,
                              int iter_max, double tol)
{
   const Load L(F, M);
   return ComputeMotion(dt, L, L, iter_max, tol);
}

// Time integration routine
bool RigidBody::ComputeMotion(double dt, const Load &L0, const Load &L1,
                              int iter_max, double tol)
{
   for (const Load *L: {&L0, &L1})
   {
      if (L->F.size() != dim || L->M.size() != rdim ||
          L->B.rows() != dim || L->B.cols() != dim)
      {
         throw std::invalid_argument("ComputeMotion: load of wrong size");
      }
   }
   if (!(dt > 0)) { throw std::invalid_argument("ComputeMotion: dt should be positive"); }

   // Start the iteration from the old state, so the result does not
   // depend on earlier calls (e.g. coupling iterations after a reload)
   state_new = state_old;
   state_new.t = state_old.t + dt;

   // Crank-Nicolson in momentum form: the load enters as impulse,
   // averaged over the time step (trapezoidal rule)
   Vector F2 = Vector::Zero(2*dim);
   F2.head(dim) = 0.5*dt*(L0.F + L1.F);

   const Matrix eye = Matrix::Identity(dim, dim);
   if (dt != dt_A)
   {
      dt_A = dt;

      const Matrix Mt = m*eye;

      // Block system for [v; x]
      Matrix A1(2*dim, 2*dim);
      A1 << Mt + 0.5*dt*Ct,  0.5*dt*Kt,
           -0.5*dt*eye,      eye;

      A0.resize(2*dim, 2*dim);
      A0 << Mt - 0.5*dt*Ct, -0.5*dt*Kt,
            0.5*dt*eye,      eye;

      A1_inv = Inverse(A1);
   }

   Vector xv0(2*dim);
   xv0 << state_old.v, state_old.x;

   Vector xv = A1_inv*(F2 + A0*xv0);
   state_new.v = xv.head(dim);
   state_new.x = xv.tail(dim);

   // Moments at the start of the time step
   const Vector rv_old = RotationVector(state_old.R);
   const Vector M_old  = L0.Moment(state_old.R);
   const Matrix C_old  = Damping(state_old.R);
   const Vector S_old  = hasKr ? Vector(Stiffness(state_old.R)*rv_old) : Vector();

   bool converged = false;
   for (iter = 0; iter < iter_max; iter++)
   {
      state_new.SetInertiaTensor(I0);
      Matrix I_inv = Inverse(state_new.I + (0.5*dt)*Damping(state_new.R));

      // Average moment over the time step (trapezoidal rule), the
      // moment at the end evaluated in the current estimate of R
      Vector M_mod = 0.5*(M_old + L1.Moment(state_new.R));
      if (hasKr)
      {
         // Spring moment -K(R) theta on the rotation vector theta
         M_mod -= 0.5*(S_old + Stiffness(state_new.R)*RotationVector(state_new.R));
      }

      state_new.w =  I_inv*((state_old.I - (0.5*dt)*C_old)*state_old.w + dt*M_mod);

      Matrix Q = Skew(0.5*(state_new.w+state_old.w));
      Matrix Qp = eye + (dt/2)*Q;
      Matrix Qm_inv = Inverse(eye - (dt/2)*Q);

      Matrix Rn= Qm_inv*Qp*state_old.R;

      double change = (state_new.R - Rn).norm();
      state_new.R =  Rn;

      if (change < tol) { converged = true; break; }
   }
   if (!converged)
   {
      std::cerr<<"Warning: rotation not converged in "<<iter_max
               <<" iterations at t = "<<state_new.t<<std::endl;
   }
   // Angles for output
   state_new.theta = GetRotation(state_new.R);
   if (verbose)
   {
      std::cout<<"iter = "<<iter<<std::endl;
      std::cout<<"dtheta = "<<dt*state_new.w.norm() <<std::endl;
   }
   return converged;
}
