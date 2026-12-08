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

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

#include "state.hpp"
#include "rigid_body.hpp"

namespace rbd
{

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

Load Load::FromPointForces(const Matrix &forces, const Matrix &arms)
{
   const auto dim = forces.cols();
   if ((dim != 2 && dim != 3) || arms.cols() != dim || arms.rows() != forces.rows())
   {
      throw std::invalid_argument("Load::FromPointForces: forces (" +
                                  std::to_string(forces.rows()) + "x" + std::to_string(dim) +
                                  ") and arms (" + std::to_string(arms.rows()) + "x" +
                                  std::to_string(arms.cols()) + ") should both be n x 2 or n x 3");
   }
   Load L(static_cast<int>(dim));
   L.F = forces.colwise().sum().transpose();   // sum_i f_i
   L.B = forces.transpose()*arms;              // sum_i f_i X_i^T
   return L;
}

Vector Load::TotalMoment(const Matrix &R) const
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

// Read an optional n x n matrix (zero if absent)
void ReadOptionalSquareMatrix(const Json &data, const char *key, int n, Matrix &A)
{
   A.setZero(n, n);
   ReadOptional(data, key, A, "rigid_body");
   Require(A.rows() == n && A.cols() == n,
           std::string(key) + " should be " + std::to_string(n) + "x" + std::to_string(n));
   Require(A.allFinite(), std::string(key) + " is not finite");
}

// Read an optional positive number
double ReadOptionalPositiveDouble(const Json &data, const char *key, double def)
{
   double value = def;
   ReadOptional(data, key, value, "rigid_body");
   Require(std::isfinite(value) && value > 0, std::string(key) + " should be positive");
   return value;
}

// The json object `block` of the file `fileName`
Json ReadBlock(const std::string &fileName, const std::string &block)
{
   const Json input = ReadJsonFile(fileName);
   if (!input.contains(block))
   {
      throw std::invalid_argument("no \"" + block + "\" in file " + fileName);
   }
   return input.at(block);
}
}

//=========================================================
// Constructors
//=========================================================
RigidBody::RigidBody(const Json &data)
{
   CheckKeys(data, {"dimension", "mass", "Ct", "Kt", "I0", "Cr", "Cr_body", "Kr", "Kr_body",
                    "dt", "max_rotation_per_step", "initial_condition"}, "rigid_body",
             {{"theta_max", "max_rotation_per_step"}});

   // Read object data
   Require(data.contains("dimension") && data.at("dimension").is_number_integer(),
           "dimension (2 or 3) is required");
   dim = data.at("dimension").get<int>();
   Require(dim == 2 || dim == 3, "dimension should be 2 or 3");
   rdim = (dim*(dim-1))/2;

   // Translational parameters
   Require(data.contains("mass"), "mass is required");
   m = ReadOptionalPositiveDouble(data, "mass", 0.0);

   ReadOptionalSquareMatrix(data, "Ct", dim, Ct);
   ReadOptionalSquareMatrix(data, "Kt", dim, Kt);

   // Rotational parameters
   Require(data.contains("I0"), "I0 is required");
   ReadOptionalSquareMatrix(data, "I0", rdim, I0);
   Require(IsSPD(I0), "I0 should be symmetric positive definite");
   I0 = 0.5*(I0 + I0.transpose());   // Remove rounding asymmetry

   // Rotational damping: in world axes (Cr) and/or in body axes (Cr_body)
   ReadOptionalSquareMatrix(data, "Cr", rdim, Cr);
   ReadOptionalSquareMatrix(data, "Cr_body", rdim, Cr_body);

   // Rotational stiffness, acting on the rotation vector
   // in world axes (Kr) and/or in body axes (Kr_body)
   hasRotationalStiffness = data.contains("Kr") || data.contains("Kr_body");
   ReadOptionalSquareMatrix(data, "Kr", rdim, Kr);
   ReadOptionalSquareMatrix(data, "Kr_body", rdim, Kr_body);

   // Integration parameters
   dt_max    = ReadOptionalPositiveDouble(data, "dt", 9999999.0);
   maxRotationPerStep = ReadOptionalPositiveDouble(data, "max_rotation_per_step", 0.5);

   // Initialize states
   state_new.Initialize(dim);
   state_old.Initialize(dim);

   if (data.contains("initial_condition"))
   {
      state_old.Read(data.at("initial_condition"), "initial_condition");
   }
}

RigidBody::RigidBody(const std::string &fileName, const std::string &block)
   : RigidBody(ReadBlock(fileName, block))
{
}

// Print
void RigidBody::Print(std::ostream &out) const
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

   // Integration parameters
   out<<"dt = "<<dt_max<<std::endl;
   out<<"max_rotation_per_step = "<<maxRotationPerStep<<std::endl;
}

Matrix RigidBody::Inertia(const Matrix &R) const
{
   // In 2D the rotation is about the fixed z-axis: I = I0
   if (dim == 2) { return I0; }
   return R*I0*R.transpose();
}

Matrix RigidBody::RotationalDamping(const Matrix &R) const
{
   // In 2D the rotation is about the fixed z-axis: both are the same
   if (dim == 2) { return Cr + Cr_body; }
   return Cr + R*Cr_body*R.transpose();
}

Matrix RigidBody::RotationalStiffness(const Matrix &R) const
{
   // In 2D the rotation is about the fixed z-axis: both are the same
   if (dim == 2) { return Kr + Kr_body; }
   return Kr + R*Kr_body*R.transpose();
}

// Largest time step: dt_max, and at most maxRotationPerStep rotation per step
double RigidBody::MaxTimeStep() const
{
   return std::fmin(dt_max, maxRotationPerStep/std::sqrt(state_old.w.squaredNorm() + 1e-24));
}

// Time integration routine, constant load
IterationInfo RigidBody::ComputeMotion(double dt, const Vector &F, const Vector &M,
                                  int maxIterations, double tol)
{
   const Load L(F, M);
   return ComputeMotion(dt, L, L, maxIterations, tol);
}

// Time integration routine
IterationInfo RigidBody::ComputeMotion(double dt, const Load &L0, const Load &L1,
                                  int maxIterations, double tol)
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

   //------------------------------------------------------
   // Translation (Crank-Nicolson, see rigid_body.hpp):
   //   A_new [v; x]_new = A_old [v; x]_old + [dt (F_old + F_new)/2; 0]
   // The first block row is the momentum balance (times dt), the
   // second dx/dt = v.
   //------------------------------------------------------
   Vector rhs = Vector::Zero(2*dim);           // load term (impulse)
   rhs.head(dim) = 0.5*dt*(L0.F + L1.F);

   const Matrix eye = Matrix::Identity(dim, dim);
   if (dt != dt_A)
   {
      dt_A = dt;

      const Matrix Mt = m*eye;                 // mass matrix

      Matrix A_new(2*dim, 2*dim);
      A_new << Mt + 0.5*dt*Ct,  0.5*dt*Kt,
              -0.5*dt*eye,      eye;

      A_old.resize(2*dim, 2*dim);
      A_old << Mt - 0.5*dt*Ct, -0.5*dt*Kt,
               0.5*dt*eye,      eye;

      invA_new = Inverse(A_new);
   }

   Vector vx_old(2*dim);                       // [v; x] at the start
   vx_old << state_old.v, state_old.x;

   const Vector vx_new = invA_new*(rhs + A_old*vx_old);
   state_new.v = vx_new.head(dim);
   state_new.x = vx_new.tail(dim);

   //------------------------------------------------------
   // Rotation (see rigid_body.hpp): fixed-point iteration on R_new
   //------------------------------------------------------
   // Terms at the start of the time step, which do not change
   const Vector rv_old = RotationVector(state_old.R);     // rotation vector
   const Vector M_old  = L0.TotalMoment(state_old.R);     // applied moment
   const Matrix I_old  = Inertia(state_old.R);            // inertia
   const Matrix C_old  = RotationalDamping(state_old.R);  // damping matrix
   const Vector S_old  = hasRotationalStiffness           // spring moment K rv
                         ? Vector(RotationalStiffness(state_old.R)*rv_old) : Vector();

   IterationInfo info;
   for (int iter = 0; iter < maxIterations; iter++)
   {
      info.iterations = iter + 1;

      // Inertia and damping at the current estimate of R_new
      const Matrix I_inv = Inverse(Inertia(state_new.R) + (0.5*dt)*RotationalDamping(state_new.R));

      // Moment averaged over the time step (trapezoidal rule), the
      // moment at the end evaluated at the current estimate of R_new
      Vector M_avg = 0.5*(M_old + L1.TotalMoment(state_new.R));
      if (hasRotationalStiffness)
      {
         // Spring moment -K(R) rv, with rv the rotation vector
         M_avg -= 0.5*(S_old + RotationalStiffness(state_new.R)*RotationVector(state_new.R));
      }

      // Angular momentum balance:
      //   (I_new + dt/2 C_new) w_new = (I_old - dt/2 C_old) w_old + dt M_avg
      state_new.w = I_inv*((I_old - (0.5*dt)*C_old)*state_old.w + dt*M_avg);

      // Cayley update: R_new = (1 - dt/2 Q)^-1 (1 + dt/2 Q) R_old
      const Matrix Q = Skew(0.5*(state_new.w + state_old.w));
      const Matrix R_next = Inverse(eye - (0.5*dt)*Q)*(eye + (0.5*dt)*Q)*state_old.R;

      // Converged: keep the R that I_new w_new was computed with (it
      // differs from R_next by less than tol). The next step then starts
      // from I(R) w with the same R, so without moments and damping the
      // angular momentum I w is conserved to round-off.
      info.change = (state_new.R - R_next).norm();
      if (info.change < tol) { info.converged = true; break; }
      state_new.R = R_next;
   }

   return info;
}

void RigidBody::Reorthogonalize()
{
   state_old.R = NearestRotation(state_old.R);
   state_new.R = state_old.R;
}

} // namespace rbd
