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
#include <iostream>
#include <cmath>

#include "state.hpp"
#include "rigid-body.hpp"

// Defacto Constructor
void RigidBody::Construct(const Json &data)
{
   CheckKeys(data, {"dimension", "mass", "Ct", "Kt", "I0", "Cr", "Kr",
                    "dt", "theta_max", "initial_condition"}, "rigid_body");

   // Read object data
   dim = data.at("dimension").get<int>();
   rdim = (dim*(dim-1))/2;

   // Translational parameters
   m = data.at("mass").get<double>();

   Ct.setZero(dim, dim);
   ReadJson(data,"Ct",Ct);

   Kt.setZero(dim, dim);
   ReadJson(data,"Kt",Kt);

   // Rotational parameters
   ReadJson(data,"I0",I0);
   assert(I0.rows() == rdim);
   assert(isSPD(I0));

   Cr.setZero(rdim, rdim);
   ReadJson(data,"Cr",Cr);

   // Rotational stiffness, acting on the rotation vector
   hasKr = data.contains("Kr");
   Kr.setZero(rdim, rdim);
   ReadJson(data,"Kr",Kr);
   assert(Kr.rows() == rdim && Kr.cols() == rdim);

   // Integration parameters
   dt_max    = data.value("dt", 9999999.0);
   theta_max = data.value("theta_max", 0.5);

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
   PrintMatrix(out, Kr, "Kr");
}

double RigidBody::GetTimeStep()
{
   return std::fmin(dt_max, theta_max/std::sqrt(state_old.w.squaredNorm() + 1e-24));
};

// Time integration routine
void RigidBody::ComputeMotion(double dt, const Vector &F, const Vector &M,
                              int iter_max, double tol)
{
   // Start the iteration from the old state, so the result does not
   // depend on earlier calls (e.g. coupling iterations after a reload)
   state_new = state_old;
   state_new.t = state_old.t + dt;

   // Crank-Nicolson in momentum form: the load enters as impulse F*dt
   Vector F2 = Vector::Zero(2*dim);
   F2.head(dim) = dt*F.head(dim);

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

   const Vector rv_old = RotationVector(state_old.R);
   for (iter = 0; iter < iter_max; iter++)
   {
      state_new.SetInertiaTensor(I0);
      Matrix I_inv = Inverse(state_new.I + (0.5*dt)*Cr);
      Vector M_mod = M;
      if (hasKr)
      {
         // Spring moment -Kr*theta on the rotation vector (trapezoidal)
         M_mod = M - 0.5*Kr*(rv_old + RotationVector(state_new.R));
      }

      state_new.w =  I_inv*((state_old.I - (0.5*dt)*Cr)*state_old.w + dt*M_mod);

      Matrix Q = Skew(0.5*(state_new.w+state_old.w));
      Matrix Qp = eye + (dt/2)*Q;
      Matrix Qm_inv = Inverse(eye - (dt/2)*Q);

      Matrix Rn= Qm_inv*Qp*state_old.R;

      double norm = (state_new.R - Rn).squaredNorm();   // as on main
      state_new.R =  Rn;

      if (norm < tol) { break; }
   }
   // Angles for output
   state_new.theta = GetRotation(state_new.R);
   if (verbose)
   {
      std::cout<<"iter = "<<iter<<std::endl;
      std::cout<<"dtheta = "<<dt*state_new.w.norm() <<std::endl;
   }
}
