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
#ifndef RBD_RIGID_BODY_HPP
#define RBD_RIGID_BODY_HPP

#include <iostream>
#include <string>

#include "state.hpp"

//=========================================================
// Load on the body at one instant in time
//
//   F : resultant force
//   M : pure moment (independent of the orientation)
//   B : moment of the forces, B = sum_i f_i X_i^T, with X_i the
//       point of application relative to the centre in the
//       reference configuration.
//
// In the configuration with rotation R the total moment is
//   M + sum_i (R X_i) x f_i  =  M + Axial(B R^T - R B^T)
// which lets the integrator evaluate it at the unknown new R.
//=========================================================
struct Load
{
   Vector F, M;
   Matrix B;

   Load() = default;
   explicit Load(int dim);                        // Zero load
   Load(const Vector &F, const Vector &M);        // No moment arms

   Vector Moment(const Matrix &R) const;          // Total moment at R
};

//=========================================================
// Outcome of one time step (the library does not print: the
// caller decides what to do, e.g. retry with a smaller step)
//=========================================================
struct StepInfo
{
   bool converged = false;   // rotation iteration converged
   int iterations = 0;       // number of rotation iterations used
   double change = 0.0;      // last change in R (Frobenius norm)
};

//=========================================================
// Define the rigid body class
//=========================================================
class RigidBody
{
private:
   int dim = -1;       // Dimension of the problem (2D/3D)
   int rdim = -1;      // Dimension of the rotational problem

   double m;           // Mass
   Matrix Ct, Kt;      // Translational damping and stiffness matrices
   Matrix I0;          // Mass moment of inertia tensor
   Matrix Cr, Kr;      // Rotational damping and stiffness matrices (global axes)
   Matrix Cr_body;     // Rotational damping in body axes (turns with the body,
                       // e.g. hydrodynamic damping)
   Matrix Kr_body;     // Rotational stiffness in body axes (turns with the body,
                       // e.g. hydrostatic restoring moment)
   bool hasKr = false;

   Matrix A1_inv,A0;   // Translational amplification matrix
   double dt_A = 0;    // Time step of translational amplification matrix

   double dt_max = 0.0;      // Maximum time step
   double theta_max = 0.0;   // Maximum rotation per time step


   State state_old, state_new;
   State state_checkpoint;   // State at the start of the coupling window

   // Common part of the constructors
   void Construct(const Json &data);

   // Total rotational damping in the configuration with rotation R:
   // Cr + R Cr_body R^T
   Matrix Damping(const Matrix &R) const;

   // Total rotational stiffness in the configuration with rotation R:
   // Kr + R Kr_body R^T, acting on the rotation vector
   Matrix Stiffness(const Matrix &R) const;

public:
   // Constructors (throw std::invalid_argument for invalid input)
   //   from the json object of the rigid body
   explicit RigidBody(const Json &data);
   //   from the block `block` of a json file
   RigidBody(const std::string &fileName, const std::string &block);

   // A single string would silently convert to a json *string* value:
   // use RigidBody(fileName, "rigid_body") to read a file
   RigidBody(const char *) = delete;
   RigidBody(const std::string &) = delete;

   // Info
   int GetDimension() const { return dim; }
   int GetRDimension() const { return rdim; }
   void Print(std::ostream &out = std::cout) const;
   const State& GetNewState() const { return state_new; }
   const State& GetOldState() const { return state_old; }

   // Time stepping routines
   double GetTimeStep() const;

   // Advance from state_old to state_new over dt, with the load L0 at
   // the start and L1 at the end of the time step (trapezoidal rule).
   // The rotation is found iteratively; the result reports whether the
   // change in R dropped below tol within iter_max iterations. If not,
   // state_new is inaccurate: retry with a smaller dt (state_old is
   // unchanged, so this is always possible).
   StepInfo ComputeMotion(double dt, const Load &L0, const Load &L1,
                          int iter_max = 100, double tol = 1e-12);

   // Constant force F and moment M over the time step
   StepInfo ComputeMotion(double dt, const Vector &F, const Vector &M,
                          int iter_max = 100, double tol = 1e-12);

   // Checkpointing for implicit coupling (also with subcycling)
   void SaveOldState()   { state_checkpoint = state_old; }
   void ReloadOldState() { state_old = state_checkpoint; }
   void EndTimeStep()    { state_old = state_new; }
};

#endif
