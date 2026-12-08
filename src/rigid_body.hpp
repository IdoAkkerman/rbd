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
#ifndef RBD_RIGID_BODY_HPP
#define RBD_RIGID_BODY_HPP

#include <iostream>
#include <string>

#include "state.hpp"

namespace rbd
{

//=========================================================
// Rigid body dynamics: equations and method
//
// The body moves as a rigid body: the motion of its center of
// mass (x, v) and its orientation (R, w). In world axes:
//
//   translation:  m dv/dt + Ct v + Kt x = F,       dx/dt = v
//   rotation:     d(I w)/dt + C(R) w + K(R) rv = M,
//                 dR/dt = Skew(w) R
//
// with
//   I  = R I0 R^T          inertia in the current configuration
//                          (I0 is given in body axes)
//   C(R) = Cr + R Cr_body R^T   rotational damping (world + body axes)
//   K(R) = Kr + R Kr_body R^T   rotational stiffness (world + body axes)
//   rv = RotationVector(R)      rotation from the reference
//                               configuration (axis times angle)
//   F, M                   applied force and moment (see Load)
//
// In 2D the rotation is a single angle about z, and I, C, K, w and
// M are scalars (stored as 1x1 matrices / 1-vectors).
//
// Time integration (ComputeMotion), from t to t + dt:
// - Translation: Crank-Nicolson (trapezoidal rule). The two
//   equations are solved together as one linear system for the
//   new [v; x]:
//      A_new [v; x]_new = A_old [v; x]_old + [dt (F_old + F_new)/2; 0]
//   A_new and A_old depend on dt only, so A_new^-1 is kept until
//   dt changes.
// - Rotation: the angular momentum balance with the trapezoidal
//   rule, d(I w) ~ (I_new w_new - I_old w_old), and the moments
//   averaged over the step. R is updated with the Cayley form of
//   the trapezoidal rule,
//      R_new = (1 - dt/2 Q)^-1 (1 + dt/2 Q) R_old,
//      Q = Skew((w_old + w_new)/2),
//   which keeps R exactly orthogonal. Since I, C, K and the moments
//   depend on the unknown R_new, the step is a fixed-point
//   iteration on R_new (see IterationInfo).
// Both parts are second-order accurate in dt; for constant loads
// the free translation is integrated exactly.
//=========================================================

//=========================================================
// Load on the body at one instant in time
//
//   F : resultant force, the sum of all forces (world axes)
//   M : pure moment (a couple), independent of the orientation
//       (world axes)
//   B : first moment of the forces (arms in the reference
//       configuration), B = sum_i f_i X_i^T, with f_i a force
//       acting at the point X_i (relative to the center of mass, in
//       the reference configuration). B is a two-point tensor: the
//       force f_i is in world axes, the arm X_i in the reference
//       configuration. B itself is not a moment, but it gives the
//       moment for any rotation R (below).
//
// In the configuration with rotation R the arm of f_i is R X_i, and
// the total moment is
//   M + sum_i (R X_i) x f_i  =  M + Axial(B R^T - R B^T)
// which follows from Skew(a x b) = b a^T - a b^T with a = R X_i,
// b = f_i. This lets the integrator evaluate the moment at the
// unknown new R.
//=========================================================
struct Load
{
   Vector F;   // Resultant force (world axes)
   Vector M;   // Pure moment (world axes)
   Matrix B;   // First moment of the forces (arms in the reference configuration)

   Load() = default;
   explicit Load(int dim);                        // Zero load
   Load(const Vector &F_, const Vector &M_);      // No moment arms (B = 0)

   // Load of point forces: row i of `forces` acts at row i of `arms`
   // (n x dim each). The arms are relative to the center of mass, in the
   // reference configuration. Gives F and B; M = 0.
   static Load FromPointForces(const Matrix &forces, const Matrix &arms);

   Vector TotalMoment(const Matrix &R) const;     // Total moment at R
};

//=========================================================
// Outcome of one time step (the library does not print: the
// caller decides what to do, e.g. retry with a smaller step)
//=========================================================
struct IterationInfo
{
   bool converged = false;   // rotation iteration converged
   int iterations = 0;       // number of rotation iterations used
   double change = 0.0;      // last change in R (Frobenius norm)
};

//=========================================================
// A rigid body: its properties (mass, inertia, damping, stiffness)
// and its state at the start (state_old) and the end (state_new) of
// the current time step. A step is computed with ComputeMotion and
// accepted with AcceptTimeStep.
//=========================================================
class RigidBody
{
private:
   int dim = 0;        // Spatial dimension: 2 or 3
   int rdim = 0;       // Rotational dimension: 1 (2D) or 3 (3D)

   // Properties; all matrices act in world axes, except those
   // marked "body axes", which turn with the body (see top)
   double m;           // Mass
   Matrix Ct, Kt;      // Translational damping and stiffness (dim x dim)
   Matrix I0;          // Inertia about the center of mass, body axes (rdim x rdim)
   Matrix Cr, Kr;      // Rotational damping and stiffness (rdim x rdim)
   Matrix Cr_body;     // Rotational damping, body axes (e.g. hydrodynamic damping)
   Matrix Kr_body;     // Rotational stiffness, body axes (e.g. hydrostatic restoring)
   bool hasRotationalStiffness = false;   // Kr or Kr_body given

   // Translational system A_new [v; x]_new = A_old [v; x]_old + ...
   // (see top), kept for the time step dt_A
   Matrix invA_new, A_old;
   double dt_A = 0;

   // Time step control (see MaxTimeStep)
   double dt_max = 0.0;               // Largest time step
   double maxRotationPerStep = 0.0;   // Largest rotation per time step (rad)

   State state_old, state_new;   // State at the start and the end of the time step
   State state_checkpoint;       // State saved by SaveCheckpoint

   // Inertia about the center of mass in the configuration with
   // rotation R, in world axes: R I0 R^T
   Matrix Inertia(const Matrix &R) const;

   // Total rotational damping in the configuration with rotation R:
   // Cr + R Cr_body R^T
   Matrix RotationalDamping(const Matrix &R) const;

   // Total rotational stiffness in the configuration with rotation R:
   // Kr + R Kr_body R^T, acting on the rotation vector
   Matrix RotationalStiffness(const Matrix &R) const;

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
   int GetRotationDimension() const { return rdim; }
   void Print(std::ostream &out = std::cout) const;
   const State& GetNewState() const { return state_new; }
   const State& GetOldState() const { return state_old; }

   // Largest time step for the next step: dt_max, and such that the
   // body rotates at most maxRotationPerStep (at the current angular
   // velocity)
   double MaxTimeStep() const;

   // Advance from state_old to state_new over dt, with the load L0 at
   // the start and L1 at the end of the time step (see top). The
   // rotation is found iteratively; the result reports whether the
   // change in R dropped below tol within maxIterations iterations. If
   // not, state_new is inaccurate: retry with a smaller dt (state_old
   // is unchanged, so this is always possible).
   IterationInfo ComputeMotion(double dt, const Load &L0, const Load &L1,
                          int maxIterations = 100, double tol = 1e-12);

   // Constant force F and moment M over the time step
   IterationInfo ComputeMotion(double dt, const Vector &F, const Vector &M,
                          int maxIterations = 100, double tol = 1e-12);

   // Accept the time step: state_new becomes state_old
   void AcceptTimeStep()    { state_old = state_new; }

   // Replace R of the accepted state by the nearest rotation, to remove
   // accumulated round-off (see State::RotationError)
   void Reorthogonalize();

   // Checkpointing for implicit coupling: save state_old at the start of
   // a coupling window, and go back to it to repeat the window
   void SaveCheckpoint() { state_checkpoint = state_old; }
   void LoadCheckpoint() { state_old = state_checkpoint; }
};

} // namespace rbd

#endif
