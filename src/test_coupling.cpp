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

//=========================================================
// Test of the preCICE adapter (precice_rbd)
//
// This program is a dummy "Fluid" participant. It provides a
// mesh, writes constant nodal forces and moments, and reads the
// rigid body motion back. The result is compared with a stand
// alone integration of the same rigid body under the same load
// history, which checks the adapter: the assembly of the load,
// the vertex displacements / velocities, rotations, angular
// velocities, and checkpointing with subcycling.
//
// Usage: test_coupling configFile rbFile
//   (run together with: precice_rbd rbFile configFile Solid Fluid-Mesh)
//=========================================================
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include <precice/precice.hpp>

#include "rigid_body.hpp"

using namespace rbd;

namespace
{

int failures = 0;

void CheckClose(const std::string &name, double value, double tol)
{
   const bool ok = std::isfinite(value) && std::fabs(value) <= tol;
   std::printf("%-4s %-45s value = %.3e (tol %.0e)\n", ok ? "PASS" : "FAIL",
               name.c_str(), value, tol);
   if (!ok) { failures++; }
}

// Mesh and loads of the dummy fluid (one row per vertex)
struct Setup
{
   Matrix X, f, m;
};

Setup MakeSetup(int dim)
{
   Setup s;
   if (dim == 2)
   {
      s.X.resize(3, 2); s.X << 2, 2,   1, 4,   0, 1;
      s.f.resize(3, 2); s.f << 10, 3,  0, 20,  5, 5;
      s.m.resize(3, 1); s.m << 1, 2, 0;
   }
   else
   {
      s.X.resize(4, 3); s.X << 2, 2, 3,   1, 4, 3,   1, 2, 5,   0, 1, 2;
      s.f.resize(4, 3); s.f << 10, 0, 0,  0, 20, 0,  0, 0, 30,  5, 5, 5;
      s.m.resize(4, 3); s.m << 1, 0, 0,   0, 2, 0,   0, 0, 3,   0, 0, 0;
   }
   return s;
}

::precice::span<double> ToSpan(Matrix &m)
{
   return {m.data(), static_cast<std::size_t>(m.size())};
}

}

int run(int argc, char **argv)
{
   if (argc != 3)
   {
      std::fprintf(stderr, "Usage: test_coupling configFile rbFile\n");
      return EXIT_FAILURE;
   }
   const std::string configFile(argv[1]);
   const std::string rbFile(argv[2]);

   const Json input = ReadJsonFile(rbFile);
   const int dim = input.at("rigid_body").at("dimension").get<int>();
   const int rdim = (dim*(dim-1))/2;
   Setup s = MakeSetup(dim);
   const int n = static_cast<int>(s.X.rows());

   //------------------------------------------------------
   // Coupled run
   //------------------------------------------------------
   precice::Participant participant("Fluid", configFile, 0, 1);
   const std::string mesh = "Fluid-Mesh";

   std::vector<precice::VertexID> ids(n);
   participant.setMeshVertices(mesh, ToSpan(s.X), ids);
   participant.initialize();

   Matrix u(n, dim), v(n, dim), rot(n, rdim), w(n, rdim);
   int windows = 0, iterations = 0;
   double windowSize = 0;
   while (participant.isCouplingOngoing())
   {
      participant.requiresWritingCheckpoint();
      const double dt = participant.getMaxTimeStepSize();
      windowSize = std::max(windowSize, dt);

      participant.writeData(mesh, "Forces",  ids, ToSpan(s.f));
      participant.writeData(mesh, "Moments", ids, ToSpan(s.m));
      participant.advance(dt);

      participant.readData(mesh, "Displacements",     ids, 0.0, ToSpan(u));
      participant.readData(mesh, "Velocities",        ids, 0.0, ToSpan(v));
      participant.readData(mesh, "Rotations",         ids, 0.0, ToSpan(rot));
      participant.readData(mesh, "AngularVelocities", ids, 0.0, ToSpan(w));

      iterations++;
      if (!participant.requiresReadingCheckpoint()) { windows++; }
   }
   participant.finalize();

   //------------------------------------------------------
   // Stand alone reference: same body, same load history and
   // same subcycling. Without initial data, preCICE interpolates
   // the loads linearly from zero over the first window.
   //------------------------------------------------------
   RigidBody rb(input.at("rigid_body"));
   Vector center = Vector::Zero(dim);
   ReadOptional(input.at("coupling"), "center", center, "coupling");
   Matrix X0 = s.X;
   X0.rowwise() -= center.transpose();

   auto load = [&](double t)
   {
      const double scale = std::min(t/windowSize, 1.0);
      Load L(dim);
      L.F = scale*s.f.colwise().sum().transpose();
      L.B = scale*s.f.transpose()*X0;
      L.M = scale*s.m.colwise().sum().transpose();
      return L;
   };

   for (int k = 0; k < windows; k++)
   {
      double remaining = windowSize;
      while (remaining > 1e-12*windowSize)
      {
         const double dt = std::min(remaining, rb.MaxTimeStep());
         const double t0 = rb.GetOldState().t;
         if (!rb.ComputeMotion(dt, load(t0), load(t0 + dt)).converged)
         {
            std::printf("FAIL reference: rotation iteration not converged\n");
            failures++;
         }
         rb.EndTimeStep();
         remaining -= dt;
      }
   }

   const State &ref = rb.GetOldState();
   const Matrix arm = X0*ref.R.transpose();
   Matrix u_ref = arm - X0;
   u_ref.rowwise() += ref.x.transpose();
   Matrix v_ref = arm*Skew(ref.w).transpose();
   v_ref.rowwise() += ref.v.transpose();
   const Matrix rot_ref = RotationVector(ref.R).transpose().replicate(n, 1);
   const Matrix w_ref   = ref.w.transpose().replicate(n, 1);

   //------------------------------------------------------
   // Checks
   //------------------------------------------------------
   std::printf("%dD: %d windows, %d coupling iterations, t = %g, |x| = %g, |w| = %g\n",
               dim, windows, iterations, ref.t, ref.x.norm(), ref.w.norm());

   const double scale = 1.0 + u_ref.norm() + v_ref.norm();
   CheckClose("time windows completed (4)",            windows - 4,            0);
   CheckClose("implicit iterations took place",         iterations > windows ? 0 : 1, 0);
   CheckClose("motion is not trivial",                  u_ref.norm() > 0.1 ? 0 : 1,   0);
   CheckClose("|Displacements - reference|",            (u - u_ref).norm()/scale,     1e-12);
   CheckClose("|Velocities - reference|",               (v - v_ref).norm()/scale,     1e-12);
   CheckClose("|Rotations - reference|",                (rot - rot_ref).norm(),       1e-12);
   CheckClose("|AngularVelocities - reference|",        (w - w_ref).norm(),           1e-12);

   std::printf("\n%d failure(s)\n", failures);
   return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}

int main(int argc, char **argv)
{
   try
   {
      return run(argc, argv);
   }
   catch (const std::exception &e)
   {
      std::fprintf(stderr, "test_coupling: %s\n", e.what());
   }
   return EXIT_FAILURE;
}
