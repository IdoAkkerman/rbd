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
#include <cstdlib>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include <precice/precice.hpp>

#include "io.hpp"
#include "rigid_body.hpp"

using namespace rbd;

//=========================================================
// preCICE adapter for the rigid body (see README)
//
// Usage: precice_rbd rbFile preciceConfigFile participantName meshName
//
// The adapter runs as one (serial) process; preCICE handles the
// communication with a parallel flow solver. It accesses the mesh
// `meshName` received from the flow solver directly.
//
// Input file layout
//
//   {
//     "rigid_body" : { ... },             // see RigidBody
//     "coupling" :                        // optional
//     {
//       "center" : [0, 0, 0],             // center of mass in the
//                                         // reference configuration
//       "read"   : ["Forces", "Moments"],
//       "write"  : ["Displacements", "Velocities",
//                   "Rotations", "AngularVelocities"]
//     }
//   }
//
// Data (per vertex of the directly accessed mesh):
//   Forces            read,  vector   nodal forces, summed to F
//                                     and, via the arm, to M
//   Moments           read,  rdim     nodal moments, summed to M
//   Displacements     write, vector   x + (R - 1) X
//   Velocities        write, vector   v + Skew(w) R X
//   Rotations         write, rdim     rotation vector of R (uniform)
//   AngularVelocities write, rdim     w (uniform)
// where X is the vertex position relative to "center", and
// rdim = 1 (scalar data) in 2D and 3 (vector data) in 3D.
//
// "center" must be the center of mass: the equations of motion
// (m x'' = F and the moment balance) hold about that point, and
// x is its displacement. Using another point gives wrong dynamics.
//
// Defaults: read Forces, write Displacements. All data listed
// must exist on the mesh in the preCICE configuration.
//
// The loads are read at the start and at the end of each time
// step and averaged by the integrator (trapezoidal rule). The
// moment of the forces is evaluated by the integrator in the
// rotated configuration (see Load).
//=========================================================

namespace
{

const std::set<std::string> knownRead  = {"Forces", "Moments"};
const std::set<std::string> knownWrite = {"Displacements", "Velocities",
                                          "Rotations", "AngularVelocities"};

// All errors are thrown: they leave run() by stack unwinding, so the
// preCICE Participant is destroyed, which finalizes it (closes the
// communication) also when the run stops early. main() reports them.
[[noreturn]] void Error(const std::string &msg)
{
   throw std::runtime_error(msg);
}

// Non-convergence of the rotation iteration: retry the step with half
// the time step, at most this many times, before stopping
const int maxHalvings = 5;

std::set<std::string> DataNames(const Json &coupling, const char *key,
                                const std::vector<std::string> &defaults,
                                const std::set<std::string> &known)
{
   std::vector<std::string> names = defaults;
   ReadOptional(coupling, key, names, "coupling");

   for (const auto &name: names)
   {
      if (!known.count(name))
      {
         Error("unknown data \"" + name + "\" in coupling/" + key);
      }
   }
   return {names.begin(), names.end()};
}

// Views on the (row-major) Eigen storage, no copies
::precice::span<double> ToSpan(Matrix &m)
{
   return {m.data(), static_cast<std::size_t>(m.size())};
}

}

//=========================================================
// The main program
//=========================================================
int run(int argc, char **argv)
{
   // Read input
   if (argc != 5)
   {
      std::cout<<"Usage:\n";
      std::cout<<"  precice_rbd rbFile preciceConfigFile participantName meshName\n";
      return EXIT_FAILURE;
   }

   const std::string rbFile(argv[1]);
   const std::string configFile(argv[2]);
   const std::string participantName(argv[3]);
   const std::string meshName(argv[4]);

   // Configure rigid body
   const Json input = ReadJsonFile(rbFile);
   CheckKeys(input, {"rigid_body", "coupling", "ref_condition"}, rbFile);
   RigidBody rb(input.at("rigid_body"));

   const Json coupling = input.value("coupling", Json::object());
   CheckKeys(coupling, {"center", "read", "write"}, "coupling");
   const auto readNames  = DataNames(coupling, "read",  {"Forces"},        knownRead);
   const auto writeNames = DataNames(coupling, "write", {"Displacements"}, knownWrite);
   auto reads  = [&](const char *name) { return readNames.count(name)  > 0; };
   auto writes = [&](const char *name) { return writeNames.count(name) > 0; };

   // Configure precice
   precice::Participant participant(participantName, configFile, 0, 1);

   const int dim  = participant.getMeshDimensions(meshName);
   const int rdim = rb.GetRotationDimension();
   if (dim != rb.GetDimension())
   {
      Error("mesh dimension (" + std::to_string(dim) + ") does not match "
            "rigid body dimension (" + std::to_string(rb.GetDimension()) + ")");
   }

   // Check the dimensions of all data used against the configuration
   for (const auto &name: readNames)
   {
      const int expected = (name == "Moments") ? rdim : dim;
      if (participant.getDataDimensions(meshName, name) != expected)
      {
         Error("data \"" + name + "\" should have " + std::to_string(expected) + " components");
      }
   }
   for (const auto &name: writeNames)
   {
      const bool rot = (name == "Rotations") || (name == "AngularVelocities");
      const int expected = rot ? rdim : dim;
      if (participant.getDataDimensions(meshName, name) != expected)
      {
         Error("data \"" + name + "\" should have " + std::to_string(expected) + " components");
      }
   }

   Vector center = Vector::Zero(dim);
   ReadOptional(coupling, "center", center, "coupling");
   if (center.size() != dim) { Error("coupling/center should have dim components"); }

   // Direct access to the complete received mesh:
   // bounding box [x_min, x_max, y_min, y_max (, z_min, z_max)]
   std::vector<double> boundingBox(2*dim);
   for (int i = 0; i < dim; i++)
   {
      boundingBox[2*i]   = -9999999.0;
      boundingBox[2*i+1] =  9999999.0;
   }
   participant.setMeshAccessRegion(meshName, boundingBox);

   participant.initialize();

   // Vertices and their position relative to the center of mass
   const int nVertices = participant.getMeshVertexSize(meshName);
   std::vector<double>              coordinates(nVertices*dim);
   std::vector<precice::VertexID>   vertexIDs(nVertices);
   participant.getMeshVertexIDsAndCoordinates(meshName, vertexIDs, coordinates);

   Matrix X0 = Eigen::Map<const Matrix>(coordinates.data(), nVertices, dim);
   X0.rowwise() -= center.transpose();

   // Per vertex data, one row per vertex
   Matrix forces(nVertices, dim), moments(nVertices, rdim);
   Matrix data(nVertices, dim), rdata(nVertices, rdim);

   // Load on the body at relative time t_rel within the time step
   auto readLoad = [&](double t_rel)
   {
      Load L(dim);
      if (reads("Forces"))
      {
         participant.readData(meshName, "Forces", vertexIDs, t_rel, ToSpan(forces));
         L.F = forces.colwise().sum().transpose();
         L.B = forces.transpose()*X0;           // sum_i f_i X_i^T
      }
      if (reads("Moments"))
      {
         participant.readData(meshName, "Moments", vertexIDs, t_rel, ToSpan(moments));
         L.M = moments.colwise().sum().transpose();
      }
      return L;
   };

   // Main timestepping/iteration loop
   while (participant.isCouplingOngoing())
   {
      if (participant.requiresWritingCheckpoint())
      {
         rb.SaveCheckpoint();
      }
      double dt = std::min(participant.getMaxTimeStepSize(), rb.MaxTimeStep());

      // Loads at the start and the end of the time step. If the rotation
      // iteration does not converge, halve the step (preCICE subcycles).
      const Load L0 = readLoad(0.0);
      for (int halvings = 0; ; halvings++)
      {
         const StepInfo info = rb.ComputeMotion(dt, L0, readLoad(dt));
         if (info.converged) { break; }

         if (halvings == maxHalvings)
         {
            Error("rotation iteration not converged at t = " +
                  std::to_string(rb.GetOldState().t) + " with dt = " + std::to_string(dt) +
                  " (after " + std::to_string(maxHalvings) + " halvings): last change in R = " +
                  std::to_string(info.change) + " after " + std::to_string(info.iterations) +
                  " iterations");
         }
         dt *= 0.5;
         std::cout<<"precice_rbd: rotation iteration not converged at t = "
                  <<rb.GetOldState().t<<", retrying with dt = "<<dt<<std::endl;
      }

      // Rigid body motion of the vertices
      const State &s1 = rb.GetNewState();
      const Matrix arm1 = X0*s1.R.transpose();

      if (writes("Displacements"))
      {
         data = arm1 - X0;
         data.rowwise() += s1.x.transpose();
         participant.writeData(meshName, "Displacements", vertexIDs, ToSpan(data));
      }
      if (writes("Velocities"))
      {
         data = arm1*Skew(s1.w).transpose();
         data.rowwise() += s1.v.transpose();
         participant.writeData(meshName, "Velocities", vertexIDs, ToSpan(data));
      }
      if (writes("Rotations"))
      {
         rdata = RotationVector(s1.R).transpose().replicate(nVertices, 1);
         participant.writeData(meshName, "Rotations", vertexIDs, ToSpan(rdata));
      }
      if (writes("AngularVelocities"))
      {
         rdata = s1.w.transpose().replicate(nVertices, 1);
         participant.writeData(meshName, "AngularVelocities", vertexIDs, ToSpan(rdata));
      }

      participant.advance(dt);

      if (participant.requiresReadingCheckpoint())
      {
         rb.LoadCheckpoint();   // Window not converged: back to its start
      }
      else
      {
         rb.EndTimeStep();
      }
   }
   participant.finalize();

   return EXIT_SUCCESS;
}

int main(int argc, char **argv)
{
   try
   {
      return run(argc, argv);
   }
   catch (const std::exception &e)   // e.g. invalid input
   {
      std::cerr<<"precice_rbd: "<<e.what()<<std::endl;
   }
   return EXIT_FAILURE;
}
