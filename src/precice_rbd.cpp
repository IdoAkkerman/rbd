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
#include <iostream>
#include <sstream>
#include <fstream>
#include <string>
#include "precice/precice.hpp"
#include <assert.h>

#include "state.hpp"
#include "rigid-body.hpp"

using namespace precice;

// Views on the Eigen storage (no copies). Matrices are
// row-major, so the data is passed on row by row.
::precice::span<double> to_span(Vector &v)
{
   return {v.data(), static_cast<std::size_t>(v.size())};
}

::precice::span<double> to_span(Matrix &m)
{
   return {m.data(), static_cast<std::size_t>(m.size())};
}

//=========================================================
// The main program
//=========================================================
int main(int argc, char **argv)
{
   // Read input
   if (argc != 5)
   {
      std::cout<<"Wrong number of inputs.\n";
      std::cout<<"  rbd rbFile\n";
      std::cout<<"  rbd rbFile configFile solverName meshName\n";
      return -1;
   }

   std::string rbFile(argv[1]);
   std::string configFile(argv[2]);
   std::string solverName(argv[3]);
   std::string meshName(argv[4]);

   // Configure rigid body
   RigidBody rb(rbFile);

   // Configure precice
   Participant participant(solverName, configFile, 0, 1);

   std::vector<double> boundingBox
   {
      -9999999, 9999999, // x-axis min and max
         -9999999, 9999999, // y-axis min and max
         -9999999, 9999999  // z-axis min and max
      };

   // Define region of interest, where we want to obtain the direct access.
   // See also the API documentation of this function for further notes.
   participant.setMeshAccessRegion(meshName, boundingBox);

   // initialize preCICE as usual
   participant.initialize();

   const int dimensions = participant.getMeshDimensions(meshName);
   const int rdim = (dimensions*(dimensions - 1))/2;
   const int vertexSize = participant.getMeshVertexSize(meshName);

   std::vector<double>  coordinates(vertexSize * dimensions);
   std::vector<int>     vertexIDs(vertexSize);

   participant.getMeshVertexIDsAndCoordinates(meshName,
                                              vertexIDs,
                                              coordinates);

   const int forceDim = participant.getDataDimensions(meshName, "Forces");
   const int momDim = participant.getDataDimensions(meshName, "Moments");
   const int displDim = participant.getDataDimensions(meshName, "Displacements");
   const int rotDim = participant.getDataDimensions(meshName, "Rotations");
   const int velDim = participant.getDataDimensions(meshName, "Velocities");
   const int angVelDim = participant.getDataDimensions(meshName, "AngularVelocities");

   Vector forces(vertexSize*dimensions);
   Vector moments(vertexSize*rdim);

   // Main timestepping/iteration loop
   while (participant.isCouplingOngoing())
   {
      if (participant.requiresWritingCheckpoint())
      {
         rb.SaveOldState();
      }
      double preciceDt = participant.getMaxTimeStepSize();
      double solverDt = rb.GetTimeStep();
      double dt = std::min(preciceDt, solverDt);

      participant.readData(meshName, "Forces", vertexIDs, dt, to_span(forces));
      participant.readData(meshName, "Moments", vertexIDs, dt, to_span(moments));

      rb.ComputeMotion(dt, forces, moments);

      if (displDim != -1)
      {
          participant.writeData(meshName, "Displacements", vertexIDs,
                                to_span(rb.GetNewState().x));
      }
      if (rotDim != -1)
      {
          participant.writeData(meshName, "Rotations", vertexIDs,
                                to_span(rb.GetNewState().R));
      }
      if (velDim != -1)
      {
          participant.writeData(meshName, "Velocities", vertexIDs,
                                to_span(rb.GetNewState().v));
      }
      if (angVelDim != -1)
      {
          participant.writeData(meshName, "AngularVelocities", vertexIDs, 
                                to_span(rb.GetNewState().w));
      }

      participant.advance(dt);

      if (participant.requiresReadingCheckpoint())
      {
         rb.ReloadOldState();
      }
      else
      {
         rb.EndTimeStep();
      }
   }
   participant.finalize();

   return 0;
}
