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
// Regression test: integrate the rigid body of a json file with
// constant loads F = [1, 2, ...], M = [1, 2, ...] and compare the
// final state with the stored "ref_condition". Without a reference,
// the final state is printed in json, to be stored as reference.
//
// Usage: test_rbd [-v] rbFile
//   -v : print the state after every step
// The history is written to output.txt.
//=========================================================
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>

#include "rigid_body.hpp"

using namespace rbd;

namespace
{

const int nSteps = 200;

// Tolerances of the comparison with the reference:
//   |a - ref| <= atol + rtol |ref|   for t, x, v, w
//   angle(a.R, ref.R) <= rtol        (radians)
const double rtol = 1e-8;
const double atol = 1e-12;

// Compare with the reference; on failure print a table of the differences
bool Equal(std::ostream &report, const State &a, const State &ref)
{
   const StateDifference d = Difference(a, ref);

   struct Row { const char *name; double diff, allowed; };
   const Row rows[] =
   {
      {"t",     d.t,     atol + rtol*std::fabs(ref.t)},
      {"x",     d.x,     atol + rtol*ref.x.norm()},
      {"v",     d.v,     atol + rtol*ref.v.norm()},
      {"w",     d.w,     atol + rtol*ref.w.norm()},
      {"angle", d.angle, rtol},
   };

   bool equal = true;
   for (const Row &r: rows) { equal = equal && (r.diff <= r.allowed); }

   if (!equal)
   {
      report<<"Difference with the reference:\n";
      for (const Row &r: rows)
      {
         char line[100];
         std::snprintf(line, sizeof(line), "  %-6s %12.3e   allowed %12.3e   %s\n",
                       r.name, r.diff, r.allowed, r.diff <= r.allowed ? "ok" : "FAILED");
         report<<line;
      }
   }
   return equal;
}

}

int run(int argc, char **argv)
{
   bool verbose = false;
   std::string fileName;
   for (int i = 1; i < argc; i++)
   {
      const std::string arg(argv[i]);
      if (arg == "-v") { verbose = true; }
      else if (fileName.empty()) { fileName = arg; }
      else { fileName.clear(); break; }
   }
   if (fileName.empty())
   {
      std::cerr<<"Usage: test_rbd [-v] rbFile\n";
      return -3;
   }

   CheckKeys(ReadJsonFile(fileName), {"rigid_body", "coupling", "ref_condition"}, fileName);
   RigidBody rb(fileName, "rigid_body");

   // F = [1, 2, ...], M = [1, 2, ...]
   Vector forces  = Vector::LinSpaced(rb.GetDimension(),  1, rb.GetDimension());
   Vector moments = Vector::LinSpaced(rb.GetRotationDimension(), 1, rb.GetRotationDimension());

   std::ofstream fs("output.txt");
   rb.GetOldState().PrintHeader(fs);
   fs<<"\n";
   rb.GetOldState().PrintRow(fs, 0.0);
   fs<<"\n";
   if (verbose)
   {
      rb.Print(std::cout);
      rb.GetOldState().Print(std::cout);
   }

   for (int i = 0; i < nSteps; i++)
   {
      const double dt = rb.MaxTimeStep();
      const IterationInfo info = rb.ComputeMotion(dt, forces, moments);
      if (!info.converged)
      {
         std::cerr<<"Step "<<i+1<<": rotation iteration not converged (change "
                  <<info.change<<" after "<<info.iterations<<" iterations)\n";
         return -5;
      }
      if (!rb.GetNewState().CheckRotation(1e-12))
      {
         std::cerr<<"Step "<<i+1<<": R is not a rotation matrix (|R R^T - 1| = "
                  <<rb.GetNewState().RotationError()<<")\n";
         PrintMatrix(std::cerr, rb.GetNewState().R, "R");
         return -5;
      }
      rb.AcceptTimeStep();
      rb.GetOldState().PrintRow(fs, dt);
      fs<<"\n";

      if (verbose)
      {
         std::cout<<"=== step "<<i+1<<", dt = "<<dt<<", "<<info.iterations<<" iterations\n";
         rb.GetOldState().Print(std::cout);
      }
   }

   State ref(rb.GetDimension());
   if (!ref.ReadFile(fileName, "ref_condition"))
   {
      std::cout<<"\"ref_condition\" : \n";
      rb.GetOldState().PrintJson(std::cout);
      return -2;
   }

   if (!Equal(std::cout, rb.GetOldState(), ref)) { return -1; }
   std::cout<<fileName<<": "<<nSteps<<" steps, t = "<<rb.GetOldState().t
            <<", matches the reference\n";
   return 0;
}

int main(int argc, char **argv)
{
   try
   {
      return run(argc, argv);
   }
   catch (const std::exception &e)   // e.g. invalid input
   {
      std::cerr<<"test_rbd: "<<e.what()<<std::endl;
   }
   return -4;
}
