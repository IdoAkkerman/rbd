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
// Tests of the input validation: unknown, misspelled and
// unused keys must be reported, valid input accepted.
//=========================================================
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

#include "rigid_body.hpp"

using namespace rbd;

namespace
{

int failures = 0;

void Report(const std::string &name, bool ok, const std::string &detail)
{
   std::printf("%-4s %-50s %s\n", ok ? "PASS" : "FAIL", name.c_str(), detail.c_str());
   if (!ok) { failures++; }
}

// Expect `f` to throw with all `parts` in its message
void ExpectError(const std::string &name, const std::function<void()> &f,
                 const std::vector<std::string> &parts)
{
   try
   {
      f();
      Report(name, false, "no error raised");
   }
   catch (const std::exception &e)
   {
      const std::string msg = e.what();
      bool ok = true;
      for (const auto &p: parts)
      {
         if (msg.find(p) == std::string::npos) { ok = false; }
      }
      Report(name, ok, msg);
   }
}

void ExpectOK(const std::string &name, const std::function<void()> &f)
{
   try
   {
      f();
      Report(name, true, "");
   }
   catch (const std::exception &e)
   {
      Report(name, false, e.what());
   }
}

// A valid 3D body using all keys
Json ValidBody()
{
   return Json::parse(R"({
      "dimension": 3,
      "mass": 1.0,
      "Ct": [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
      "Kt": [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
      "I0": [[1, 0, 0], [0, 2, 0], [0, 0, 3]],
      "Cr": [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
      "Cr_body": [[1, 0, 0], [0, 2, 0], [0, 0, 3]],
      "Kr": [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
      "Kr_body": [[1, 0, 0], [0, 2, 0], [0, 0, 3]],
      "dt": 0.1,
      "max_rotation_per_step": 0.5,
      "initial_condition": {
         "t": 1.0, "x": [0, 0, 0], "v": [0, 0, 0], "w": [0, 0, 0],
         "angles_rad": [0.1, 0.2, 0.3]
      }
   })");
}

// The valid body with `key` (in `block`) replaced by `newKey`
Json Modified(const std::string &key, const std::string &newKey,
              const std::string &block = "")
{
   Json j = ValidBody();
   Json &b = block.empty() ? j : j[block];
   b[newKey] = b[key];
   b.erase(key);
   return j;
}

void Construct(const Json &j) { RigidBody rb(j); }

// The valid body with j[block][key] set to value ("" = remove the key)
Json With(const std::string &key, const Json &value, const std::string &block = "")
{
   Json j = ValidBody();
   Json &b = block.empty() ? j : j[block];
   if (value.is_string() && value.get<std::string>().empty()) { b.erase(key); }
   else { b[key] = value; }
   return j;
}

const Json I3  = Json::parse("[[1,0,0],[0,1,0],[0,0,1]]");
const Json I2  = Json::parse("[[1,0],[0,1]]");

}

int main()
{
   // Valid input
   ExpectOK("valid body with all keys", [] { Construct(ValidBody()); });
   ExpectOK("valid body, rotation given as R", []
   {
      Json j = ValidBody();
      j["initial_condition"].erase("angles_rad");
      j["initial_condition"]["R"] = Json::parse("[[1,0,0],[0,1,0],[0,0,1]]");
      Construct(j);
   });

   // Misspelled keys in "rigid_body", with suggestion
   ExpectError("rigid_body: max_rotation_per_stp",
               [] { Construct(Modified("max_rotation_per_step", "max_rotation_per_stp")); },
               {"\"max_rotation_per_stp\"", "\"rigid_body\"", "did you mean \"max_rotation_per_step\""});
   ExpectError("rigid_body: wrong case (kr)",
               [] { Construct(Modified("Kr", "kr")); },
               {"\"kr\"", "did you mean \"Kr\""});
   ExpectError("rigid_body: trailing space (\"Kr \")",
               [] { Construct(Modified("Kr", "Kr ")); },
               {"\"Kr \"", "did you mean \"Kr\""});
   ExpectError("rigid_body: Cr_Body",
               [] { Construct(Modified("Cr_body", "Cr_Body")); },
               {"\"Cr_Body\"", "did you mean \"Cr_body\""});
   ExpectError("rigid_body: Kr_Body",
               [] { Construct(Modified("Kr_body", "Kr_Body")); },
               {"\"Kr_Body\"", "did you mean \"Kr_body\""});
   ExpectError("rigid_body: initial_conditions",
               [] { Construct(Modified("initial_condition", "initial_conditions")); },
               {"did you mean \"initial_condition\""});

   // Keys of earlier versions: say what they are called now
   ExpectError("rigid_body: theta_max (renamed)",
               [] { Construct(Modified("max_rotation_per_step", "theta_max")); },
               {"\"theta_max\"", "has been renamed to \"max_rotation_per_step\""});
   ExpectError("initial_condition: radians (renamed)",
               [] { Construct(Modified("angles_rad", "radians", "initial_condition")); },
               {"\"radians\"", "has been renamed to \"angles_rad\""});

   // Unknown key without a close match: no suggestion, list allowed keys
   ExpectError("rigid_body: unknown key (colour)", []
   {
      Json j = ValidBody();
      j["colour"] = "red";
      Construct(j);
   }, {"\"colour\"", "Allowed keys:"});

   // Keys in "initial_condition"
   ExpectError("initial_condition: angle_rad",
               [] { Construct(Modified("angles_rad", "angle_rad", "initial_condition")); },
               {"\"angle_rad\"", "\"initial_condition\"", "did you mean \"angles_rad\""});
   ExpectError("initial_condition: velocity",
               [] { Construct(Modified("v", "velocity", "initial_condition")); },
               {"\"velocity\"", "\"initial_condition\""});

   // Unused keys: theta is derived from R, rotation given twice
   ExpectError("initial_condition: theta (unused)", []
   {
      Json j = ValidBody();
      j["initial_condition"]["theta"] = {0.0, 0.0, 0.0};
      Construct(j);
   }, {"\"theta\""});
   ExpectError("initial_condition: angles_rad and R (one unused)", []
   {
      Json j = ValidBody();
      j["initial_condition"]["R"] = Json::parse("[[1,0,0],[0,1,0],[0,0,1]]");
      Construct(j);
   }, {"rotation more than once"});
   ExpectError("initial_condition: angles_deg and angles_rad", []
   {
      Json j = ValidBody();
      j["initial_condition"]["angles_deg"] = {10, 20, 30};
      Construct(j);
   }, {"rotation more than once"});

   // Blocks of the wrong type
   ExpectError("initial_condition is not an object", []
   {
      Json j = ValidBody();
      j["initial_condition"] = {1, 2, 3};
      Construct(j);
   }, {"\"initial_condition\" should be a json object"});

   // Reference state read from a json object
   ExpectError("ref_condition: theta (unused)", []
   {
      State s(2);
      s.Read(Json::parse(R"({"t": 1, "R": [[1,0],[0,1]], "theta": [0]})"), "ref_condition");
   }, {"\"theta\"", "\"ref_condition\""});

   // File level and "coupling" block, as checked by the programs
   const std::vector<std::string> top = {"rigid_body", "coupling", "ref_condition"};
   const std::vector<std::string> coupling = {"center", "read", "write", "output",
                                              "rotation_tolerance"};
   ExpectOK("file: rigid_body, coupling, ref_condition", [&]
   {
      CheckKeys(Json::parse(R"({"rigid_body": {}, "coupling": {}, "ref_condition": {}})"),
                top, "file");
   });
   ExpectError("file: rigidbody", [&]
   {
      CheckKeys(Json::parse(R"({"rigidbody": {}})"), top, "file");
   }, {"did you mean \"rigid_body\""});
   ExpectError("coupling: centre", [&]
   {
      CheckKeys(Json::parse(R"({"centre": [0, 0, 0]})"), coupling, "coupling");
   }, {"\"centre\"", "\"coupling\"", "did you mean \"center\""});
   ExpectOK("coupling: output, rotation_tolerance", [&]
   {
      CheckKeys(Json::parse(R"({"output": "body.txt", "rotation_tolerance": 1e-8})"),
                coupling, "coupling");
   });
   ExpectError("coupling: rotation_tol", [&]
   {
      CheckKeys(Json::parse(R"({"rotation_tol": 1e-8})"), coupling, "coupling");
   }, {"unknown key \"rotation_tol\"", "rotation_tolerance"});

   // Invalid values in "rigid_body"
   struct Case { std::string name; Json body; std::string part; };
   const std::vector<Case> cases =
   {
      {"dimension missing",        With("dimension", ""),            "dimension (2 or 3) is required"},
      {"dimension 4",              With("dimension", 4),             "dimension should be 2 or 3"},
      {"dimension 2.5",            With("dimension", 2.5),           "dimension (2 or 3) is required"},
      {"mass missing",             With("mass", ""),                 "mass is required"},
      {"mass zero",                With("mass", 0.0),                "mass should be positive"},
      {"mass negative",            With("mass", -1.0),               "mass should be positive"},
      {"I0 missing",               With("I0", ""),                   "I0 is required"},
      {"I0 wrong size",            With("I0", I2),                   "I0 should be 3x3"},
      {"I0 not symmetric",         With("I0", Json::parse("[[1,1,0],[0,1,0],[0,0,1]]")),
                                   "I0 should be symmetric positive definite"},
      {"I0 not positive definite", With("I0", Json::parse("[[1,0,0],[0,-1,0],[0,0,1]]")),
                                   "I0 should be symmetric positive definite"},
      {"Ct wrong size",            With("Ct", I2),                   "Ct should be 3x3"},
      {"Kt wrong size",            With("Kt", I2),                   "Kt should be 3x3"},
      {"Cr wrong size",            With("Cr", I2),                   "Cr should be 3x3"},
      {"Cr_body wrong size",       With("Cr_body", I2),              "Cr_body should be 3x3"},
      {"Kr wrong size",            With("Kr", I2),                   "Kr should be 3x3"},
      {"Kr_body wrong size",       With("Kr_body", I2),              "Kr_body should be 3x3"},
      {"matrix rows differ",       With("Kr", Json::parse("[[1,0,0],[0,1],[0,0,1]]")),
                                   "matrix rows differ in length"},
      {"dt negative",              With("dt", -0.1),                 "dt should be positive"},
      {"max_rotation_per_step zero", With("max_rotation_per_step", 0.0), "max_rotation_per_step should be positive"},
      {"mass not a number",        With("mass", "heavy"),            "\"rigid_body/mass\": type must be number"},
      {"I0 entry not a number",    With("I0", Json::parse(R"([[1,0,0],[0,1,0],[0,0,"a"]])")),
                                   "\"rigid_body/I0\": type must be number"},
      {"dt not a number",          With("dt", Json::array()),        "\"rigid_body/dt\": type must be number"},
   };
   for (const auto &c: cases)
   {
      ExpectError("rigid_body: " + c.name, [&] { Construct(c.body); }, {c.part});
   }

   // Wrong types in "initial_condition" name the entry
   ExpectError("initial_condition: x not an array",
               [] { Construct(With("x", 3, "initial_condition")); },
               {"\"initial_condition/x\": type must be array"});
   ExpectError("initial_condition: t not a number",
               [] { Construct(With("t", "now", "initial_condition")); },
               {"\"initial_condition/t\": type must be number"});

   // Matrices may also be given as a flat, square array (row by row)
   ExpectOK("flat matrix input (Kr as 9 numbers)", []
   {
      Construct(With("Kr", Json::parse("[1, 0, 0, 0, 2, 0, 0, 0, 3]")));
   });
   ExpectError("flat matrix input, not square (5 numbers)",
               [] { Construct(With("Kr", Json::parse("[1, 0, 0, 0, 2]"))); },
               {"\"rigid_body/Kr\": flat matrix is not square"});
   ExpectOK("flat matrix equals nested matrix", []
   {
      const Matrix a = Json::parse("[1, 2, 3, 4]").get<Matrix>();
      const Matrix b = Json::parse("[[1, 2], [3, 4]]").get<Matrix>();
      if (a != b) { throw std::runtime_error("flat and nested differ"); }
   });

   // Rotation given with limited precision is accepted, a clearly
   // non-orthogonal one is not
   ExpectOK("initial_condition: R with 6 digits", []
   {
      Json j = With("angles_rad", "", "initial_condition");
      j["initial_condition"]["R"] = Json::parse(
         "[[0.936293, -0.275096, 0.218351], [0.289629, 0.956425, -0.036957], [-0.198669, 0.097843, 0.975170]]");
      Construct(j);
   });
   ExpectError("initial_condition: R off by 1e-3", []
   {
      Json j = With("angles_rad", "", "initial_condition");
      j["initial_condition"]["R"] = Json::parse("[[1.001,0,0],[0,1,0],[0,0,1]]");
      Construct(j);
   }, {"\"initial_condition/R\" is not a rotation matrix"});

   // Inertia checks are relative to its size (independent of units)
   ExpectOK("I0 of a tiny body (1e-13 * identity)", []
   {
      Construct(With("I0", Matrix(1e-13*Matrix::Identity(3, 3))));
   });
   ExpectOK("I0 with large, rounded values (asymmetry 4e-15 relative)", []
   {
      Matrix I(3, 3);
      I << 1.2345678901e6, 2.3456789012e5, 0,
           2.3456789012e5 + 1e-9, 3.4567890123e6, 0,
           0, 0, 4e6;
      Construct(With("I0", I));
   });
   ExpectError("I0 asymmetric by 1e-6 relative", []
   {
      Matrix I = Matrix::Identity(3, 3);
      I(0, 1) = 1e-6;
      Construct(With("I0", I));
   }, {"I0 should be symmetric positive definite"});

   // 2D: the rotational matrices are 1x1
   ExpectError("rigid_body 2D: Kr given as 2x2", []
   {
      Construct(Json::parse(R"({"dimension": 2, "mass": 1, "I0": [[1]], "Kr": [[1,0],[0,1]]})"));
   }, {"Kr should be 1x1"});

   // Invalid values in "initial_condition"
   const std::vector<Case> states =
   {
      {"x wrong size",          With("x", {0, 0}, "initial_condition"),       "\"initial_condition/x\" has 2 components, expected 3"},
      {"v wrong size",          With("v", {0, 0, 0, 0}, "initial_condition"), "\"initial_condition/v\" has 4 components, expected 3"},
      {"w wrong size",          With("w", {0}, "initial_condition"),          "\"initial_condition/w\" has 1 components, expected 3"},
      {"radians wrong size",    With("angles_rad", {0.1, 0.2}, "initial_condition"), "\"initial_condition/angles_rad\" has 2 components"},
   };
   for (const auto &c: states)
   {
      ExpectError("initial_condition: " + c.name, [&] { Construct(c.body); }, {c.part});
   }
   ExpectError("initial_condition: R wrong size", []
   {
      Json j = With("angles_rad", "", "initial_condition");
      j["initial_condition"]["R"] = I2;
      Construct(j);
   }, {"\"initial_condition/R\" has 2 components, expected 3"});
   ExpectError("initial_condition: R not a rotation (scaled)", []
   {
      Json j = With("angles_rad", "", "initial_condition");
      j["initial_condition"]["R"] = Json::parse("[[2,0,0],[0,2,0],[0,0,2]]");
      Construct(j);
   }, {"\"initial_condition/R\" is not a rotation matrix"});
   ExpectError("initial_condition: R a reflection (det = -1)", []
   {
      Json j = With("angles_rad", "", "initial_condition");
      j["initial_condition"]["R"] = Json::parse("[[1,0,0],[0,1,0],[0,0,-1]]");
      Construct(j);
   }, {"\"initial_condition/R\" is not a rotation matrix"});

   // Run time checks
   ExpectError("ComputeMotion: force of wrong size", []
   {
      RigidBody rb(ValidBody());
      rb.ComputeMotion(0.1, Vector::Zero(2), Vector::Zero(3));
   }, {"load of wrong size"});
   ExpectError("ComputeMotion: dt = 0", []
   {
      RigidBody rb(ValidBody());
      rb.ComputeMotion(0.0, Vector::Zero(3), Vector::Zero(3));
   }, {"dt should be positive"});
   ExpectError("missing input file", []
   {
      RigidBody rb("does-not-exist.json", "rigid_body");
   }, {"could not be opened"});

   std::printf("\n%d failure(s)\n", failures);
   return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
