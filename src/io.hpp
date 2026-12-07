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
#ifndef RBD_IO_HPP
#define RBD_IO_HPP

#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include "linalg.hpp"

using Json = nlohmann::json;

//=========================================================
// Json <-> Vector / Matrix conversion
//
// These specialisations hook into nlohmann's conversion
// machinery, so one can simply write
//    Matrix m = j.get<Matrix>();   Json j = m;
//
//   Vector : [a, b, c]
//   Matrix : [[a, b], [c, d]]   (rows; a flat square array
//                                [a, b, c, d] is accepted too)
//=========================================================
namespace nlohmann
{
template <>
struct adl_serializer<Vector>
{
   static void to_json(json &j, const Vector &v);
   static void from_json(const json &j, Vector &v);
};

template <>
struct adl_serializer<Matrix>
{
   static void to_json(json &j, const Matrix &m);
   static void from_json(const json &j, Matrix &m);
};
}

//=========================================================
// Helpers
//=========================================================
// Parse a json file; throws std::runtime_error if it cannot be read
Json ReadJsonFile(const std::string &fileName);

// Input validation: throws std::invalid_argument if j is not an object or
// contains a key that is not in `allowed`. The message names `context`
// and, for a likely misspelling, the closest allowed key.
void CheckKeys(const Json &j, const std::vector<std::string> &allowed,
               const std::string &context);

// Throws std::invalid_argument for a value that could not be read,
// naming "context/key" and the reason (e.g. the wrong type)
[[noreturn]] void ThrowReadError(const std::string &context, const char *key,
                                 const std::exception &e);

// Set value from j[key] if the key exists; leave it untouched otherwise
template <typename T>
void ReadJson(const Json &j, const char *key, T &value, const std::string &context = "")
{
   if (!j.contains(key)) { return; }
   try
   {
      j.at(key).get_to(value);
   }
   catch (const std::exception &e)
   {
      ThrowReadError(context, key, e);
   }
}

#endif
