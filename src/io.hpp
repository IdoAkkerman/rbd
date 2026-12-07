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
#ifndef RBD_IO_HPP
#define RBD_IO_HPP

#include <map>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include "linalg.hpp"

namespace rbd
{
using Json = nlohmann::json;
}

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
struct adl_serializer<rbd::Vector>
{
   static void to_json(json &j, const rbd::Vector &v);
   static void from_json(const json &j, rbd::Vector &v);
};

template <>
struct adl_serializer<rbd::Matrix>
{
   static void to_json(json &j, const rbd::Matrix &m);
   static void from_json(const json &j, rbd::Matrix &m);
};
}

namespace rbd
{

//=========================================================
// Helpers
//=========================================================
// Parse a json file; throws std::runtime_error if it cannot be read
Json ReadJsonFile(const std::string &fileName);

// Input validation: throws std::invalid_argument if j is not an object or
// contains a key that is not in `allowed`. The message names `context`
// and, for a likely misspelling, the closest allowed key. `renamed` maps
// keys of earlier versions to their new name, for a clear message.
void CheckKeys(const Json &j, const std::vector<std::string> &allowed,
               const std::string &context,
               const std::map<std::string, std::string> &renamed = {});

namespace detail
{
// Used by ReadOptional: throws std::invalid_argument for a value that
// could not be read, naming "context/key" and the reason (e.g. the type)
[[noreturn]] void ThrowReadError(const std::string &context, const char *key,
                                 const std::exception &e);
}

// Set value from j[key] if the key exists; leave it untouched otherwise
template <typename T>
void ReadOptional(const Json &j, const char *key, T &value, const std::string &context = "")
{
   if (!j.contains(key)) { return; }
   try
   {
      j.at(key).get_to(value);
   }
   catch (const std::exception &e)
   {
      detail::ThrowReadError(context, key, e);
   }
}

} // namespace rbd

#endif
