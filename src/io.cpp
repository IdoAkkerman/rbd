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
#include <cctype>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <vector>

#include "io.hpp"

namespace nlohmann
{
//=========================================================
// Vector
//=========================================================
void adl_serializer<rbd::Vector>::to_json(json &j, const rbd::Vector &v)
{
   j = std::vector<double>(v.data(), v.data() + v.size());
}

void adl_serializer<rbd::Vector>::from_json(const json &j, rbd::Vector &v)
{
   const auto tmp = j.get<std::vector<double>>();
   v = Eigen::Map<const rbd::Vector>(tmp.data(), tmp.size());
}

//=========================================================
// Matrix
//=========================================================
void adl_serializer<rbd::Matrix>::to_json(json &j, const rbd::Matrix &m)
{
   j = json::array();
   for (Eigen::Index i = 0; i < m.rows(); i++)
   {
      j.push_back(rbd::Vector(m.row(i).transpose()));
   }
}

void adl_serializer<rbd::Matrix>::from_json(const json &j, rbd::Matrix &m)
{
   if (!j.is_array() || j.empty())
   {
      throw std::invalid_argument("matrix must be a non-empty json array");
   }

   if (j.front().is_array())
   {
      // Nested rows: [[a, b], [c, d]]
      const auto rows = j.get<std::vector<std::vector<double>>>();
      const std::size_t n = rows.size();
      m.resize(n, rows[0].size());
      for (std::size_t i = 0; i < n; i++)
      {
         if (rows[i].size() != rows[0].size())
         {
            throw std::invalid_argument("matrix rows differ in length");
         }
         for (std::size_t k = 0; k < rows[i].size(); k++)
         {
            m(i, k) = rows[i][k];
         }
      }
   }
   else
   {
      // Flat square: [a, b, c, d]
      const auto flat = j.get<std::vector<double>>();
      const auto n = static_cast<Eigen::Index>(std::lround(std::sqrt(flat.size())));
      if (static_cast<std::size_t>(n*n) != flat.size())
      {
         throw std::invalid_argument("flat matrix is not square");
      }
      m = Eigen::Map<const rbd::Matrix>(flat.data(), n, n);
   }
}
}

namespace rbd
{

//=========================================================
// Read a complete json file
//=========================================================
Json ReadJsonFile(const std::string &fileName)
{
   std::ifstream file(fileName);
   if (!file)
   {
      throw std::runtime_error("file " + fileName + " could not be opened");
   }
   return Json::parse(file);
}

//=========================================================
// Input validation
//=========================================================
namespace
{
// Case insensitive edit (Levenshtein) distance
std::size_t EditDistance(const std::string &a, const std::string &b)
{
   std::vector<std::size_t> row(b.size() + 1);
   for (std::size_t j = 0; j <= b.size(); j++) { row[j] = j; }

   for (std::size_t i = 1; i <= a.size(); i++)
   {
      std::size_t diag = row[0];
      row[0] = i;
      for (std::size_t j = 1; j <= b.size(); j++)
      {
         const bool same = std::tolower(static_cast<unsigned char>(a[i-1])) ==
                           std::tolower(static_cast<unsigned char>(b[j-1]));
         const std::size_t next = std::min({row[j] + 1, row[j-1] + 1,
                                            diag + (same ? 0 : 1)});
         diag = row[j];
         row[j] = next;
      }
   }
   return row[b.size()];
}
}

void CheckKeys(const Json &j, const std::vector<std::string> &allowed,
               const std::string &context,
               const std::map<std::string, std::string> &renamed)
{
   if (!j.is_object())
   {
      throw std::invalid_argument("\"" + context + "\" should be a json object");
   }

   for (const auto &item: j.items())
   {
      const std::string &key = item.key();
      if (std::find(allowed.begin(), allowed.end(), key) != allowed.end())
      {
         continue;
      }

      const auto old = renamed.find(key);
      if (old != renamed.end())
      {
         throw std::invalid_argument("key \"" + key + "\" in \"" + context +
                                     "\" has been renamed to \"" + old->second + "\"");
      }

      std::string msg = "unknown key \"" + key + "\" in \"" + context + "\"";

      // Suggest the closest allowed key, if close enough to be a typo
      std::size_t best = 3;
      std::string suggestion;
      for (const auto &a: allowed)
      {
         const std::size_t d = EditDistance(key, a);
         if (d < best) { best = d; suggestion = a; }
      }
      if (!suggestion.empty()) { msg += " (did you mean \"" + suggestion + "\"?)"; }

      msg += ". Allowed keys:";
      for (const auto &a: allowed) { msg += " " + a; }
      throw std::invalid_argument(msg);
   }
}

//=========================================================
// Error while reading an entry
//=========================================================
void detail::ThrowReadError(const std::string &context, const char *key,
                            const std::exception &e)
{
   // Drop nlohmann's "[json.exception.type_error.302] " prefix
   std::string reason = e.what();
   if (!reason.empty() && reason[0] == '[')
   {
      const auto pos = reason.find("] ");
      if (pos != std::string::npos) { reason = reason.substr(pos + 2); }
   }

   const std::string where = context.empty() ? key : context + "/" + key;
   throw std::invalid_argument("\"" + where + "\": " + reason);
}

} // namespace rbd
