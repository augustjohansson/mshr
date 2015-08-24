// Copyright (C) 2015 Benjamin Kehlet
//
// This file is part of mshr.
//
// mshr is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
// 
// mshr is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
// 
// You should have received a copy of the GNU General Public License
// along with mshr.  If not, see <http://www.gnu.org/licenses/>.
//

#include <mshr/MeshFileReader.h>

#include <dolfin/geometry/Point.h>
#include <dolfin/common/constants.h>
#include <dolfin/log/LogStream.h>
#include <dolfin/log/log.h>

#define BOOST_FILESYSTEM_NO_DEPRECATED
#include <boost/filesystem.hpp>
#include <boost/tokenizer.hpp>
#include <boost/algorithm/string.hpp>

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <algorithm>
#include <string>
#include <map>

namespace
{
  inline double strToDouble(const std::string& s)
  {
    std::istringstream is(s);
    double val;
    is >> val;

    return val;
  }

  inline std::size_t strToUint(const std::string& s)
  {
    std::istringstream is(s);
    std::size_t val;
    is >> val;

    return val;
  }


inline void get_next_line(std::ifstream& file, std::string& line, std::size_t &lineno)
{
  std::getline(file, line);
  lineno++;
}

} // end anonymous namespace
//-----------------------------------------------------------------------------
namespace mshr
{

void MeshFileReader::read(const std::string filename,
                          std::vector<std::array<double, 3>>& vertices,
                          std::vector<std::array<std::size_t, 3>>& facets)
{

  dolfin::log(dolfin:: TRACE, "Reading surface from %s ", filename.c_str());

  typedef boost::tokenizer<boost::char_separator<char> > tokenizer;

  std::ifstream file(filename.c_str());
  if (!file.is_open())
  {
    dolfin::dolfin_error("MeshFileReader.cpp",
                         "open .mesh file to read 3D surface",
                         "Failed to open file");
  }

  std::string line;
  std::size_t lineno = 0;
  const boost::char_separator<char> sep(" ");

  // Read the first line and trim away whitespaces
  get_next_line(file, line, lineno);
  boost::algorithm::trim(line);

  while (true)
  {
    tokenizer tokens(line, sep);
    tokenizer::iterator tok_iter = tokens.begin();

    if (*tok_iter != "Vertex")
      break;

    ++tok_iter;
    dolfin_assert(strToUint(*tok_iter) == vertices.size()+1);
    ++tok_iter;
    
    const double x = strToDouble(*tok_iter); ++tok_iter;
    const double y = strToDouble(*tok_iter); ++tok_iter;
    const double z = strToDouble(*tok_iter); ++tok_iter;

    std::array<double, 3> vertex = {{x, y, z}};
    vertices.push_back(vertex);

    // Get next line
    get_next_line(file, line, lineno);
    boost::algorithm::trim(line);
  }

  dolfin::log(dolfin::TRACE, "Read %u vertices from file", vertices.size());

  while (file.good())
  {
    tokenizer tokens(line, sep);
    tokenizer::iterator tok_iter = tokens.begin();

    dolfin_assert(*tok_iter == "Vertex");
    tok_iter++;

    dolfin_assert(strToUint(*tok_iter) == facets.size()+1);
    tok_iter++;
    
    const std::size_t v0 = strToUint(*tok_iter)-1;
    tok_iter++;
    const std::size_t v1 = strToUint(*tok_iter)-1;
    tok_iter++;
    const std::size_t v2 = strToUint(*tok_iter)-1;

    //std::vector<std::size_t> facet{{ v0, v1, v2}};
    facets.push_back(std::array<std::size_t, 3>{v0, v1, v2});
    
    // Get next line
    get_next_line(file, line, lineno);
    boost::algorithm::trim(line);

  }

  
  dolfin::log(dolfin::TRACE, "Read %u facets from file", facets.size());
  dolfin::log(dolfin::TRACE, "Done reading surface from file");
}

}
