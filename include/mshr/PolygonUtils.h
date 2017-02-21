// Copyright (C) 2016 Benjamin Kehlet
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

#ifndef __MSHR_POLYGONSUTILS_H
#define __MSHR_POLYGONUTILS_H


#include <dolfin/geometry/Point.h>

#include <vector>


namespace mshr
{
   class PolygonUtils
   {
     public:
      /// Computes the constrained delaunay triangulation.
      /// If constraints is non-empty, then it must contain the edges that
      /// bounds the domain (ie. the outer boundary of the polygon). Constraints
      /// can contain other edges as well. If constraints is empty then the
      /// sequence of the vertices is assumed define the polygon.
     static std::vector<std::array<std::size_t, 3>>
       triangulate_polygon(const std::vector<std::array<double, 2>>& vertices,
                           const std::vector<std::array<std::size_t, 2>>& constraints =
                             std::vector<std::array<std::size_t, 2>>());


   };
}
   

#endif
