// Copyright (C) 2014 Benjamin Kehlet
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

#include <dolfin/geometry/Point.h>

namespace mshr
{
  // Check if a point x is on the line segment from a to b.
  inline bool point_on_segment(dolfin::Point a, dolfin::Point b, dolfin::Point x, double tolerance=DOLFIN_EPS)
  {
    const dolfin::Point n = b-a;
    
    const double t = (n.dot(x)-n.dot(a))/n.dot(n);

    if (t < -tolerance || t > 1.0+tolerance)
      return false;

    const dolfin::Point proj = a + t*n;
    return x.distance(proj) < tolerance;
  }

}
