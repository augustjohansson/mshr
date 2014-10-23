// Copyright (C) 2012 Anders Logg, 2012, 2014 Benjamin Kehlet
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

#include <mshr/CSGPrimitives3D.h>

#include <dolfin/math/basic.h>
#include <dolfin/log/log.h>
#include <dolfin/log/LogStream.h>

#include <sstream>

#include "Common.h"

namespace mshr
{
//-----------------------------------------------------------------------------
CSGPrimitive3D::CSGPrimitive3D()
{}
//-----------------------------------------------------------------------------


//-----------------------------------------------------------------------------
// Sphere
//-----------------------------------------------------------------------------
Sphere::Sphere(dolfin::Point center, double radius, std::size_t segments)
  : c(center), r(radius), _segments(segments)
{
  if (r < DOLFIN_EPS)
  {
    dolfin::dolfin_error("CSGPrimitives3D.cpp",
                         "Create sphere",
                         "Sphere with center (%f, %f, %f) has zero or negative radius", c.x(), c.y(), c.z());
  }

  if (segments < 1)
  {
    dolfin::dolfin_error("CSGPrimitives3D.cpp",
		 "Create sphere",
		 "Can't create sphere with zero segments");
  }
}
//-----------------------------------------------------------------------------
std::string Sphere::str(bool verbose) const
{
  std::stringstream s;

  if (verbose)
  {
    s << "<Sphere with center at " << c << " "
      << "and radius " << r << ">";
  }
  else
    s << "Sphere(" << c << ", " << r << ")";

  return s.str();
}
//-----------------------------------------------------------------------------
bool Sphere::is_sharp(dolfin::Point /* a */,
                      dolfin::Point /* b */,
                      double /* angle_bound */) const
{
  return false;
}
//-----------------------------------------------------------------------------
CSGGeometry::Location Sphere::locate(dolfin::Point a) const
{
  const double d = a.distance(c);

  if (d < DOLFIN_EPS)
    return BOUNDARY;
  else if (d > 0)
    return EXTERIOR;
  else
    return INTERIOR;
}

//-----------------------------------------------------------------------------
// Box
//-----------------------------------------------------------------------------
Box::Box(dolfin::Point p1, dolfin::Point p2)
  : a(dolfin::Point(std::min(p1.x(), p2.x()), std::min(p1.y(), p2.y()), std::min(p1.z(), p2.z()))),
    b(dolfin::Point(std::max(p1.x(), p2.x()), std::max(p1.y(), p2.y()), std::max(p1.z(), p2.z())))
{
  if (dolfin::near(a.x(), b.x()) || dolfin::near(a.y(), b.y()) || dolfin::near(a.z(), b.z()))
  {
    std::stringstream s;
    s << "Box with corner " << a.str() << " and " << b.str() << " degenerated";

    dolfin::dolfin_error("CSGPrimitives3D.cpp",
                         "Create axis aligned box",
                         s.str());
  }
}
//-----------------------------------------------------------------------------
std::string Box::str(bool verbose) const
{
  std::stringstream s;

  if (verbose)
  {
    s << "<Box with first corner at (" << a.str(true) << ") "
      << "and second corner at (" << b.str(true) << ")>";
  }
  else
  {
    s << "Box(" << a.str(false) << ", " << b.str(false) << ")";
  }

  return s.str();
}
//-----------------------------------------------------------------------------
bool Box::is_sharp(dolfin::Point p, dolfin::Point q, double angle_bound) const
{
  dolfin::cout << "Testing sharp segment: " << p << ", " << q << dolfin::endl;
  dolfin::cout << "Angle bound: " << angle_bound << dolfin::endl;

  if ( angle_bound > 90 )
    return false;

  // Iterate through all vertices (except the last one)
  for (uint i = 0; i < 7; i++)
  {
    const double x1 = (i%2 == 0 ? p[0] : q[0]);
    const double y1 = ( (i/2)%2 == 0 ? p[1] : q[1] );
    const double z1 = ( (i/4)%2 == 0 ? p[2] : q[2] );

    dolfin::Point p1(x1, y1, z1);
    for (uint j = i+1; j < 8; j++)
    {
      const double x2 = ( j    %2 == 0 ? p[0] : q[0] );
      const double y2 = ( (j/2)%2 == 0 ? p[1] : q[1] );
      const double z2 = ( (j/4)%2 == 0 ? p[2] : q[2] );

      dolfin::Point p2(x2, y2, z2);

      dolfin::cout << "Testing if " << p << " is on (" << p1 << ", " << p2 << ")" << dolfin::endl;
      dolfin::cout << "Testing if " << q << " is on (" << p1 << ", " << p2 << ")" << dolfin::endl;

      if( point_on_segment(p1, p2, p) &&
          point_on_segment(p1, p2, q))
        return true;
    }
  }

  return false;
}
//-----------------------------------------------------------------------------
CSGGeometry::Location Box::locate(dolfin::Point p) const
{
  if (p.x() < a.x()-DOLFIN_EPS || p.x() > b.x()+DOLFIN_EPS ||
      p.y() < a.y()-DOLFIN_EPS || p.y() > b.y()+DOLFIN_EPS ||
      p.z() < a.z()-DOLFIN_EPS || p.z() > b.z()+DOLFIN_EPS)
    return EXTERIOR;
  else if (p.x() > a.x()+DOLFIN_EPS && p.x() < b.x()-DOLFIN_EPS &&
           p.y() > a.y()+DOLFIN_EPS && p.y() < b.y()-DOLFIN_EPS &&
           p.z() > a.z()+DOLFIN_EPS && p.z() < b.z()-DOLFIN_EPS)
    return INTERIOR;
  else
    return BOUNDARY;
}
//-----------------------------------------------------------------------------
// Cylinder
//-----------------------------------------------------------------------------
Cylinder::Cylinder(dolfin::Point top, 
                   dolfin::Point bottom, 
                   double top_radius, 
                   double bottom_radius,
                   std::size_t segments)
  : _top(top), _bottom(bottom), _top_radius(top_radius),
    _bottom_radius(bottom_radius), _segments(segments)
{
  if (dolfin::near(top_radius, 0.0) && dolfin::near(bottom_radius, 0.0))
  {
    dolfin::dolfin_error("CSGPrimitives3D.cpp",
		   "Create cylinder",
		   "Cylinder with zero thickness");
  }

  if (top.distance(bottom) < DOLFIN_EPS)
  {
    dolfin::dolfin_error("CSGPrimitives3D.cpp",
                         "Create cylinder",
                         "Cylinder with zero length");
  }
}
//-----------------------------------------------------------------------------
std::string Cylinder::str(bool verbose) const
{
  std::stringstream s;
  if (verbose)
  {
    s << "<Cylinder with top at " << _top << ", top radius " << _top_radius
      << " and bottom at " << _bottom << ", bottom radius "
      << _bottom_radius << ", with " << _segments << " segments>";
  }
  else
  {
    s << "Cylinder( " << _top << ", " << _bottom << ", " << _top_radius
      << ", " << _bottom_radius << " )";
  }

  return s.str();
}
//-----------------------------------------------------------------------------
bool Cylinder::is_sharp(dolfin::Point a , dolfin::Point b ,
                        double /* angle_bound */) const
{
  // Check is both points are in the top endcap plane
  if (_top_radius > DOLFIN_EPS &&
      dolfin::near( (a-_top).dot(_bottom-_top), 0 ) &&
      dolfin::near( (b-_top).dot(_bottom-_top), 0 ) &&
      dolfin::near( a.distance(_top), _top_radius) &&
      dolfin::near( b.distance(_top), _top_radius) )
    return true;

  // and the bottom endcap plane
  if ( _bottom_radius > DOLFIN_EPS &&
       dolfin::near( (a-_bottom).dot(_bottom-_top), 0 ) &&
       dolfin::near( (b-_bottom).dot(_bottom-_top), 0 ) &&
       dolfin::near( a.distance(_bottom), _bottom_radius) &&
       dolfin::near( b.distance(_bottom), _bottom_radius) )
    return true;

  return false;
}
//-----------------------------------------------------------------------------
CSGGeometry::Location Cylinder::locate(dolfin::Point p) const
{
  const dolfin::Point c = _top-_bottom;
  const double t = (_bottom.dot(c) - p.dot(c))/c.dot(c);

  if (t < -DOLFIN_EPS || t > 1.0+DOLFIN_EPS)
    return EXTERIOR;

  const dolfin::Point center_projection = _bottom + t*c;
  const double distance_to_center = p.distance(center_projection);
  const double r_t = (center_projection.distance(_bottom)/_top.distance(_bottom))*(_top_radius-_bottom_radius);


  if ( distance_to_center > r_t+DOLFIN_EPS )
    return EXTERIOR;

  else if (t > DOLFIN_EPS && t < 1.0-DOLFIN_EPS &&
           distance_to_center < r_t-DOLFIN_EPS)
    return INTERIOR;

  else
    return BOUNDARY;
}
//-----------------------------------------------------------------------------
Tetrahedron::Tetrahedron(dolfin::Point a,
                         dolfin::Point b, 
                         dolfin::Point c, 
                         dolfin::Point d)
  : a(a), b(b), c(c), d(d)
{
  // TODO: Check validity of coordinates
}
//-----------------------------------------------------------------------------
/// Informal string representation
std::string Tetrahedron::str(bool verbose) const
{
  std::stringstream s;
  if (verbose)
  {
    s << "<Tetrahedron with points at " << a << ", " << b << ", "
      << c << ", " << d << ">";
  }
  else
  {
    s << "Tetrahedron( " << a << ", " << b << ", " << c << ", "
      << d << ")";
  }
  return s.str();
}
//-----------------------------------------------------------------------------
bool Tetrahedron::is_sharp(dolfin::Point p, dolfin::Point q,
                           double /* angle_bound */) const
{
  return ( point_on_segment(a, b, p) && point_on_segment(a, b, q) ) ||
         ( point_on_segment(a, c, p) && point_on_segment(a, c, q) ) ||
         ( point_on_segment(a, d, p) && point_on_segment(a, d, q) ) ||
         ( point_on_segment(b, c, p) && point_on_segment(b, c, q) ) ||
         ( point_on_segment(b, d, p) && point_on_segment(b, d, q) ) ||
         ( point_on_segment(c, d, p) && point_on_segment(c, d, q) );
}
//-----------------------------------------------------------------------------
Surface3D::Surface3D(std::string filename, double degenerate_tolerance) 
 : _filename(filename), degenerate_tolerance(degenerate_tolerance)
{
  // Do nothing
}
//-----------------------------------------------------------------------------
std::string Surface3D::str(bool verbose) const
{
  return std::string("Surface3D from file ") + _filename;
}
//-----------------------------------------------------------------------------
}
