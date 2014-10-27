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
void Sphere::normal(std::vector<dolfin::Point>& n, dolfin::Point p) const
{
  n.push_back(p-c);
  n.back() /= n.back().norm();
  dolfin_assert(dolfin::near(n.back().norm(), 1.0));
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
void Box::normal(std::vector<dolfin::Point>& n, dolfin::Point p) const
{
  if (dolfin::near(p.x(), a.x()))
    n.push_back(dolfin::Point(-1,0,0));
  if (dolfin::near(p.x(), b.x()))
    n.push_back(dolfin::Point(1,0,0));

  if (dolfin::near(p.y(), a.y()))
    n.push_back(dolfin::Point(0,-1,0));
  if (dolfin::near(p.y(), b.y()))
    n.push_back(dolfin::Point(0,1,0));

  if (dolfin::near(p.z(), a.z()))
    n.push_back(dolfin::Point(0,0,-1));
  if (dolfin::near(p.z(), b.z()))
    n.push_back(dolfin::Point(0,0,1));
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
void Cylinder::normal(std::vector<dolfin::Point>& n, dolfin::Point p) const
{
  if ((dolfin::near(_top_radius, 0.0) &&
       dolfin::near(_top.x(), p.x()) &&
       dolfin::near(_top.y(), p.y()) &&
       dolfin::near(_top.z(), p.z())) ||
      (dolfin::near(_top_radius, 0.0) &&
       dolfin::near(_top.x(), p.x()) &&
       dolfin::near(_top.y(), p.y()) &&
       dolfin::near(_top.z(), p.z())))
  {
    std::ostringstream msg("Possible singular point at ");
    msg << p.str();
    dolfin::warning(msg.str());
  }

  // project p onto center line
  const dolfin::Point c = _top-_bottom;
  const double t = (c.dot(p)-c.dot(_bottom))/c.dot(c);
  const dolfin::Point center_proj = _bottom + t*c;

  // if point is at endcap, add up- or downwards normal
  if (t < DOLFIN_EPS)
  {
    n.push_back(c/(-c.norm()));

    if (!dolfin::near(p.distance(_bottom), _bottom_radius))
      return;
  }

  if (dolfin::near(t, _top.distance(_bottom)))
  {
    n.push_back(c/c.norm());

    if (!dolfin::near(p.distance(_top), _top_radius))
      return;
  }


  const dolfin::Point center_direction = (p-center_proj)/p.distance(center_proj);

  const bool upwards = t < .5;
  const dolfin::Point periferi = (upwards ? _top : _bottom) + center_direction*(upwards ? _top_radius : _bottom_radius);

  const dolfin::Point a = periferi-p;
  const double t2 = (p.dot(a)-_bottom.dot(a))/c.dot(a);

  const dolfin::Point normal = _bottom + c*t2;
  n.push_back(normal/normal.norm());
}
//-----------------------------------------------------------------------------
Tetrahedron::Tetrahedron(dolfin::Point a,
                         dolfin::Point b, 
                         dolfin::Point c, 
                         dolfin::Point d)
  : vertices({a, b, c, d})
{
  if (dolfin::near(det(), 0.0))
  {
    dolfin::dolfin_error("CSGPrimitives3D.cpp",
                         "creating tetrahedron primitive",
                         "tetrahedron is degenerate (points are coplanar)");
  }
}
//-----------------------------------------------------------------------------
/// Informal string representation
std::string Tetrahedron::str(bool verbose) const
{
  const dolfin::Point& a = vertices[0];
  const dolfin::Point& b = vertices[1];
  const dolfin::Point& c = vertices[2];
  const dolfin::Point& d = vertices[3];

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
  const dolfin::Point& a = vertices[0];
  const dolfin::Point& b = vertices[1];
  const dolfin::Point& c = vertices[2];
  const dolfin::Point& d = vertices[3];

  return ( point_on_segment(a, b, p) && point_on_segment(a, b, q) ) ||
         ( point_on_segment(a, c, p) && point_on_segment(a, c, q) ) ||
         ( point_on_segment(a, d, p) && point_on_segment(a, d, q) ) ||
         ( point_on_segment(b, c, p) && point_on_segment(b, c, q) ) ||
         ( point_on_segment(b, d, p) && point_on_segment(b, d, q) ) ||
         ( point_on_segment(c, d, p) && point_on_segment(c, d, q) );
}
//-----------------------------------------------------------------------------
double Tetrahedron::det() const
{
  // compute determinant of linear system for transforming to barycentric coordinates.
  // used when determining if tetrahedron is degenerate.
  // see locate() for explanation

  const dolfin::Point& a = vertices[0];
  const dolfin::Point& b = vertices[1];
  const dolfin::Point& c = vertices[2];
  const dolfin::Point& d = vertices[3];

  return a[0]*b[1]*c[2] - a[0]*b[1]*d[2] - a[0]*b[2]*c[1] + a[0]*b[2]*d[1] + a[0]*c[1]*d[2] - a[0]*c[2]*d[1] - a[1]*b[0]*c[2] + a[1]*b[0]*d[2] + a[1]*b[2]*c[0] - a[1]*b[2]*d[0] - a[1]*c[0]*d[2] + a[1]*c[2]*d[0] + a[2]*b[0]*c[1] - a[2]*b[0]*d[1] - a[2]*b[1]*c[0] + a[2]*b[1]*d[0] + a[2]*c[0]*d[1] - a[2]*c[1]*d[0] - b[0]*c[1]*d[2] + b[0]*c[2]*d[1] + b[1]*c[0]*d[2] - b[1]*c[2]*d[0] - b[2]*c[0]*d[1] + b[2]*c[1]*d[0];
}
//-----------------------------------------------------------------------------
CSGGeometry::Location Tetrahedron::locate(dolfin::Point p) const
{
  // Compute barycenter coordinates, by solving linear system
  // with Cramers rule (gaussian eliminiation and LU gives numerical problems).
  // Sympy code:
  // x_a, x_b, x_c, x_d = sympy.symbols( "a[0] b[0] c[0] d[0]" )
  // y_a, y_b, y_c, y_d = sympy.symbols( "a[1] b[1] c[1] d[1]" )
  // z_a, z_b, z_c, z_d = sympy.symbols( "a[2] b[2] c[2] d[2]" )
  // x_p, y_p, z_p = sympy.symbols( "p[0] p[1] p[2]" )

  // A_columns = [(x_a-x_d, y_a-y_d, z_a-z_d),
  //              (x_b-x_d, y_b-y_d, z_b-z_d),
  //              (x_c-x_d, y_c-y_d, z_c-z_d)]

  // rhs = (x_p-x_d, y_p-y_d, z_p-z_d)

  // T = sympy.Matrix(A_columns).transpose()

  // for i in range(3) :
  //     A = A_columns[:]
  //     A[i] = rhs

  //     T = sympy.Matrix(A).transpose()
  //     print T.det()

  const double determinant = det();

  const dolfin::Point& a = vertices[0];
  const dolfin::Point& b = vertices[1];
  const dolfin::Point& c = vertices[2];
  const dolfin::Point& d = vertices[3];

  const double l1 = (-b[0]*c[1]*d[2] + b[0]*c[1]*p[2] + b[0]*c[2]*d[1] - b[0]*c[2]*p[1] - b[0]*d[1]*p[2] + b[0]*d[2]*p[1] + b[1]*c[0]*d[2] - b[1]*c[0]*p[2] - b[1]*c[2]*d[0] + b[1]*c[2]*p[0] + b[1]*d[0]*p[2] - b[1]*d[2]*p[0] - b[2]*c[0]*d[1] + b[2]*c[0]*p[1] + b[2]*c[1]*d[0] - b[2]*c[1]*p[0] - b[2]*d[0]*p[1] + b[2]*d[1]*p[0] + c[0]*d[1]*p[2] - c[0]*d[2]*p[1] - c[1]*d[0]*p[2] + c[1]*d[2]*p[0] + c[2]*d[0]*p[1] - c[2]*d[1]*p[0])/determinant;

  const double l2 = (a[0]*c[1]*d[2] - a[0]*c[1]*p[2] - a[0]*c[2]*d[1] + a[0]*c[2]*p[1] + a[0]*d[1]*p[2] - a[0]*d[2]*p[1] - a[1]*c[0]*d[2] + a[1]*c[0]*p[2] + a[1]*c[2]*d[0] - a[1]*c[2]*p[0] - a[1]*d[0]*p[2] + a[1]*d[2]*p[0] + a[2]*c[0]*d[1] - a[2]*c[0]*p[1] - a[2]*c[1]*d[0] + a[2]*c[1]*p[0] + a[2]*d[0]*p[1] - a[2]*d[1]*p[0] - c[0]*d[1]*p[2] + c[0]*d[2]*p[1] + c[1]*d[0]*p[2] - c[1]*d[2]*p[0] - c[2]*d[0]*p[1] + c[2]*d[1]*p[0])/determinant;

  const double l3 = (-a[0]*b[1]*d[2] + a[0]*b[1]*p[2] + a[0]*b[2]*d[1] - a[0]*b[2]*p[1] - a[0]*d[1]*p[2] + a[0]*d[2]*p[1] + a[1]*b[0]*d[2] - a[1]*b[0]*p[2] - a[1]*b[2]*d[0] + a[1]*b[2]*p[0] + a[1]*d[0]*p[2] - a[1]*d[2]*p[0] - a[2]*b[0]*d[1] + a[2]*b[0]*p[1] + a[2]*b[1]*d[0] - a[2]*b[1]*p[0] - a[2]*d[0]*p[1] + a[2]*d[1]*p[0] + b[0]*d[1]*p[2] - b[0]*d[2]*p[1] - b[1]*d[0]*p[2] + b[1]*d[2]*p[0] + b[2]*d[0]*p[1] - b[2]*d[1]*p[0])/determinant;

  const double l4 = 1.0 - l1 - l2 - l3;

  // std::cout << "Barycenter coordinates: (" <<  l1 <<  ", " << l2 << ", " << l3 << ", " << l4 << ")" << std::endl;

  if (l1 > DOLFIN_EPS && l1 < 1.-DOLFIN_EPS &&
      l2 > DOLFIN_EPS && l2 < 1.-DOLFIN_EPS &&
      l3 > DOLFIN_EPS && l3 < 1.-DOLFIN_EPS &&
      l4 > DOLFIN_EPS && l4 < 1.-DOLFIN_EPS)
    return CSGGeometry::INTERIOR;

  else if (l1 < -DOLFIN_EPS || l1 > 1+DOLFIN_EPS ||
           l2 < -DOLFIN_EPS || l2 > 1+DOLFIN_EPS ||
           l3 < -DOLFIN_EPS || l3 > 1+DOLFIN_EPS ||
           l4 < -DOLFIN_EPS || l4 > 1+DOLFIN_EPS)
    return CSGGeometry::EXTERIOR;

  else return CSGGeometry::BOUNDARY;
}
//-----------------------------------------------------------------------------
void Tetrahedron::normal(std::vector<dolfin::Point>& n, dolfin::Point p) const
{
  const dolfin::Point center = (vertices[0]+vertices[1]+vertices[2]+vertices[3])/4.0;

  // Loop over facets
  for (uint i = 0; i < 2; i++)
  {
    for (uint j = i+1; j < 3; j++)
    {
      for (uint k = j+1; k < 4; k++)
      {
        const dolfin::Point& a = vertices[i];
        const dolfin::Point& b = vertices[j];
        const dolfin::Point& c = vertices[k];

        // std::cout << a << ", " << b << ", " << c << std::endl;

        // Compute the cross product of the
        const dolfin::Point e1 = (b-a)/b.distance(a);
        const dolfin::Point e2 = (c-b)/c.distance(b);
        const dolfin::Point e3 = (a-c)/a.distance(c);

        // Compute the normal from the edge that are most orthogonal to
        // each other
        dolfin::Point normal = e1.cross(e2);
        {
          dolfin::Point candidate = e2.cross(e3);
          if (candidate.norm() > normal.norm()) normal = candidate;

          candidate = e3.cross(e1);
          if (candidate.norm() > normal.norm())
            normal = candidate;
        }

        // Solve n.dot(p - a*t*n) = 0 wrt. t
        const double t = (p.dot(normal) - a.dot(normal))/normal.dot(normal);

        // Check if point is on this facet
        if (dolfin::near(t, 0.0))
        {
          const double sign = ( (center.dot(normal) - a.dot(normal))/normal.dot(normal) ) > 0 ? -1 : 1;
          n.push_back(normal/normal.norm()*sign);
        }
      }
    }
  }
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
