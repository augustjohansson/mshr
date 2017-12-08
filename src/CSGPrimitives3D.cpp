// Copyright (C) 2012 Anders Logg and 2012, 2014-2017 Benjamin Kehlet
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
#include <dolfin/log/LogStream.h>
#include <sstream>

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
std::pair<dolfin::Point, dolfin::Point> Sphere::bounding_box() const
{
  return std::make_pair(c - dolfin::Point(r, r, r),
			c + dolfin::Point(r, r, r));
}
//-----------------------------------------------------------------------------
bool Sphere::inside(dolfin::Point p) const
{
  return (c.squared_distance(p)) < r*r;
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
// Box
//-----------------------------------------------------------------------------
Box::Box(dolfin::Point a_, dolfin::Point b_)
  : a(dolfin::Point(std::min(a_.x(), b_.x()), std::min(a_.y(), b_.y()), std::min(a_.z(), b_.z()))),
    b(dolfin::Point(std::max(a_.x(), b_.x()), std::max(a_.y(), b_.y()), std::max(a_.z(), b_.z())))
{
  if (dolfin::near(a.x(), b.x()) || dolfin::near(a.y(), b.y()) || dolfin::near(a.z(), b.z()))
  {
    std::stringstream s;
    s << "Box with corner " << a_.str() << " and " << b_.str() << "is degenerate";

    dolfin::dolfin_error("CSGPrimitives3D.cpp",
                         "Create axis aligned box",
                         s.str());
  }
}
//-----------------------------------------------------------------------------
std::pair<dolfin::Point, dolfin::Point> Box::bounding_box() const
{
  return std::make_pair(a, b);
}
//-----------------------------------------------------------------------------
bool Box::inside(dolfin::Point p) const
{
  return p.x() >= a.x() && p.y() >= a.y() && p.z() >= a.z() &&
         p.x() <= b.x() && p.y() <= b.y() && p.z() <= b.z();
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
// Cone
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
std::pair<dolfin::Point, dolfin::Point> Cylinder::bounding_box() const
{
  dolfin_not_implemented();
  return std::make_pair(dolfin::Point(), dolfin::Point());
}
//-----------------------------------------------------------------------------
bool Cylinder::inside(dolfin::Point p) const
{
  // Project p onto center axis of cylinder
  const dolfin::Point AB = _top-_bottom;
  const double t = (p-_top).dot(AB)/AB.squared_norm();
  if (t > 1 || t < 0)
    return false;

  const dolfin::Point projection = _top + t*AB;

  const double thickness = _bottom_radius*t + _top_radius*(1-t);
  return thickness*thickness >= projection.squared_distance(p);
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
Tetrahedron::Tetrahedron(dolfin::Point a,
                         dolfin::Point b,
                         dolfin::Point c,
                         dolfin::Point d)
  : vertices{a, b, c, d}
{
  // TODO: Check validity of coordinates
}
//-----------------------------------------------------------------------------
std::pair<dolfin::Point, dolfin::Point> Tetrahedron::bounding_box() const
//-----------------------------------------------------------------------------
{
  return std::make_pair(dolfin::Point(std::min(vertices[0].x(),
					       std::min(vertices[1].x(),
							std::min(vertices[2].x(),
								 vertices[3].x()))),
				      std::min(vertices[0].y(),
					       std::min(vertices[1].y(),
							std::min(vertices[2].y(),
								 vertices[3].y()))),
				      std::min(vertices[0].z(),
					       std::min(vertices[1].z(),
							std::min(vertices[2].z(),
								 vertices[3].z())))),
			dolfin::Point(std::max(vertices[0].x(),
					       std::max(vertices[1].x(),
							std::max(vertices[2].x(),
								 vertices[3].x()))),
				      std::max(vertices[0].y(),
					       std::max(vertices[1].y(),
							std::max(vertices[2].y(),
								 vertices[3].y()))),
				      std::max(vertices[0].z(),
					       std::max(vertices[1].z(),
							std::max(vertices[2].z(),
								 vertices[3].z())))));
}
//-----------------------------------------------------------------------------
bool Tetrahedron::inside(dolfin::Point p) const
//-----------------------------------------------------------------------------
{
  // Check that for all three facets, p is on the same side as the
  // remaining vertex
  for (int i = 0; i < 4; i++)
  {
    const dolfin::Point n = (vertices[(i+1)%4]-vertices[i]).cross(vertices[(i+2)%4]-vertices[i]);
    // const double n_sqlength = n.squared_length();
    const double p_ = (vertices[i]-p).dot(n);
    const double v_ = (vertices[i]-vertices[(i+3)%4]).dot(n);

    // Check that
    if (std::signbit(p_) != std::signbit(v_) && p_ != 0)
      return false;
  }

  return true;
}
//-----------------------------------------------------------------------------
/// Informal string representation
std::string Tetrahedron::str(bool verbose) const
{
  std::stringstream s;
  if (verbose)
  {
    s << "<Tetrahedron with points at " << vertices[0] << ", " << vertices[1] << ", "
      << vertices[2] << ", " << vertices[3] << ">";
  }
  else
  {
    s << "Tetrahedron( " << vertices[0] << ", " << vertices[1] << ", " << vertices[2] << ", "
      << vertices[3] << ")";
  }
  return s.str();
}
//-----------------------------------------------------------------------------
// Surface3D::Surface3D(std::string filename)
//  : _filename(filename),
//    mesh(NULL),
//    vertex_tolerance(.0),
//    degenerate_tolerance(1e-12),
//    repair(false),
//    single_connected_component(false),
//    sharp_features_filter(-1),
//    first_facet(0),
//    flip_facets(false),
//    debug_dump("")
// {
//   // Do nothing
// }
// //-----------------------------------------------------------------------------
// Surface3D::Surface3D(std::shared_ptr<const dolfin::Mesh> m)
//  : _filename(""),
//    mesh(m),
//    vertex_tolerance(.0),
//    degenerate_tolerance(1e-12),
//    repair(false),
//    single_connected_component(false),
//    sharp_features_filter(-1),
//    first_facet(0),
//    cell_domain(0),
//    use_cell_domain(false)
// {}
// //-----------------------------------------------------------------------------
// Surface3D::Surface3D(std::shared_ptr<const dolfin::Mesh> m,
//                      std::size_t cell_domain)
//  : _filename(""),
//    mesh(m),
//    vertex_tolerance(.0),
//    degenerate_tolerance(1e-12),
//    repair(false),
//    single_connected_component(false),
//    sharp_features_filter(-1),
//    first_facet(0),
//    cell_domain(cell_domain),
//    use_cell_domain(true)
// {}
// //-----------------------------------------------------------------------------
// std::string Surface3D::str(bool verbose) const
// {
//   return std::string("Surface3D from file ") + _filename;
// }
// //-----------------------------------------------------------------------------
// bool Surface3D::inside(dolfin::Point p) const
// {
//   dolfin_not_implemented();
//   return false;
// }
//-----------------------------------------------------------------------------
Ellipsoid::Ellipsoid(dolfin::Point center, double a, double b, double c, std::size_t segments)
  : center(center), a(a), b(b), c(c), _segments(segments)
{
  if (a < DOLFIN_EPS || b < DOLFIN_EPS || c < DOLFIN_EPS)
  {
    dolfin::dolfin_error("CSGPrimitives3D.cpp",
                         "Create ellipsoid",
                         "Ellipsoid with zero or negative semi-principal axis");
  }

  if (segments < 1)
  {
    dolfin::dolfin_error("CSGPrimitives3D.cpp",
                         "Create ellipsoid",
                         "Can't create ellipsoid with zero segments");
  }
}
std::pair<dolfin::Point, dolfin::Point> Ellipsoid::bounding_box() const
//-----------------------------------------------------------------------------
{
  const dolfin::Point t(a, b, c);
  return std::make_pair(center-t, center+t);
}
//-----------------------------------------------------------------------------
bool Ellipsoid::inside(dolfin::Point p) const
{
  // Translate by center
  const dolfin::Point p_ = p-center;
  return (p_.x()*p_.x())/(a*a) + (p_.y()*p_.y())/(b*b) + (p_.z()*p_.z())/(c*c) <= 1.;
}
//-----------------------------------------------------------------------------
std::string Ellipsoid::str(bool verbose) const
{
  std::stringstream ss;
  if (verbose)
  {
    ss << "Ellipsoid centered at " << center.str() << " with semi-principal axes of lengths ";
    ss << a  << ", " << b << " and " << c;
  }
  else
  {
    ss << "Ellipsoid(" << center.str() << ", " << a << ", " << b << ", " << c << ")";
  }
  return ss.str();
}
//-----------------------------------------------------------------------------
Extrude2D::Extrude2D(std::shared_ptr<CSGGeometry> geometry_2d, double z)
  : geometry_2d(geometry_2d), z(z)
{
  if (geometry_2d->dim() != 2)
  {
    std::stringstream ss;
    ss << "Expected geometry of dimension 2, got ";
    ss << geometry_2d->dim();
    dolfin::dolfin_error("CSGPrimitives3D.cpp",
                         "Extrude 2D geometry",
                         ss.str());
}
}
//-----------------------------------------------------------------------------
std::pair<dolfin::Point, dolfin::Point> Extrude2D::bounding_box() const
{
  std::pair<dolfin::Point, dolfin::Point> bb  = geometry_2d->bounding_box();
  bb.first[2] = 0;
  bb.second[2] = z;

  return bb;
}
//-----------------------------------------------------------------------------
bool Extrude2D::inside(dolfin::Point p) const
{
  return p.z() >= 0 && p.z() <= z && geometry_2d->inside(p);
}
//-----------------------------------------------------------------------------
std::string Extrude2D::str(bool verbose) const
{
  std::stringstream ss;
  ss << "Extruded 2D polygon, z = " << z;
  if (verbose)
  {
    ss << geometry_2d->str(true);
  }

  return ss.str();
}
}
