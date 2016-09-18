// Copyright (C) 2012 Anders Logg, 2016 Benjamin Kehlet
//
// This file is part of DOLFIN.
//
// DOLFIN is free software: you can redistribute it and/or modify
// it under the terms of the GNU Lesser General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// DOLFIN is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
// GNU Lesser General Public License for more details.
//
// You should have received a copy of the GNU Lesser General Public License
// along with DOLFIN. If not, see <http://www.gnu.org/licenses/>.
//



#include <dolfin.h>
#include <mshr.h>

int main(int argc, char** argv)
{
  // Define 3D geometry
  std::shared_ptr<mshr::Box> box(new mshr::Box(dolfin::Point(0, 0, 0), dolfin::Point(1, 1, 1)));
  std::shared_ptr<mshr::Sphere> sphere(new mshr::Sphere(dolfin::Point(0, 0, 0), 0.3));
  std::shared_ptr<mshr::Cone> cone(new mshr::Cone(dolfin::Point(0, 0, -1), dolfin::Point(0, 0, 1), .5));

  const std::shared_ptr<const mshr::CSGGeometry> g3d = box + cone - sphere;

  std::shared_ptr<dolfin::Mesh> mesh3d = mshr::generate_mesh(g3d, 24);

  return 0;
}
