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

#include <memory>

// forward declaration
namespace dolfin { class Mesh; }

namespace mshr
{

class MeshUtils
{
 public:
  static std::shared_ptr<dolfin::Mesh> merge_meshes(std::shared_ptr<dolfin::Mesh> a,
                                                    std::shared_ptr<dolfin::Mesh> b);
};

}
