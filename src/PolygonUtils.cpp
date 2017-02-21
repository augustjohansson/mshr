// Copyright (C) 2017 Benjamin Kehlet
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

#include <mshr/PolygonUtils.h>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Constrained_Delaunay_triangulation_2.h>

namespace mshr
{
       std::vector<std::array<std::size_t, 3>>
       PolygonUtils::triangulate_polygon(const std::vector<std::array<double, 2>>& vertices,
                                         const std::vector<std::array<std::size_t, 2>>& constraints)
   {
     std::cout << "Now triangulating polygon in 2D" << std::endl;

      typedef CGAL::Exact_predicates_inexact_constructions_kernel                K;
      typedef CGAL::Exact_predicates_tag                                         Itag;
      typedef CGAL::Constrained_Delaunay_triangulation_2<K, CGAL::Default, Itag> CDT;
      typedef CDT::Point                                                         Point_2;

      CDT cdt;

      // Insert vertices into 2D triangulation
      std::vector<typename CDT::Vertex_handle> v_handles;
      std::map<typename CDT::Vertex_handle, std::size_t> vertex_map;

      for (const std::array<double, 2>& p : vertices)
      {
        v_handles.push_back(cdt.insert(Point_2(p[0], p[1])));
        vertex_map.emplace(std::make_pair(v_handles.back(), v_handles.size()-1));
      }

      if (constraints.empty())
      {
        for (std::size_t i = 0; i < v_handles.size(); i++)
          cdt.insert_constraint(v_handles[i], v_handles[(i+1)%v_handles.size()]);
      }
      else
      {
        for (const std::array<std::size_t, 2>& c : constraints)
          cdt.insert_constraint(v_handles[c[0]], v_handles[c[1]]);
      }


      std::vector<std::array<std::size_t, 3>> triangulation;

      // Assuming for now that the domain is convex, so all finite faces will be in the domain
      for (CDT::Finite_faces_iterator fit = cdt.finite_faces_begin();
	   fit != cdt.finite_faces_end(); ++fit)
      {
	    triangulation.push_back({ vertex_map[fit->vertex(0)],
                                      vertex_map[fit->vertex(1)],
                                      vertex_map[fit->vertex(2)] });
      }

      std::cout << "Done triangulating in 2D" << std::endl;
      return triangulation;
   }
}
