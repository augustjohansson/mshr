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

#include <mshr/PolygonUtils.h>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Constrained_Delaunay_triangulation_2.h>

namespace mshr
{
   void PolygonUtils::triangulate_polygon(const std::vector<dolfin::Point>& vertices,
			       std::vector<std::pair<std::size_t, std::size_t>>& edges)
   {
      typedef CGAL::Exact_predicates_inexact_constructions_kernel                K;
      typedef CGAL::Exact_predicates_tag                                         Itag;
      typedef CGAL::Constrained_Delaunay_triangulation_2<K, CGAL::Default, Itag> CDT;
      typedef CDT::Point                                                         Point_2;

      CDT cdt;

      // Insert vertices into 2D triangulation
      std::vector<typename CDT::Vertex_handle> v_handles;
      std::map<typename CDT::Vertex_handle, std::size_t> vertex_map;

      for (const dolfin::Point& p : vertices)
      {
	 v_handles.push_back(cdt.insert(Point_2(p.x(), p.y())));
	 vertex_map.emplace(std::make_pair(v_handles.back(), v_handles.size()-1));
      }

      for (std::size_t i = 0; i < v_handles.size(); i++)
	 cdt.insert_constraint(v_handles[i], v_handles[(i+1)%v_handles.size()]);
      

      for (CDT::Finite_edges_iterator eit = cdt.finite_edges_begin();
	   eit != cdt.finite_edges_end(); ++eit)
      {
	 if (!cdt.is_constrained(*eit))
	 {
	    typename CDT::Vertex_handle v1 = eit->first->vertex((eit->second+1)%3);
	    typename CDT::Vertex_handle v2 = eit->first->vertex((eit->second+2)%3);
	    
	    edges.push_back(std::make_pair(vertex_map[v1],
					   vertex_map[v2]));
	 }
      }
   }
}
