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


#ifndef POLYHEDRON_UTILS_H__
#define POLYHEDRON_UTILS_H__



/* template<typename Polyhedron> */
/* void recursive_remove(std::set<typename Polyhedron::Vertex_const_handle>& s, */
/*                       typename Polyhedron::Vertex_const_handle h) */
/* { */
/*   typedef typename Polyhedron::Halfedge_around_vertex_const_circulator HV_const_circulator; */
/*   typedef typename Polyhedron::Vertex_const_handle Vertex_const_handle; */
/*   typedef Polyhedron Polyhedron_type; */

/*   const HV_const_circulator start = h->vertex_begin(); */
/*   HV_const_circulator current = start; */
/*   do */
/*   { */
/*     Vertex_const_handle current_vertex = current->opposite()->vertex(); */
/*     assert(current_vertex != h); */
/*     if (s.count(current_vertex)) */
/*     { */
/*       s.erase(current_vertex); */
/*       recursive_remove<Polyhedron_type>(s, current_vertex); */
/*     } */
/*     current++; */
/*   } while (current != start); */
/* } */
//-----------------------------------------------------------------------------
// Scans the vertices of the polyhedron the polyhedron and returns a
// Polyhedron::Vertex_const_handle for each disconnected component.
template <typename Polyhedron, typename OutputIterator>
void scan_for_disconnected_components(const Polyhedron& p, OutputIterator it)
{
  typedef Polyhedron Polyhedron_t;
  typedef typename Polyhedron_t::Vertex_const_handle Vertex_const_handle;
  typedef typename Polyhedron::Halfedge_around_vertex_const_circulator HV_const_circulator;



  // store all vertices in a set
  std::set<Vertex_const_handle> all_vertices;
  for (typename Polyhedron_t::Vertex_const_iterator vit = p.vertices_begin();
       vit != p.vertices_end(); vit++)
    all_vertices.insert(vit);

  while (!all_vertices.empty())
  {
    // Add the component to the output
    typename std::set<Vertex_const_handle>::iterator start_it = all_vertices.begin();
    Vertex_const_handle start = *start_it;
    all_vertices.erase(start_it);

    *it = start;
    it++;

    std::set<Vertex_const_handle> visited;
    std::set<Vertex_const_handle> local_queue;
    local_queue.insert(start);

    while (!local_queue.empty())
    {
      typename std::set<Vertex_const_handle>::iterator start_it = local_queue.begin();
      Vertex_const_handle v = *start_it;
      local_queue.erase(start_it);
      visited.insert(v);
      all_vertices.erase(v);

      const HV_const_circulator start = v->vertex_begin();
      HV_const_circulator current = start;
      do
      {
        Vertex_const_handle neighbor_vertex = current->opposite()->vertex();
        assert(neighbor_vertex != h);
        if (visited.count(neighbor_vertex) == 0)
        {
          local_queue.insert(neighbor_vertex);
        }
        current++;
      } while (current != start);      
    }
  }
}
//-----------------------------------------------------------------------------

#endif
