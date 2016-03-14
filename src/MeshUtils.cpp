#include <mshr/MeshUtils.h>

#include "FuzzyPointLocator.h"

#include <dolfin/geometry/Point.h>
#include <dolfin/mesh/Vertex.h>
#include <dolfin/mesh/Cell.h>
#include <dolfin/mesh/MeshEditor.h>

#include <iostream>
#include <map>

namespace mshr
{

  std::shared_ptr<dolfin::Mesh> merge_meshes(std::shared_ptr<dolfin::Mesh> m1,
                                             std::shared_ptr<dolfin::Mesh> m2)
  {
    
    // Map vertex (geometric) points to index for m1
    FuzzyPointMap vertex_map_inner(1e-14);
    std::vector<std::size_t> map_to_mesh_index;
    
    std::size_t counter = 0;
    for (dolfin::VertexIterator v(*m1); !v.end(); ++v)
    {
      dolfin_assert(!vertex_map_inner.countains(v->point()));
      const std::size_t map_index = vertex_map_inner.insert_point(v->point());
      dolfin_assert(map_inex == counter);
      map_to_mesh_index[map_index] = v->global_index();
    }

    // Count number of shared vertices
    // (We need this to initialize the mesh editor)
    std::size_t shared_vertices = 0;
    for (dolfin::VertexIterator v(*m2); !v.end(); ++v)
    {
      if (vertex_map_inner.contains(v->point()))
        shared_vertices++;
    }

    std::cout << "Number of shared vertices: " << shared_vertices << std::endl;

    std::shared_ptr<dolfin::Mesh> outmesh(new dolfin::Mesh);
    dolfin::MeshEditor editor;
    editor.open(*outmesh, 3, 3);
    editor.init_vertices(m1->num_vertices() + m2->num_vertices() - shared_vertices);
    std::cout << "Total number of vertices: " << (m1->num_vertices() + m2->num_vertices() - shared_vertices) << std::endl;
  
    // Add vertices from m1
    std::cout << "Adding vertices from m1" << std::endl;
    for (dolfin::VertexIterator v(*m1); !v.end(); ++v)
    {
      editor.add_vertex(v->global_index(), v->point());
    }

    // Add vertices from m2
    std::cout << "Adding vertices from m2" << std::endl;
    std::vector<std::size_t> m2_vertex_map(m2->num_cells());

    std::size_t m2_vertex_counter = m1.num_vertices();
    for (dolfin::VertexIterator v(*m2); !v.end(); ++v)
    {
      // std::cout << "Index: " << v->global_index() << std::endl;
      std::size_t index;
      if (vertex_map_inner.contains(v->point()))
      {
        index = map_to_mesh_index[vertex_map_inner[v->point()]];
      }
      else
      {
        index = m2_vertex_counter;
        editor.add_vertex(index, v->point());
      
        m2_vertex_counter++;
      }
    
      m2_vertex_map[v->global_index()] = index;
    }

    editor.init_cells(m1.num_cells() + m2->num_cells());
  
    std::size_t cell_counter = 0;
  
    // Add cells from m1
    std::cout << "Adding cells from m1" << std::endl;
    for (dolfin::CellIterator c(*m1); !c.end(); ++c)
    {
      editor.add_cell(cell_counter,
                      c->entities(0)[0],
                      c->entities(0)[1],
                      c->entities(0)[2],
                      c->entities(0)[3]);
      cell_counter++;
    }

    std::cout << "Adding cells from m2" << std::endl;
    for (dolfin::CellIterator c(*m2); !c.end(); ++c)
    {
      editor.add_cell(cell_counter,
                      m2_vertex_map[c->entities(0)[0]],
                      m2_vertex_map[c->entities(0)[1]],
                      m2_vertex_map[c->entities(0)[2]],
                      m2_vertex_map[c->entities(0)[3]]);
      cell_counter++;
    }
    std::cout << "Added " << cell_counter << " cells to mesh" << std::endl;
    editor.close();

    // Mark cells from 
    dolfin::MeshDomains &domain_markers = outmesh->domains();
    domain_markers.init(2);
    domain_markers.init(3);

    for (std::size_t i = 0; i < outmesh->num_cells(); ++i)
    {
      domain_markers.set_marker(std::make_pair(i,
                                               i < m1.num_cells() ? 1 : 2), 3);
    }

    // Mark facets

    // Boundary facets are marked with 1 or 2 depending on the source meshes the
    // origined from. Facets shared by the two source meshes will be marked with
    // 3.

    // Compute facet - cell connectivity
    std::cout << "Compute facet - cell connectivity" << std::endl;
    outmesh.init(2, 3);
    std::cout << "Done" << std::endl;
    for (dolfin::FacetIterator f(*outmesh); !f.end(); ++f)
    {
      if (f->exterior())
      {
        const std::size_t marker = f->entities(3)[0] < m1.num_cells() ? 1 : 2;
        domain_markers.set_marker(std::make_pair(f->index(), marker), 2);
      }
      else
      {
        const std::size_t cell1 = f->entities(3)[0];
        const std::size_t cell2 = f->entities(3)[1];
        if ( (cell1 < m1->num_cells() && cell2 >= m1->num_cells()) ||
             (cell1 >= m1->num_cells() && cell2 < m1->num_cells()))
          domain_markers.set_marker(std::make_pair(f->index(), 3), 2);
      }
    }
  
    return outmesh;
  }
}
