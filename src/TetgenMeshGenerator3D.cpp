// Copyright (C) 2014-2016 Benjamin Kehlet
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

#include <mshr/TetgenMeshGenerator3D.h>
#include <mshr/CSGOperators.h>
#include "FuzzyPointLocator.h"

#include <dolfin/mesh/Mesh.h>
#include <dolfin/mesh/MeshEditor.h>
#include <dolfin/mesh/MeshPartitioning.h>
#include <dolfin/log/log.h>

#include <tetgen.h>

// Bounding sphere computation
#define CGAL_HEADER_ONLY 1
#include <CGAL/Cartesian.h>
#include <CGAL/Min_sphere_of_spheres_d.h>
#include <CGAL/Min_sphere_of_spheres_d_traits_3.h>

#include <vector>
#include <array>

const std::size_t MAIN_DOMAIN_MARKER = 200;

namespace
{
//-----------------------------------------------------------------------------
void build_dolfin_mesh(const tetgenio& tetgenmesh, dolfin::Mesh& dolfinmesh)
{
  // Clear mesh
  // dolfin::Mesh::clear has been removed
  // dolfinmesh.clear();

  // Create and initialize mesh editor
  dolfin::MeshEditor mesh_editor;
  mesh_editor.open(dolfinmesh, 3, 3);
  mesh_editor.init_vertices(tetgenmesh.numberofpoints);

  const int offset = tetgenmesh.firstnumber;

  for (int i = 0; i < tetgenmesh.numberofpoints; i++)
  {

    dolfin::Point p(tetgenmesh.pointlist[i * 3],
                    tetgenmesh.pointlist[i * 3 + 1],
                    tetgenmesh.pointlist[i * 3 + 2]);
    mesh_editor.add_vertex(i, p);
  }


  mesh_editor.init_cells(tetgenmesh.numberoftetrahedra);
  dolfin_assert(tetgenmesh.numberofcorners == 4);

  for (int i = 0; i < tetgenmesh.numberoftetrahedra; i++)
  {
    mesh_editor.add_cell(i,
                         tetgenmesh.tetrahedronlist[i*4 + 0]-offset,
                         tetgenmesh.tetrahedronlist[i*4 + 1]-offset,
                         tetgenmesh.tetrahedronlist[i*4 + 2]-offset,
                         tetgenmesh.tetrahedronlist[i*4 + 3]-offset);
  }

  if (tetgenmesh.numberoftetrahedronattributes > 0)
  {
    dolfin::log(dolfin::DBG, "Reading subdomains from tetgen mesh");

    std::set<std::size_t> markers_used;

    // There shouldn't be more than one attribute per tet. (May change
    dolfin_assert(tetgenmesh.numberoftetrahedronattributes == 1);

    // Build domain marker mesh function
    dolfin::MeshDomains &domain_markers = dolfinmesh.domains();
    for (int i = 0; i < tetgenmesh.numberoftetrahedra; i++)
    {
      const std::size_t m = static_cast<std::size_t>(tetgenmesh.tetrahedronattributelist[i]);
      const std::size_t marker = m == MAIN_DOMAIN_MARKER ? 0 : m;
      domain_markers.set_marker(std::make_pair(static_cast<std::size_t>(i),
                                               marker),
                                3);

      markers_used.insert(marker);

      // std::cout << "Marker : " << m  << ", " << marker << std::endl;
    }
  }

  // Close mesh editor
  mesh_editor.close();
}
//-----------------------------------------------------------------------------
double bounding_sphere_radius(const std::vector<double>& vertices)
{
  typedef double FT;
  typedef CGAL::Cartesian<FT> K;
  typedef CGAL::Min_sphere_of_spheres_d_traits_3<K, FT> MinSphereTraits;
  typedef CGAL::Min_sphere_of_spheres_d<MinSphereTraits> Min_sphere;
  typedef MinSphereTraits::Sphere Sphere;

  std::vector<Sphere> S;

  for (std::size_t i = 0; i < vertices.size(); i += 3)
  {
    S.push_back(Sphere(K::Point_3( vertices[i],
                                   vertices[i+1],
                                   vertices[i+2]), 0.0));
  }

  Min_sphere ms(S.begin(), S.end());
  dolfin_assert(ms.is_valid());

  return ms.radius();
}
//-----------------------------------------------------------------------------
void add_surface_patch_to_plc(FuzzyPointMap& vertices,
                              std::vector<std::array<std::size_t, 3>>& facets,
                              const std::vector<double>& vertices_to_be_inserted,
                              const std::vector<std::size_t>& facets_to_be_inserted)
{
  std::vector<std::size_t> subdomain_vertex_mapping;
  {
    subdomain_vertex_mapping.resize(vertices_to_be_inserted.size()/3);
    for (std::size_t i = 0; i < vertices_to_be_inserted.size()/3; i++)
    {
      dolfin::Point p( vertices_to_be_inserted[i*3],
                       vertices_to_be_inserted[i*3+1],
                       vertices_to_be_inserted[i*3+2]);
      subdomain_vertex_mapping[i] = vertices.insert_point(p);
    }
  }

  for (std::size_t i = 0; i < facets_to_be_inserted.size()/3; i++)
  {
    facets.push_back({subdomain_vertex_mapping[facets_to_be_inserted[i*3  ]],
                      subdomain_vertex_mapping[facets_to_be_inserted[i*3+1]],
                      subdomain_vertex_mapping[facets_to_be_inserted[i*3+2]]});
  }
}

} // end anonymous namespace
//-----------------------------------------------------------------------------
namespace mshr
{

TetgenMeshGenerator3D::TetgenMeshGenerator3D()
{
  parameters = default_parameters();
}
//-----------------------------------------------------------------------------
TetgenMeshGenerator3D::~TetgenMeshGenerator3D()
{
}
//-----------------------------------------------------------------------------
std::shared_ptr<dolfin::Mesh>
TetgenMeshGenerator3D::generate(std::shared_ptr<const CSGCGALDomain3D> domain,
                                std::vector<std::pair<std::size_t, std::shared_ptr<CSGCGALDomain3D>>> subdomains) const
{

  double r;
  {
    std::unique_ptr<const std::vector<double>> vertices = domain->get_vertices();
    r = bounding_sphere_radius(*vertices);

    dolfin::log(dolfin::TRACE, "Radius of bounding sphere of domain is %f", r);
  }

  double max_edge_length, max_cell_size;
  if (double(parameters["max_tet_volume"]) > 0)
  {
    max_cell_size = double(parameters["max_tet_volume"]);
    max_edge_length = max_cell_size*8.5;
  }
  else
  {
    max_edge_length = r/double(parameters["mesh_resolution"]);
    max_cell_size = max_edge_length/8.5;
  }


  if (parameters["remesh_surface"])
  {
    dolfin::log(dolfin::TRACE, "Remeshing surface with max edge length %f", max_edge_length);
    std::shared_ptr<CSGCGALDomain3D> remeshed = domain->remesh_surface(max_edge_length);
    domain = remeshed;
  }

  domain->save("total-domain.off");

  // Start with a empty polyhedron and extend when new subdomains are added
  std::shared_ptr<CSGCGALDomain3D>
    previously_added_subdomains(new CSGCGALDomain3D());

  // FuzzyPointMap vertices(1e-14);
  // std::vector<std::array<std::size_t, 3>> facets;
  std::vector<std::pair<std::size_t, dolfin::Point>> region_markers;

  std::vector<std::shared_ptr<CSGCGALDomain3D>> processed_subdomains;

  // Traverse in reverse order to get the latest added subdomain on top and get
  // a polyhedron for each subdomain s.t. edges adjacent to more than one
  // subdomains are represented equally in the corresponding polyhedrons.
  // Also collect points inside the subdomains add markers to tetgen.

  dolfin::cout << "Num subdomains: " << subdomains.size() << dolfin::endl;

  typedef std::vector<std::pair<std::size_t,
                                std::shared_ptr<CSGCGALDomain3D>>>::const_reverse_iterator reverse_iterator;
  for (reverse_iterator it = subdomains.rbegin(); it != subdomains.rend(); it++)
  {
    dolfin::log(dolfin::DBG, "Processing subdomain (%u)", it->first);

    // Remove parts of subdomain outside of total domain and inside previously added
    std::shared_ptr<const CSGCGALDomain3D> subdomain;
    {
      std::shared_ptr<CSGCGALDomain3D> current = it->second;
      std::shared_ptr<CSGGeometry> intersection(new CSGIntersection(domain,
                                                                    current));
      std::shared_ptr<CSGGeometry> current_geometry(new CSGDifference(intersection,
                                                                      previously_added_subdomains));
      subdomain.reset(new CSGCGALDomain3D(current_geometry));
    }

    {
      // Get region marker points for tetgen
      std::shared_ptr<CSGCGALDomain3DQueryStructure> q = subdomain->get_query_structure();
      std::vector<dolfin::Point> points_inside = subdomain->get_point_inside(q);
      dolfin::log(dolfin::DBG, "  Found %u separated regions", points_inside.size());
      for (dolfin::Point p : points_inside)
      {
        region_markers.push_back(std::make_pair(it->first, p));
      }
    }

    {
      // keep only the part of the subdomain outside the already added
      // subdomains
      std::pair<std::shared_ptr<CSGCGALDomain3D>,
                std::shared_ptr<CSGCGALDomain3D>> splitted
        = subdomain->split(previously_added_subdomains);

      // Remesh subdomain interface (if requested)
      if (parameters["remesh_surface"])
      {

        splitted.first->save("to_be_remeshed.off");
        std::shared_ptr<CSGCGALDomain3D> remeshed = splitted.first->remesh_surface(max_edge_length,
                                                                                   60,
                                                                                   true);
        splitted.first = remeshed;
      }

      splitted.first->save(std::string("subdomain-clipped-")+std::to_string(it->first)+".off");

      dolfin::log(dolfin::DBG, "Matching subdomain interfaces");
      bool modified = true;
      while (modified)
      {
        modified = false;
        for (std::shared_ptr<CSGCGALDomain3D> subdomain : processed_subdomains)
        {
          std::cout << "Preparing subdomain" << std::endl;
          modified = subdomain->match_boundary(splitted.first);
          if (modified)
            break;

          modified |= subdomain->match_facets(splitted.first);
          if (modified)
            break;
        }
      }

      splitted.first->save(std::string("subdomain-processed-")+std::to_string(it->first)+".off");

      processed_subdomains.push_back(splitted.first);

      // std::unique_ptr<std::vector<double>> subdomain_vertices = splitted.first->get_vertices();
      // std::unique_ptr<std::vector<std::size_t>> subdomain_facets = splitted.first->get_facets();

      std::cout << "Facets original: " << subdomain->num_facets() << ", clipped: " << splitted.first->num_facets() << std::endl;

      // const std::size_t num_vertices_prev = vertices.size();
      // add_surface_patch_to_plc(vertices, facets,
      //                          *subdomain_vertices,
      //                          *subdomain_facets);

      // if (vertices.size() != num_vertices_prev +
      //                        subdomain_vertices->size()/3 -
      //                        splitted.first->num_boundary_vertices())
      // {
      //   std::cout << "Prev vertices: " << num_vertices_prev << std::endl;
      //   std::cout << "vertices: " << vertices.size() << std::endl;
      //   std::cout << "current subdomain vertices: " << (subdomain_vertices->size()/3) << std::endl;
      //   std::cout << "current subdomain boundary vertices: " << splitted.first->num_boundary_vertices() << std::endl;


      //   dolfin::dolfin_error("TetgenMeshGenerator3D.cpp",
      //                        "creating input plc to mesh generator",
      //                        "Couldn't match vertices with existing domain (internal error, please file a bug report)");
      // }
    }

    // Update the "previously added" polyhedron
    {
      std::shared_ptr<CSGGeometry> join(new CSGUnion(subdomain, previously_added_subdomains));
      std::shared_ptr<CSGCGALDomain3D> added(new CSGCGALDomain3D(join));
      previously_added_subdomains = added;
    }
  }

  // Add the remaining part of the total domain
  {
    std::shared_ptr<CSGCGALDomain3D> rest_of_domain;
    std::shared_ptr<CSGGeometry> diff(new CSGDifference(domain, previously_added_subdomains));
    rest_of_domain.reset(new CSGCGALDomain3D(diff));

    std::shared_ptr<CSGCGALDomain3DQueryStructure> q = rest_of_domain->get_query_structure();
    std::vector<dolfin::Point> region_points = rest_of_domain->get_point_inside(q);
    dolfin::log(dolfin::DBG, "  Found %u separated regions in total domain", region_points.size());
    for (dolfin::Point p : region_points)
      region_markers.push_back(std::make_pair(MAIN_DOMAIN_MARKER, p));

    std::pair<std::shared_ptr<CSGCGALDomain3D>,
              std::shared_ptr<CSGCGALDomain3D>> splitted = rest_of_domain->split(previously_added_subdomains);

    std::cout << "Total domain outside: " << splitted.first->num_vertices() << std::endl;
    splitted.first->save("rest-of-domain.off");

    bool modified = true;
    while (modified)
    {
      modified = false;
      for (std::shared_ptr<CSGCGALDomain3D> subdomain : processed_subdomains)
      {
        modified = subdomain->match_boundary(splitted.first);
        if (modified)
          break;
      }
    }

    splitted.first->save("rest-splitted.off");
    processed_subdomains.push_back(splitted.first);
  }

  // Now prepare the plc
  tetgenio in;

  {
    FuzzyPointMap vertices(1e-14);;
    std::vector<std::array<std::size_t, 3>> facets;
    for (std::shared_ptr<CSGCGALDomain3D> subdomain : processed_subdomains)
    {
      std::unique_ptr<std::vector<double>> subdomain_vertices = subdomain->get_vertices();
      std::unique_ptr<std::vector<std::size_t>> subdomain_facets = subdomain->get_facets();

      //const std::size_t num_vertices_prev = vertices.size();
      add_surface_patch_to_plc(vertices, facets,
                               *subdomain_vertices,
                               *subdomain_facets);
    }

    // Copy the vertices to the tetgen structure
    {
      const std::vector<std::array<double, 3>>& v = vertices.get_points();
      dolfin::log(dolfin::TRACE, "Copying %u vertices", v.size());
      in.numberofpoints = v.size();
      in.pointlist = new REAL[in.numberofpoints * 3];

      for (std::size_t i = 0; i < v.size(); i++)
      {
        in.pointlist[i*3]   = v[i][0];
        in.pointlist[i*3+1] = v[i][1];
        in.pointlist[i*3+2] = v[i][2];
      }
    }

    // Copy the facets to the tetgen structure
    {
      dolfin::log(dolfin::TRACE, "Copying %u facets", facets.size());
      in.numberoffacets = facets.size();
      in.facetlist = new tetgenio::facet[in.numberoffacets];
      //in.facetmarkerlist = new int[in.numberoffacets];

      for (std::size_t i = 0; i < facets.size(); i++)
      {
        tetgenio::facet& f = in.facetlist[i];
        f.numberofpolygons = 1;
        f.polygonlist = new tetgenio::polygon[f.numberofpolygons];
        f.numberofholes = 0;
        f.holelist = NULL;
        tetgenio::polygon& p = f.polygonlist[0];
        p.numberofvertices = 3;
        p.vertexlist = new int[p.numberofvertices];
        p.vertexlist[0] = facets[i][0];
        p.vertexlist[1] = facets[i][1];
        p.vertexlist[2] = facets[i][2];
      }
    }
  }

  // Mark holes in the domain
  {
    std::vector<dolfin::Point> holes;
    domain->get_points_in_holes(holes);

    dolfin::log(dolfin::TRACE, "Marking %u holes", holes.size());
    if (holes.size() > 0)
    {
      in.numberofholes = holes.size();
      in.holelist = new REAL[in.numberofholes*3];
      std::size_t i = 0;
      for (dolfin::Point& p : holes)
      {
        in.holelist[i*3]     = p.x();
        in.holelist[i*3 + 1] = p.y();
        in.holelist[i*3 + 2] = p.z();
        i++;
      }
    }
  }

  // Mark regions
  in.numberofregions = region_markers.size();
  in.regionlist = new REAL[in.numberofregions*5];
  dolfin::log(dolfin::TRACE, "Marking %u regions", region_markers.size());

  for (std::size_t i = 0; i < region_markers.size(); i++)
  {
    const REAL marker = static_cast<REAL>(region_markers[i].first);
    const dolfin::Point& region = region_markers[i].second;

    dolfin::log(dolfin::DBG, "  %u : (%f, %f, %f)", region_markers[i].first,
                                                    region.x(),
                                                    region.y(),
                                                    region.z());

    in.regionlist[i*5]   = region.x();
    in.regionlist[i*5+1] = region.y();
    in.regionlist[i*5+2] = region.z();

    in.regionlist[i*5+3] = marker;
    in.regionlist[i*5+4] = -1.;
  }

  // Release domain object, possibly deleting it
  domain.reset();

  // set tetgen parameters
  std::stringstream tetgenparams;
  tetgenparams << std::fixed << std::setprecision(16);

  // tetrahedralize a plc
  tetgenparams << "p";

  if (!parameters["disable_quality_improvement"])
  {
    // set quality constraints
    const double ratio = parameters["max_radius_edge_ratio"];
    const double angle = parameters["min_dihedral_angle"];
    tetgenparams << "q" << ratio << "/" << angle;

    tetgenparams << "a" << max_cell_size;

    if (parameters["preserve_surface"])
    {
      tetgenparams << "Y";
    }
  }


  // turn of region marking
  if (in.numberofregions > 0)
    tetgenparams << "A";

  if (dolfin::get_log_level() > dolfin::DBG)
  {
    // set verbosity level
    tetgenparams << "Q";
  }
  else
  {
    std::string verbosity = parameters["verbosity_level"];
    tetgenparams << verbosity;
  }

  dolfin::log(dolfin::TRACE, "Calling tetgen with parameters: " + tetgenparams.str());

  // Tetgen requires a char[] (as opposed to a const char[])
  // so we need to copy of from the string
  const std::string str = tetgenparams.str();
  std::unique_ptr<char[]> writable(new char[str.size() + 1]);
  std::copy(str.begin(), str.end(), writable.get());
  writable.get()[str.size()] = '\0'; // terminating 0

  tetgenio out;
  tetrahedralize(writable.get(), &in, &out);

  std::shared_ptr<dolfin::Mesh> mesh(new dolfin::Mesh());
  build_dolfin_mesh(out, *mesh);

  // Distribute the mesh (if in parallel)
  dolfin::MeshPartitioning::build_distributed_mesh(*mesh);

  return mesh;
}
//-----------------------------------------------------------------------------
} // end namespace mshr
