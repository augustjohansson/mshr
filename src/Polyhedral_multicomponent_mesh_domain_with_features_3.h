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


#ifndef POLYHEDRAL_MULTICOMPONENT_MESH_DOMAIN_WITH_FEATURES_3_H
#define POLYHEDRAL_MULTICOMPONENT_MESH_DOMAIN_WITH_FEATURES_3_H

#include "Point3FuzzyStrictlyLess.h"
#include <CGAL/Polyhedral_mesh_domain_with_features_3.h>

#include <dolfin/log/log.h>
//-----------------------------------------------------------------------------
template<typename Polyhedron>
void recursive_remove(std::set<typename Polyhedron::Vertex_const_handle>& s,
                      typename Polyhedron::Vertex_const_handle h)
{
  typedef typename Polyhedron::Halfedge_around_vertex_const_circulator HV_const_circulator;
  typedef typename Polyhedron::Vertex_const_handle Vertex_const_handle;
  typedef Polyhedron Polyhedron_type;

  const HV_const_circulator start = h->vertex_begin();
  HV_const_circulator current = start;
  do
  {
    Vertex_const_handle current_vertex = current->opposite()->vertex();
    assert(current_vertex != h);
    if (s.count(current_vertex))
    {
      s.erase(current_vertex);
      recursive_remove<Polyhedron_type>(s, current_vertex);
    }
    current++;
  } while (current != start);
}
//-----------------------------------------------------------------------------
// Scans the vertices of the polyhedron the polyhedron and returns a
// Polyhedron::Vertex_const_handle for each disconnected component.
template <typename Polyhedron, typename OutputIterator>
void get_disconnected_components(const Polyhedron& p, OutputIterator it)
{
  typedef Polyhedron Polyhedron_t;
  typedef typename Polyhedron_t::Vertex_const_handle Vertex_const_handle;

  // store all vertices in a set
  std::set<Vertex_const_handle> v;
  for (typename Polyhedron_t::Vertex_const_iterator vit = p.vertices_begin();
       vit != p.vertices_end(); vit++)
    v.insert(vit);

  while (!v.empty())
  {
    // Add the component to the output
    typename std::set<Vertex_const_handle>::iterator start_it = v.begin();
    Vertex_const_handle start = *start_it;
    v.erase(start_it);

    *it = start;
    it++;

    // Remove rest of component
    recursive_remove<Polyhedron_t>(v, start);
  }
}
//-----------------------------------------------------------------------------
// This class modifies CGAL::Polyhedron_mesh_domain_with features in two ways:
// * reimplements Construct_initial_points (from Polyhedral_mesh_domain)
//   in order to make sure that all disconnected parts of the polyhedron are
//   sufficiently covered. Otherwise the meshing algorithm may miss them entirely.
// * reimplements detect_features() so that all features polylines are "approved"
//   by an object (which type is templated). This is used to avoid that features 
//   which are introduced as a result of triangulation is inserted into the mesh. 
//   The approver is here the CSG geometry object.

template< typename IGT_, typename Geometry >
class Polyhedral_multicomponent_mesh_domain_with_features_3
  : public CGAL::Polyhedral_mesh_domain_with_features_3< IGT_ >
{
 public:
  typedef typename CGAL::Polyhedral_mesh_domain_with_features_3< IGT_ > Base;

  // Index types
  typedef typename Base::Index                Index;
  typedef typename Base::Corner_index         Corner_index;
  typedef typename Base::Curve_segment_index  Curve_segment_index;
  typedef typename Base::Surface_patch_index  Surface_patch_index;
  typedef typename Base::Subdomain_index      Subdomain_index;

  typedef typename Base::Polyhedron Polyhedron;
  typedef typename Base::Point_3   Point_3;
  typedef typename Base::FT FT;

  // Passing the edge size with the constructor is a workaround. Ideally CGAL should pass it
  // when calling construct_initial_points
Polyhedral_multicomponent_mesh_domain_with_features_3(const Polyhedron& p, double edge_size, const Geometry& g)
  : Base(p), edge_size(edge_size), geometry(g)
  {
  }

  ~Polyhedral_multicomponent_mesh_domain_with_features_3(){}

  void detect_features(FT angle_in_degree=FT(60));

  struct Construct_initial_points
  {
    Construct_initial_points(const Polyhedral_multicomponent_mesh_domain_with_features_3& domain,
                             double edge_size)
     : r_domain_(domain), edge_size(edge_size) {}

    template<class OutputIterator>
    OutputIterator operator()(OutputIterator pts, const int n = 8) const;

   private:
    const Polyhedral_multicomponent_mesh_domain_with_features_3& r_domain_;
    const double edge_size;
  };

  Construct_initial_points construct_initial_points_object() const
  {
    return Construct_initial_points(*this, edge_size);
  }

 private :
  const double edge_size;
  const Geometry& geometry;
};
//-----------------------------------------------------------------------------
template<typename Set, typename Polyhedron>
  void recursive_insert(Set& set,
                        std::set<typename Polyhedron::Vertex_const_handle>& visited,
                        typename Polyhedron::Vertex_const_handle v,
                        std::size_t n)
{
  std::pair<typename std::set<typename Polyhedron::Vertex_const_handle>::iterator, bool> v_insert = visited.insert(v);

  // If vertex is already visited, then return
  if (!v_insert.second)
  {
    return;
  }

  // Add point to set.
  set.insert(v->point());

  typename Polyhedron::Halfedge_around_vertex_const_circulator start = v->vertex_begin(), current = start;
  do
  {
    if ( set.size() >= n )
      break;

    recursive_insert<Set, Polyhedron>(set, visited, current->opposite()->vertex(), n);

    current++;
  } while (current != start);
}

//-----------------------------------------------------------------------------
template<typename IGT_, typename Geometry>
template<class OutputIterator>
OutputIterator
Polyhedral_multicomponent_mesh_domain_with_features_3<IGT_, Geometry>::
Construct_initial_points::operator()(OutputIterator pts, const int n) const
{
  typedef typename Polyhedral_multicomponent_mesh_domain_with_features_3::Polyhedron Polyhedron;
  typedef typename Polyhedron::Point_3 Point_3;
  typedef typename Polyhedron::Vertex_const_handle Vertex_const_handle;

  const Polyhedron& P  = r_domain_.polyhedron();
  std::list<Vertex_const_handle> components;
  get_disconnected_components(P, std::back_inserter(components));

  // Collect inserted points in a set with a fuzzy comparison operator
  // to ensure no points closer than the tolerance are inserted.
  typedef Point3FuzzyStrictlyLess<Point_3> CompareFunctor;
  typedef std::set<Point_3, CompareFunctor>  FuzzyPointSet;
  std::set<Vertex_const_handle> visited;

  //const CompareFunctor cf(edge_size);
  // TODO: Tune this parameter
  const double tolerance = edge_size*3;
  FuzzyPointSet inserted_points(CompareFunctor(tolerance*tolerance));

  std::size_t current_index;
  {
    // get corners
    std::vector<std::pair<int, Point_3> > corners;
    r_domain_.get_corners(std::back_inserter(corners));
    current_index = corners.size();
    current_index++;
    for (typename std::vector<std::pair<int, Point_3> >::iterator it = corners.begin();
         it != corners.end(); it++)
    {
      inserted_points.insert(it->second);
    }
  }

  // Insert n surface points from each disconnected component
  for (typename std::list<Vertex_const_handle>::iterator it = components.begin();
       it != components.end(); it++)
  {
    Vertex_const_handle current = *it;
    recursive_insert<FuzzyPointSet, Polyhedron>(inserted_points, visited, current, n+inserted_points.size());
  }

  for (auto it = inserted_points.begin(); it != inserted_points.end(); it++)
  {
    *pts = std::make_pair(*it, current_index);
    pts++;
    current_index++;
  }

  return pts;
}
//-----------------------------------------------------------------------------
template< typename IGT_, typename Geometry >
void Polyhedral_multicomponent_mesh_domain_with_features_3<IGT_, Geometry>::
detect_features(FT angle_in_degree)
{
  std::cout << "Detecting features" << std::endl;
  using namespace CGAL;

  Polyhedron& p = this->polyhedron();

  this->initialize_ts(p);

  // Get sharp features
  Mesh_3::detect_features(p,angle_in_degree);

  // Get polylines
  typedef std::vector<Point_3> Bare_polyline;
  typedef Mesh_3::Polyline_with_context<Surface_patch_index, Curve_segment_index,
    Bare_polyline > Polyline;

  std::vector<Polyline> polylines;
  typedef std::back_insert_iterator<std::vector<Polyline> > Output_iterator;

  Mesh_3::detect_polylines<Polyhedron,Polyline,Output_iterator>(
    &p, std::back_inserter(polylines));


  Mesh_3::Extract_bare_polyline<Polyline> extractor;

  // Approve polylines
  std::vector<Bare_polyline> bare_polylines(boost::make_transform_iterator(polylines.begin(),extractor),
                                            boost::make_transform_iterator(polylines.end(),extractor));

  std::vector<Bare_polyline> approved_polylines;

  geometry.filter_sharp_polylines(bare_polylines, approved_polylines);

    /* for (typename std::vector<Polyline>::iterator it = polylines.begin(); */
    /*      it != polylines.end(); it++) */
    /* { */
    /*   std::cout << "Polyline: "; */
    /*   for(typename std::vector<Point_3>::iterator it2 = it->polyline_content.begin(); */
    /*       it2 != it->polyline_content.end(); it2++) */
    /*   { */
    /*     std::cout << "(" << *it2 << ") "; */
    /*   } */
    /*     std::cout << std::endl; */
    /* } */

    // Insert polylines in domain
    /* this->add_features( */
    /*   boost::make_transform_iterator(polylines.begin(),extractor), */
    /*   boost::make_transform_iterator(polylines.end(),extractor)); */

  this->add_features(approved_polylines.begin(), approved_polylines.end());
}

#endif
