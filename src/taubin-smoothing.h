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
// along with mshr. If not, see <http://www.gnu.org/licenses/>.
//

#ifndef __TAUBIN_SMOOTHING_H
#define __TAUBIN_SMOOTHING_H

namespace
{
  template<typename Polyhedron>
    typename Polyhedron::Traits::Vector_3 smooth_vertex(typename Polyhedron::Vertex_handle v,
                                                        double scale_factor)
  {
    typedef typename Polyhedron::Halfedge_around_vertex_const_circulator HV_const_circulator;
    typedef typename Polyhedron::Traits::Point_3 Point_3;
    typedef typename Polyhedron::Traits::Vector_3 Vector_3;

    const Point_3 current = v->point();

    std::cout << "Smoothing: " << current << " with scale factor " << scale_factor << std::endl;

    Vector_3 delta(0,0,0);

    const HV_const_circulator h_start = v->vertex_begin();
    HV_const_circulator h_current = h_start;
    do
    {
      std::cout << "  Neighbor: " << h_current->opposite()->vertex()->point() << std::endl;
      delta = delta + (h_current->opposite()->vertex()->point()-current);
      std::cout << "    delta: " << (h_current->opposite()->vertex()->point()-current) << std::endl;
      h_current++;
    } while (h_current != h_start);

    const Vector_3 Delta = scale_factor*delta/v->vertex_degree();
    std::cout << "  Delta: " << Delta << " (" << Delta.squared_length() << ")" << std::endl;
    return Delta;
  }
}

namespace mshr
{
class TaubinSmoother
{
 public:

  template<typename Polyhedron>
    static void smooth_surface(Polyhedron& p,
                               double k_pb,
                               double delta_pb,
                               double k_sb,
                               double delta_sb)
  {
    if (k_pb <= 0 || k_pb  >= 2)
      dolfin::dolfin_error("taubin-smoothing.h",
                           "smooth surface",
                           "violating precondition: 0 < k_pb < 2");
    if (k_sb <= 0 || k_sb >= 2)
      dolfin::dolfin_error("taubin-smoothing.h",
                           "smooth surface",
                           "violating precondition0 <  k_sb < 2");

    if (delta_pb >= 0)
      dolfin::dolfin_error("taubin-smoothing.h",
                           "smooth surface",
                           "violating precondition delta_pb > 0");

    if (delta_sb <= 0 || delta_sb >= 1)
      dolfin::dolfin_error("taubin-smoothing.h",
                           "smooth surface",
                           "violating precondition: 0 < delta_pb < 1");

    if (k_pb >= k_sb)
      dolfin::dolfin_error("taubin-smoothing.h",
                           "smooth surface",
                           "violating precondition: k_sb > k_pb");

  }

  template<typename Polyhedron>
  static void smooth_surface(Polyhedron& p,
                             double lambda,
                             double mu,
                             std::size_t iterations)
  {
    typedef typename Polyhedron::Vertex_handle Vertex_handle;
    typedef typename Polyhedron::Traits::Point_3 Point_3;
    typedef typename Polyhedron::Traits::Vector_3 Vector_3;


    std::vector<std::pair<Vertex_handle, Vector_3>> smoothed_points;

    for (std::size_t i = 0; i < iterations; i++)
    {
      for (double scale_factor : { lambda, -mu } )
      {
        if (scale_factor != 0)
        {
          std::cout << "Running smooth step with scale factor = " << scale_factor << std::endl;
          for (typename Polyhedron::Vertex_iterator vit = p.vertices_begin(); vit != p.vertices_end(); vit++)
          {
            Vertex_handle v = vit;
            smoothed_points.push_back(std::make_pair(v, smooth_vertex<Polyhedron>(v, scale_factor)));
          }
        }

        // Apply the stored smoothing delta
        for (std::pair<Vertex_handle, Vector_3> smoothed : smoothed_points)
        {
          Point_3& vc = smoothed.first->point();
          vc = vc + smoothed.second;
        }
      }
    }
  }
};
}
#endif
