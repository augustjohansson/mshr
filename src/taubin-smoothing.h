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
    typename Polyhedron::Traits::Vector_3 smooth_vertex(typename Polyhedron::Vertex_const_handle v,
                                                        double scale_factor)
  {
    typedef typename Polyhedron::Halfedge_around_vertex_const_circulator HV_const_circulator;
    typedef typename Polyhedron::Traits::Point_3 Point_3;
    typedef typename Polyhedron::Traits::Vector_3 Vector_3;

    const Point_3 current = v->point();

    Vector_3 delta(0,0,0);

    const HV_const_circulator h_start = v->vertex_begin();

    HV_const_circulator h_current = h_start;
    do
    {

      delta = delta + (h_current->opposite()->vertex()->point()-current);
      // neighbors.push_back(h_current->opposite()->vertex()->point());
      h_current++;

    } while (h_current != h_start);

    const Vector_3 Delta = scale_factor*delta/v->vertex_degree();

    return Delta;
  }
}

namespace mshr
{

class LaplacianSmoothing
{
 public:
  template<typename Polyhedron>
  static void smooth(Polyhedron& p, double c=1.0)
  {
    typedef typename Polyhedron::Vertex_handle Vertex_handle;
    typedef typename Polyhedron::Traits::Point_3 Point_3;
    typedef typename Polyhedron::Traits::Vector_3 Vector_3;
    typedef typename Polyhedron::Halfedge_around_vertex_const_circulator HV_const_circulator;

    assert(p.is_valid());

    std::vector<std::pair<Vertex_handle, Point_3>> smoothed;

    std::cout << "     Running laplacian smoothing step scale factor = " << c << std::endl;
    std::cout << "     Size of polyhedron: " << p.size_of_vertices() << std::endl;

    for (typename Polyhedron::Vertex_iterator vit = p.vertices_begin();
         vit != p.vertices_end();
         vit++)
    {
      const Point_3 current = vit->point();

      Vector_3 delta;

      const HV_const_circulator h_start = vit->vertex_begin();
      HV_const_circulator h_current = h_start;
      do
      {
        delta = delta + (h_current->opposite()->vertex()->point()-current);
        h_current++;
      } while (h_current != h_start);

      smoothed.push_back(std::make_pair(Vertex_handle(vit), current + c*delta/vit->vertex_degree()));
    }

    // Apply the smoothing
    for (const std::pair<Vertex_handle, Point_3>& s : smoothed)
    {
      s.first->point() = s.second;
    }

    std::cout << "Updated: " << smoothed.size() << " points" << std::endl;
  }
};

class TaubinSmoother
{
 public:
  template<typename Polyhedron>
  static void smooth_surface(Polyhedron& p,
                             double lambda,
                             double mu,
                             std::size_t iterations)
  {
    // typedef typename Polyhedron::Vertex_handle Vertex_handle;
    // typedef typename Polyhedron::Traits::Point_3 Point_3;
    // typedef typename Polyhedron::Traits::Vector_3 Vector_3;

    if (lambda <= 0)
      dolfin::dolfin_error("taubin-smoothing.h",
                           "smooth surface",
                           "violating precondition: 0 < lambda");

    if (mu >= 0)
      dolfin::dolfin_error("taubin-smoothing.h",
                           "smooth surface",
                           "violating precondition: 0 < -mu");

    if (lambda >= -mu)
      dolfin::dolfin_error("taubin-smoothing.h",
                           "smooth surface",
                           "violating precondition: lambda < -mu");

    std::cout << "k_pb = " << (1/lambda + 1/mu) << std::endl;

    for (std::size_t i = 0; i < iterations; i++)
    {
      std::cout << "-- Iteration " << i << std::endl;

      for (double scale_factor : { lambda, mu } )
      {
        if (scale_factor != 0)
        {
          LaplacianSmoothing::smooth(p, scale_factor);
        }
      }
    }
  }
  //-----------------------------------------------------------------------------
  template<typename Polyhedron>
    static void smooth_surface(Polyhedron& p,
                               double k_pb,
                               double delta_pb,
                               double k_sb,
                               double delta_sb)
  {
    std::cout << "Taubin parameters: " << k_pb << ", " << delta_pb << ", " << k_sb << ", " << delta_sb << std::endl;

    if (k_pb <= 0 || k_pb  >= 2)
      dolfin::dolfin_error("taubin-smoothing.h",
                           "smooth surface",
                           "violating precondition: 0 < k_pb < 2");
    if (k_sb <= 0 || k_sb >= 2)
      dolfin::dolfin_error("taubin-smoothing.h",
                           "smooth surface",
                           "violating precondition0 <  k_sb < 2");

    if (delta_pb <= 0)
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

    const double lambda = k_pb;
    const double mu = 1/(k_pb - 1/lambda);
    std::cout << "taubin lambda = " << lambda << ", mu = " << mu << std::endl;

    if (lambda >= -mu)
      dolfin::dolfin_error("taubin-smoothing.h",
                           "smooth surface",
                           "violating precondition: lambda < -mu, lambda=%f, mu=%f", lambda, mu);

    if (lambda >= 1/k_sb)
      dolfin::dolfin_error("taubin-smoothing.h",
                           "smooth surface",
                           "violating precondition: lambda < 1/k_sb, lambda=%f, k_sb=%f", lambda, k_sb);

    const double inequality_six_lhs = (lambda-mu)*(lambda-mu)/(-4*lambda*mu);
    const double inequality_six_rhs = 1 + delta_pb;

    const std::size_t N_six = inequality_six_lhs > inequality_six_rhs ? static_cast<std::size_t>(ceil(log(inequality_six_rhs)/log(inequality_six_lhs))) : 1;

    std::cout << "Equation (6): " << inequality_six_lhs << " < " << inequality_six_rhs << std::endl;

    const double inequality_seven_lhs = (1-lambda*k_sb)*(1 - mu*k_sb);
    const double inequality_seven_rhs = delta_sb;

    std::cout << "N_seven: " << (log(inequality_seven_rhs)/log(inequality_seven_lhs)) << std::endl;
    const std::size_t N_seven = static_cast<std::size_t>(ceil(log(inequality_seven_rhs)/log(inequality_seven_lhs)));

    const std::size_t N = std::max(N_six, N_seven);
    std::cout << "N = " << N << " (" << N_six << ", " << N_seven << ")" << std::endl;

    std::cout << "Equation (7): " << inequality_seven_lhs << " < " << inequality_seven_rhs << std::endl;
    std::cout << "Equation (7): " << std::pow(inequality_seven_lhs, N) << " < " << inequality_seven_rhs << std::endl;

    if (std::pow(inequality_six_lhs, N) >= inequality_six_rhs)
      dolfin::dolfin_error("taubin-smoothing.h",
                           "smooth surface",
                           "violating precondition: ( (lambda-mu)*(lambda-mu)/(-4*lambda*mu))^N < 1 + delta_pb");

    if (std::pow(inequality_seven_lhs, N) >= inequality_seven_rhs)
      dolfin::dolfin_error("taubin-smoothing.h",
                           "smooth surface",
                           "violating precondition: (1-lambda*k_sb)*(1 - mu*k_sb)^N < delta_sb");

    smooth_surface(p, lambda, mu, N);
  }


};
}
#endif
