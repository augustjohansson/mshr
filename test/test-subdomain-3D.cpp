#include <dolfin.h>
#include <mshr.h>

int main(int argc, char** argv)
{
  dolfin::set_log_level(dolfin::DBG);
  
  // Parameters for geometry
  const double a = 0.04;
  const double b = a + 0.004;
  const double c = a + 0.01;
  const double L = 0.5;

  // Define domain and subdomains
  std::shared_ptr<mshr::CSGGeometry> domain
    = std::shared_ptr<mshr::Cylinder>(new mshr::Cylinder(dolfin::Point(0, 0, 0),
                                                         dolfin::Point(0, 0, L), c, c, 50));
  domain->set_subdomain(2, std::shared_ptr<mshr::Cylinder>(new mshr::Cylinder(dolfin::Point(0, 0, 0),
                                                                              dolfin::Point(0, 0, L), b, b, 50)));
  domain->set_subdomain(1, std::shared_ptr<mshr::Cylinder>(new mshr::Cylinder(dolfin::Point(0, 0, 0),
                                                                              dolfin::Point(0, 0, L), a, a, 50)));
  
  // generate mesh
  std::shared_ptr<dolfin::Mesh> mesh = mshr::generate_mesh(domain, 40, "tetgen");
  
  // export subdomain to VTK file for visualization
  // mf = dolfin.MeshFunction("size_t", mesh, 3, mesh.domains())
  // dolfin::File VTKFile("subdomains.pvd")
  // VTKFile << mf
}

