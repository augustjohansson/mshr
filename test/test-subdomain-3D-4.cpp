#include <dolfin.h>
#include <mshr.h>

int main(int argc, char** argv)
{
  dolfin::set_log_level(dolfin::DBG);

  // Define domain and subdomains
  std::shared_ptr<mshr::CSGGeometry> domain
    = std::shared_ptr<mshr::Box>(new mshr::Box(dolfin::Point(0, 0, 0),
                                               dolfin::Point(4, 4, 4)));

  domain->set_subdomain(1, std::shared_ptr<mshr::Box>(new mshr::Box(dolfin::Point(1., 1., 1.),
                                                                    dolfin::Point(2.5, 2.5, 2.5))));

  domain->set_subdomain(2, std::shared_ptr<mshr::Box>(new mshr::Box(dolfin::Point(1.5, 1.5, 1.5),
                                                                    dolfin::Point(3., 3., 3.))));

  // domain->set_subdomain(3, std::shared_ptr<mshr::Box>(new mshr::Box(dolfin::Point(1.5, 2.5, 2.5), 1.0, 3)));

  std::cout << "Now generating" << std::endl;
  // generate mesh
  std::shared_ptr<dolfin::Mesh> mesh = mshr::generate_mesh(domain, 40, "tetgen");
}
