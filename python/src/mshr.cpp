#include <pybind11/pybind11.h>

#include <mshr/CSGGeometry.h>
#include <mshr/CSGPrimitives2D.h>
#include <mshr/CSGPrimitives3D.h>
#include <mshr/MeshGenerator.h>

namespace py = pybind11;


PYBIND11_MODULE(cpp, m)
{
  // Create module for C++ wrappers
  m.doc() ="mshr python interface";

  // CSGGeometry
  py::class_<mshr::CSGGeometry,
	     std::shared_ptr<mshr::CSGGeometry>> (m, "CSGGeometry")
    .def("dim", &mshr::CSGGeometry::dim)
    .def("set_subdomain",
	 static_cast<void(mshr::CSGGeometry::*)(std::size_t i,
						std::shared_ptr<mshr::CSGGeometry> s)>(&mshr::CSGGeometry::set_subdomain))
    .def("has_subdomains", &mshr::CSGGeometry::has_subdomains);

  // Cirlce
  py::class_<mshr::Circle, mshr::CSGGeometry,
    std::shared_ptr<mshr::Circle>>(m, "Circle")
    .def(py::init<dolfin::Point, double, std::size_t>(),
	 py::arg("c"), py::arg("r"), py::arg("segments")=0)
    .def("center", &mshr::Circle::center)
    .def("radius", &mshr::Circle::radius);

  // Ellipse
  py::class_<mshr::Ellipse, mshr::CSGGeometry,
	     std::shared_ptr<mshr::Ellipse>>(m, "Ellipse")
    .def(py::init<dolfin::Point, double, double, std::size_t>(),
	 py::arg("c"), py::arg("a"), py::arg("b"), py::arg("segments")=0)
    .def("center", &mshr::Ellipse::center)
    .def("a", &mshr::Ellipse::a)
    .def("b", &mshr::Ellipse::b);

  // Rectangle
  py::class_<mshr::Rectangle, mshr::CSGGeometry,
	     std::shared_ptr<mshr::Rectangle>> (m, "Rectangle")
    .def(py::init<dolfin::Point, dolfin::Point>());

  // generate_mesh
  m.def("generate_mesh",
	&mshr::generate_mesh,
	py::arg("geoemtry"), py::arg("resolution"), py::arg("backend")="cgal");
}
