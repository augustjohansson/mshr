#include <pybind11/pybind11.h>

#include <mshr/CSGGeometry.h>
#include <mshr/CSGPrimitives2D.h>
#include <mshr/CSGPrimitives3D.h>

namespace py = pybind11;


PYBIND11_MODULE(cpp, m)
{
  // Create module for C++ wrappers
  m.doc() ="mshr python interface";

  py::class_<mshr::CSGGeometry,
	     std::shared_ptr<mshr::CSGGeometry>> (m, "CSGGeometry");

  py::class_<mshr::Rectangle,
	     std::shared_ptr<mshr::Rectangle>> (m, "Rectangle")
    .def(py::init<dolfin::Point, dolfin::Point>());
}
