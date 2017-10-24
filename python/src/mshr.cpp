#include <pybind11/pybind11.h>

#include <mshr/CSGGeometry.h>

namespace py = pybind11;


PYBIND11_MODULE(cpp, m)
{
  // Create module for C++ wrappers
  m.doc() ="mshr python interface";

  py::class_<mshr::CSGGeometry,
	     std::shared_ptr<mshr::CSGGeometry>> (m, "CSGGeometry")
    
  
}

