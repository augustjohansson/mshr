from dolfin import *
from mshr import *



geometry = Sphere(Point(0.0,0.0,0.0),10.)
domain = CSGCGALDomain3D(geometry)

domain.save_asc("sphere.asc")
surf  = Surface3D("sphere.asc")

domain = CSGCGALDomain3D(surf)
generator = CSGCGALMeshGenerator3D() 

mesh = generator.generate(domain)

plot(mesh, interactive=True)


