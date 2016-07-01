from dolfin import *
from mshr import *

import os
import random 
geometry = Sphere(Point(0.0,0.0,0.0),10.)
domain = CSGCGALDomain3D(geometry)

tmp= "ASCTESTFOLDER"
if not os.path.isdir(tmp):
	os.mkdir(tmp)

domain.save(temp+"/sphere.asc")
surf  = Surface3D(temp+"/sphere.asc")



domain = CSGCGALDomain3D(surf)
generator = CSGCGALMeshGenerator3D() 

mesh = generator.generate(domain)


os.remove(tmp+"/sphere.asc")
os.rmdir(tmp)
