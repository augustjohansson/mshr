import os, sys
import subprocess
import json

from setuptools import setup, Extension


# Call cmake to generate json file with include and link information about dolfin and pybind11
if not os.path.isfile(os.path.join("build", "config.json")) :
    if not os.path.exists("build") :
        os.mkdir("build")
    subprocess.check_call(["cmake", os.getcwd()], cwd=os.path.abspath("build"))

with open(os.path.join("build", "config.json"), 'r') as infile :
    config = json.load(infile)

include_dirs = config["pybind11"]["include_dirs"].split(";") + config["dolfin"]["include_dirs"].split(";")
include_dirs += [os.path.abspath(os.path.join("..", "include")),]
print(include_dirs)


mshr_ext = Extension('mshr.cpp',
                     ['src/mshr.cpp'],
                     include_dirs=include_dirs,
                     library_dirs=[os.path.abspath(os.path.join("..", "build")),],
                     libraries=['mshr',],
                     extra_compile_args=['-std=c++11'],
                     language='c++11')


setup(name             = 'mshr',
      version          = '2018.1.0.dev0',
      author           = 'FEniCS Project',
      description      = 'mshr python interface (via pybind11)',
      long_description = '',
      packages         = ["mshr",],
      ext_modules      = [mshr_ext],
      #cmdclass         = {'build_ext' : CMakeBuild},
      install_requires = ["numpy", "fenics-dolfin"]
      #zip_safe         = False)
      )
