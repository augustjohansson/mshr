from dolfin import *
import mshr
import math


def test_rectangle() :
    r = mshr.Rectangle(Point(0,-.5), Point(4,.5))

    # Trivial inside outside
    assert r.inside(Point( .5,  .0))
    assert not r.inside(Point(1.5, 1.5))

    rotated = mshr.CSGRotation(r, math.pi/2)
    assert not rotated.inside(Point(1.5, 1.5))
    assert rotated.inside(Point(0., 1.5))
    assert not rotated.inside(Point(0., 4.5))
    assert not rotated.inside(Point(0., -.5))

    # Translation
    translated = mshr.CSGTranslation(rotated, Point(2, 1))
    assert translated.inside(Point(2, 1.5))
    assert not translated.inside(Point(0, 1.5))

    # Rectangle with the vertices not ordered
    assert mshr.Rectangle(Point(0,0),Point(-1,-1)).inside(Point(-0.5,-0.5))

def test_circle() :
    c = mshr.Circle(Point(2, 1), .5)
    assert c.inside(Point(2, 1))
    assert not c.inside(Point(3, 1))

    c_rotated = mshr.CSGRotation(c, Point(2,1), math.pi)
    assert c_rotated.inside(Point(2,1))
    assert not c_rotated.inside(Point(3, 1))

    c_rotated_2 = mshr.CSGRotation(c_rotated, pi/2)
    assert not c_rotated_2.inside(Point(2,1))
    assert c_rotated_2.inside(Point(-1,2))


def test_box() :
    p1 = Point(1,2,3)
    p2 = Point(2, 2.5, 5)
    b = mshr.Box(p1, p2)
    bb = b.bounding_box()
    assert bb[0] == p1
    assert bb[1] == p2

    # Box with the vertices not ordered
    assert mshr.Box(Point(0,0,0),Point(-1,-1,-1)).inside(Point(-0.5,-0.5,-0.5))

def test_sphere() :
    center = Point(1, 2, .5)
    r = .5
    s = mshr.Sphere(center, r)
    assert s.inside(center)
    assert s.inside(center + Point(r/2, r/2, r/2))
    bb = s.bounding_box()
    assert abs((bb[1]-bb[0]).norm()-2*r) < 1e-15

# Run tests
test_rectangle()
test_circle()
test_box()
test_sphere()
