#!/usr/bin/env python3
"""
Cusp-side compression body test by Dehn filling; used in compression_pass.py

Let C be the cusp side of a genus-2 surface S (ideal cusp + real genus-2
boundary).
  * If C is a genus-2 compression body, filling the cusp torus along ANY slope
    gives a genus-2 handlebody.
  * If three fillings along slopes at distance >= 2 are all genus-2
    handlebodies, and no slope is distance 1 to all three, then C is a compression body.
So: fill along two slopes at distance 2 and run handlebody recognition on
each. Both genus 2 -> compression body; either one not -> not.

Slopes. After truncating the cusp and minimising the boundary, the cusp torus
is a two-triangle torus with edges e0, e1, e2. Regina's fillTorus(c0, c1, c2,
bc) fills along the curve meeting e0, e1, e2 in c0, c1, c2 points (coprime,
two summing to the third). In a basis with e0 = a, e1 = b, e2 = a +- b:
    (1, 1, 0) is the curve a +- b (parallel to e2),
    (1, 1, 2) is the curve a -+ b,
    (2, 3, 1)
and these are at distance |det| = 2; no slope on boundary is at distance 1 to all three.
"""

import regina

from an_surfaces import as_surface, rint
from facecheck import components
from hbody_pass import make_ideal

SLOPES = [(0, 1, 1), (1, 1, 2), (2, 3, 1)]   # see the docstring


def torus_component(T):
    tori = [b for b in T.boundaryComponents()
            if b.isReal() and rint(b.eulerChar()) == 0
            and b.countTriangles() == 2]
    return tori[0] if len(tori) == 1 else None


def truncated_cusp(C):
    #truncates and simplifies to a minimal vertex material triangulation
    D = regina.Triangulation3(C)
    D.idealToFinite()                    # alias of truncateIdeal()
    D.simplify()
    D.minimiseBoundary()                 # close books / layerings; same manifold
    if torus_component(D) is None:
        raise RuntimeError("no two-triangle torus after minimiseBoundary")
    return D


def fill_genus(D, cuts):
    F = regina.Triangulation3(D)
    bc = torus_component(F)
    if not F.fillTorus(cuts[0], cuts[1], cuts[2], bc):
        raise RuntimeError("fillTorus%s refused" % (cuts,))
    F.simplify()
    make_ideal(F)                        # genus-2 boundary -> ideal vertex
    F.simplify()
    return F.recogniseHandlebody()


def cusp_side_by_filling(T, v):
    pieces = components(as_surface(T, v).cutAlong())
    cusp = [P for P in pieces if P.isIdeal()]
    if len(pieces) != 2 or len(cusp) != 1:
        return False, "no single cusp side"
    C = cusp[0]
    C.simplify()
    D = truncated_cusp(C)
    print("    cusp side: %d tetrahedra; truncated + minimal boundary: %d"
          % (C.size(), D.size()))
    for cuts in SLOPES:
        g = fill_genus(D, cuts)
        print("      filling %s: handlebody genus %d" % (cuts, g))
        if g != 2:
            return False, "filling %s is not a genus-2 handlebody (got %d)" % (cuts, g)
    return True, ("fillings %s, %s and %s are genus-2 handlebodies"
                  % tuple(SLOPES))
