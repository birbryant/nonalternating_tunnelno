#!/usr/bin/env python3
"""
Independently verify the t(K) >= 2 certificates in tunnel_lower_bound_13n.jsonl.

    sage -python verify_lower_bounds.py data/CERTIFICATES.jsonl [--full] [--first N]

For each knot, rebuilding the triangulation T exactly from its gluing table:
  1. isosig(T) equals the recorded isosig;
  2. every removed surface is a thin edge link of the recorded edge
     (those cases are covered by the edge-drilling certificates);
  3. every listed surface has Euler characteristic -2, and:
       - "not a genus-2 handlebody": cutting along it, the non-cusp side is
         not a genus-2 handlebody;
       - "genus-2 handlebody": the non-cusp side IS a genus-2 handlebody and
         the recorded Dehn filling of the cusp side is NOT a genus-2
         handlebody (so the cusp side is not a compression body), or, for
         surfaces marked "rejected_by" the vertex-disc enumeration, rerunning
         that enumeration finds no disc cutting the cusp side into T^2 x I
         (or T^2 x I + solid torus).
With --full it also recomputes all chi = -2 lattice points (strict angle
structure + Normaliz) and checks that they are exactly the listed surfaces
plus the removed edge links, i.e. that the list is complete.

Requires Regina, SnapPy, PyNormaliz and SciPy, and the pipeline modules in
code/: edge_pass.py, an_surfaces.py, hbody_pass.py, facecheck.py,
filling_test.py and (for vertex-disc rejections) compression_pass.py.
"""

import json
import os
import sys

# the pipeline modules live in code/ next to this script
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "code"))

from edge_pass import from_gluings
from an_surfaces import as_surface, rint
from hbody_pass import non_cusp_genus
from filling_test import truncated_cusp, fill_genus
from facecheck import components


def thin_link_edges(S):
    r = S.isThinEdgeLink()
    edges = [e for e in (r if isinstance(r, (tuple, list)) else [r]) if e is not None]
    return sorted(e.index() for e in edges)


def cusp_side(T, v):
    pieces = components(as_surface(T, v).cutAlong())
    cusp = [P for P in pieces if P.isIdeal()]
    if len(pieces) != 2 or len(cusp) != 1:
        raise ValueError("surface does not split off a single cusp side")
    C = cusp[0]
    C.simplify()
    return C


def check(c, full):
    T = from_gluings(c["gluings"])
    if T.isoSig() != c["isosig"]:
        return ["gluings do not reproduce isosig"]
    bad = []
    for edges, v in c["edge_links_removed"]:
        if thin_link_edges(as_surface(T, v)) != sorted(edges):
            bad.append("removed surface is not the thin link of edge %s" % edges)
    for s in c["surfaces"]:
        v = s["vector"]
        if rint(as_surface(T, v).eulerChar()) != -2:
            bad.append("surface with Euler characteristic != -2")
            continue
        g = non_cusp_genus(T, v)
        if s["noncusp_side"] == "not a genus-2 handlebody":
            if g == 2:
                bad.append("non-cusp side IS a genus-2 handlebody")
        else:
            if g != 2:
                bad.append("non-cusp side is not a genus-2 handlebody (got %s)" % g)
            elif "rejecting_filling" in s:
                if fill_genus(truncated_cusp(cusp_side(T, v)),
                              tuple(s["rejecting_filling"])) == 2:
                    bad.append("filling %s IS a genus-2 handlebody" % (s["rejecting_filling"],))
            else:
                # rejected by the vertex-disc enumeration (cusp_side_pass.py)
                from compression_pass import cusp_side_is_compression_body
                ok, note = cusp_side_is_compression_body(T, v)
                if ok:
                    bad.append("cusp side IS a compression body (%s)" % note)
    if full:
        from an_surfaces import chi_minus_two_points
        got = {tuple(int(x) for x in p) for p in chi_minus_two_points(T)}
        want = {tuple(s["vector"]) for s in c["surfaces"]} | \
               {tuple(v) for _, v in c["edge_links_removed"]}
        if got != want:
            bad.append("recomputed chi = -2 surfaces differ (%d missing, %d extra)"
                       % (len(got - want), len(want - got)))
    return bad


def main(path, full=False, first=None):
    ok = failed = 0
    with open(path) as fh:
        for i, line in enumerate(fh):
            if first is not None and i >= first:
                break
            c = json.loads(line)
            bad = check(c, full)
            if bad:
                failed += 1
                print("%s: FAILED: %s" % (c["knot"], "; ".join(bad)), flush=True)
            else:
                ok += 1
                print("%s: verified (%d surfaces, %d edge links)"
                      % (c["knot"], len(c["surfaces"]), len(c["edge_links_removed"])),
                      flush=True)
    print("\nverified %d, failed %d" % (ok, failed))
    return failed == 0


if __name__ == "__main__":
    args = sys.argv[1:]
    full = "--full" in args
    first = int(args[args.index("--first") + 1]) if "--first" in args else None
    path = [a for a in args if a.endswith(".jsonl")]
    sys.exit(0 if main(path[0] if path else "data/tunnel_lower_bound_13n.jsonl", full, first) else 1)
