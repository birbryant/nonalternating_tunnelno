#!/usr/bin/env python3
"""
Independently verify the t(K) = 1 certificates in tunnel_number_one_13n.jsonl.

    sage -python verify_edge_certificates.py data/tunnel_number_one_13n.jsonl

For each knot:
  1. rebuild the triangulation T exactly from its gluing table and check that
     its isomorphism signature equals the recorded isosig;
  2. check that T triangulates the knot exterior: T is isomorphic to the
     triangulation SnapPy gives for snappy_name (same isosig);
  3. drill T along tunnel_edge (Weeks pillow, as in edge_pass.py), simplify,
     and check that Regina recognises a genus-2 handlebody.
Steps 1 and 3 together prove that tunnel_edge is an unknotting tunnel.
Requires Regina and SnapPy, and edge_pass.py (drill_edge, knot_triangulation).
"""

import json
import os
import sys

# the pipeline modules live in code/ next to this script
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "code"))

from edge_pass import drill_edge, knot_triangulation, from_gluings


def snappy_isosig(name):
    return knot_triangulation(name).isoSig()


def main(path):
    ok = bad = 0
    for line in open(path):
        if not line.strip():
            continue
        c = json.loads(line)
        T = from_gluings(c["gluings"])
        problems = []
        if T.isoSig() != c["isosig"]:
            problems.append("gluings do not reproduce isosig")
        if snappy_isosig(c["snappy_name"]) != c["isosig"]:
            problems.append("not SnapPy's triangulation of %s" % c["snappy_name"])
        D = drill_edge(T, c["tunnel_edge"])
        D.simplify()
        g = D.recogniseHandlebody()
        if g != 2:
            problems.append("drilled manifold is not a genus-2 handlebody (got %s)" % g)
        if problems:
            bad += 1
            print("%s: FAILED: %s" % (c["knot"], "; ".join(problems)), flush=True)
        else:
            ok += 1
            print("%s: verified (edge %d)" % (c["knot"], c["tunnel_edge"]), flush=True)
    print("\nverified %d, failed %d" % (ok, bad))
    return bad == 0


if __name__ == "__main__":
    sys.exit(0 if main(sys.argv[1] if len(sys.argv) > 1 else "data/tunnel_number_one_13n.jsonl") else 1)
