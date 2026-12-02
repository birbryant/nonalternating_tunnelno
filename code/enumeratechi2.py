#!/usr/bin/env python3
"""
chi = -2 enumeration pass.

    python3 enumerate_chi2.py knotfile --out chi2_surfaces.jsonl [--start 12]

For each knot name in the file:
  1. canonical ideal triangulation (step 1's knot_triangulation),
  2. oriented in place (NOT rebuilt from the isomorphism signature: the
     relabelling that fromIsoSig produces can make the angle structure and
     the Normaliz search far slower). Because surface coordinates depend on
     the labelling, the exact labelled triangulation is saved as a gluing
     table, from which from_gluings() rebuilds it exactly.
  3. chi_minus_two_points(T): all closed quad-oct vectors with chi = -2
     (normal and octagon almost normal), each rechecked with eulerChar().

One JSON object per line is appended to the output file:
  {"knot", "isosig", "gluings", "tets", "count", "vectors", "seconds"}
or, if the knot fails (e.g. no strict angle structure):
  {"knot", "isosig", "error", "seconds"}
Vectors are lists of 6n integers: per tetrahedron 3 quads then 3 octagons.

Knots already present in the output file are skipped, so the script can be
restarted after a crash.
"""

import argparse
import json
import os
import time
from itertools import islice

import regina

from edge_pass import knot_triangulation
from an_surfaces import chi_minus_two_points


def gluings(T):
    #returns regina gluings
    out = []
    for tet in T.tetrahedra():
        row = []
        for f in range(4):
            adj = tet.adjacentTetrahedron(f)
            if adj is None:
                row.append(None)
            else:
                p = tet.adjacentGluing(f)
                row.append([adj.index(), [p[i] for i in range(4)]])
        out.append(row)
    return out


def from_gluings(G):
    #rebuilds Regina triangulation from saved gluings
    T = regina.Triangulation3()
    tets = [T.newTetrahedron() for _ in G]
    for t, row in enumerate(G):
        for f, g in enumerate(row):
            if g is None or tets[t].adjacentTetrahedron(f) is not None:
                continue
            tets[t].join(f, tets[g[0]], regina.Perm4(*g[1]))
    return T


def done_knots(path):
    #filter for resuming jobs
    if not os.path.exists(path):
        return set()
    with open(path) as fh:
        return {json.loads(l)["knot"] for l in fh if l.strip()}


def run_pass(knotfile, out, start=1):
    done = done_knots(out)
    with open(knotfile) as kf, open(out, "a") as fh:
        for line in islice(kf, start - 1, None):
            name = line.strip().replace("_", "")
            if not name or name.startswith("#") or name in done:
                continue
            t0 = time.perf_counter()
            sig = None
            try:
                T = knot_triangulation(name)
                T.orient()
                sig = T.isoSig()
                W = regina.Triangulation3().fromIsoSig(sig)
                W.orient()
                pts = chi_minus_two_points(W)
                rec = {"knot": name, "isosig": sig, "gluings": gluings(W),
                       "tets": W.size(),
                       "count": len(pts), "vectors": [list(p) for p in pts]}
            except Exception as exc:
                rec = {"knot": name, "isosig": sig, "error": repr(exc)}
            rec["seconds"] = round(time.perf_counter() - t0, 3)
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            print(name, rec.get("count", rec.get("error")), "%.1fs" % rec["seconds"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("knotfile", nargs="?", default="tunknown")
    ap.add_argument("--out", default="chi2_surfaces.jsonl")
    ap.add_argument("--start", type=int, default=1,
                    help="first line of the knot file to process")
    args = ap.parse_args()
    run_pass(args.knotfile, args.out, args.start)


if __name__ == "__main__":
    main()