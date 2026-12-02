#!/usr/bin/env python3
"""
First pass.
One array subjob of the edge-drilling pass. Splits the knots in a knotfile into separate chunks

    python edge_pass.py KNOTFILE TASK_ID NTASKS OUTDIR

Splitting: the knot list (one name per line) is read in order; knot number i
(counting from 0) belongs to subjob i % NTASKS. The shares are disjoint and
together cover the whole list, so no knot is given to two subjobs.

Output: OUTDIR/edge_<TASK_ID>.jsonl, one JSON record per knot:
    knot, isosig, gluings, tets, edges, hit_edge, drilled_isosig,
    t_le_1, seconds, note
gluings is the exact labelled triangulation T that was drilled, so later passes
rebuild exactly the same T (see from_gluings below).

Restart-safe: a rerun of the same subjob skips knots already in the file.
Compile the subjob files with merge_json.py.



For each knot we
1. Build the knot exterior in SnapPy from its name and pass it to Regina.
2. For each edge class of the ideal triangulation (unsimplified), glue in
   Weeks' pillow with a pre-drilled tube along a face containing that edge.
   The result triangulates E(K) drilled along the edge.
3. simplify(), then handlebody recognition.
4. The first edge whose drilled triangulation is a genus-2 handlebody is an
   unknotting tunnel (so t(K) = 1); it is recorded as hit_edge, with the
   isosig of the drilled triangulation.

Pillow (Weeks), faces (abc) -> glued face; dashes are boundary faces:
    tet/face   (012)      (013)      (023)      (123)
    P0         P1(013)    --         --         P1(012)
    P1         P0(123)    P0(012)    P1(123)    P1(023)
Boundary faces P0(013), P0(023) are matched by 0<->0, 1<->2, 3<->3; the tube
runs between corners a = P0:0 and b = P0:1 = P0:2, parallel to the pillow
edge ab.
"""


import argparse
import csv
import json
import os
import sys
import time

import regina
import snappy

from itertools import islice

Perm4 = regina.Perm4

##edge trilling machinery

def build_pillow():
    P = regina.Triangulation3()
    p0, p1 = P.newTetrahedron(), P.newTetrahedron()
    p0.join(3, p1, Perm4(0, 1, 3, 2))   # P0(012) -> P1(013)
    p0.join(0, p1, Perm4(3, 0, 1, 2))   # P0(123) -> P1(012)
    p1.join(1, p1, Perm4(1, 0, 2, 3))   # P1(023) -> P1(123)
    return P


PILLOW = build_pillow()


def drill_edge(T, edge_index):
    #Copy of T with the pillow glued into a face containing a copy of the
    #edge class, tube parallel to that copy
    D = regina.Triangulation3(T)
    emb = D.edge(edge_index).embedding(0)
    tet, v = emb.tetrahedron(), emb.vertices()
    x, y, z, w = v[0], v[1], v[2], v[3]           # edge xy, face xyz
    nbr, g = tet.adjacentTetrahedron(w), tet.adjacentGluing(w)
    tet.unjoin(w)
    base = D.size()
    D.insertTriangulation(PILLOW)
    p0 = D.tetrahedron(base)
    p0.join(2, tet, Perm4(x, y, w, z))            # P0(013) -> tet(xyz)
    p0.join(1, nbr, Perm4(g[x], g[w], g[y], g[z]))  # P0(023) -> nbr(gx,gy,gz)
    return D



def first_tunnel_edge(T):
    #Drill the edge classes of T one at a time and stop at the first one
    #whose drilled triangulation is a genus-2 handlebody.

    ##if return != None this ceritfies that the knot has tunnel number 1

    #Returns ((edge_index, drilled_isosig), note) on success, or
    #(None, note) after trying every edge class."""
    for e in T.edges():
        D = drill_edge(T, e.index())
        D.simplify()
        if D.recogniseHandlebody() == 2:
            return ((e.index(), D.isoSig()),
                    "edge %d is an unknotting tunnel: t(K) = 1" % e.index())
    return None, ("none of the %d edge classes is an unknotting tunnel "
                  "in this triangulation" % T.countEdges())


def knot_triangulation(name):
    M = snappy.Manifold(name)
    T = regina.Triangulation3().fromIsoSig(M.triangulation_isosig().partition("_")[0])
    return T



def gluings(T):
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
    T = regina.Triangulation3()
    tets = [T.newTetrahedron() for _ in G]
    for t, row in enumerate(G):
        for f, g in enumerate(row):
            if g is None or tets[t].adjacentTetrahedron(f) is not None:
                continue
            tets[t].join(f, tets[g[0]], regina.Perm4(*g[1]))
    return T


def read_knots(knotfile):
    with open(knotfile) as fh:
        names = [l.strip().replace("_", "") for l in fh
                 if l.strip() and not l.startswith("#")]
    return list(dict.fromkeys(names))     # no-op on a clean list; a safeguard


def main(knotfile, task_id, ntasks, outdir):
    task_id, ntasks = int(task_id), int(ntasks)
    mine = read_knots(knotfile)[task_id::ntasks]

    os.makedirs(outdir, exist_ok=True)
    out = os.path.join(outdir, "edge_%04d.jsonl" % task_id)
    done = set()
    if os.path.exists(out):
        with open(out) as fh:
            done = {json.loads(l)["knot"] for l in fh if l.strip()}
    print("subjob %d of %d: %d knots, %d already done"
          % (task_id, ntasks, len(mine), len(done & set(mine))), flush=True)

    for name in mine:
        if name in done:
            continue
        t0 = time.perf_counter()
        rec = {"knot": name}
        try:
            T = knot_triangulation(name)
            rec.update(isosig=T.isoSig(), gluings=gluings(T),
                       tets=T.size(), edges=T.countEdges())
            hit, note = first_tunnel_edge(T)
            rec["hit_edge"], rec["drilled_isosig"] = hit if hit else (None, None)
            rec["t_le_1"] = hit is not None
            rec["note"] = note
        except Exception as exc:
            rec["note"] = "error: %r" % (exc,)
        rec["seconds"] = round(time.perf_counter() - t0, 2)
        with open(out, "a") as fh:
            fh.write(json.dumps(rec) + "\n")
        done.add(name)
        print("%s: %s (%.1fs)" % (name, rec["note"], rec["seconds"]), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:5])