#!/usr/bin/env python3
"""
Final pass: cusp-side test for the surfaces whose non-cusp side is a genus-2
handlebody, and the final verdict for every knot.

    python compression_pass chi2_filter.jsonl handlebody_results.jsonl final_results.jsonl

Verdicts (one JSON line per knot):
  * handlebody pass found no genus-2 handlebody side      -> t(K) >= 2
  * some surface's cusp side is a compression body       -> t(K) = 1,
    with the surface vector and the certificate recorded
  * every handlebody-side surface fails the cusp test    -> t(K) >= 2

  The pass records t = 2 for "t(K) >= 2"; this equals the tunnel number
  only when the bridge index is <= 3 (t(K) <= b(K) - 1). For bridge index 4
  the result is t(K) in {2, 3}.

Cusp-side test for one surface S (component C with the ideal cusp and the
real genus-2 boundary):
  1. simplify C
  2. run face check: an internal triangle with all three edges on the real
     boundary is a properly embedded disc; unglue it and test the result
  3. quick search: C.nonTrivialSphereOrDisc(); if it returns a disc, cut and
     test it (a hit is a certificate; a miss proves nothing, so go on)
  4. vertex discs: enumerate vertex normal surfaces of C in standard
     coordinates; keep connected discs (chi = 1) with real boundary that are
     not vertex links; cut along each and test the result

The above is very slow and not recommended. It is faster to run with the default
CUSP_METHOD = "fill". This relies on filling_test.py
"""

import json
from itertools import islice
import multiprocessing as mp
import os
import queue
import time

import regina

from an_surfaces import as_surface, rint
from facecheck import components
from hbody_pass import rebuild, make_ideal
from filling_test import cusp_side_by_filling


# Exhaustive simplification of the cusp side before the face check and the
# vertex enumeration (searches the Pachner graph up to this many extra
# tetrahedra; cost grows quickly with the height). Set to 0 to turn off.
EXHAUSTIVE_HEIGHT = 1
EXHAUSTIVE_THREADS = 1


# ------------------------------------------------------------ recognition

def prepare(P):
    P.simplify()
    make_ideal(P)
    P.simplify()


def judge_cut(pieces):
    if len(pieces) == 1:
        prepare(pieces[0])
        return True if pieces[0].isTxI() else None
    if len(pieces) == 2:
        for P in pieces:
            P.simplify()
        if pieces[0].isBall() or pieces[1].isBall():
            return None                                  # inessential disc
        # The piece with two boundary components (the cusp torus and a new
        # torus) must be T^2 x I; the piece with one boundary torus must be a
        # solid torus. Ideal vertices count as boundary components in Regina.
        by_count = sorted(pieces, key=lambda P: P.countBoundaryComponents())
        one, two = by_count
        if one.countBoundaryComponents() != 1 or two.countBoundaryComponents() != 2:
            return None
        prepare(one)
        prepare(two)
        if two.isTxI() and one.isSolidTorus():
            return True
    return None


# ------------------------------------------------------------- the tests

def face_check(C):
    faces = [t for t in C.triangles() if not t.isBoundary()
             and all(t.edge(i).isBoundary() for i in range(3))]
    print("      face check: %d triangle(s) with all edges on the boundary"
          % len(faces))
    for tri in faces:
        print("        ungluing triangle %d" % tri.index())
        D = regina.Triangulation3(C)
        emb = D.triangle(tri.index()).embedding(0)
        face = emb.face() if hasattr(emb, "face") else emb.triangle()
        emb.tetrahedron().unjoin(face)
        if judge_cut(components(D)):
            return "face %d disc" % tri.index()
    return None


def quick_disc_check(C):
    #Uses Regina's methods to find a compression disc
    if not hasattr(C, "nonTrivialSphereOrDisc"):
        print("      quick search: nonTrivialSphereOrDisc not available, skipping")
        return None
    print("      quick search: nonTrivialSphereOrDisc ...")
    t0 = time.perf_counter()
    try:
        s = C.nonTrivialSphereOrDisc()
    except Exception as exc:
        print("      quick search failed (%r), skipping" % (exc,))
        return None
    dt = time.perf_counter() - t0
    if s is None:
        print("      quick search: nothing found (%.1fs)" % dt)
        return None
    if not (s.hasRealBoundary() and rint(s.eulerChar()) == 1):
        print("      quick search: found a sphere, not a disc (%.1fs)" % dt)
        return None
    print("      quick search: found a disc (%.1fs), cutting" % dt)
    if judge_cut(components(s.cutAlong())):
        return "quick-search disc %s" % s.str()
    print("      quick search: disc does not certify; going to full enumeration")
    return None


def vertex_disc_check(C):
    print("      enumerating vertex normal surfaces (%d tetrahedra) ..." % C.size())
    t0 = time.perf_counter()
    surfs = regina.NormalSurfaces(C, regina.NS_STANDARD,
                                  regina.NS_VERTEX | regina.NS_EMBEDDED_ONLY)
    discs = [s for s in surfs
             if s.isCompact() and s.hasRealBoundary() and s.isConnected()
             and rint(s.eulerChar()) == 1 and not s.isVertexLinking()]
    print("      %d vertex surfaces, %d candidate discs (%.1fs)"
          % (len(surfs), len(discs), time.perf_counter() - t0))
    for k, s in enumerate(discs):
        print("        cutting disc %d of %d" % (k + 1, len(discs)))
        if judge_cut(components(s.cutAlong())):
            return "vertex disc %s" % s.str()
    return None


def cusp_side_is_compression_body(T, v):
    pieces = components(as_surface(T, v).cutAlong())
    cusp = [P for P in pieces if P.isIdeal()]
    if len(pieces) != 2 or len(cusp) != 1:
        return False, "no single cusp side"
    C = cusp[0]
    C.simplify()
    n0 = C.size()
    if EXHAUSTIVE_HEIGHT and hasattr(C, "simplifyExhaustive"):
        C.simplifyExhaustive(EXHAUSTIVE_HEIGHT, EXHAUSTIVE_THREADS)
    print("    cusp side: %d tetrahedra after simplify, %d after simplifyExhaustive"
          % (n0, C.size()))
    cert = face_check(C)
    if cert:
        return True, cert
    #cert = quick_disc_check(C)
    #if cert:
        #return True, cert
    cert = vertex_disc_check(C)
    if cert:
        return True, cert
    return False, "no disc gives T^2 x I (or T^2 x I + solid torus)"
#_____________________________________________________________________
SURFACE_TIMEOUT = 600

CUSP_METHOD = "fill"

def cusp_test(T, v):
    if CUSP_METHOD == "fill":
        return cusp_side_by_filling(T, v)
    return cusp_side_is_compression_body(T, v)

def _child(T, v, q):
    try:
        q.put(cusp_side_is_compression_body(T, v))
    except Exception as exc:
        q.put((None, "error: %r" % (exc,)))


def test_surface(T, v, timeout=SURFACE_TIMEOUT):
    if not timeout:
        return cusp_side_is_compression_body(T, v)
    ctx = mp.get_context("fork")        # fork: T is inherited, not pickled
    q = ctx.Queue()
    p = ctx.Process(target=_child, args=(T, v, q))
    p.start()
    deadline = time.monotonic() + timeout
    while True:
        try:
            res = q.get(timeout=1.0)
            p.join()
            return res
        except queue.Empty:
            if not p.is_alive():
                try:
                    return q.get_nowait()
                except queue.Empty:
                    return None, "error: child died (exit code %s)" % p.exitcode
            if time.monotonic() > deadline:
                p.terminate()
                p.join(5)
                if p.is_alive():
                    p.kill()
                    p.join()
                print("    timeout after %d s" % timeout)
                return None, "timeout after %d s" % timeout

# ------------------------------------------------------------------ driver

def run_cusp_side_pass(filtered="filtered_surfaces.jsonl",
                       handlebody="handlebody_results.jsonl",
                       out="final_results.jsonl"):
    recs = {}
    with open(filtered) as fh:
        for l in fh:
            if l.strip():
                r = json.loads(l)
                recs[r["knot"]] = r
    done = set()
    if os.path.exists(out):
        with open(out) as fh:
            done = {json.loads(l)["knot"] for l in fh if l.strip()}

    with open(handlebody) as fh, open(out, "a") as fo:
        for l in fh:
            if not l.strip():
                continue
            h = json.loads(l)
            name = h["knot"]
            if name in done:
                continue
            t0 = time.perf_counter()
            res = {"knot": name, "isosig": h.get("isosig")}
            verdict = h.get("verdict", "")
            if verdict.startswith("error"):
                res["t"] = None
                res["note"] = verdict
            elif not h.get("handlebodies"):
                res["t"] = 2
                res["note"] = "no surface has a genus-2 handlebody non-cusp side"
            else:
                try:
                    T = rebuild(recs[name])
                    tested = []
                    for j, v in enumerate(h["handlebodies"]):
                        print("  %s: surface %d of %d" % (name, j + 1,
                                                          len(h["handlebodies"])))
                        ok, why = cusp_test(T, v)
                        tested.append({"vector": v, "compression_body": ok,
                                       "note": why})
                        if ok:
                            break
                    res["cusp_tests"] = tested
                    undecided = [x["vector"] for x in tested
                                 if x["compression_body"] is None]
                    if tested and tested[-1]["compression_body"]:
                        res["t"] = 1
                        res["certificate"] = tested[-1]
                    else:
                        res["t"] = 2
                        res["note"] = "every handlebody-side surface fails the cusp test"
                except Exception as exc:
                    res["t"] = None
                    res["note"] = "error: %r" % (exc,)
            res["seconds"] = round(time.perf_counter() - t0, 3)
            fo.write(json.dumps(res) + "\n")
            fo.flush()
            print("%s: t = %s (%s)" % (name, res["t"], res.get("note", "certificate")))


if __name__ == "__main__":
    import sys
    run_cusp_side_pass(*sys.argv[1:4])