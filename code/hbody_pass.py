#!/usr/bin/env python3
"""
Handlebody pass over the filtered chi = -2 surfaces (non-cusp side only).

    python3 handlebody_pass.py chi2_filtered.jsonl handlebody_results.jsonl

For every surface of every knot:
#cut along it -> take the component with no ideal vertex (non-cusp side)
#-> simplify -> make the boundary ideal -> simplify -> recogniseHandlebody

Per knot, one JSON line is written:
    {knot, isosig, tested, genera (one entry per surface: genus, -1, or a
    note such as "nonseparating"), handlebodies (the vectors whose non-cusp
    side is a genus-2 handlebody), verdict, seconds}
Verdicts:
    "no genus-2 handlebody side"  every surface gave -1 (or does not
                                  separate): with the edge test, t(K) = 2
    "handlebody found"            at least one surface has a genus-2
                                  handlebody on its non-cusp side; ALL
                                  surfaces are still processed and recorded.
                                  The cusp side of those surfaces is not
                                  tested here. These knots are sent to 
                                  compression_pass.by
    "error: ..."                  something failed; nothing concluded

Knots already in the output file are skipped, so the pass can be restarted.
"""

import json
import os
import sys
import time
from itertools import islice

import regina

from an_surfaces import as_surface, rint
from facecheck import components


def rebuild(rec):
    #make sure to work in the same triangulation as enumeratechi2
    if "gluings" in rec:
        from enumeratechi2 import from_gluings
        return from_gluings(rec["gluings"])
    T = regina.Triangulation3.fromIsoSig(rec["isosig"])
    T.orient()
    return T


def make_ideal(T):
    #attempt to work with older Regina versions
    for name in ("makeIdeal", "finiteToIdeal"):
        if hasattr(T, name):
            getattr(T, name)()
            return
    raise AttributeError("no makeIdeal/finiteToIdeal in this Regina")



def non_cusp_genus(T, v):
    #returns genus g of handlebody H
    #returns -1 if H is not a handlebody
    pieces = components(as_surface(T, v).cutAlong())
    if len(pieces) != 2:
        return "nonseparating"
    side = [P for P in pieces if not P.isIdeal()]
    if len(side) != 1:
        return "cusp not on exactly one side"
    H = side[0]
    H.simplify()
    make_ideal(H)
    H.simplify()
    return H.recogniseHandlebody()


def done_knots(path):
    #filter to resume jobs
    if not os.path.exists(path):
        return set()
    with open(path) as fh:
        return {json.loads(l)["knot"] for l in fh if l.strip()}


def run_handlebody_pass(inp="filtered_surfaces.jsonl", out="handlebody_results.jsonl", start = 1):
    done = done_knots(out)
    with open(inp) as fi, open(out, "a") as fo:
        for line in islice(fi,start, None):
            if not line.strip():
                continue
            rec = json.loads(line)
            name = rec["knot"]
            if name in done:
                continue
            t0 = time.perf_counter()
            res = {"knot": name, "isosig": rec.get("isosig")}
            if "error" in rec:
                res["verdict"] = "error: enumeration failed (%s)" % rec["error"]
            else:
                try:
                    T = rebuild(rec)
                    genera, hits = [], []
                    for v in rec.get("vectors", []):
                        g = non_cusp_genus(T, v)
                        genera.append(g)
                        if g == 2:
                            hits.append(v)
                    res.update({"tested": len(genera), "genera": genera,
                                "handlebodies": hits,
                                "verdict": ("handlebody found" if hits
                                            else "no genus-2 handlebody side")})
                except Exception as exc:
                    res["verdict"] = "error: %r" % (exc,)
            res["seconds"] = round(time.perf_counter() - t0, 3)
            fo.write(json.dumps(res) + "\n")
            fo.flush()
            print("%s: %s (%s surfaces, %.1fs)" % (name, res["verdict"],
                                                    res.get("tested", "-"),
                                                    res["seconds"]))


if __name__ == "__main__":
    run_handlebody_pass(*sys.argv[1:3])