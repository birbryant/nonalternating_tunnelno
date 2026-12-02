#!/usr/bin/env python3
"""
Removes thin edge-linking surfaces from the chi = -2 enumeration file.

    python3 filter_edge_links.py chi2_surfaces.jsonl chi2_filtered.jsonl

A thin edge link is Fr N(cusp u e) = Lambda_e, already decided by the
drilled-pillow edge test on the same triangulation, so it can be dropped.

Each triangulation is rebuilt exactly as in the enumeration pass: from the
stored gluing table.
"""

import json
import sys

import regina

from an_surfaces import as_surface


def rebuild(rec):
    if "gluings" in rec:
        from enumeratechi2 import from_gluings
        return from_gluings(rec["gluings"])
    T = regina.Triangulation3.fromIsoSig(rec["isosig"])
    T.orient()
    return T


def thin_edge_link_edges(S):
    r = S.isThinEdgeLink()
    edges = [e for e in (r if isinstance(r, (tuple, list)) else [r])
             if e is not None]
    return [e.index() for e in edges]


def filter_file(inp, out):
    total_in = total_out = 0
    with open(inp) as fi, open(out, "w") as fo:
        for line in fi:
            if not line.strip():
                continue
            rec = json.loads(line)
            if "error" in rec or not rec.get("vectors"):
                fo.write(json.dumps(rec) + "\n")
                continue
            T = rebuild(rec)
            keep, links = [], []
            for v in rec["vectors"]:
                edges = thin_edge_link_edges(as_surface(T, v))
                if edges:
                    links.append([edges, v])
                else:
                    keep.append(v)
            total_in += len(rec["vectors"])
            total_out += len(keep)
            rec["vectors"], rec["count"], rec["edge_links"] = keep, len(keep), links
            fo.write(json.dumps(rec) + "\n")
            print("%s: %d -> %d (%d thin edge links)"
                  % (rec["knot"], len(keep) + len(links), len(keep), len(links)))
    print("total: %d -> %d surfaces" % (total_in, total_out))


if __name__ == "__main__":
    filter_file(sys.argv[1], sys.argv[2])