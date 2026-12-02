#!/usr/bin/env python3
"""
Compression-body test by a face cut (no normal surface calculations).
If a face is a compression disc, this is faster than trying to find normal compression discs.

Input: a triangulation C of a candidate cusp side, with the genus-2 surface
as REAL boundary and the cusp either ideal or real.

Test: find an internal triangle all three of whose edges lie in the real
boundary. That triangle is a properly embedded disc D with boundary on the
genus-2 surface. Unglue it (cut C along D), simplify, and check:
  * one piece   and it is T^2 x I                -> C = (T^2 x I) u 1-handle
  * two pieces, one T^2 x I and one solid torus  -> C = (T^2 x I) # (S^1 x D^2)
Either way C is a genus-2 compression body with inner boundary the torus,
and the face is the certificate. Failing on one face proves nothing (the disc
may be inessential, or the wrong disc), so every such face is tried; if none
works the answer is inconclusive.
"""

import sys
import regina


def components(T):
    if hasattr(T, "triangulateComponents"):
        return list(T.triangulateComponents())
    groups = {}
    for tet in T.tetrahedra():
        groups.setdefault(tet.component().index(), []).append(tet.index())
    out = []
    for idxs in groups.values():
        S = regina.Triangulation3()
        new = {i: S.newTetrahedron() for i in idxs}
        for i in idxs:
            t = T.tetrahedron(i)
            for f in range(4):
                adj = t.adjacentTetrahedron(f)
                if adj is None or new[i].adjacentTetrahedron(f) is not None:
                    continue
                new[i].join(f, new[adj.index()], t.adjacentGluing(f))
        out.append(S)
    return out


def candidate_faces(C):
    return [t.index() for t in C.triangles()
            if not t.isBoundary() and all(t.edge(i).isBoundary() for i in range(3))]


def cut_face(C, tri_index):
    D = regina.Triangulation3(C)
    emb = D.triangle(tri_index).embedding(0)
    face = emb.face() if hasattr(emb, "face") else emb.triangle()
    emb.tetrahedron().unjoin(face)
    return D


def compression_body_face_test(C):
    faces = candidate_faces(C)
    if not faces:
        return None, "no internal triangle with all edges in the boundary"
    for f in faces:
        pieces = components(cut_face(C, f))
        for P in pieces:
            P.simplify()
        if len(pieces) == 1 and pieces[0].isTxI():
            return True, ("triangle %d is a nonseparating disc; "
                          "cutting gives T^2 x I" % f)
        if len(pieces) == 2:
            a, b = pieces
            if (a.isTxI() and b.isSolidTorus()) or (b.isTxI() and a.isSolidTorus()):
                return True, ("triangle %d is a separating disc; cutting gives "
                              "T^2 x I and a solid torus" % f)
    return None, ("tried %d boundary-edged triangle(s); none gave T^2 x I "
                  "(inconclusive)" % len(faces))


if __name__ == "__main__":
    C = regina.Triangulation3.fromIsoSig(sys.argv[1])
    ok, note = compression_body_face_test(C)
    print(note)