#!/usr/bin/env python3
"""
Contains methods used by enumeratechi2.py to find genus 2 surfaces.

Method as_surface gets called by any script that needs to build the surface
from a vector in the triangulation.
"""
import sys
from fractions import Fraction
from math import lcm
import regina
from PyNormaliz import Cone


def coords(enum_name, *alts):
    for n in (enum_name,) + alts:
        obj = regina
        try:
            for p in n.split("."):
                obj = getattr(obj, p)
            return obj
        except AttributeError:
            pass
    raise AttributeError(enum_name)


QO_CLOSED = coords("NormalCoords.AlmostNormalQuadOctClosed",
                   "NS_AN_QUAD_OCT_CLOSED")
QO = coords("NormalCoords.AlmostNormalQuadOct", "NS_AN_QUAD_OCT")
VERTEX = coords("NormalList.Vertex", "NS_VERTEX")


#####helper functions handling regina's data types


def rint(x):
    #convert regina integer to python int
    try:
        return int(x)
    except TypeError:
        return int(str(x))

def frac(r):
    #convert regina rational to fraction
    return Fraction(str(r))


def qo_vector(s, n):
    #quad-oct vector 6*n 3 quads then 3 octagons to match regina's convention
    v = []
    for t in range(n):
        v += [rint(s.quads(t, q)) for q in range(3)]
        v += [rint(s.octs(t, o)) for o in range(3)]
    return v


def oct_position(v, n):
    return [(t, o) for t in range(n) for o in range(3) if v[6 * t + 3 + o]]


def admissible(v, n):
    #embedding requirement (at most one quad or oct type per tetrahedron)
    for t in range(n):
        if sum(1 for k in range(6) if v[6 * t + k]) > 1:
            return False
    return sum(v[6 * t + 3 + o] for t in range(n) for o in range(3)) <= 1


def as_surface(T, p):
    return regina.NormalSurface(T, QO, list(p))


#####Gauss Bonnet from angle structure#########

# Regina edge numbers 0..5 = 01,02,03,12,13,23. Edge pair k (the pair missed
# by quad type k) is {01,23}, {02,13}, {03,12} for k = 0, 1, 2.
EDGE_PAIR = {0: 0, 5: 0, 1: 1, 4: 1, 2: 2, 3: 2}



def angle_equations(T):
    #Rows (coeffs over the 3n angle variables, rhs), angles in units of pi:
    #each tetrahedron sums to 1, each edge class sums to 2.
    n = T.size()
    rows = []
    for t in range(n):
        r = [0] * (3 * n)
        r[3 * t:3 * t + 3] = [1, 1, 1]
        rows.append((r, Fraction(1)))
    for e in T.edges():
        r = [0] * (3 * n)
        for i in range(e.degree()):
            emb = e.embedding(i)
            num = emb.face() if hasattr(emb, "face") else emb.edge()
            r[3 * emb.tetrahedron().index() + EDGE_PAIR[num]] += 1
        rows.append((r, Fraction(2)))
    return rows


def _rref(rows, ncols):
    #Exact reduced row echelon form over Fractions; returns rows, pivots.
    M = [[Fraction(x) for x in r] + [Fraction(b)] for r, b in rows]
    piv, i = [], 0
    for j in range(ncols):
        k = next((k for k in range(i, len(M)) if M[k][j] != 0), None)
        if k is None:
            continue
        M[i], M[k] = M[k], M[i]
        p = M[i][j]
        M[i] = [x / p for x in M[i]]
        for k in range(len(M)):
            if k != i and M[k][j] != 0:
                f = M[k][j]
                M[k] = [a - f * b for a, b in zip(M[k], M[i])]
        piv.append(j)
        i += 1
        if i == len(M):
            break
    return M[:i], piv


def strict_angles(T):

    import numpy as np
    from scipy.optimize import linprog

    n = T.size()
    N = 3 * n
    rows = angle_equations(T)
    A_eq = np.array([[float(x) for x in r] + [0.0] for r, _ in rows])
    b_eq = np.array([float(b) for _, b in rows])
    A_ub = np.hstack([-np.eye(N), np.ones((N, 1))])       # s - a_i <= 0
    b_ub = np.zeros(N)
    c = np.zeros(N + 1); c[-1] = -1.0                       # maximise s
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                  bounds=[(0, 1)] * (N + 1), method="highs")
    if not res.success or res.x[-1] <= 1e-9:
        raise RuntimeError("no strict angle structure found (max min angle %s)"
                           % (res.x[-1] if res.success else res.message))
    a = res.x[:N]

    R, piv = _rref(rows, N)
    free = [j for j in range(N) if j not in piv]
    for den in (12, 60, 360, 2520, 10 ** 4, 10 ** 6, 10 ** 9):
        x = [None] * N
        for j in free:
            x[j] = Fraction(a[j]).limit_denominator(den)
        for r, j in zip(R, piv):
            x[j] = r[-1] - sum(r[k] * x[k] for k in free)
        if all(v > 0 for v in x):
            return [x[3 * t:3 * t + 3] for t in range(n)]
    raise RuntimeError("could not find an exact rational strict angle structure")


def chi_coefficients(theta):
    #Coefficients c (length 6n) with chi(x) = c . x
    c = []
    for row in theta:
        c += [-row[k] for k in range(3)]          # quads
        c += [row[k] - 2 for k in range(3)]       # octagons
    return c


####send mathcing equations with appended chi inequality to normaliz

def chi_minus_two_points(T):
    n = T.size()
    theta = strict_angles(T)
    c = chi_coefficients(theta)
    D = lcm(*[x.denominator for x in c])
    c_int = [int(x * D) for x in c]               # D*chi(x) = c_int . x

    E = regina.makeMatchingEquations(T, QO_CLOSED)   # matching + slope eqns
    rows = [[rint(E.entry(r, j)) for j in range(E.columns())] + [0]
            for r in range(E.rows())]
    rows.append(c_int + [2 * D])                  # c_int . x + 2D = 0
    nonneg = [[1 if j == i else 0 for j in range(6 * n)] + [0]
              for i in range(6 * n)]

    C = Cone(inhom_equations=rows, inhom_inequalities=nonneg)
    pts = [tuple(rint(a) for a in p[:-1]) for p in C.ModuleGenerators()]
    keep = [p for p in pts if admissible(p, n)]
    print("%d lattice points with chi = -2, %d admissible" % (len(pts), len(keep)))