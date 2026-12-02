# Tunnel numbers of non-alternating knots: the open 11/12-crossing cases and the 13-crossing census

Rigorous computer certificates for the tunnel numbers t(K) of

1. the **192** prime non-alternating knots with 11 or 12 crossings whose
   tunnel number was previously known only to be 1 or 2
   (Castellano-Macías and Owad): all have **t(K) = 2**;
2. the **5,108** hyperbolic prime non-alternating knots with 13 crossings
   (Hoste–Thistlethwaite table). The two non-hyperbolic knots, 13n_4587 and
   13n_4639, are outside the method and are not included.

## Summary

| Knots | t = 1 | t = 2 | t ∈ {2, 3} | total |
|---|---|---|---|---|
| open 11/12-crossing cases | 0 | 192 | 0 | 192 |
| 13-crossing non-alternating (hyperbolic) | 240 | 4,530 | 338 | 5,108 |

## Method

1. **Edge drilling (t = 1).** For each edge of SnapPy's ideal triangulation
   T of the exterior E(K), drill E(K) along the edge (Weeks' pre-drilled
   pillow) and test the result for being a genus-2 handlebody (Regina). A hit
   is an unknotting tunnel, so t(K) = 1.
2. **Lower bound t(K) ≥ 2.** Every genus-2 Heegaard surface of E(K) is
   strongly irreducible, hence isotopic to an almost normal surface with one
   octagon or one tube. Tubes are edge links, which step 1 already covers.
   The closed normal and one-octagon surfaces with Euler characteristic −2
   are the lattice points of a bounded polytope, bounded using a strict angle
   structure. Each is shown not to be a Heegaard surface: either its non-cusp
   side is not a genus-2 handlebody, or its cusp side is not a compression
   body. The second is shown by a Dehn filling of the cusp that is not a
   genus-2 handlebody (every filling of a genus-2 compression body is one),
   or, for two surfaces of 11n_66, by an enumeration of vertex normal discs.
3. **Upper bound.** t(K) ≤ b(K) − 1, with the bridge index b(K) from
   KnotInfo. Bridge index ≤ 3 gives t(K) = 2; bridge index 4 leaves t(K) $\in$ {2, 3}.

## Files

| File | Contents |
|---|---|
| `data/11_12n_open_192_tunnel_no.csv` | the 192 open 11/12-crossing knots: t(K) = 2 and how it was certified |
| `data/11_12n_tunnel_lower_bound.jsonl` | their t ≥ 2 certificates (840 surfaces, 2,383 edge links removed) |
| `data/13nh_tunnel_census.csv` | the 5,108 hyperbolic 13-crossing knots: tunnel number, bounds, certificate type |
| `data/13nh_tunnel_number_one.jsonl` | the 240 t = 1 certificates (tunnel edge of the triangulation) |
| `data/13nh_tunnel_lower_bound_.jsonl.bz2` | the 4,868 t ≥ 2 certificates (33,212 surfaces, 71,958 edge links removed) |
| `verify_edge_certificates.py` | independent check of the t = 1 certificates |
| `verify_lower_bounds.py` | independent check of the t ≥ 2 certificates (either data set) |
| `code/` | the pipeline that produced the data (below); the verifiers import from it |

### Pipeline (`code/`)

Run in this order; each step is one script and is restartable.

| Step | Script | What it does |
|---|---|---|
| 1 | `edge_pass.py` | builds T from SnapPy, drills each edge (Weeks pillow), tests for a genus-2 handlebody; records the exact gluing table |
| 2 | `enumeratechi2.py` with `an_surfaces.py` | max-min-angle strict angle structure (SciPy), then all closed χ = −2 normal/one-octagon surfaces as lattice points (PyNormaliz) |
| 3 | `edgefilter.py` | removes thin edge links (covered by step 1) |
| 4 | `hbody_pass.py` | cuts along each surface; is the non-cusp side a genus-2 handlebody? |
| 5 | `compression_pass.py` with `filling_test.py`, `facecheck.py` | cusp side: Dehn-filling test (default), or face check + vertex-disc enumeration |
| — | `merge_json.py` | merges the per-job outputs of a split run, checking each knot appears exactly once |

Knots with an ideal triangulation (with a strict angle structure) with < 40 tetrahedra will check in around 2 hours. 

```
sage: M = snappy.Manifold("name")
sage: T = regina.Triangulation3().fromSnapPea(M._to_string())
sage: edge_pass.first_tunnel_edge(T)
sage: surfaces = an_surfaces.chi_minus_two_points(T)
sage: for S in surfaces:
            if edgefilter.thin_edge_link_edges(S):
                  surfaces.pop(S)
sage: for S in surfaces:
            if hbody_pass.non_cusp_genus(T,S) = 2:
                  filling_test.cusp_side_by_filling(T,S)                  
```

### Tables (`data/*.csv`)

| Column | Meaning |
|---|---|
| `knot` | KnotInfo name, e.g. `13n_14` |
| `snappy_name` | name accepted by `snappy.Manifold`, e.g. `K13n14` |
| `tunnel_number` | `1`, `2` or `2-3` |
| `lower_bound`, `upper_bound` | proven bounds on t(K) |
| `certificate` | which argument settles the knot |
| `isosig` | Regina isomorphism signature of the triangulation used |

### t = 1 certificates (`data/tunnel_number_one_13n.jsonl`)

One JSON object per line: `knot`, `snappy_name`, `tunnel_number`,
`tetrahedra`, `edges`, `isosig`, `gluings`, `tunnel_edge`,
`drilled_isosig`. Here `gluings` is the exact labelled gluing table of the
triangulation: `gluings[t][f] = [u, [p0, p1, p2, p3]]` glues face f of
tetrahedron t to tetrahedron u by i ↦ p_i. `tunnel_edge` indexes an edge
class of the triangulation rebuilt from `gluings`, and `drilled_isosig` is
the drilled, simplified triangulation (a genus-2 handlebody).

### t ≥ 2 certificates (`data/tunnel_lower_bound_*.jsonl`)

One JSON object per line:

| Field | Meaning |
|---|---|
| `knot`, `snappy_name` | as above |
| `tunnel_number_lower_bound` | 2 |
| `tunnel_number_upper_bound` | 2 (bridge index ≤ 3) or 3 (bridge index 4) |
| `isosig`, `gluings` | the oriented triangulation T the surfaces live in |
| `coordinates` | closed quad-oct coordinates: 6 per tetrahedron, 3 quad types then 3 octagon types |
| `surfaces` | every closed χ = −2 normal or one-octagon surface except thin edge links, each with `vector` and `noncusp_side` (`"not a genus-2 handlebody"` or `"genus-2 handlebody"`). A surface with a handlebody side also has either `rejecting_filling`, the cut numbers (c₀, c₁, c₂) of a slope on the minimised cusp torus whose filling of the cusp side is not a genus-2 handlebody, or `rejected_by` (vertex-disc enumeration) |
| `edge_links_removed` | `[edge indices, vector]` for the thin edge links, covered by edge drilling |

## Verification

To verify the computation:

```
sage -python verify_edge_certificates.py data/tunnel_number_one_13n.jsonl
sage -python verify_lower_bounds.py data/tunnel_lower_bound_11_12n.jsonl
sage -python verify_lower_bounds.py data/tunnel_lower_bound_13n.jsonl
```

Add `--full` to `verify_lower_bounds.py` to also recompute every χ = −2
surface list, which checks that each list is complete. Add `--first N` to
check only the first N knots.

## Software

Regina 7.4, SnapPy 3.3.2, PyNormaliz 2.23, SciPy 1.18.1,
Python 3.14.10. The 13-crossing computations ran on the ASA-X
supercomputer of the Alabama Supercomputer Authority.

## Licence

[CC BY 4.0]
