# Changelog

## 0.2.0

- Curve edges were wrong: the tropical line was reported unbalanced, and curves without a vertex had no edges. Edges are now segments, rays and lines with a point and both end vertices.
- `TropicalCurve::new`, `from_monomials`, `NewtonPolytope::from_points` and `minkowski_sum` return `Result`; `genus`, `pick_formula` and `lattice_points` return `Option`.
- Polytopes are one- or two-dimensional only; higher dimensions gave wrong volumes and hulls. Collinear points no longer panic. Facet normals are primitive integer vectors.
- `is_reflexive` is now the lattice-polygon test up to translation (it was never true before for the usual reflexive polygons).
- The genus of a curve in one variable is 0 (it was the degree less one).
- NaN is no longer dropped by max; a missing coordinate gives NaN.
- Removed `compose` (it returned `self`), `verify_bezout` and `refine_intersection` (neither did what it named). `stable_intersect` is renamed `common_points`.
