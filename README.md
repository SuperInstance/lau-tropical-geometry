# lau-tropical-geometry

Tropical geometry replaces addition with max and multiplication with addition. The result: polynomial root counting becomes piecewise-linear geometry, and algebraic curves become skeletons of polyhedral complexes.

Tropical geometry freezes the continuous into discrete — like a hermit crab's shell preserving the shape of every home it's ever had.

## The math in 60 seconds

The **tropical semiring** is (ℝ ∪ {-∞}, ⊕, ⊗) where ⊕ = max and ⊗ = +. A tropical polynomial like `max(x, y, x+y-3)` is a piecewise-linear convex function. The locus where two or more monomials tie — the **tropical hypersurface** — is a polyhedral complex of codimension 1.

Key results this crate implements:

- **Newton polygons:** the convex hull of exponent vectors (one or two variables), with lattice points counted by Pick's theorem
- **Plane tropical curves:** vertices, edges and rays with weights, the balancing condition and smoothness
- **Genus:** the interior lattice points of the Newton polygon, which is the genus of a smooth curve

It does not compute stable intersections or check Bezout's theorem.

References: Maclagan & Sturmfels, *Introduction to Tropical Geometry* (2015)

## Quick start

```rust
use lau_tropical_geometry::{TropicalCurve, TropicalMonomial};

// The tropical line max(x, y, 0)
let line = TropicalCurve::from_monomials(vec![
    TropicalMonomial::new(0.0, vec![1, 0]),
    TropicalMonomial::new(0.0, vec![0, 1]),
    TropicalMonomial::new(0.0, vec![0, 0]),
])
.unwrap();

assert_eq!(line.polynomial.evaluate(&[2.0, 1.0]), 2.0);
assert_eq!(line.curve_vertices.len(), 1); // at the origin
assert_eq!(line.edges.len(), 3); // three rays
assert!(line.is_balanced() && line.is_smooth());

let newton = line.newton_polygon().unwrap();
assert_eq!(newton.volume(), 0.5);
```

## Key types

| Type | What it is |
|------|-----------|
| `TropicalSemiring` | The max-plus operations and their identity elements |
| `TropicalPolynomial` | A piecewise-linear convex function from monomial terms |
| `NewtonPolytope` | Exact convex hull in one or two dimensions with lattice point counting |
| `TropicalCurve` | The corner locus of a polynomial in two variables |
| `TropicalRationalMap` | Difference of tropical polynomials (models ReLU networks) |
| `TropicalIntersection` | Which of the points you give lie on two corner loci |

## Contributing

[Open an issue](https://github.com/SuperInstance/lau-tropical-geometry/issues) or PR. Interesting directions:

- Mixed volumes and Bernstein's theorem
- Tropical linear spaces and matroids
- Connections to ReLU network complexity
