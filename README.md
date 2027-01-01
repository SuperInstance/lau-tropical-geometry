# lau-tropical-geometry

Max-plus tropical geometry for small exact computations: tropical
polynomials as convex piecewise-linear functions, Newton polygons with
Pick and mixed-area counts, the vertex/edge/ray skeleton of plane
tropical curves with balancing and smoothness checks, and tropical
rational maps with symbolic composition.

```toml
[dependencies]
lau-tropical-geometry = "0.2"
```

## Why it exists

Given a tropical polynomial in two variables, what does its curve look
like — where are the vertices, which rays go to infinity, with what
weights — and how many points does it share with another curve? The
crate answers those questions exactly for plane curves of small degree,
and states the classical theorems (balancing, Pick, Baker, tropical
Bernstein/Bézout) as tests that the computed objects pass.

Negative space — what this crate is not:

- **Not a tropical linear-algebra or shortest-path library.** There are
  no tropical matrices, no Kleene star, no max-plus GEMM. A
  `cargo search tropical` on 2026-12-27 lists `tropical-gemm` 0.4.0
  (SIMD/GPU tropical matrix products), `tropic` 0.1.0 (law-tested
  semiring matrices and closure), and `amari-tropical` 0.25.0 (max-plus
  algebra carriers); use those for matrix work.
- **Not a polyhedral geometry package in dimension ≥ 3.** Convex hulls,
  facets, and lattice points are exact in ambient dimension 1 and 2
  only (see *Honest limitations*). For real higher-dimensional work use
  polymake or Gfan (references).
- **Not min-plus.** Only max-plus is implemented; convert by negating
  every value, `min(a, b) = −max(−a, −b)`.
- **Not a ReLU-network compiler.** `TropicalRationalMap` is the
  function class ReLU networks compute, but the crate does not translate
  networks into maps.

Corrections in the 0.2 line: the curve edges were wrong — the tropical
line was reported unbalanced, and a curve without a vertex had no edges
at all; edges are now segments, rays and whole lines, each with a point
on it and both end vertices. `TropicalCurve::new` and
`from_monomials`, `NewtonPolytope::from_points` and
`minkowski_sum` return `Result`, and `genus`, `pick_formula` and
`lattice_points` return `Option`, so invalid input is refused instead
of answered. Polytopes are one- or two-dimensional only (higher
dimensions gave wrong volumes and hulls), collinear points no longer
panic, and facet normals are primitive integer vectors. `is_reflexive`
is now the lattice-polygon test up to translation (it was never true
before for the usual reflexive polygons). The genus of a curve in one
variable is 0 (it was the degree less one). NaN is no longer dropped by
max, and a missing coordinate gives NaN. `verify_absorption` now
returns `false` for `b > 0` as its own documentation promised. The
composition is `try_compose`, which answers `None` instead of
panicking; `compose` (which returned `self` unchanged),
`verify_bezout` and `refine_intersection` (neither did what it named)
are gone, and the grid sampler `stable_intersect` is renamed
`common_points`, because it only filters the points it is given.

## Theory

**Semiring.** The tropical semiring is `𝕋 = (ℝ ∪ {−∞}, ⊕, ⊗)` with
`a ⊕ b = max(a, b)` and `a ⊗ b = a + b`. Its zero is `−∞`, its one is
`0`. Tropical powers are `a^{⊗n} = n·a`, with the convention
`a^{⊗0} = 0` even for `a = −∞` (plain IEEE `0·(−∞)` is NaN; the crate
returns 0). Addition is idempotent (`a ⊕ a = a`), which is what makes
the geometry piecewise linear. Absorption `a ⊕ (a ⊗ b) = a` holds **iff
`b ≤ 0`** for finite `a`.

**Polynomials.** A tropical monomial is `c ⊗ x^{⊗a} = c + ⟨a, x⟩` with
`a ∈ ℕⁿ`. A tropical polynomial is the maximum of finitely many
monomials, `f(x) = max_i (c_i + ⟨a_i, x⟩)` — a convex piecewise-linear
function with integer slopes. The empty polynomial is the tropical zero
(`−∞` everywhere). Product: `(f ⊗ g)(x) = f(x) + g(x)`, realised
symbolically by adding coefficients and exponent vectors pairwise.
Power: because `k·max_i m_i = max_i k·m_i` for `k ≥ 0`, the function
`f^{⊗k}` is obtained by scaling every monomial by `k` (no expansion).

**Corner locus.** The tropical hypersurface `V(f)` is the set of points
where at least two monomials attain the maximum. In the plane it is a
finite graph with bounded edges and unbounded rays. The crate decides
"attain the maximum" with an absolute tolerance of `1e-10`.

**Newton polytope and duality.** `Newt(f) = conv{a_i}`. The coefficients
induce a regular subdivision of `Newt(f)` (project the upper hull of the
lifted points `(a_i, c_i)`); the tropical curve is dual to it: each
vertex of the curve ↔ a 2-cell of the subdivision, each edge ↔ an edge
of the subdivision (perpendicular to it), each ray ↔ a boundary edge of
`Newt(f)`. The **weight** of a curve edge is the lattice length of its
dual edge, `gcd(|Δa₁|, |Δa₂|)`.

**Theorems stated and pinned by tests** (file `tests/textbook_invariants.rs`):

1. *Balancing* (Mikhalkin 2005; Maclagan–Sturmfels Prop. 3.3.2). At
   every vertex `v`, `Σ_e w_e·u_e = 0`, where `u_e` is the primitive
   integer direction of edge `e` pointing away from `v`. Pinned for the
   line, the weight-2 conic `max(2x, 2y, 0)`, and generic curves of
   degree 1–4.
2. *Counts for a smooth plane curve of degree `d`*: the dual subdivision
   is a unimodular triangulation of the degree-`d` triangle, so the curve
   has `d²` vertices (one per unit triangle), `3d` rays, and first Betti
   number `E_bounded − V + 1 = (d−1)(d−2)/2`. Pinned for `d = 1..=4` with
   coefficients `c(i, j) = −(i² + ij + j²)`.
3. *Baker's theorem* (Baker 1893; Khovanskii 1978): the genus of a
   generic curve with Newton polygon `P` is the number of interior
   lattice points of `P`. `genus()` returns that count; it equals the
   cycle count of the skeleton only when the curve is smooth.
4. *Pick's theorem*: for a lattice polygon with non-empty interior,
   `Area = I + B/2 − 1`. Pinned on five polygons (triangles, a pentagon,
   a rectangle with an interior input point, a diamond).
5. *Tropical Bernstein / Bézout* (Maclagan–Sturmfels Thm. 4.6.8 in the
   plane; Bernstein 1975): two plane tropical curves meet in exactly
   `MV(Newt f, Newt g) = Area(P+Q) − Area(P) − Area(Q)` points of their
   stable intersection, with multiplicity. For full triangles of degree
   `d₁, d₂` this is `d₁·d₂`. Pinned for all `d₁, d₂ ∈ 1..=4`.
6. *Reflexive polygons*: a lattice polygon is reflexive (after
   translating an interior lattice point to the origin) iff it has
   exactly one interior lattice point; there are 16 up to unimodular
   equivalence (Poonen–Rodriguez-Villegas 2000). Exponent vectors are
   non-negative, so the origin is never interior and the strict notion
   never applies; the crate uses the up-to-translation notion.

**Smoothness.** A curve is smooth iff its dual subdivision is a
unimodular triangulation. `is_smooth` checks this locally at each
computed vertex: valence 3, all incident weights 1, and
`|det(u₁, u₂)| = 1`.

**Rational maps.** `f ⊘ g = f − g`. With an outer univariate map
`N ⊘ D`, `N = max_k (c_k + a_k t)`, `D = max_l (d_l + b_l t)`,
`A = max a_k`, `B = max b_l`, and an inner map `P ⊘ Q`, composition is
the rational map

```text
[max_k (c_k + a_k·P + (A − a_k)·Q) + B·Q]  ⊘  [max_l (d_l + b_l·P + (B − b_l)·Q) + A·Q]
```

(clear the denominators `Q^{⊗a_k}` against the common `Q^{⊗A}`). It
agrees with nested evaluation wherever the inner map is finite; pinned
on a 13 × 13 grid.

## Worked examples

All numbers below are produced by the code in the block that follows,
which runs as a doctest (`cargo test --doc`).

*By hand.* `f = max(x, y, 0)` at `(2, 1)` is `max(2, 1, 0) = 2`; at the
origin all three monomials tie, so the origin is the vertex of the
tropical line. Its rays point in directions `(−1, 0)`, `(0, −1)`,
`(1, 1)`, each of weight 1, and they sum to zero (balancing).

*A smooth conic.* Coefficients `c(i, j) = −(i² + ij + j²)` on the
degree-2 triangle give
`f = max(0, x−1, y−1, 2x−4, x+y−3, 2y−4)`. At `(1, 1)` the values are
`0, 0, 0, −2, −1, −2`: three monomials tie, so `(1, 1)` is a vertex.
The curve has the 4 vertices `(1,1), (2,2), (2,3), (3,2)`, 3 bounded
edges, 6 rays, and genus 0 (the degree-2 triangle has no interior
lattice point).

*A cubic polygon.* The triangle `conv{(0,0),(3,0),(0,3)}` has area 4.5,
`I = 1`, `B = 9`; Pick: `1 + 9/2 − 1 = 4.5`. One interior point, so it is
reflexive and a smooth cubic with this polygon has genus 1.

*Bézout.* A conic and a cubic: `MV = Area(T₅) − Area(T₂) − Area(T₃)
= 12.5 − 2 − 4.5 = 6 = 2·3`.

```rust
use lau_tropical_geometry::*;

// The tropical line max(x, y, 0).
let line = TropicalPolynomial::new(vec![
    TropicalMonomial::new(0.0, vec![1, 0]),
    TropicalMonomial::new(0.0, vec![0, 1]),
    TropicalMonomial::constant(0.0),
]);
assert_eq!(line.evaluate(&[2.0, 1.0]), 2.0);
assert_eq!(line.active_monomials(&[0.0, 0.0]), vec![0, 1, 2]);

let c = TropicalCurve::new(line.clone()).unwrap();
assert_eq!(c.curve_vertices.len(), 1);
assert_eq!(c.num_rays(), 3);
assert!(c.is_balanced() && c.is_smooth());

// A smooth conic: c(i,j) = -(i² + ij + j²).
let conic = TropicalCurve::from_monomials(
    [(0, 0, 0.0), (1, 0, -1.0), (0, 1, -1.0), (2, 0, -4.0), (1, 1, -3.0), (0, 2, -4.0)]
        .iter()
        .map(|&(i, j, c)| TropicalMonomial::new(c, vec![i, j]))
        .collect(),
)
.unwrap();
let mut pts: Vec<(f64, f64)> = conic.curve_vertices.iter().map(|v| v.point).collect();
pts.sort_by(|a, b| a.partial_cmp(b).unwrap());
assert_eq!(pts, vec![(1.0, 1.0), (2.0, 2.0), (2.0, 3.0), (3.0, 2.0)]);
assert_eq!(conic.num_rays(), 6);
assert_eq!(conic.edges.len() - conic.num_rays(), 3);
assert!(conic.is_balanced() && conic.is_smooth());
assert_eq!(conic.genus(), Some(0));

// Pick and reflexivity on the cubic triangle.
let t3 = NewtonPolytope::from_points(&[vec![0, 0], vec![3, 0], vec![0, 3]]).unwrap();
assert_eq!(t3.volume(), 4.5);
assert_eq!(t3.pick_formula().unwrap(), (1, 9));
assert!(t3.is_reflexive());

// Tropical Bézout: conic · cubic = 6.
let cubic = TropicalPolynomial::new(vec![
    TropicalMonomial::new(0.0, vec![3, 0]),
    TropicalMonomial::new(0.0, vec![0, 3]),
    TropicalMonomial::constant(0.0),
]);
let n = TropicalIntersection::bernstein_count(&conic.polynomial, &cubic).unwrap();
assert_eq!(n, 6.0);

// Composition: outer(t) = max(2t, 0) − 0 applied to inner(x, y) = max(x, y) − 0.
let outer = TropicalRationalMap::new(
    TropicalPolynomial::new(vec![
        TropicalMonomial::new(0.0, vec![2]),
        TropicalMonomial::constant(0.0),
    ]),
    TropicalPolynomial::new(vec![TropicalMonomial::constant(0.0)]),
);
let inner = TropicalRationalMap::new(
    TropicalPolynomial::new(vec![
        TropicalMonomial::new(0.0, vec![1, 0]),
        TropicalMonomial::new(0.0, vec![0, 1]),
    ]),
    TropicalPolynomial::new(vec![TropicalMonomial::constant(0.0)]),
);
let comp = outer.try_compose(&inner).unwrap();
assert_eq!(comp.evaluate(&[1.5, -4.0]), 3.0); // max(2·1.5, 0)
assert_eq!(comp.evaluate(&[-1.0, -2.0]), 0.0);
```

## API guide

All types are re-exported at the crate root. Every function is
deterministic; none allocate beyond their outputs.

**`TropicalSemiring`** (zero-sized; associated functions on `f64`):
`zero() -> f64` (`−∞`), `one() -> f64` (`0`), `add(a, b)` (max),
`mul(a, b)` (sum), `pow(a: f64, n: u32) -> f64` (`n·a`, `0` for
`n = 0`). Checkers `verify_idempotent`, `verify_distributivity`
(tolerance `1e-10`), `verify_add_associative`, `verify_mul_associative`,
`verify_add_commutative`, `verify_absorption` return `bool` and never
panic; they evaluate an identity on the given numbers, nothing more.
`verify_absorption(a, b)` is `false` for `b > 0`, as documented.

**`TropicalMonomial { coeff: f64, exponents: Vec<u32> }`**: `new`,
`constant`, `evaluate(&self, point: &[f64]) -> f64` (NaN if the point
lacks a coordinate for a variable that appears in the monomial),
`degree`, `num_variables`, `exponent_vector`. Never panics.

**`TropicalPolynomial { monomials: Vec<TropicalMonomial> }`**:

| Operation | Cost | Failure mode |
|---|---|---|
| `new(Vec<TropicalMonomial>) -> Self` (zero-pads exponents to equal length) | O(n·vars) | none |
| `evaluate(&[f64]) -> f64` | O(n·vars) | none; empty → `−∞` |
| `active_monomials(&[f64]) -> Vec<usize>` (tolerance `1e-10`) | O(n·vars) | none |
| `corner_locus`, `is_smooth_point` → `bool` | O(n·vars) | none |
| `try_mul(&Self) -> Option<Self>` (simplified product) | O(n·m) | `None` on `u32` exponent overflow |
| `try_pow(u32) -> Option<Self>` | O(n·vars) | `None` on overflow |
| `simplify(&mut self)` (merge equal exponents, keep max coeff, sort) | O(n log n) | none |
| `newton_polytope() -> Result<NewtonPolytope, String>` | see below | `Err` if the exponents are not 1- or 2-dimensional |

**`NewtonPolytope`** (`vertices: Vec<Vec<f64>>`, `facets: Vec<Facet>`):
`from_points(&[Vec<u32>]) -> Result<Self, String>` refuses an empty
point set, points of different lengths, a dimension other than 1 or 2,
and more than `MAX_POINTS` points; it never panics. `dimension()` is
the *ambient* dimension. `volume() -> f64` is Euclidean (not
`n!`-normalised). `lattice_points() -> Option<Vec<Vec<u32>>>` and
`pick_formula() -> Option<(u64, u64)>` answer `None` when they cannot
be counted. `is_reflexive() -> bool` is the up-to-translation test and
is `false` outside dimension 2. `minkowski_sum(&Self) -> Result<Self,
String>` is O(|P|·|Q|) and saturating, and `mixed_area(&Self) ->
Option<f64>` is `None` unless both are 2D. In 2D, facets carry
primitive outward normals and `normal · x = offset`.

**`TropicalCurve`**: `new(TropicalPolynomial) -> Result<Self, String>`
is an error for no terms, more than two variables, a NaN or infinite
coefficient, or more than `MAX_TERMS`/`MAX_EXPONENT`; `from_monomials`
has the same contract. Queries: `curve_vertices`, `edges`
(`TropicalEdge { direction, weight, point, vertices: (Option<usize>,
Option<usize>) }` — a segment has both end vertices, a ray only the
first, a whole line neither), `num_rays`, `ray_weight_total` (lattice
perimeter of the polygon), `balancing`, `is_balanced`, `is_smooth`,
`genus() -> Option<usize>` (the interior lattice points of the Newton
polygon; 0 for a curve in one variable), `newton_polygon() -> Result`.

**`TropicalIntersection`**: `bernstein_count(&f, &g) -> Option<f64>`
is exact (`None` unless both have exactly 2 variables).
`common_points(&f, &g, points: &[Vec<f64>]) -> Vec<Vec<f64>>` only
filters the points it is given — it does not find or count
intersections.

**`TropicalRationalMap { numerator, denominator }`**: `evaluate`
(`num − den`, IEEE arithmetic: an empty denominator gives `+∞`),
`is_linear` (degree ≤ 1 test on the representation — `max(x, 0)` passes
though it has a kink), `corner_locus` (union of both loci; may contain
cancelled kinks), and `try_compose(&inner) -> Option<Self>` (`None` if
the outer map has > 1 variable, an empty part, or an exponent overflows).

## Honest limitations

- Hulls, facets, lattice points, Pick counts, and reflexivity are exact
  only in ambient dimension 1 or 2. In dimension ≥ 3 nothing is
  computed: the point set is refused.
- The curve skeleton is found from the tied monomials. A curve whose
  Newton polygon is a segment (e.g. `max(x, 0)`) has no vertex and no
  bounded edge, although its corner locus is a union of parallel lines.
  Vertices closer than the probe step `1e-6·max(1, |v|)` are not
  resolved, and all tie tests use absolute tolerances (`1e-10`, `1e-9`),
  so coefficients of very large magnitude lose resolution.
- Curve construction is O(n⁴) in the number of monomials; a degree-10
  curve (66 monomials) is about 2·10⁷ monomial evaluations.
- Only curves (2 variables) get a skeleton; there is no surface or
  higher-codimension machinery and no Gröbner/initial-ideal
  computation.
- `bernstein_count` counts points of the stable intersection without
  locating them; `common_points` only filters the points it is given.
- Exponents are `u32`; products and powers return `None` on overflow.
  Coefficients are `f64` with IEEE semantics; NaN coefficients are not
  rejected.
- `std` only; `serde` derives on the data types.

Corrections made in 0.1.1 (each pinned by a test): `compose` used to
return `self` unchanged; curve edges were unsigned unit vectors that
included non-edges and were never bounded, so balancing failed even for
the tropical line; `is_reflexive` returned `true` for the 3D standard
simplex; `pick_formula` underflowed on collinear or repeated points;
`volume` was documented as normalised; `verify_absorption` returned
`true` for every `b > 0`; `pow(−∞, 0)` was NaN; univariate input to
`TropicalCurve` panicked; `simplify` had random output order; earlier
docs claimed a min-plus semiring and a `stable intersection` that the
code does not compute.

## Not this? Look next

- Need tropical **matrix** products, shortest paths, or Kleene closure?
  Use `tropical-gemm` or `tropic` on crates.io — this crate has no
  matrices.
- Need the tropical view of **neural networks** (ReLU nets as tropical
  rational maps, linear-region counting)? Look at
  [tropical-neural](https://github.com/SuperInstance/tropical-neural);
  this crate supplies the rational-map algebra but no network import.
- Need classical (non-tropical) varieties, ideals, or projective
  geometry? Use
  [lau-algebraic-geometry](https://github.com/SuperInstance/lau-algebraic-geometry);
  tropical curves here are the "shadows" (amoeba limits) of those.
- Need a tropical semiring only as a musical/algebraic carrier type?
  [flux-algebra-rs](https://github.com/SuperInstance/flux-algebra-rs)
  has one; this crate is about the geometry.
- Need polytopes in dimension ≥ 3? Use polymake or Gfan (references).

Arriving from one of those because you need plane tropical curves,
Newton polygons, or intersection counts? Start at *Worked examples*.

## Goes with

- Recipe — *count a system before solving it*: build two
  `TropicalPolynomial`s from the valuations of your coefficients
  (`c = −val(coefficient)`, caller-side) → `TropicalIntersection::bernstein_count`
  (`Option<f64>`) → the number of solutions in `(ℂ*)²` of a generic
  system with those supports, before running a numerical solver.
- Recipe — *inspect a curve*: `Vec<TropicalMonomial>` →
  `TropicalCurve::new` → `curve_vertices: Vec<TropicalVertex>` (points
  `(f64, f64)`) and `edges: Vec<TropicalEdge>` (primitive directions,
  weights) → plot or feed to a graph library such as
  [lau-graph-theory](https://github.com/SuperInstance/lau-graph-theory)
  (vertices = `curve_vertices` indices, edges = bounded `TropicalEdge`s).
- Recipe — *piecewise-linear function algebra*: `TropicalRationalMap`
  for `f − g` of convex PL functions, `try_compose` to chain them,
  `corner_locus` to find kinks.
- The catalog entry for this crate lives in the SuperInstance synergy
  map (`PARTS.jsonl`, `INTERCONNECTIONS.md`).

## Help improve / expand

Each item is sized for one sitting; "done" means
`cargo test --all-targets` passes with the new test.

- **Locate stable intersection points.** Add
  `TropicalIntersection::stable_points(&TropicalCurve, &TropicalCurve)`
  intersecting edges segment-by-segment with multiplicity
  `w₁w₂|det(u₁, u₂)|`. Pin: the multiplicities sum to
  `bernstein_count` for the degree pairs in `bezout_by_mixed_area`.
- **Higher-dimensional polytopes.** The hull, facet and lattice-point
  code is exact in dimensions 1 and 2 only; a gift-wrapping hull would
  let the same code serve dimension 3.
- **Min-plus wrapper.** A `MinPlus` newtype that negates on the way in
  and out. Pin: `min(a, b)` laws on the semiring sweep.

## References

- Maclagan, D. & Sturmfels, B. (2015). *Introduction to Tropical
  Geometry*. Graduate Studies in Mathematics 161, AMS. (Balancing,
  Prop. 3.3.2; stable intersection and tropical Bernstein, §3.6 and
  Thm. 4.6.8.)
- Mikhalkin, G. (2005). Enumerative tropical algebraic geometry in ℝ².
  *J. Amer. Math. Soc.* 18(2), 313–377.
- Bernstein, D. N. (1975). The number of roots of a system of
  equations. *Funct. Anal. Appl.* 9(3), 183–185.
- Baker, H. F. (1893). Examples of the application of Newton's polygon
  to the theory of singular points of algebraic functions. *Trans.
  Cambridge Phil. Soc.* 15, 403–450. Khovanskii, A. G. (1978). Newton
  polyhedra and the genus of complete intersections. *Funct. Anal.
  Appl.* 12(1), 38–46.
- Pick, G. (1899). Geometrisches zur Zahlenlehre. *Sitzungsber.
  Lotos Prag* 19, 311–319.
- Poonen, B. & Rodriguez-Villegas, F. (2000). Lattice polygons and the
  number 12. *Amer. Math. Monthly* 107(3), 238–250.
- Zhang, L., Naitzat, G. & Lim, L.-H. (2018). Tropical geometry of deep
  neural networks. *Proc. ICML*, PMLR 80, 5824–5832.
- Gawrilow, E. & Joswig, M. (2000). polymake: a framework for analyzing
  convex polytopes; Jensen, A. N. Gfan, software for Gröbner fans and
  tropical varieties (https://users-math.au.dk/jensen/software/gfan/gfan.html).

MIT. Dependency: `serde`.
