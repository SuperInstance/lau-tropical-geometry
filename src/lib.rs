#![deny(unsafe_code)]
#![warn(missing_docs)]
//! # lau-tropical-geometry
//!
//! Tropical geometry over the max-plus semiring `(ℝ ∪ {−∞}, max, +)`:
//! tropical polynomials, Newton polytopes (exact in dimension ≤ 2), the
//! vertex/edge/ray skeleton of plane tropical curves with balancing and
//! smoothness checks, mixed-area intersection counts (tropical
//! Bernstein/Bézout), and tropical rational maps with symbolic
//! composition.
//!
//! A tropical polynomial in *n* variables is the convex piecewise-linear
//! function `x ↦ max_i (c_i + ⟨a_i, x⟩)`; its corner locus (where ≥ 2
//! monomials attain the maximum) is the **tropical hypersurface**, a
//! polyhedral complex of codimension 1. There is no min-plus variant:
//! negate values to convert.
//!
//! The README below is the crate's textbook chapter; its examples are
//! compiled and run as doctests.
#![cfg_attr(doctest, doc = include_str!("../README.md"))]

/// Plane tropical curves: vertex/edge/ray skeleton, balancing, smoothness, genus.
pub mod curve;
/// Intersection counts (mixed area) and grid-sampling heuristics.
pub mod intersection;
/// Tropical monomials `c + ⟨a, x⟩`.
pub mod monomial;
/// Tropical polynomials `max_i (c_i + ⟨a_i, x⟩)`, products and powers.
pub mod polynomial;
/// Newton polytopes: hull, volume, lattice points, Pick counts, Minkowski sums, mixed area.
pub mod polytope;
/// Tropical rational maps `f ⊘ g = f − g` and their composition.
pub mod rational_map;
/// The max-plus semiring operations and identity checkers.
pub mod semiring;

pub use curve::{TropicalCurve, TropicalEdge, TropicalVertex};
pub use intersection::TropicalIntersection;
pub use monomial::TropicalMonomial;
pub use polynomial::TropicalPolynomial;
pub use polytope::{Facet, NewtonPolytope};
pub use rational_map::TropicalRationalMap;
pub use semiring::TropicalSemiring;
