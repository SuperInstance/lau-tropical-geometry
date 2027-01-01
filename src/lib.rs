#![deny(unsafe_code)]
#![warn(missing_docs)]
//! # lau-tropical-geometry
//!
//! Tropical geometry over the max-plus semiring.
//!
//! A tropical polynomial in *n* variables is the convex piecewise-linear
//! function `x ↦ max_i (c_i + ⟨a_i, x⟩)`; its corner locus (where ≥ 2
//! monomials attain the maximum) is the **tropical hypersurface**, a
//! polyhedral complex of codimension 1. There is no min-plus variant:
//! negate values to convert.
//!
//! The README below is the crate's textbook chapter; its examples are
//! compiled and run as doctests.
#![doc = include_str!("../README.md")]

/// Plane tropical curves: vertex/edge/ray skeleton, balancing, smoothness, genus.
pub mod curve;
/// Common points of two corner loci, and the mixed-area intersection count.
pub mod intersection;
/// Tropical monomials `c + <a, x>`.
pub mod monomial;
/// Tropical polynomials `max_i (c_i + <a_i, x>)`, products and powers.
pub mod polynomial;
/// Newton polytopes: hull, volume, lattice points, Pick counts, Minkowski sums, mixed area.
pub mod polytope;
/// Tropical rational maps `f / g = f - g` and their composition.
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
