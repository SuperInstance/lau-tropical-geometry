use crate::monomial::TropicalMonomial;
use crate::polynomial::TropicalPolynomial;
use crate::polytope::NewtonPolytope;
use serde::{Deserialize, Serialize};

/// A tropical edge in the 1-skeleton of a tropical curve.
/// An edge of a plane tropical curve: a segment, a ray or a whole line.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TropicalEdge {
    /// Primitive integer direction, pointing away from `vertices.0`.
    pub direction: (f64, f64),
    /// Lattice length of the dual edge of the Newton subdivision.
    pub weight: u32,
    /// A point on the edge (its first vertex if it has one).
    pub point: (f64, f64),
    /// End vertices. A ray has no second one; a line has neither.
    pub vertices: (Option<usize>, Option<usize>),
}

/// A vertex of a tropical curve.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TropicalVertex {
    /// The point of the vertex.
    pub point: (f64, f64),
    /// Number of edges at the vertex.
    pub valence: usize,
    /// Indices into [`TropicalCurve::edges`] of the incident edges.
    pub incident_edges: Vec<usize>,
}

/// The corner locus of a max-plus polynomial in at most two variables.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TropicalCurve {
    /// The polynomial whose corner locus this curve is.
    pub polynomial: TropicalPolynomial,
    /// The edges of the 1-skeleton.
    pub edges: Vec<TropicalEdge>,
    /// The vertices of the 1-skeleton.
    pub curve_vertices: Vec<TropicalVertex>,
}

/// Most terms in a polynomial whose curve is computed.
pub const MAX_TERMS: usize = 200;
/// Largest exponent in a polynomial whose curve is computed.
pub const MAX_EXPONENT: u32 = 1_000_000;

impl TropicalCurve {
    /// Compute the curve. Terms with coefficient negative infinity are absent.
    ///
    /// An error for no terms, more than two variables, NaN or positive
    /// infinity, or more than [`MAX_TERMS`] / [`MAX_EXPONENT`]. Ties are
    /// decided with a relative tolerance of 1e-9.
    pub fn new(poly: TropicalPolynomial) -> Result<Self, String> {
        let terms = terms(&poly)?;
        let mut curve = Self {
            polynomial: poly,
            edges: vec![],
            curve_vertices: vec![],
        };
        for i in 0..terms.len() {
            for j in 0..terms.len() {
                if terms[i].0 < terms[j].0 {
                    curve.add_edge(&terms, i, j)?;
                }
            }
        }
        Ok(curve)
    }

    /// Convenience: build from monomials (same contract as [`new`](Self::new)).
    pub fn from_monomials(monomials: Vec<TropicalMonomial>) -> Result<Self, String> {
        Self::new(TropicalPolynomial::new(monomials))
    }

    /// The edge where terms `i` and `j` tie and are largest, if `i` and `j`
    /// are the outermost exponents of all the terms tied along it.
    fn add_edge(&mut self, terms: &[Term], i: usize, j: usize) -> Result<(), String> {
        let (ei, ci) = terms[i];
        let (ej, cj) = terms[j];
        let (da, db) = (ei.0 - ej.0, ei.1 - ej.1);
        let g = gcd(da.unsigned_abs(), db.unsigned_abs());
        let u = (-db / g as i64, da / g as i64);
        let norm = (da * da + db * db) as f64;
        let p0 = ((cj - ci) * da as f64 / norm, (cj - ci) * db as f64 / norm);
        let value = |(e, c): Term| c + e.0 as f64 * p0.0 + e.1 as f64 * p0.1;
        let top = value(terms[i]);
        let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
        for &(ek, ck) in terms {
            let alpha = top - value((ek, ck));
            let beta = (ei.0 - ek.0) * u.0 + (ei.1 - ek.1) * u.1;
            let scale = 1.0 + top.abs() + ck.abs();
            if !scale.is_finite() || !alpha.is_finite() {
                return Err("coefficients too large".into());
            }
            if beta == 0 {
                if alpha < -1e-9 * scale {
                    return Ok(());
                }
                // Tied along the whole line: keep only the outermost pair.
                if alpha <= 1e-9 * scale && (ek < ei || ek > ej) {
                    return Ok(());
                }
            } else if beta > 0 {
                lo = lo.max(-alpha / beta as f64);
            } else {
                hi = hi.min(-alpha / beta as f64);
            }
        }
        let size = 1.0 + p0.0.abs() + p0.1.abs();
        if hi - lo <= 1e-7 * size {
            return Ok(());
        }
        let at = |t: f64| (p0.0 + t * u.0 as f64, p0.1 + t * u.1 as f64);
        let mut direction = (u.0 as f64, u.1 as f64);
        let (mut start, mut end) = (lo, hi);
        if !lo.is_finite() && hi.is_finite() {
            (start, end) = (hi, lo);
            direction = (-direction.0, -direction.1);
        }
        let index = self.edges.len();
        let first = start.is_finite().then(|| self.vertex(at(start), index));
        let second = end.is_finite().then(|| self.vertex(at(end), index));
        self.edges.push(TropicalEdge {
            direction,
            weight: g as u32,
            point: if start.is_finite() { at(start) } else { p0 },
            vertices: (first, second),
        });
        Ok(())
    }

    fn vertex(&mut self, p: (f64, f64), edge: usize) -> usize {
        let tol = 1e-7 * (1.0 + p.0.abs() + p.1.abs());
        let found = self
            .curve_vertices
            .iter()
            .position(|v| (v.point.0 - p.0).abs() <= tol && (v.point.1 - p.1).abs() <= tol);
        let index = found.unwrap_or_else(|| {
            self.curve_vertices.push(TropicalVertex {
                point: p,
                valence: 0,
                incident_edges: vec![],
            });
            self.curve_vertices.len() - 1
        });
        let v = &mut self.curve_vertices[index];
        v.incident_edges.push(edge);
        v.valence += 1;
        index
    }

    /// Interior lattice points of the Newton polygon: the genus of a smooth
    /// curve, and an upper bound otherwise. `None` if it cannot be counted.
    pub fn genus(&self) -> Option<usize> {
        let polygon = self.newton_polygon().ok()?;
        // One variable: the polygon is a segment, with nothing inside.
        if polygon.dimension() < 2 {
            return Some(0);
        }
        let (interior, _) = polygon.pick_formula()?;
        usize::try_from(interior).ok()
    }

    /// Tropically smooth: every edge has weight 1, and every vertex has three
    /// edges, two of which span the integer lattice.
    pub fn is_smooth(&self) -> bool {
        !self.edges.is_empty()
            && self.edges.iter().all(|e| e.weight == 1)
            && self.curve_vertices.iter().all(|v| {
                let at: Vec<&TropicalEdge> = v
                    .incident_edges
                    .iter()
                    .filter_map(|&e| self.edges.get(e))
                    .collect();
                at.len() == 3 && {
                    let (a, b) = (at[0].direction, at[1].direction);
                    (a.0 * b.1 - a.1 * b.0).abs() == 1.0
                }
            })
    }

    /// Is the weighted sum of outgoing directions zero at this vertex?
    pub fn balancing(&self, vertex: &TropicalVertex) -> bool {
        let Some(here) = self.curve_vertices.iter().position(|v| v == vertex) else {
            return false;
        };
        let (mut x, mut y) = (0.0, 0.0);
        for &e in &vertex.incident_edges {
            let Some(edge) = self.edges.get(e) else {
                return false;
            };
            let sign = if edge.vertices.0 == Some(here) {
                1.0
            } else {
                -1.0
            };
            x += sign * edge.weight as f64 * edge.direction.0;
            y += sign * edge.weight as f64 * edge.direction.1;
        }
        !vertex.incident_edges.is_empty() && x == 0.0 && y == 0.0
    }

    /// Balanced at every vertex. `false` if there is no curve.
    pub fn is_balanced(&self) -> bool {
        !self.edges.is_empty() && self.curve_vertices.iter().all(|v| self.balancing(v))
    }

    /// Number of unbounded edges (rays). For a curve whose Newton polygon is
    /// the full degree-`d` triangle this is `3d` counted with weight; see
    /// [`ray_weight_total`](Self::ray_weight_total).
    ///
    /// A ray has one end vertex and no second one; a whole line has neither,
    /// so a line is not counted as a ray.
    pub fn num_rays(&self) -> usize {
        self.edges
            .iter()
            .filter(|e| e.vertices.1.is_none() && e.vertices.0.is_some())
            .count()
    }

    /// Sum of the weights of the rays: the lattice perimeter of the Newton
    /// polygon (`3d` for the degree-`d` triangle).
    pub fn ray_weight_total(&self) -> u32 {
        self.edges
            .iter()
            .filter(|e| e.vertices.1.is_none() && e.vertices.0.is_some())
            .map(|e| e.weight)
            .sum()
    }

    /// The Newton polygon of the underlying polynomial.
    pub fn newton_polygon(&self) -> Result<NewtonPolytope, String> {
        self.polynomial.newton_polytope()
    }
}

type Term = ((i64, i64), f64);

/// The finite terms, one per exponent with the largest coefficient.
fn terms(poly: &TropicalPolynomial) -> Result<Vec<Term>, String> {
    if poly.monomials.len() > MAX_TERMS {
        return Err("too many terms".into());
    }
    let mut best = std::collections::BTreeMap::new();
    for m in &poly.monomials {
        if m.exponents.len() > 2 {
            return Err("curves need at most two variables".into());
        }
        if m.exponents.iter().any(|&e| e > MAX_EXPONENT) {
            return Err("exponent too large".into());
        }
        if m.coeff.is_nan() || m.coeff == f64::INFINITY {
            return Err("coefficients must be finite or negative infinity".into());
        }
        if m.coeff == f64::NEG_INFINITY {
            continue;
        }
        let exponent = |k: usize| m.exponents.get(k).map_or(0, |&e| i64::from(e));
        let c = best
            .entry((exponent(0), exponent(1)))
            .or_insert(f64::NEG_INFINITY);
        *c = c.max(m.coeff);
    }
    if best.is_empty() {
        return Err("no terms".into());
    }
    Ok(best.into_iter().collect())
}

fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a.max(1)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_max_xyz() -> TropicalCurve {
        // max(x, y, 0) — the simplest tropical curve
        TropicalCurve::from_monomials(vec![
            TropicalMonomial::new(0.0, vec![1, 0]),
            TropicalMonomial::new(0.0, vec![0, 1]),
            TropicalMonomial::constant(0.0),
        ])
        .unwrap()
    }

    #[test]
    fn test_curve_vertices_at_origin() {
        let curve = make_max_xyz();
        // At (0,0), all three monomials are equal: x=0, y=0, 0=0
        // So there should be a vertex at (0,0)
        let has_origin = curve
            .curve_vertices
            .iter()
            .any(|v| v.point.0.abs() < 1e-9 && v.point.1.abs() < 1e-9);
        assert!(
            has_origin,
            "should have vertex at origin, vertices: {:?}",
            curve.curve_vertices
        );
    }

    #[test]
    fn test_curve_edges() {
        let curve = make_max_xyz();
        // Should have 3 edges emanating from the origin vertex
        assert!(curve.edges.len() >= 3, "edges: {}", curve.edges.len());
    }

    #[test]
    fn test_genus_zero() {
        // max(x, y, 0) has Newton polygon = triangle {(1,0), (0,1), (0,0)}
        // Interior lattice points = 0, genus = 0
        let curve = make_max_xyz();
        assert_eq!(curve.genus().unwrap(), 0);
    }

    #[test]
    fn test_genus_nonzero() {
        // Tropical curve with Newton polygon = {(3,0), (0,3), (0,0)}
        // Interior lattice point: (1,1), so genus = 1
        let curve = TropicalCurve::from_monomials(vec![
            TropicalMonomial::new(0.0, vec![3, 0]),
            TropicalMonomial::new(0.0, vec![0, 3]),
            TropicalMonomial::constant(0.0),
        ])
        .unwrap();
        assert_eq!(curve.genus().unwrap(), 1);
    }

    #[test]
    fn test_is_smooth_trivalent() {
        let curve = make_max_xyz();
        // The origin vertex has 3 monomials active, so valence 3
        let origin = curve
            .curve_vertices
            .iter()
            .find(|v| v.point.0.abs() < 1e-9 && v.point.1.abs() < 1e-9);
        if let Some(v) = origin {
            assert_eq!(v.valence, 3);
        }
    }

    #[test]
    fn test_newton_polygon() {
        let curve = make_max_xyz();
        let np = curve.newton_polygon().unwrap();
        assert_eq!(np.vertices.len(), 3); // (0,0), (1,0), (0,1)
    }

    #[test]
    fn test_quadratic_curve() {
        // max(x², y², 0) — tropical conic
        let curve = TropicalCurve::from_monomials(vec![
            TropicalMonomial::new(0.0, vec![2, 0]),
            TropicalMonomial::new(0.0, vec![0, 2]),
            TropicalMonomial::constant(0.0),
        ])
        .unwrap();
        // Should have a vertex at origin
        let has_origin = curve
            .curve_vertices
            .iter()
            .any(|v| v.point.0.abs() < 1e-9 && v.point.1.abs() < 1e-9);
        assert!(has_origin);
        // Newton polygon: {(2,0), (0,2), (0,0)}, boundary x+y=2
        // (1,1) is on the boundary (1+1=2), so interior = 0, genus = 0
        assert_eq!(curve.genus().unwrap(), 0);
    }

    #[test]
    fn test_four_monomial_curve() {
        // max(x, y, x+y, 0) — 4 monomials
        let curve = TropicalCurve::from_monomials(vec![
            TropicalMonomial::new(0.0, vec![1, 0]),
            TropicalMonomial::new(0.0, vec![0, 1]),
            TropicalMonomial::new(0.0, vec![1, 1]),
            TropicalMonomial::constant(0.0),
        ])
        .unwrap();
        // Should have multiple vertices
        assert!(!curve.curve_vertices.is_empty());
    }

    #[test]
    fn test_tropical_edge_direction() {
        let edge = TropicalEdge {
            direction: (1.0, 0.0),
            weight: 1,
            vertices: (Some(0), None),
            point: (0.0, 0.0),
        };
        assert_eq!(edge.direction, (1.0, 0.0));
    }

    #[test]
    fn test_tropical_vertex_valence() {
        let v = TropicalVertex {
            point: (0.0, 0.0),
            valence: 3,
            incident_edges: vec![0, 1, 2],
        };
        assert_eq!(v.valence, 3);
        assert_eq!(v.incident_edges.len(), 3);
    }
}
