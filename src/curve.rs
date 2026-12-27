use crate::monomial::TropicalMonomial;
use crate::polynomial::TropicalPolynomial;
use crate::polytope::NewtonPolytope;
use serde::{Deserialize, Serialize};

/// An edge (bounded segment or unbounded ray) of a plane tropical curve.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TropicalEdge {
    /// Primitive integer direction vector (stored as `f64`), pointing from
    /// `vertices.0` towards `vertices.1` for a bounded edge, or outward
    /// along the ray for an unbounded one. It is perpendicular to the dual
    /// edge of the Newton subdivision.
    pub direction: (f64, f64),
    /// Weight (multiplicity): the lattice length of the dual edge, i.e.
    /// `gcd(|Δa|, |Δb|)` of the difference of the two extreme exponent
    /// vectors that tie along the edge.
    pub weight: u32,
    /// Endpoint vertex indices into [`TropicalCurve::curve_vertices`]:
    /// `(from, Some(to))` for a bounded edge, `(from, None)` for a ray.
    pub vertices: (usize, Option<usize>),
}

/// A vertex of a plane tropical curve: a point where ≥ 3 monomials attain
/// the maximum and the corner locus is not locally a line.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TropicalVertex {
    /// The point where the vertex lies.
    pub point: (f64, f64),
    /// Number of incident edges (equal to `incident_edges.len()`).
    pub valence: usize,
    /// Indices into [`TropicalCurve::edges`] of the incident edges.
    pub incident_edges: Vec<usize>,
}

/// A plane tropical curve: the corner locus of a tropical polynomial in
/// two variables, as a graph of vertices, bounded edges, and rays.
///
/// The skeleton is discovered **from its vertices**: every point where
/// three monomials tie and are maximal, found by solving each 3×3 tie
/// system (`O(n³)` triples for `n` monomials, each checked in `O(n)`).
/// Edges are found by probing a small step (`1e-6 · max(1, |v|)`) from each
/// vertex in each candidate direction. Consequences, stated as limitations:
/// a curve with no vertex (Newton polygon a segment, e.g. `max(x, 0)`)
/// has `edges == []` even though its corner locus is non-empty, and
/// vertices closer together than the probe step are not resolved.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TropicalCurve {
    /// The underlying tropical polynomial (simplified: duplicate exponent
    /// vectors merged, monomials sorted by exponent vector).
    pub polynomial: TropicalPolynomial,
    /// Computed edges of the curve.
    pub edges: Vec<TropicalEdge>,
    /// Computed vertices of the curve.
    pub curve_vertices: Vec<TropicalVertex>,
}

impl TropicalCurve {
    /// Create a tropical curve from a polynomial in (at most) 2 variables.
    ///
    /// # Panics
    ///
    /// Panics if any monomial has more than 2 exponents (use
    /// [`try_new`](Self::try_new) to get `None` instead). Univariate and
    /// constant monomials are zero-padded to 2 variables.
    pub fn new(poly: TropicalPolynomial) -> Self {
        match Self::try_new(poly) {
            Some(c) => c,
            None => panic!("TropicalCurve::new: polynomial has more than 2 variables"),
        }
    }

    /// Like [`new`](Self::new), but returns `None` if any monomial has more
    /// than 2 exponents. The polynomial is padded to 2 variables and
    /// [`simplified`](TropicalPolynomial::simplify) before the skeleton is
    /// computed.
    pub fn try_new(poly: TropicalPolynomial) -> Option<Self> {
        if poly.monomials.iter().any(|m| m.exponents.len() > 2) {
            return None;
        }
        let mut poly = poly;
        for m in &mut poly.monomials {
            m.exponents.resize(2, 0);
        }
        poly.simplify();
        let mut curve = Self {
            polynomial: poly,
            edges: vec![],
            curve_vertices: vec![],
        };
        curve.compute_skeleton();
        Some(curve)
    }

    /// Convenience: build from monomials (same contract as [`new`](Self::new)).
    pub fn from_monomials(monomials: Vec<TropicalMonomial>) -> Self {
        Self::new(TropicalPolynomial::new(monomials))
    }

    fn exp(&self, i: usize) -> (i64, i64) {
        let e = &self.polynomial.monomials[i].exponents;
        (e[0] as i64, e[1] as i64)
    }

    /// Compute the 1-skeleton (edges and vertices) of the tropical curve.
    fn compute_skeleton(&mut self) {
        let n = self.polynomial.monomials.len();
        if n < 3 {
            return;
        }

        // 1. Vertices: points where three monomials with affinely
        //    independent exponents tie and are maximal.
        let mut points: Vec<(f64, f64)> = Vec::new();
        for i in 0..n {
            for j in (i + 1)..n {
                for k in (j + 1)..n {
                    if let Some(pt) = self.triple_intersection(i, j, k) {
                        let val = self.polynomial.monomials[i].evaluate(&[pt.0, pt.1]);
                        let poly_val = self.polynomial.evaluate(&[pt.0, pt.1]);
                        if (val - poly_val).abs() < 1e-9 {
                            let tol = 1e-9 * (1.0 + pt.0.abs().max(pt.1.abs()));
                            let dup = points
                                .iter()
                                .any(|q| (q.0 - pt.0).abs() < tol && (q.1 - pt.1).abs() < tol);
                            if !dup {
                                points.push(pt);
                            }
                        }
                    }
                }
            }
        }
        self.curve_vertices = points
            .iter()
            .map(|&p| TropicalVertex {
                point: p,
                valence: 0,
                incident_edges: vec![],
            })
            .collect();

        // 2. Edges: probe each candidate direction out of each vertex.
        let mut edges: Vec<TropicalEdge> = Vec::new();
        // Bounded-edge identity: (lower vertex, upper vertex, tied set).
        let mut bounded: Vec<(usize, usize, Vec<usize>)> = Vec::new();
        for vi in 0..points.len() {
            let (vx, vy) = points[vi];
            let active = self.polynomial.active_monomials(&[vx, vy]);
            let mut seen_dirs: Vec<(i64, i64)> = Vec::new();
            for a in 0..active.len() {
                for b in (a + 1)..active.len() {
                    let (ia, ja) = self.exp(active[a]);
                    let (ib, jb) = self.exp(active[b]);
                    let (da, db) = (ib - ia, jb - ja);
                    if da == 0 && db == 0 {
                        continue;
                    }
                    let g = gcd_i64(da.abs(), db.abs());
                    let prim = (db / g, -da / g);
                    for s in [1i64, -1] {
                        let u = (s * prim.0, s * prim.1);
                        if seen_dirs.contains(&u) {
                            continue;
                        }
                        let ulen = ((u.0 * u.0 + u.1 * u.1) as f64).sqrt();
                        let eps = 1e-6 * (1.0 + vx.abs().max(vy.abs()));
                        let probe = [vx + eps * u.0 as f64 / ulen, vy + eps * u.1 as f64 / ulen];
                        let tied = self.polynomial.active_monomials(&probe);
                        if tied.len() < 2 || !tied.iter().all(|t| active.contains(t)) {
                            continue;
                        }
                        seen_dirs.push(u);
                        // Dual edge: extreme exponent vectors of the tied set.
                        let mut ex: Vec<(i64, i64)> = tied.iter().map(|&t| self.exp(t)).collect();
                        ex.sort_unstable();
                        let (lo, hi) = (ex[0], ex[ex.len() - 1]);
                        let weight = gcd_i64((hi.0 - lo.0).abs(), (hi.1 - lo.1).abs()) as u32;
                        // Nearest other vertex along the ray where the tied set still ties.
                        let mut best: Option<(usize, f64)> = None;
                        for (wi, &(wx, wy)) in points.iter().enumerate() {
                            if wi == vi {
                                continue;
                            }
                            let (dx, dy) = (wx - vx, wy - vy);
                            let t = (dx * u.0 as f64 + dy * u.1 as f64) / (ulen * ulen);
                            let cross = dx * u.1 as f64 - dy * u.0 as f64;
                            let tol = 1e-7 * (1.0 + dx.abs().max(dy.abs()));
                            if t <= 0.0 || cross.abs() > tol {
                                continue;
                            }
                            let wact = self.polynomial.active_monomials(&[wx, wy]);
                            if !tied.iter().all(|x| wact.contains(x)) {
                                continue;
                            }
                            if best.is_none_or(|(_, bt)| t < bt) {
                                best = Some((wi, t));
                            }
                        }
                        match best {
                            Some((wi, _)) => {
                                let key = (vi.min(wi), vi.max(wi), tied.clone());
                                if bounded.contains(&key) {
                                    continue;
                                }
                                bounded.push(key);
                                let ei = edges.len();
                                edges.push(TropicalEdge {
                                    direction: (u.0 as f64, u.1 as f64),
                                    weight,
                                    vertices: (vi, Some(wi)),
                                });
                                self.curve_vertices[vi].incident_edges.push(ei);
                                self.curve_vertices[wi].incident_edges.push(ei);
                            }
                            None => {
                                let ei = edges.len();
                                edges.push(TropicalEdge {
                                    direction: (u.0 as f64, u.1 as f64),
                                    weight,
                                    vertices: (vi, None),
                                });
                                self.curve_vertices[vi].incident_edges.push(ei);
                            }
                        }
                    }
                }
            }
        }
        for v in &mut self.curve_vertices {
            v.valence = v.incident_edges.len();
        }
        self.edges = edges;
    }

    /// Solve where three monomials are simultaneously equal.
    /// Returns the intersection point if it exists.
    fn triple_intersection(&self, i: usize, j: usize, k: usize) -> Option<(f64, f64)> {
        let mi = &self.polynomial.monomials[i];
        let mj = &self.polynomial.monomials[j];
        let mk = &self.polynomial.monomials[k];

        // mi(x,y) = mj(x,y) and mi(x,y) = mk(x,y)
        // (ai - aj)*x + (bi - bj)*y = cj - ci
        // (ai - ak)*x + (bi - bk)*y = ck - ci
        let a11 = mi.exponents[0] as f64 - mj.exponents[0] as f64;
        let a12 = mi.exponents[1] as f64 - mj.exponents[1] as f64;
        let b1 = mj.coeff - mi.coeff;

        let a21 = mi.exponents[0] as f64 - mk.exponents[0] as f64;
        let a22 = mi.exponents[1] as f64 - mk.exponents[1] as f64;
        let b2 = mk.coeff - mi.coeff;

        let det = a11 * a22 - a12 * a21;
        if det.abs() < 1e-12 {
            return None;
        }

        let x = (b1 * a22 - b2 * a12) / det;
        let y = (a11 * b2 - a21 * b1) / det;
        Some((x, y))
    }

    /// Number of interior lattice points of the Newton polygon.
    ///
    /// By Baker's theorem (1893; Khovanskii 1978 in general dimension) this
    /// is the genus of a generic algebraic curve with that Newton polygon,
    /// and it is the first Betti number (number of independent cycles) of a
    /// **smooth** tropical curve with that polygon. For a full degree-`d`
    /// triangle it equals `(d − 1)(d − 2)/2`. It is computed from the
    /// polygon alone: for a non-smooth curve the actual cycle count of the
    /// skeleton can be smaller.
    pub fn genus(&self) -> usize {
        let np = self.polynomial.newton_polytope();
        let (interior, _boundary) = np.pick_formula();
        interior as usize
    }

    /// Is the curve smooth, i.e. is the dual subdivision of the Newton
    /// polygon a unimodular triangulation?
    ///
    /// Checked locally at each computed vertex: valence 3, every incident
    /// edge of weight 1, and `|det(u₁, u₂)| = 1` for two incident primitive
    /// directions (the dual triangle has area 1/2). Vacuously `true` for a
    /// curve with no computed vertex.
    pub fn is_smooth(&self) -> bool {
        self.curve_vertices.iter().all(|v| {
            if v.valence != 3 {
                return false;
            }
            let mut dirs = Vec::with_capacity(3);
            for &ei in &v.incident_edges {
                match self.edges.get(ei) {
                    Some(e) if e.weight == 1 => dirs.push(e.direction),
                    _ => return false,
                }
            }
            let det = dirs[0].0 * dirs[1].1 - dirs[0].1 * dirs[1].0;
            (det.abs() - 1.0).abs() < 1e-9
        })
    }

    /// Weighted sum of outward primitive directions at a vertex:
    /// `Σ_e w_e · u_e`, where `u_e` points away from the vertex.
    ///
    /// The vertex is identified by address if it is an element of
    /// [`curve_vertices`](Self::curve_vertices), otherwise by an exactly
    /// equal `point`. Returns `None` if it matches no vertex of this curve.
    pub fn balance_vector(&self, vertex: &TropicalVertex) -> Option<(f64, f64)> {
        let idx = self
            .curve_vertices
            .iter()
            .position(|v| std::ptr::eq(v, vertex))
            .or_else(|| {
                self.curve_vertices
                    .iter()
                    .position(|v| v.point == vertex.point)
            })?;
        let mut sum = (0.0, 0.0);
        for &ei in &self.curve_vertices[idx].incident_edges {
            let e = self.edges.get(ei)?;
            let sign = if e.vertices.0 == idx { 1.0 } else { -1.0 };
            let w = e.weight as f64;
            sum.0 += sign * w * e.direction.0;
            sum.1 += sign * w * e.direction.1;
        }
        Some(sum)
    }

    /// Check the balancing condition at a vertex: `Σ_e w_e · u_e = 0` over
    /// the incident edges with outward primitive directions `u_e` and
    /// weights `w_e` (absolute tolerance `1e-9`).
    ///
    /// Every tropical curve is balanced at every vertex (Mikhalkin 2005,
    /// Maclagan–Sturmfels Prop. 3.3.2); a `false` here means the skeleton
    /// was mis-resolved (see the type-level limitations). Returns `false`
    /// for a vertex that does not belong to this curve.
    pub fn balancing(&self, vertex: &TropicalVertex) -> bool {
        match self.balance_vector(vertex) {
            Some((x, y)) => x.abs() < 1e-9 && y.abs() < 1e-9,
            None => false,
        }
    }

    /// Is the entire curve balanced (balancing condition at every vertex)?
    pub fn is_balanced(&self) -> bool {
        self.curve_vertices.iter().all(|v| self.balancing(v))
    }

    /// Number of unbounded edges (rays). For a curve whose Newton polygon is
    /// the full degree-`d` triangle this is `3d` counted with weight; see
    /// [`ray_weight_total`](Self::ray_weight_total).
    pub fn num_rays(&self) -> usize {
        self.edges.iter().filter(|e| e.vertices.1.is_none()).count()
    }

    /// Sum of the weights of the rays: the lattice perimeter of the Newton
    /// polygon (`3d` for the degree-`d` triangle).
    pub fn ray_weight_total(&self) -> u32 {
        self.edges
            .iter()
            .filter(|e| e.vertices.1.is_none())
            .map(|e| e.weight)
            .sum()
    }

    /// The Newton polygon of the underlying polynomial.
    pub fn newton_polygon(&self) -> NewtonPolytope {
        self.polynomial.newton_polytope()
    }
}

fn gcd_i64(a: i64, b: i64) -> i64 {
    let (mut a, mut b) = (a, b);
    while b != 0 {
        let t = b;
        b = a % b;
        a = t;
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
        assert_eq!(curve.genus(), 0);
    }

    #[test]
    fn test_genus_nonzero() {
        // Tropical curve with Newton polygon = {(3,0), (0,3), (0,0)}
        // Interior lattice point: (1,1), so genus = 1
        let curve = TropicalCurve::from_monomials(vec![
            TropicalMonomial::new(0.0, vec![3, 0]),
            TropicalMonomial::new(0.0, vec![0, 3]),
            TropicalMonomial::constant(0.0),
        ]);
        assert_eq!(curve.genus(), 1);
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
        let np = curve.newton_polygon();
        assert_eq!(np.vertices.len(), 3); // (0,0), (1,0), (0,1)
    }

    #[test]
    fn test_quadratic_curve() {
        // max(x², y², 0) — tropical conic
        let curve = TropicalCurve::from_monomials(vec![
            TropicalMonomial::new(0.0, vec![2, 0]),
            TropicalMonomial::new(0.0, vec![0, 2]),
            TropicalMonomial::constant(0.0),
        ]);
        // Should have a vertex at origin
        let has_origin = curve
            .curve_vertices
            .iter()
            .any(|v| v.point.0.abs() < 1e-9 && v.point.1.abs() < 1e-9);
        assert!(has_origin);
        // Newton polygon: {(2,0), (0,2), (0,0)}, boundary x+y=2
        // (1,1) is on the boundary (1+1=2), so interior = 0, genus = 0
        assert_eq!(curve.genus(), 0);
    }

    #[test]
    fn test_four_monomial_curve() {
        // max(x, y, x+y, 0) — 4 monomials
        let curve = TropicalCurve::from_monomials(vec![
            TropicalMonomial::new(0.0, vec![1, 0]),
            TropicalMonomial::new(0.0, vec![0, 1]),
            TropicalMonomial::new(0.0, vec![1, 1]),
            TropicalMonomial::constant(0.0),
        ]);
        // Should have multiple vertices
        assert!(!curve.curve_vertices.is_empty());
    }

    #[test]
    fn test_tropical_edge_direction() {
        let edge = TropicalEdge {
            direction: (1.0, 0.0),
            weight: 1,
            vertices: (0, None),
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
