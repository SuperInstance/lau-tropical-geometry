use lau_tropical_geometry::{TropicalCurve, TropicalMonomial, TropicalPolynomial};

fn curve(terms: &[(f64, u32, u32)]) -> TropicalCurve {
    TropicalCurve::from_monomials(
        terms
            .iter()
            .map(|&(c, a, b)| TropicalMonomial::new(c, vec![a, b]))
            .collect(),
    )
    .unwrap()
}

#[test]
fn the_tropical_line_is_balanced_with_three_rays() {
    let line = curve(&[(0.0, 1, 0), (0.0, 0, 1), (0.0, 0, 0)]);
    assert!(line.is_balanced());
    assert_eq!(line.edges.len(), 3);
    assert_eq!(line.curve_vertices.len(), 1);
}

#[test]
fn a_curve_without_a_vertex_still_has_an_edge() {
    let line = curve(&[(0.0, 1, 0), (0.0, 0, 0)]);
    assert_eq!(line.edges.len(), 1);
    assert_eq!(line.curve_vertices.len(), 0);
}

/// Segment `p`-`q` meets the edge (tolerance for end points).
fn meets(c: &TropicalCurve, k: usize, p: (f64, f64), q: (f64, f64)) -> bool {
    let e = &c.edges[k];
    let (u, o) = (e.direction, e.point);
    let d = (q.0 - p.0, q.1 - p.1);
    let det = u.0 * -d.1 + d.0 * u.1;
    if det == 0.0 {
        return false;
    }
    let r = (p.0 - o.0, p.1 - o.1);
    let t = (r.0 * -d.1 + d.0 * r.1) / det;
    let s = (u.0 * r.1 - u.1 * r.0) / det;
    // Length of a finite edge in units of its direction.
    let end = e.vertices.1.map_or(f64::INFINITY, |v| {
        let w = c.curve_vertices[v].point;
        (w.0 - o.0).hypot(w.1 - o.1) / u.0.hypot(u.1)
    });
    let start = if e.vertices.0.is_some() {
        0.0
    } else {
        f64::NEG_INFINITY
    };
    (-1e-9..=1.0 + 1e-9).contains(&s) && t >= start - 1e-9 && t <= end + 1e-9
}

/// Random polynomials, checked against evaluation of the polynomial itself.
#[test]
fn random_curves_match_the_polynomial() {
    let mut seed = 11u64;
    let mut next = move |n: u64| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 33) % n
    };
    for case in 0..1500 {
        let terms: Vec<(f64, u32, u32)> = (0..2 + next(6))
            .map(|_| (next(9) as f64 - 4.0, next(4) as u32, next(4) as u32))
            .collect();
        let poly = TropicalPolynomial::new(
            terms
                .iter()
                .map(|&(c, a, b)| TropicalMonomial::new(c, vec![a, b]))
                .collect(),
        );
        let c = TropicalCurve::new(poly.clone()).unwrap();
        // The exponent of the only largest term, if there is one.
        let top = |p: (f64, f64)| {
            let value = |&(k, a, b): &(f64, u32, u32)| k + a as f64 * p.0 + b as f64 * p.1;
            let max = terms.iter().map(value).fold(f64::MIN, f64::max);
            let mut at: Vec<(u32, u32)> = terms
                .iter()
                .filter(|t| value(t) > max - 1e-7)
                .map(|t| (t.1, t.2))
                .collect();
            at.dedup();
            at.sort_unstable();
            at.dedup();
            (at.len() == 1).then(|| at[0])
        };
        // Points of edges lie on the corner locus.
        for e in &c.edges {
            let far = e.vertices.1.map_or(3.5, |v| {
                let w = c.curve_vertices[v].point;
                (w.0 - e.point.0).hypot(w.1 - e.point.1) / e.direction.0.hypot(e.direction.1)
            });
            for t in [0.1, 0.5, 0.9] {
                let p = (
                    e.point.0 + t * far * e.direction.0,
                    e.point.1 + t * far * e.direction.1,
                );
                assert_eq!(top(p), None, "case {case}: {terms:?} at {p:?}");
            }
        }
        // Two points with different largest terms are separated by an edge.
        for _ in 0..40 {
            let mut point = || {
                (
                    next(4001) as f64 / 100.0 - 20.0,
                    next(4001) as f64 / 100.0 - 20.0,
                )
            };
            let (p, q) = (point(), point());
            if let (Some(a), Some(b)) = (top(p), top(q)) {
                if a != b {
                    assert!(
                        (0..c.edges.len()).any(|k| meets(&c, k, p, q)),
                        "case {case}: {terms:?} {p:?} {q:?}"
                    );
                }
            }
        }
        if c.edges.is_empty() {
            continue;
        }
        assert!(c.is_balanced(), "case {case}: {terms:?}");
        // Weighted rays equal the lattice perimeter of the Newton polygon.
        let (interior, boundary) = c.newton_polygon().unwrap().pick_formula().unwrap();
        let rays: u64 = c
            .edges
            .iter()
            .map(|e| match e.vertices {
                (Some(_), Some(_)) => 0,
                (Some(_), None) => e.weight as u64,
                _ => 2 * e.weight as u64,
            })
            .sum();
        let segment = c.newton_polygon().unwrap().volume() == 0.0;
        let perimeter = if segment {
            2 * (boundary - 1)
        } else {
            boundary
        };
        assert_eq!(rays, perimeter, "case {case}: {terms:?}");
        // A smooth curve has as many independent cycles as interior points.
        if c.is_smooth() && !c.curve_vertices.is_empty() {
            let finite = c.edges.iter().filter(|e| e.vertices.1.is_some()).count();
            let cycles = finite + 1 - c.curve_vertices.len();
            assert_eq!(cycles as u64, interior, "case {case}: {terms:?}");
        }
    }
}

/// A segment has no interior as a plane polygon, however the one-variable
/// polynomial was written.
#[test]
fn a_curve_in_one_variable_has_genus_zero() {
    let line = TropicalCurve::from_monomials(
        (0..4)
            .map(|k| TropicalMonomial::new(0.0, vec![k]))
            .collect(),
    )
    .unwrap();
    assert_eq!(line.genus(), Some(0));
}
