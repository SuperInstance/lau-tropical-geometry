//! Invariants stated in the README, and regression pins for every error
//! corrected in the textbook pass.

use lau_tropical_geometry::*;

fn full_triangle(d: u32, coeff: impl Fn(i64, i64) -> f64) -> TropicalPolynomial {
    let mut m = Vec::new();
    for i in 0..=d {
        for j in 0..=(d - i) {
            m.push(TropicalMonomial::new(coeff(i as i64, j as i64), vec![i, j]));
        }
    }
    TropicalPolynomial::new(m)
}

/// Strictly concave lifting that induces a unimodular triangulation.
fn generic(i: i64, j: i64) -> f64 {
    -((i * i + i * j + j * j) as f64)
}

// ---------------------------------------------------------------- semiring

#[test]
fn semiring_axioms_on_a_sweep() {
    let vals = [-7.5, -1.0, 0.0, 0.25, 3.0, 1e6];
    for &a in &vals {
        assert!(TropicalSemiring::verify_idempotent(a));
        for &b in &vals {
            assert!(TropicalSemiring::verify_add_commutative(a, b));
            for &c in &vals {
                assert!(TropicalSemiring::verify_distributivity(a, b, c));
                assert!(TropicalSemiring::verify_add_associative(a, b, c));
                assert!(TropicalSemiring::verify_mul_associative(a, b, c));
            }
        }
    }
}

/// Regression: `verify_absorption` used to return `true` for every `b > 0`.
#[test]
fn absorption_holds_iff_b_at_most_zero() {
    for &a in &[-3.0, 0.0, 2.5] {
        for &b in &[-2.0, -0.5, 0.0] {
            assert!(TropicalSemiring::verify_absorption(a, b));
        }
        for &b in &[0.5, 1.0, 10.0] {
            assert!(!TropicalSemiring::verify_absorption(a, b), "a={a} b={b}");
        }
    }
}

/// Regression: `pow(−∞, 0)` was `0 · −∞ = NaN`; the tropical convention is 0.
#[test]
fn zeroth_power_is_tropical_one() {
    assert_eq!(TropicalSemiring::pow(f64::NEG_INFINITY, 0), 0.0);
    assert_eq!(TropicalSemiring::pow(5.0, 0), 0.0);
    let m = TropicalMonomial::new(2.0, vec![0, 1]);
    assert_eq!(m.evaluate(&[f64::NEG_INFINITY, 3.0]), 5.0);
}

// ---------------------------------------------------------------- polynomials

#[test]
fn product_is_pointwise_sum_and_power_is_scaling() {
    let f = TropicalPolynomial::new(vec![
        TropicalMonomial::new(1.0, vec![1, 0]),
        TropicalMonomial::new(-2.0, vec![0, 1]),
        TropicalMonomial::constant(0.0),
    ]);
    let g = full_triangle(2, generic);
    let fg = f.try_mul(&g).unwrap();
    let f3 = f.try_pow(3).unwrap();
    for x in -4..=4 {
        for y in -4..=4 {
            let p = [x as f64 * 0.7, y as f64 * 1.3];
            assert!((fg.evaluate(&p) - (f.evaluate(&p) + g.evaluate(&p))).abs() < 1e-9);
            assert!((f3.evaluate(&p) - 3.0 * f.evaluate(&p)).abs() < 1e-9);
        }
    }
    assert_eq!(f.try_pow(0).unwrap().evaluate(&[9.0, 9.0]), 0.0);
    // Newt(f ⊗ g) = Newt(f) + Newt(g): areas 1/2 and 2 → triangle of degree 3.
    assert_eq!(fg.newton_polytope().volume(), 4.5);
}

/// Regression: `simplify` used a HashMap, so monomial order was random.
#[test]
fn simplify_is_deterministic_and_function_preserving() {
    let mut p = TropicalPolynomial::new(vec![
        TropicalMonomial::new(1.0, vec![2, 0]),
        TropicalMonomial::new(0.0, vec![0, 1]),
        TropicalMonomial::new(4.0, vec![2, 0]),
        TropicalMonomial::constant(-1.0),
    ]);
    let before = p.evaluate(&[0.3, -0.2]);
    p.simplify();
    let exps: Vec<Vec<u32>> = p.monomials.iter().map(|m| m.exponents.clone()).collect();
    assert_eq!(exps, vec![vec![0, 0], vec![0, 1], vec![2, 0]]);
    assert_eq!(p.monomials[2].coeff, 4.0);
    assert_eq!(p.evaluate(&[0.3, -0.2]), before);
}

// ---------------------------------------------------------------- polytopes

/// Regression: `volume` was documented as normalised (n!·vol); it is Euclidean.
#[test]
fn volume_is_euclidean() {
    let t = NewtonPolytope::from_points(&[vec![0, 0], vec![4, 0], vec![0, 4]]);
    assert_eq!(t.volume(), 8.0);
    let s =
        NewtonPolytope::from_points(&[vec![0, 0, 0], vec![1, 0, 0], vec![0, 1, 0], vec![0, 0, 1]]);
    assert!((s.volume() - 1.0 / 6.0).abs() < 1e-12);
    // 3D non-simplex: not computed, and the checked form says so.
    let cube: Vec<Vec<u32>> = (0..8)
        .map(|k| vec![k & 1, (k >> 1) & 1, (k >> 2) & 1])
        .collect();
    let c = NewtonPolytope::from_points(&cube);
    assert_eq!(c.volume_checked(), None);
    assert_eq!(c.volume(), 0.0);
}

/// Pick's theorem `A = I + B/2 − 1` on a sweep of lattice polygons.
#[test]
fn pick_theorem_sweep() {
    let shapes: Vec<Vec<Vec<u32>>> = vec![
        vec![vec![0, 0], vec![3, 0], vec![0, 3]],
        vec![vec![0, 0], vec![5, 1], vec![2, 4]],
        vec![vec![1, 0], vec![4, 0], vec![5, 3], vec![2, 5], vec![0, 2]],
        vec![vec![0, 0], vec![6, 0], vec![6, 4], vec![0, 4], vec![3, 2]],
        vec![vec![0, 1], vec![1, 0], vec![2, 1], vec![1, 2]],
    ];
    for pts in shapes {
        let p = NewtonPolytope::from_points(&pts);
        let (i, b) = p.pick_formula();
        let pick = i as f64 + b as f64 / 2.0 - 1.0;
        assert!(
            (p.volume() - pick).abs() < 1e-9,
            "{pts:?}: area {} vs {pick}",
            p.volume()
        );
    }
}

/// Regression: collinear and repeated points made `pick_formula` underflow
/// (`u64` subtraction panic) or invent an interior point.
#[test]
fn degenerate_pick_counts() {
    let seg = NewtonPolytope::from_points(&[vec![0, 0], vec![1, 1], vec![2, 2], vec![3, 3]]);
    assert_eq!(seg.pick_formula(), (0, 4));
    let dup = NewtonPolytope::from_points(&[vec![1, 1], vec![1, 1]]);
    assert_eq!(dup.pick_formula(), (0, 1));
    assert_eq!(dup.vertices.len(), 1);
    let poly = TropicalPolynomial::new(vec![
        TropicalMonomial::new(0.0, vec![1, 1]),
        TropicalMonomial::new(1.0, vec![1, 1]),
    ]);
    assert_eq!(TropicalCurve::new(poly).genus(), 0);
}

/// Regression: mixed-length points indexed out of bounds.
#[test]
fn mixed_length_points_are_padded() {
    let p = NewtonPolytope::from_points(&[vec![2], vec![0, 2], vec![]]);
    assert_eq!(p.dimension(), 2);
    assert_eq!(p.volume(), 2.0);
}

/// Regression: `is_reflexive` returned `true` for the 3D standard simplex
/// (no facets in 3D → vacuous loop) and used a wrong origin test.
#[test]
fn reflexive_means_exactly_one_interior_point() {
    let cubic = NewtonPolytope::from_points(&[vec![0, 0], vec![3, 0], vec![0, 3]]);
    assert_eq!(cubic.is_reflexive_checked(), Some(true));
    let unit = NewtonPolytope::from_points(&[vec![0, 0], vec![1, 0], vec![0, 1]]);
    assert_eq!(unit.is_reflexive_checked(), Some(false));
    let square2 = NewtonPolytope::from_points(&[vec![0, 0], vec![2, 0], vec![2, 2], vec![0, 2]]);
    assert!(square2.is_reflexive());
    let simplex3 =
        NewtonPolytope::from_points(&[vec![0, 0, 0], vec![1, 0, 0], vec![0, 1, 0], vec![0, 0, 1]]);
    assert_eq!(simplex3.is_reflexive_checked(), None);
    assert!(!simplex3.is_reflexive());
}

/// Tropical Bézout via mixed area: MV(T_a, T_b) = a·b for a, b in 1..=4.
#[test]
fn bezout_by_mixed_area() {
    for a in 1..=4u32 {
        for b in 1..=4u32 {
            let f = full_triangle(a, generic);
            let g = full_triangle(b, |_, _| 0.0);
            let n = TropicalIntersection::bernstein_count(&f, &g).unwrap();
            assert!((n - (a * b) as f64).abs() < 1e-9, "a={a} b={b} n={n}");
        }
    }
    // Univariate input is refused.
    let u = TropicalPolynomial::new(vec![TropicalMonomial::new(0.0, vec![1])]);
    assert_eq!(TropicalIntersection::bernstein_count(&u, &u), None);
}

// ---------------------------------------------------------------- curves

/// Regression: edge directions were unsigned unit vectors, non-edges were
/// emitted, and no edge was ever bounded, so even `max(x, y, 0)` failed
/// the balancing condition.
#[test]
fn tropical_line_is_balanced_with_three_primitive_rays() {
    let c = TropicalCurve::new(full_triangle(1, |_, _| 0.0));
    assert_eq!(c.curve_vertices.len(), 1);
    let mut dirs: Vec<(f64, f64)> = c.edges.iter().map(|e| e.direction).collect();
    dirs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    assert_eq!(dirs, vec![(-1.0, 0.0), (0.0, -1.0), (1.0, 1.0)]);
    assert!(c
        .edges
        .iter()
        .all(|e| e.weight == 1 && e.vertices.1.is_none()));
    assert!(c.is_balanced());
    assert!(c.is_smooth());
}

/// Smooth plane curve of degree d: d² vertices, 3d rays, and
/// E_bounded − V + 1 = genus = (d−1)(d−2)/2.
#[test]
fn smooth_curve_counts_degrees_1_to_4() {
    for d in 1..=4u32 {
        let c = TropicalCurve::new(full_triangle(d, generic));
        let v = c.curve_vertices.len();
        let rays = c.num_rays();
        let bounded = c.edges.len() - rays;
        assert_eq!(v, (d * d) as usize, "d={d}");
        assert_eq!(rays, 3 * d as usize, "d={d}");
        assert!(c.is_balanced(), "d={d}");
        assert!(c.is_smooth(), "d={d}");
        let betti = bounded as i64 - v as i64 + 1;
        assert_eq!(betti, c.genus() as i64, "d={d}");
        assert_eq!(c.genus() as i64, (d as i64 - 1) * (d as i64 - 2) / 2);
    }
}

#[test]
fn non_smooth_conic_has_weight_two_rays() {
    // max(2x, 2y, 0): one vertex, three rays of weight 2; balanced, not smooth.
    let c = TropicalCurve::from_monomials(vec![
        TropicalMonomial::new(0.0, vec![2, 0]),
        TropicalMonomial::new(0.0, vec![0, 2]),
        TropicalMonomial::constant(0.0),
    ]);
    assert_eq!(c.edges.len(), 3);
    assert!(c.edges.iter().all(|e| e.weight == 2));
    assert_eq!(c.ray_weight_total(), 6);
    assert!(c.is_balanced());
    assert!(!c.is_smooth());
}

/// Regression: univariate monomials indexed `exponents[1]` and panicked;
/// more than 2 variables were silently ignored.
#[test]
fn curve_variable_count_contract() {
    let uni = TropicalPolynomial::new(vec![
        TropicalMonomial::new(0.0, vec![1]),
        TropicalMonomial::new(0.0, vec![2]),
        TropicalMonomial::constant(0.0),
    ]);
    let c = TropicalCurve::new(uni);
    assert!(c.curve_vertices.is_empty());
    let tri = TropicalPolynomial::new(vec![TropicalMonomial::new(0.0, vec![1, 1, 1])]);
    assert!(TropicalCurve::try_new(tri).is_none());
}

// ---------------------------------------------------------------- rational maps

/// Regression: `compose` returned `self.clone()`, ignoring its argument.
#[test]
fn compose_equals_nested_evaluation() {
    // outer(t) = max(2t, t + 1, 0) − max(t, −1)
    let outer = TropicalRationalMap::new(
        TropicalPolynomial::new(vec![
            TropicalMonomial::new(0.0, vec![2]),
            TropicalMonomial::new(1.0, vec![1]),
            TropicalMonomial::constant(0.0),
        ]),
        TropicalPolynomial::new(vec![
            TropicalMonomial::new(0.0, vec![1]),
            TropicalMonomial::constant(-1.0),
        ]),
    );
    // inner(x, y) = max(x, y + 0.5) − max(0, x + y − 2)
    let inner = TropicalRationalMap::new(
        TropicalPolynomial::new(vec![
            TropicalMonomial::new(0.0, vec![1, 0]),
            TropicalMonomial::new(0.5, vec![0, 1]),
        ]),
        TropicalPolynomial::new(vec![
            TropicalMonomial::constant(0.0),
            TropicalMonomial::new(-2.0, vec![1, 1]),
        ]),
    );
    let comp = outer.compose(&inner);
    for x in -6..=6 {
        for y in -6..=6 {
            let p = [x as f64 * 0.8, y as f64 * 0.55];
            let want = outer.evaluate(&[inner.evaluate(&p)]);
            assert!((comp.evaluate(&p) - want).abs() < 1e-9, "at {p:?}");
        }
    }
    // A multivariate outer map is refused.
    assert!(inner.try_compose(&outer).is_none());
}
