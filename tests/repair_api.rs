use lau_tropical_geometry::{NewtonPolytope, TropicalCurve, TropicalMonomial, TropicalSemiring};

#[test]
fn bad_input_is_an_error() {
    assert!(NewtonPolytope::from_points(&[]).is_err());
    assert!(NewtonPolytope::from_points(&[vec![0, 0], vec![1]]).is_err());
    assert!(NewtonPolytope::from_points(&[vec![0, 0, 0]]).is_err());
    assert!(TropicalCurve::from_monomials(vec![]).is_err());
    let nan = TropicalMonomial::new(f64::NAN, vec![1, 0]);
    assert!(TropicalCurve::from_monomials(vec![nan]).is_err());
    assert!(TropicalSemiring::add(f64::NAN, 1.0).is_nan());
}

#[test]
fn collinear_and_huge_polytopes_do_not_panic() {
    let segment = NewtonPolytope::from_points(&[vec![0, 0], vec![5, 5]]).unwrap();
    assert_eq!(segment.pick_formula(), Some((0, 6)));
    assert_eq!(segment.lattice_points().unwrap().len(), 6);
    let huge = NewtonPolytope::from_points(&[vec![0, 0], vec![u32::MAX, 0], vec![0, u32::MAX]]);
    assert_eq!(huge.unwrap().lattice_points(), None);
}

/// Pick's theorem against direct counting, on random point sets.
#[test]
fn pick_matches_counting() {
    let mut seed = 3u64;
    let mut next = move || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((seed >> 33) % 7) as u32
    };
    for case in 0..500 {
        let points: Vec<Vec<u32>> = (0..3 + case % 5).map(|_| vec![next(), next()]).collect();
        let p = NewtonPolytope::from_points(&points).unwrap();
        let all = p.lattice_points().unwrap();
        let on_edge = |q: &Vec<u32>| {
            p.facets
                .iter()
                .any(|f| f.normal[0] * q[0] as f64 + f.normal[1] * q[1] as f64 == f.offset)
        };
        let boundary = if p.volume() == 0.0 {
            all.len()
        } else {
            all.iter().filter(|q| on_edge(q)).count()
        };
        assert_eq!(
            p.pick_formula(),
            Some(((all.len() - boundary) as u64, boundary as u64)),
            "case {case}: {points:?}"
        );
    }
}
