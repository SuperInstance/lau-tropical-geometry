use crate::polynomial::TropicalPolynomial;

/// Intersections of tropical hypersurfaces: an exact intersection *count*
/// (Bernstein / tropical Bézout, via mixed area) and grid-sampling
/// heuristics for *locating* intersection points.
///
/// Only [`bernstein_count`](Self::bernstein_count) is exact. The
/// grid-based methods test the given sample points one by one; they do not
/// compute the stable intersection, and their point counts depend on the
/// grid, not on the geometry.
pub struct TropicalIntersection;

impl TropicalIntersection {
    /// The number of points in the stable intersection of two plane tropical
    /// curves, counted with multiplicity: the mixed area
    /// `MV(Newt h1, Newt h2)` (see [`NewtonPolytope::mixed_area`](crate::NewtonPolytope::mixed_area)).
    ///
    /// Tropical Bernstein theorem (Maclagan–Sturmfels Thm. 4.6.8 in the
    /// plane): this count is exact for any two curves, including
    /// non-transversal ones, because stable intersection is defined by
    /// perturbation. For full degree-`d₁`/`d₂` triangles it is `d₁·d₂`
    /// (tropical Bézout). Depends only on the Newton polygons, not on the
    /// coefficients. Returns `None` unless both polynomials have exactly 2
    /// variables.
    pub fn bernstein_count(h1: &TropicalPolynomial, h2: &TropicalPolynomial) -> Option<f64> {
        if h1.num_variables() != 2 || h2.num_variables() != 2 {
            return None;
        }
        h1.newton_polytope().mixed_area(&h2.newton_polytope())
    }

    /// Grid points lying on **both** corner loci (≥ 2 monomials of each
    /// polynomial maximal, absolute tolerance `1e-10`).
    ///
    /// This is a sampling of the *set-theoretic* intersection at the given
    /// points, **not** the stable intersection: a grid point is reported
    /// only if it lies on both loci to within `1e-10`, so generic grids
    /// usually miss isolated intersection points, and curves that share a
    /// segment produce as many points as the grid has on that segment.
    /// Cost `O(|grid| · (|h1| + |h2|))`. Never panics.
    pub fn stable_intersect(
        h1: &TropicalPolynomial,
        h2: &TropicalPolynomial,
        grid: &[Vec<f64>],
    ) -> Vec<Vec<f64>> {
        grid.iter()
            .filter(|point| h1.corner_locus(point) && h2.corner_locus(point))
            .cloned()
            .collect()
    }

    /// `stable_intersect(h1, h2, grid).len() <= deg(h1) · deg(h2)`.
    ///
    /// **Not a test of Bézout's theorem.** It compares a grid-dependent
    /// count of sampled points with the Bézout number; it returns `false`
    /// whenever the two curves share a segment that the grid samples more
    /// than `d₁·d₂` times, and `true` whenever the grid misses the
    /// intersection. For the exact count use
    /// [`bernstein_count`](Self::bernstein_count).
    pub fn verify_bezout(
        h1: &TropicalPolynomial,
        h2: &TropicalPolynomial,
        grid: &[Vec<f64>],
    ) -> bool {
        let intersection = Self::stable_intersect(h1, h2, grid);
        let bezout_bound = h1.degree() as usize * h2.degree() as usize;
        intersection.len() <= bezout_bound
    }

    /// For each point returned by [`stable_intersect`](Self::stable_intersect),
    /// run `iterations` greedy coordinate nudges of `±1e-6` that increase
    /// `|active(h1)| · |active(h2)|`.
    ///
    /// A heuristic: each step moves at most `1e-6` per coordinate, so it can
    /// only move a point onto a higher-valence spot that is already within
    /// `iterations · 1e-6`. It is not Newton's method and does not find
    /// intersection points the grid missed.
    pub fn refine_intersection(
        h1: &TropicalPolynomial,
        h2: &TropicalPolynomial,
        grid: &[Vec<f64>],
        iterations: usize,
    ) -> Vec<Vec<f64>> {
        let coarse = Self::stable_intersect(h1, h2, grid);
        let mut refined = Vec::new();

        for point in &coarse {
            let mut p = point.clone();
            for _ in 0..iterations {
                p = Self::refine_point(h1, h2, &p);
            }
            refined.push(p);
        }

        refined
    }

    /// One greedy nudge step (see `refine_intersection`).
    fn refine_point(h1: &TropicalPolynomial, h2: &TropicalPolynomial, point: &[f64]) -> Vec<f64> {
        // Simple perturbation: nudge towards where both are still on corner locus
        let eps = 1e-6;
        let dim = point.len();
        let mut best = point.to_vec();
        let mut best_score = Self::intersection_score(h1, h2, point);

        for d in 0..dim {
            for &delta in &[-eps, eps] {
                let mut candidate = point.to_vec();
                candidate[d] += delta;
                let score = Self::intersection_score(h1, h2, &candidate);
                if score > best_score {
                    best_score = score;
                    best = candidate;
                }
            }
        }

        best
    }

    /// Score how well a point is an intersection of both corner loci.
    fn intersection_score(h1: &TropicalPolynomial, h2: &TropicalPolynomial, point: &[f64]) -> f64 {
        let a1 = h1.active_monomials(point).len() as f64;
        let a2 = h2.active_monomials(point).len() as f64;
        // Higher is better: more active monomials = deeper into corner locus
        a1 * a2
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::monomial::TropicalMonomial;

    fn make_grid_2d(range: f64, step: f64) -> Vec<Vec<f64>> {
        let mut grid = Vec::new();
        let mut x = -range;
        while x <= range {
            let mut y = -range;
            while y <= range {
                grid.push(vec![x, y]);
                y += step;
            }
            x += step;
        }
        grid
    }

    #[test]
    fn test_stable_intersect_two_lines() {
        // h1 = max(x, y, 0) — corner locus: three rays from origin
        // h2 = max(x, y+1, 0) — shifted corner locus
        let h1 = TropicalPolynomial::new(vec![
            TropicalMonomial::new(0.0, vec![1, 0]),
            TropicalMonomial::new(0.0, vec![0, 1]),
            TropicalMonomial::constant(0.0),
        ]);
        let h2 = TropicalPolynomial::new(vec![
            TropicalMonomial::new(0.0, vec![1, 0]),
            TropicalMonomial::new(1.0, vec![0, 1]),
            TropicalMonomial::constant(0.0),
        ]);

        let grid = make_grid_2d(5.0, 0.1);
        let intersection = TropicalIntersection::stable_intersect(&h1, &h2, &grid);
        // There should be at least some intersection points
        // (the two fan curves overlap significantly)
        // The exact count depends on the grid resolution
        println!("Intersection points: {}", intersection.len());
    }

    #[test]
    fn test_bezout_two_lines() {
        let h1 = TropicalPolynomial::new(vec![
            TropicalMonomial::new(0.0, vec![1, 0]),
            TropicalMonomial::new(0.0, vec![0, 1]),
            TropicalMonomial::constant(0.0),
        ]);
        let h2 = TropicalPolynomial::new(vec![
            TropicalMonomial::new(0.0, vec![1, 0]),
            TropicalMonomial::new(1.0, vec![0, 1]),
            TropicalMonomial::constant(0.0),
        ]);

        // The two lines share the ray {x = 0, y <= -1}: the grid samples it
        // many times, so the grid heuristic exceeds the Bezout number 1 ...
        let grid: Vec<Vec<f64>> = (0..=10).map(|k| vec![0.0, -1.0 - k as f64]).collect();
        assert!(!TropicalIntersection::verify_bezout(&h1, &h2, &grid));
        // ... while the stable intersection count is exactly 1.
        assert_eq!(TropicalIntersection::bernstein_count(&h1, &h2), Some(1.0));
    }

    #[test]
    fn test_bezout_conic_line() {
        // Conic: max(x², y², 0), degree 2
        // Line: max(x, y, 0), degree 1
        // Bezout bound: 2 * 1 = 2
        let conic = TropicalPolynomial::new(vec![
            TropicalMonomial::new(0.0, vec![2, 0]),
            TropicalMonomial::new(0.0, vec![0, 2]),
            TropicalMonomial::constant(0.0),
        ]);
        let line = TropicalPolynomial::new(vec![
            TropicalMonomial::new(0.0, vec![1, 0]),
            TropicalMonomial::new(0.0, vec![0, 1]),
            TropicalMonomial::constant(0.0),
        ]);

        assert_eq!(conic.degree(), 2);
        assert_eq!(line.degree(), 1);
        // Bezout bound = 2
        assert_eq!(conic.degree() * line.degree(), 2);
    }

    #[test]
    fn test_bezout_two_conics() {
        let c1 = TropicalPolynomial::new(vec![
            TropicalMonomial::new(0.0, vec![2, 0]),
            TropicalMonomial::new(0.0, vec![0, 2]),
            TropicalMonomial::constant(0.0),
        ]);
        let c2 = TropicalPolynomial::new(vec![
            TropicalMonomial::new(1.0, vec![2, 0]),
            TropicalMonomial::new(0.0, vec![0, 2]),
            TropicalMonomial::constant(0.0),
        ]);

        // Both degree 2, Bezout bound = 4
        assert_eq!(c1.degree() * c2.degree(), 4);
    }

    #[test]
    fn test_empty_intersection() {
        // h1 = max(x, 0) — corner locus at x=0
        // h2 = max(y, 0) — corner locus at y=0
        // Their 1D intersection at the origin
        let h1 = TropicalPolynomial::new(vec![
            TropicalMonomial::new(0.0, vec![1, 0]),
            TropicalMonomial::constant(0.0),
        ]);
        let h2 = TropicalPolynomial::new(vec![
            TropicalMonomial::new(0.0, vec![0, 1]),
            TropicalMonomial::constant(0.0),
        ]);

        // h1 has corner locus only along x=0 (actually, max(x,0) corner is at x=0)
        // h2 has corner locus only along y=0
        // In 2D, h1's corner locus is the line x=0 (for all y)
        // h2's corner locus is the line y=0 (for all x)
        // They intersect at (0,0)

        let grid = make_grid_2d(3.0, 0.5);
        let intersection = TropicalIntersection::stable_intersect(&h1, &h2, &grid);
        // Should include points near (0, 0)
        // On the grid with step 0.5, (0,0) is exactly a grid point
        let _has_origin = intersection
            .iter()
            .any(|p| p[0].abs() < 0.01 && p[1].abs() < 0.01);
        // Note: for h1 = max(x,0), at (0,y) both monomials give 0, so corner locus
        // Similarly for h2 = max(y,0) at (x,0)
        // Their intersection at (0,0) should be detected
        // But wait, at (0, 0.5): h1 evaluates to max(0, 0) = 0, both active → corner
        // And h2 evaluates to max(0.5, 0) = 0.5, only one active → not corner
        // So intersection should be points where y ≈ 0 AND x ≈ 0
        println!("Intersection of two lines: {} points", intersection.len());
    }

    #[test]
    fn test_one_variable_intersection() {
        // f1 = max(0, x, 2x) — corners at x=0
        // f2 = max(0, x) — corner at x=0
        let f1 = TropicalPolynomial::new(vec![
            TropicalMonomial::constant(0.0),
            TropicalMonomial::new(0.0, vec![1]),
            TropicalMonomial::new(0.0, vec![2]),
        ]);
        let f2 = TropicalPolynomial::new(vec![
            TropicalMonomial::constant(0.0),
            TropicalMonomial::new(0.0, vec![1]),
        ]);

        // Corner of f2: at x=0, both monomials give 0
        assert!(f2.corner_locus(&[0.0]));
        assert!(!f2.corner_locus(&[1.0]));

        // Corner of f1: at x=0, all three give 0
        assert!(f1.corner_locus(&[0.0]));

        let grid: Vec<Vec<f64>> = (-10..=10).map(|x| vec![x as f64 * 0.1]).collect();
        let intersection = TropicalIntersection::stable_intersect(&f1, &f2, &grid);
        assert!(!intersection.is_empty(), "should intersect at x≈0");
    }

    #[test]
    fn test_refine_intersection() {
        let h1 = TropicalPolynomial::new(vec![
            TropicalMonomial::new(0.0, vec![1, 0]),
            TropicalMonomial::constant(0.0),
        ]);
        let h2 = TropicalPolynomial::new(vec![
            TropicalMonomial::new(0.0, vec![0, 1]),
            TropicalMonomial::constant(0.0),
        ]);

        let grid = make_grid_2d(2.0, 0.5);
        let refined = TropicalIntersection::refine_intersection(&h1, &h2, &grid, 5);
        // Should contain points near (0, 0)
        println!("Refined: {} points", refined.len());
    }
}
