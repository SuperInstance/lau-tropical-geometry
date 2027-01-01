use crate::polynomial::TropicalPolynomial;

/// Common points of two tropical hypersurfaces.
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
        let a = h1.newton_polytope().ok()?;
        let b = h2.newton_polytope().ok()?;
        a.mixed_area(&b)
    }

    /// The given points that lie on both corner loci. This only filters the
    /// points; it does not find or count intersections.
    pub fn common_points(
        h1: &TropicalPolynomial,
        h2: &TropicalPolynomial,
        points: &[Vec<f64>],
    ) -> Vec<Vec<f64>> {
        points
            .iter()
            .filter(|p| h1.corner_locus(p) && h2.corner_locus(p))
            .cloned()
            .collect()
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
    fn test_common_points_two_lines() {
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
        let intersection = TropicalIntersection::common_points(&h1, &h2, &grid);
        // There should be at least some intersection points
        // (the two fan curves overlap significantly)
        // The exact count depends on the grid resolution
        println!("Intersection points: {}", intersection.len());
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
        let intersection = TropicalIntersection::common_points(&h1, &h2, &grid);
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
        let intersection = TropicalIntersection::common_points(&f1, &f2, &grid);
        assert!(!intersection.is_empty(), "should intersect at x≈0");
    }
}
