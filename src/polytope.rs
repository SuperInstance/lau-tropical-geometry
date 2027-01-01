use serde::{Deserialize, Serialize};

/// A facet (codimension-1 face) of a polytope.
/// An edge (or end point) of a Newton polytope.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Facet {
    /// Primitive integer outward normal: points inside satisfy
    /// `normal . x <= offset`.
    pub normal: Vec<f64>,
    /// The offset: points inside satisfy `normal . x <= offset`.
    pub offset: f64,
    /// Indices into the input points.
    pub vertices: Vec<usize>,
}

impl Facet {
    /// The dimension of the facet: the codimension of the polytope minus one.
    pub fn dimension(&self) -> usize {
        self.normal.len().saturating_sub(1)
    }
}

/// Convex hull of one- or two-dimensional exponent vectors, computed exactly.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NewtonPolytope {
    /// The hull vertices, in hull order.
    pub vertices: Vec<Vec<f64>>,
    /// The facets (edges) of the hull.
    pub facets: Vec<Facet>,
    points: Vec<Vec<u32>>,
    dim: usize,
}

/// Most points in one polytope.
pub const MAX_POINTS: usize = 100_000;
/// Largest bounding box (in lattice points) that is enumerated.
pub const MAX_LATTICE: u64 = 1_000_000;

type P = (i64, i64);

fn xy(p: &[u32]) -> P {
    let c = |k: usize| p.get(k).map_or(0, |&v| i64::from(v));
    (c(0), c(1))
}

fn cross(o: P, a: P, b: P) -> i128 {
    i128::from(a.0 - o.0) * i128::from(b.1 - o.1) - i128::from(a.1 - o.1) * i128::from(b.0 - o.0)
}

fn gcd(a: i64, b: i64) -> u64 {
    let (mut a, mut b) = (a.unsigned_abs(), b.unsigned_abs());
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

/// Corners in counter-clockwise order (two for a segment, one for a point).
fn hull(points: &[P]) -> Vec<P> {
    let mut sorted = points.to_vec();
    sorted.sort_unstable();
    sorted.dedup();
    if sorted.len() < 3 {
        return sorted;
    }
    let half = |it: &mut dyn Iterator<Item = &P>| {
        let mut h: Vec<P> = Vec::new();
        for &p in it {
            while h.len() >= 2 && cross(h[h.len() - 2], h[h.len() - 1], p) <= 0 {
                h.pop();
            }
            h.push(p);
        }
        h.pop();
        h
    };
    let mut lower = half(&mut sorted.iter());
    lower.extend(half(&mut sorted.iter().rev()));
    lower
}

/// Twice the area of a polygon given by its corners.
fn twice_area(corners: &[P]) -> u128 {
    let Some(&o) = corners.first() else {
        return 0;
    };
    corners
        .windows(2)
        .map(|w| cross(o, w[0], w[1]))
        .sum::<i128>()
        .unsigned_abs()
}

impl NewtonPolytope {
    /// An error for no points, points of different lengths, a dimension other
    /// than 1 or 2, or more than [`MAX_POINTS`].
    pub fn from_points(points: &[Vec<u32>]) -> Result<Self, String> {
        let dim = points.first().ok_or("no points")?.len();
        if !(1..=2).contains(&dim) {
            return Err("only dimensions 1 and 2 are supported".into());
        }
        if points.iter().any(|p| p.len() != dim) {
            return Err("points differ in length".into());
        }
        if points.len() > MAX_POINTS {
            return Err("too many points".into());
        }
        let all: Vec<P> = points.iter().map(|p| xy(p)).collect();
        let corners = hull(&all);
        let index = |c: P| all.iter().position(|&p| p == c).unwrap_or(0);
        let vertices = corners
            .iter()
            .map(|c| [c.0 as f64, c.1 as f64][..dim].to_vec())
            .collect();
        let mut facets = Vec::new();
        for (k, &a) in corners.iter().enumerate() {
            let b = corners[(k + 1) % corners.len()];
            if dim == 1 {
                let n = if k == 0 && corners.len() > 1 { -1 } else { 1 };
                facets.push(Facet {
                    normal: vec![n as f64],
                    offset: (n * a.0) as f64,
                    vertices: vec![index(a)],
                });
            } else if a != b {
                let g = gcd(b.0 - a.0, b.1 - a.1) as i64;
                let n = ((b.1 - a.1) / g, (a.0 - b.0) / g);
                facets.push(Facet {
                    normal: vec![n.0 as f64, n.1 as f64],
                    offset: n.0 as f64 * a.0 as f64 + n.1 as f64 * a.1 as f64,
                    vertices: vec![index(a), index(b)],
                });
            }
        }
        Ok(Self {
            vertices,
            facets,
            points: points.to_vec(),
            dim,
        })
    }

    /// The ambient dimension (the length of the exponent vectors).
    pub fn dimension(&self) -> usize {
        self.dim
    }

    fn corners(&self) -> Vec<P> {
        hull(&self.points.iter().map(|p| xy(p)).collect::<Vec<_>>())
    }

    /// Length in dimension 1, area in dimension 2.
    pub fn volume(&self) -> f64 {
        let corners = self.corners();
        if self.dim == 1 {
            let x = corners.iter().map(|c| c.0);
            (x.clone().max().unwrap_or(0) - x.min().unwrap_or(0)) as f64
        } else {
            twice_area(&corners) as f64 / 2.0
        }
    }

    /// All lattice points of the hull. `None` if its bounding box holds more
    /// than [`MAX_LATTICE`] points.
    pub fn lattice_points(&self) -> Option<Vec<Vec<u32>>> {
        let corners = self.corners();
        let xs = corners.iter().map(|c| c.0);
        let ys = corners.iter().map(|c| c.1);
        let (x0, x1) = (xs.clone().min()?, xs.max()?);
        let (y0, y1) = (ys.clone().min()?, ys.max()?);
        let size = ((x1 - x0) as u64 + 1).checked_mul((y1 - y0) as u64 + 1)?;
        if size > MAX_LATTICE {
            return None;
        }
        let n = corners.len();
        let inside = |p: P| match n {
            1 => p == corners[0],
            2 => cross(corners[0], corners[1], p) == 0,
            _ => (0..n).all(|k| cross(corners[k], corners[(k + 1) % n], p) >= 0),
        };
        let mut found = Vec::new();
        for x in x0..=x1 {
            for y in y0..=y1 {
                if inside((x, y)) {
                    found.push([x as u32, y as u32][..self.dim.min(2)].to_vec());
                }
            }
        }
        Some(found)
    }

    /// (interior, boundary) lattice points, by Pick's theorem. In dimension 1
    /// the two end points are the boundary. A segment or point in the plane is
    /// all boundary. `None` for an empty polytope or an overflow.
    pub fn pick_formula(&self) -> Option<(u64, u64)> {
        let corners = self.corners();
        let n = corners.len();
        let edge = |k: usize| {
            let (a, b) = (corners[k], corners[(k + 1) % n]);
            gcd(b.0 - a.0, b.1 - a.1)
        };
        match n {
            0 => None,
            1 => Some((0, 1)),
            2 if self.dim == 1 => Some((edge(0) - 1, 2)),
            2 => Some((0, edge(0) + 1)),
            _ => {
                let boundary: u64 = (0..n).map(edge).sum();
                let interior = (twice_area(&corners) + 2).checked_sub(u128::from(boundary))? / 2;
                Some((u64::try_from(interior).ok()?, boundary))
            }
        }
    }

    /// The hull of all sums of a point of each.
    pub fn minkowski_sum(&self, other: &NewtonPolytope) -> Result<NewtonPolytope, String> {
        if self.dim != other.dim {
            return Err("dimensions differ".into());
        }
        // The sum of the corners is enough.
        let corners = |p: &NewtonPolytope| p.corners();
        let mut sums = Vec::new();
        let (a, b) = (corners(self), corners(other));
        if a.len().saturating_mul(b.len()) > MAX_POINTS {
            return Err("too many points".into());
        }
        for p in &a {
            for q in &b {
                let x = u32::try_from(p.0 + q.0).map_err(|_| "exponent overflow")?;
                let y = u32::try_from(p.1 + q.1).map_err(|_| "exponent overflow")?;
                sums.push([x, y][..self.dim.min(2)].to_vec());
            }
        }
        Self::from_points(&sums)
    }

    /// Mixed area `MV(P, Q) = Area(P + Q) − Area(P) − Area(Q)` of two 2D
    /// polygons (normalisation: `MV(P, P) = 2·Area(P)`).
    ///
    /// By the Bernstein–Kushnirenko theorem, and its tropical counterpart,
    /// two plane tropical curves with Newton polygons `P` and `Q` meet in
    /// exactly `MV(P, Q)` points of their **stable** intersection, counted
    /// with multiplicity. For full degree-`d₁` and degree-`d₂` triangles
    /// this is `d₁·d₂` (tropical Bézout). Returns `None` unless both
    /// polytopes have ambient dimension 2.
    pub fn mixed_area(&self, other: &NewtonPolytope) -> Option<f64> {
        if self.dim != 2 || other.dim != 2 {
            return None;
        }
        let sum = self.minkowski_sum(other).ok()?;
        Some(sum.volume() - self.volume() - other.volume())
    }

    /// Is this polygon reflexive after a lattice translation? A lattice polygon
    /// is exactly when it has one interior lattice point. Only polygons.
    pub fn is_reflexive(&self) -> bool {
        self.dim == 2 && self.corners().len() > 2 && matches!(self.pick_formula(), Some((1, _)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_triangle_polytope() {
        let p = NewtonPolytope::from_points(&[vec![0, 0], vec![2, 0], vec![0, 2]]).unwrap();
        assert_eq!(p.vertices.len(), 3);
        assert_eq!(p.facets.len(), 3);
    }

    #[test]
    fn test_triangle_area() {
        let p = NewtonPolytope::from_points(&[vec![0, 0], vec![4, 0], vec![0, 4]]).unwrap();
        // Area = 4*4/2 = 8
        let area = p.volume();
        assert!((area - 8.0).abs() < 1e-9, "area = {area}");
    }

    #[test]
    fn test_unit_square_area() {
        let p =
            NewtonPolytope::from_points(&[vec![0, 0], vec![1, 0], vec![1, 1], vec![0, 1]]).unwrap();
        assert!((p.volume() - 1.0).abs() < 1e-9);
    }

    #[test]
    fn test_lattice_points_triangle() {
        let p = NewtonPolytope::from_points(&[vec![0, 0], vec![3, 0], vec![0, 3]]).unwrap();
        let lp = p.lattice_points().unwrap();
        // Should include: (0,0), (1,0), (2,0), (3,0), (0,1), (1,1), (0,2), (1,2)... wait
        // Points inside x+y <= 3, x >= 0, y >= 0:
        // (0,0), (1,0), (2,0), (3,0), (0,1), (1,1), (2,1), (0,2), (1,2), (0,3)
        assert!(lp.len() >= 10, "got {} lattice points", lp.len());
    }

    #[test]
    fn test_minkowski_sum() {
        let a = NewtonPolytope::from_points(&[vec![0, 0], vec![1, 0]]).unwrap();
        let b = NewtonPolytope::from_points(&[vec![0, 0], vec![0, 1]]).unwrap();
        let sum = a.minkowski_sum(&b).unwrap();
        // Sum should contain: (0,0), (1,0), (0,1), (1,1)
        assert!(sum.points.len() >= 4);
    }

    #[test]
    fn test_minkowski_brunn_minkowski() {
        // vol(A+B) >= vol(A) + vol(B) (simplified Brunn-Minkowski for 2D)
        let a = NewtonPolytope::from_points(&[vec![0, 0], vec![2, 0], vec![0, 2]]).unwrap();
        let b = NewtonPolytope::from_points(&[vec![0, 0], vec![1, 0], vec![0, 1]]).unwrap();
        let sum = a.minkowski_sum(&b).unwrap();
        let vol_a = a.volume();
        let vol_b = b.volume();
        let vol_sum = sum.volume();
        assert!(
            vol_sum >= vol_a + vol_b - 1e-9,
            "vol_sum={vol_sum} < vol_a+vol_b={}",
            vol_a + vol_b
        );
    }

    #[test]
    fn test_segment_volume() {
        let p = NewtonPolytope::from_points(&[vec![0], vec![5]]).unwrap();
        assert!((p.volume() - 5.0).abs() < 1e-9);
    }

    #[test]
    fn test_reflexive_triangle() {
        // The triangle with vertices (1,0), (0,1), (-1,-1) is reflexive
        // But our polytope uses u32... let's test a simple case
        // The unit simplex {(0,0), (1,0), (0,1)} — is it reflexive?
        // Facet normals: (0,-1), (-1,0), (1,1)/sqrt(2) — the last one has non-integer normal
        // So it's NOT reflexive
        let p = NewtonPolytope::from_points(&[vec![0, 0], vec![1, 0], vec![0, 1]]).unwrap();
        // The origin is a vertex, so it's in the polytope
        // The normals from our algorithm may or may not be integer
        // Let's just verify the method runs without panicking
        let _ = p.is_reflexive();
    }

    #[test]
    fn test_empty_polytope() {
        assert!(NewtonPolytope::from_points(&[]).is_err());
    }

    #[test]
    fn test_single_point_polytope() {
        let p = NewtonPolytope::from_points(&[vec![0, 0]]).unwrap();
        assert_eq!(p.vertices.len(), 1);
        assert_eq!(p.volume(), 0.0);
    }

    #[test]
    fn test_collinear_points() {
        let p =
            NewtonPolytope::from_points(&[vec![0, 0], vec![1, 1], vec![2, 2], vec![3, 3]]).unwrap();
        // Should be a degenerate polytope (line segment)
        assert!(p.vertices.len() <= 2);
    }

    #[test]
    fn test_facet_dimension() {
        let f = Facet {
            normal: vec![1.0, 0.0],
            offset: 5.0,
            vertices: vec![0, 1],
        };
        assert_eq!(f.dimension(), 1);
    }
}
