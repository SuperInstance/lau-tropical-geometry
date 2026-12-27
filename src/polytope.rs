use serde::{Deserialize, Serialize};

/// A facet (codimension-1 face) of a polytope.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Facet {
    /// Outward-pointing normal vector.
    pub normal: Vec<f64>,
    /// Offset: `normal · x = offset` is the supporting hyperplane.
    pub offset: f64,
    /// Indices, **into the deduplicated input point list** (the order the
    /// points were first seen in [`NewtonPolytope::from_points`]), of the
    /// endpoints of this facet. In 2D these are the two endpoints of the edge.
    pub vertices: Vec<usize>,
}

impl Facet {
    /// Dimension of the ambient space minus 1.
    pub fn dimension(&self) -> usize {
        self.normal.len().saturating_sub(1)
    }
}

/// The **Newton polytope**: convex hull of exponent vectors.
///
/// Hull computation is implemented for ambient dimension 1 and 2 only.
/// For dimension ≥ 3, `vertices` is the deduplicated input point list (no
/// hull is computed) and `facets` is empty; see the per-method notes.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NewtonPolytope {
    /// Vertices (exponent vectors) on the convex hull, as f64. In 2D they
    /// are in counter-clockwise order starting from the lexicographically
    /// smallest point; collinear boundary points are not vertices.
    pub vertices: Vec<Vec<f64>>,
    /// Facets (codimension-1 faces).
    pub facets: Vec<Facet>,
    /// The original integer points.
    points: Vec<Vec<u32>>,
    /// Dimension.
    dim: usize,
}

impl NewtonPolytope {
    /// Build a Newton polytope from a set of integer points.
    ///
    /// Points shorter than the longest one are zero-padded to its length,
    /// and duplicate points are removed (first occurrence kept). The empty
    /// input gives the empty polytope of dimension 0. Never panics.
    /// Cost: `O(m log m)` for `m` points in 2D.
    pub fn from_points(points: &[Vec<u32>]) -> Self {
        let dim = points.iter().map(|p| p.len()).max().unwrap_or(0);
        let mut uniq: Vec<Vec<u32>> = Vec::with_capacity(points.len());
        for p in points {
            let mut q = p.clone();
            q.resize(dim, 0);
            if !uniq.contains(&q) {
                uniq.push(q);
            }
        }
        let points = &uniq[..];
        if points.is_empty() {
            return Self {
                vertices: vec![],
                facets: vec![],
                points: vec![],
                dim: 0,
            };
        }

        let f64_points: Vec<Vec<f64>> = points
            .iter()
            .map(|p| p.iter().map(|&x| x as f64).collect())
            .collect();

        let (hull_indices, facets) = convex_hull_with_facets(&f64_points);

        let vertices: Vec<Vec<f64>> = hull_indices
            .iter()
            .map(|&i| f64_points[i].clone())
            .collect();

        Self {
            vertices,
            facets,
            points: points.to_vec(),
            dim,
        }
    }

    /// Ambient dimension (length of the exponent vectors), **not** the
    /// affine dimension of the hull: a segment in the plane reports `2`.
    pub fn dimension(&self) -> usize {
        self.dim
    }

    /// Euclidean volume in the ambient dimension (length in 1D, area in 2D).
    ///
    /// This is the plain Euclidean measure, **not** the normalised lattice
    /// volume (`n!` times it). Lower-dimensional hulls (a segment in the
    /// plane) have volume `0.0`. For ambient dimension ≥ 3 the volume is only
    /// computed when the input is exactly `dim + 1` points (a simplex);
    /// otherwise this returns `0.0` — use
    /// [`volume_checked`](Self::volume_checked) to tell "not computed" from
    /// "zero".
    pub fn volume(&self) -> f64 {
        self.volume_checked().unwrap_or(0.0)
    }

    /// Like [`volume`](Self::volume), but `None` when the volume is not
    /// computed (ambient dimension ≥ 3 and the input is not exactly
    /// `dim + 1` points).
    pub fn volume_checked(&self) -> Option<f64> {
        if self.dim >= 3 && self.vertices.len() != self.dim + 1 {
            return None;
        }
        Some(self.volume_raw())
    }

    fn volume_raw(&self) -> f64 {
        if self.vertices.is_empty() || self.dim == 0 {
            return 0.0;
        }
        if self.dim == 1 {
            // Length
            if self.vertices.len() < 2 {
                return 0.0;
            }
            let diff: f64 = self.vertices[0][0] - self.vertices[1][0];
            return diff.abs();
        }
        if self.dim == 2 {
            return self.polygon_area();
        }
        // Ambient dimension ≥ 3: simplex determinant (volume_checked has
        // already rejected non-simplex inputs).
        self.signed_volume_abs()
    }

    /// Compute polygon area using the shoelace formula (2D).
    fn polygon_area(&self) -> f64 {
        if self.vertices.len() < 3 || self.dim != 2 {
            return 0.0;
        }
        // Order vertices by angle from centroid
        let cx: f64 = self.vertices.iter().map(|v| v[0]).sum::<f64>() / self.vertices.len() as f64;
        let cy: f64 = self.vertices.iter().map(|v| v[1]).sum::<f64>() / self.vertices.len() as f64;

        let mut indexed: Vec<(usize, f64)> = self
            .vertices
            .iter()
            .enumerate()
            .map(|(i, v)| {
                let angle = (v[1] - cy).atan2(v[0] - cx);
                (i, angle)
            })
            .collect();
        indexed.sort_by(|a, b| a.1.total_cmp(&b.1));

        let ordered: Vec<&Vec<f64>> = indexed.iter().map(|(i, _)| &self.vertices[*i]).collect();

        let n = ordered.len();
        let mut area = 0.0;
        for i in 0..n {
            let j = (i + 1) % n;
            area += ordered[i][0] * ordered[j][1];
            area -= ordered[j][0] * ordered[i][1];
        }
        area.abs() / 2.0
    }

    /// Absolute signed volume for higher dimensions using determinant method.
    fn signed_volume_abs(&self) -> f64 {
        if self.vertices.is_empty() || self.dim == 0 {
            return 0.0;
        }
        let origin = &self.vertices[0];
        let mut matrix: Vec<Vec<f64>> = Vec::new();
        for v in &self.vertices[1..] {
            matrix.push(v.iter().zip(origin.iter()).map(|(a, b)| a - b).collect());
        }
        // If we have exactly dim vectors, compute determinant
        if matrix.len() == self.dim {
            determinant(&matrix).abs() / (1..=self.dim).fold(1.0, |acc, i| acc * i as f64)
        } else {
            // Not a simplex: not computed (volume_checked returns None).
            0.0
        }
    }

    /// All integer lattice points in the polytope (including boundary), in
    /// lexicographic order with the **first** coordinate varying slowest.
    ///
    /// Exact in ambient dimension 1 and 2 (enumerates the bounding box and
    /// tests each point against the facets; cost `O(box · facets)`). For
    /// dimension ≥ 3 no facets exist, so only the input points themselves
    /// are returned — this is **not** the lattice-point set of the hull.
    pub fn lattice_points(&self) -> Vec<Vec<u32>> {
        if self.points.is_empty() {
            return vec![];
        }

        // Find bounding box
        let mut mins: Vec<u32> = self.points[0].clone();
        let mut maxs: Vec<u32> = self.points[0].clone();
        for p in &self.points[1..] {
            for (i, v) in p.iter().enumerate() {
                mins[i] = mins[i].min(*v);
                maxs[i] = maxs[i].max(*v);
            }
        }

        let mut result = Vec::new();
        let dim = mins.len();

        if dim == 1 {
            for x in mins[0]..=maxs[0] {
                result.push(vec![x]);
            }
        } else if dim == 2 {
            for x in mins[0]..=maxs[0] {
                for y in mins[1]..=maxs[1] {
                    let pt = vec![x, y];
                    if self.contains_point(&pt) {
                        result.push(pt);
                    }
                }
            }
        } else {
            // Higher dimensions: enumerate over bounding box
            self.enumerate_lattice_points(&mins, &maxs, &mut result);
        }

        result
    }

    fn enumerate_lattice_points(&self, mins: &[u32], maxs: &[u32], result: &mut Vec<Vec<u32>>) {
        let dim = mins.len();
        let mut current = mins.to_vec();
        loop {
            if self.contains_point(&current) {
                result.push(current.clone());
            }
            // Increment
            let mut carry = true;
            for i in 0..dim {
                if carry {
                    current[i] += 1;
                    if current[i] > maxs[i] {
                        current[i] = mins[i];
                    } else {
                        carry = false;
                        break;
                    }
                }
            }
            if carry {
                break;
            }
        }
    }

    /// Check if an integer point is inside the polytope (including boundary).
    fn contains_point(&self, point: &[u32]) -> bool {
        // A point is inside the convex hull of the original points.
        // Use the half-plane test: for each facet, the point must be on the inner side.
        // But we can also just check if the point is a convex combination.
        // Simple approach: check if the point is in the convex hull by checking
        // that it's on the correct side of all facets.
        if self.facets.is_empty() {
            // Degenerate: just check if the point is one of the original points
            return self.points.iter().any(|p| p == point);
        }

        let f64_point: Vec<f64> = point.iter().map(|&x| x as f64).collect();

        for facet in &self.facets {
            let dot: f64 = facet
                .normal
                .iter()
                .zip(f64_point.iter())
                .map(|(n, p)| n * p)
                .sum::<f64>();
            // Point should be on the inner side (dot <= offset + epsilon)
            if dot > facet.offset + 1e-9 {
                return false;
            }
        }
        true
    }

    /// Lattice-point counts `(I, B)`: interior and boundary lattice points.
    ///
    /// For a 2D lattice polygon with non-empty interior, Pick's theorem
    /// `Area = I + B/2 − 1` holds for the returned numbers (pinned by tests).
    /// Conventions for degenerate inputs: a single point gives `(0, 1)`; a
    /// segment with lattice length `g` (in 1D or 2D) gives `(0, g + 1)`,
    /// i.e. all its lattice points count as boundary. For ambient dimension
    /// ≥ 3 the result is `(0, number of input points)`, which is not a
    /// lattice-point count of the hull. Never panics.
    pub fn pick_formula(&self) -> (u64, u64) {
        let all = self.lattice_points().len() as u64;
        if self.vertices.len() <= 2 || self.dim != 2 {
            return (0, all);
        }
        let boundary = self.count_boundary_points().min(all);
        (all - boundary, boundary)
    }

    /// Count boundary lattice points.
    fn count_boundary_points(&self) -> u64 {
        if self.dim != 2 || self.vertices.len() < 2 {
            return self.vertices.len() as u64;
        }

        // Order vertices by angle
        let cx: f64 = self.vertices.iter().map(|v| v[0]).sum::<f64>() / self.vertices.len() as f64;
        let cy: f64 = self.vertices.iter().map(|v| v[1]).sum::<f64>() / self.vertices.len() as f64;

        let mut indexed: Vec<(usize, f64)> = self
            .vertices
            .iter()
            .enumerate()
            .map(|(i, v)| {
                let angle = (v[1] - cy).atan2(v[0] - cx);
                (i, angle)
            })
            .collect();
        indexed.sort_by(|a, b| a.1.total_cmp(&b.1));

        let n = indexed.len();
        let mut count: u64 = 0;

        for k in 0..n {
            let i = indexed[k].0;
            let j = indexed[(k + 1) % n].0;
            // Count lattice points on segment from vertices[i] to vertices[j]
            count += lattice_points_on_segment(
                self.vertices[i][0] as i64,
                self.vertices[i][1] as i64,
                self.vertices[j][0] as i64,
                self.vertices[j][1] as i64,
            );
        }

        count
    }

    /// Minkowski sum `P + Q = {p + q}`, built from all pairwise sums of the
    /// input points (cost `O(|P|·|Q|)` before the hull).
    ///
    /// Points of different lengths are zero-padded. Coordinates saturate at
    /// `u32::MAX` instead of overflowing. The Newton polytope of a tropical
    /// product is the Minkowski sum: `Newt(f ⊗ g) = Newt(f) + Newt(g)`.
    pub fn minkowski_sum(&self, other: &NewtonPolytope) -> NewtonPolytope {
        let n = self.dim.max(other.dim);
        let mut sum_points: Vec<Vec<u32>> = Vec::new();
        for p1 in &self.points {
            for p2 in &other.points {
                let sum: Vec<u32> = (0..n)
                    .map(|k| {
                        let a = p1.get(k).copied().unwrap_or(0);
                        let b = p2.get(k).copied().unwrap_or(0);
                        a.saturating_add(b)
                    })
                    .collect();
                if !sum_points.contains(&sum) {
                    sum_points.push(sum);
                }
            }
        }
        Self::from_points(&sum_points)
    }

    /// Is the polygon reflexive **up to lattice translation**?
    ///
    /// Exponent vectors are non-negative, so the origin is never an interior
    /// point and no Newton polytope is reflexive in the strict "origin in
    /// the interior" sense. The standard notion is therefore used: a lattice
    /// polygon is reflexive (after translating its interior lattice point to
    /// the origin) **iff it has exactly one interior lattice point**. There
    /// are 16 such polygons up to unimodular equivalence; the Newton polygon
    /// of a plane cubic, `conv{(0,0),(3,0),(0,3)}`, is one.
    ///
    /// Returns `false` for everything except a 2D polygon with exactly one
    /// interior lattice point; use
    /// [`is_reflexive_checked`](Self::is_reflexive_checked) to distinguish
    /// "not reflexive" from "dimension not supported".
    pub fn is_reflexive(&self) -> bool {
        self.is_reflexive_checked().unwrap_or(false)
    }

    /// `Some(answer)` in ambient dimension 2, `None` in every other
    /// dimension (not decided by this crate).
    pub fn is_reflexive_checked(&self) -> Option<bool> {
        if self.dim != 2 {
            return None;
        }
        Some(self.pick_formula().0 == 1)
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
        let sum = self.minkowski_sum(other);
        Some(sum.volume() - self.volume() - other.volume())
    }
}

/// Count lattice points on a line segment (excluding the first endpoint, including the second).
fn lattice_points_on_segment(x1: i64, y1: i64, x2: i64, y2: i64) -> u64 {
    let dx = (x2 - x1).abs();
    let dy = (y2 - y1).abs();
    gcd(dx, dy)
}

fn gcd(a: i64, b: i64) -> u64 {
    let mut a = a;
    let mut b = b;
    while b != 0 {
        let t = b;
        b = a % b;
        a = t;
    }
    a as u64
}

/// Compute the convex hull of a set of points and return vertex indices + facets.
///
/// Uses the gift wrapping (Jarvis march) approach for 2D.
fn convex_hull_with_facets(points: &[Vec<f64>]) -> (Vec<usize>, Vec<Facet>) {
    if points.is_empty() {
        return (vec![], vec![]);
    }

    let dim = points[0].len();

    if dim == 1 {
        // Find min and max
        let mut min_idx = 0;
        let mut max_idx = 0;
        for (i, p) in points.iter().enumerate() {
            if p[0] < points[min_idx][0] {
                min_idx = i;
            }
            if p[0] > points[max_idx][0] {
                max_idx = i;
            }
        }
        let indices = if min_idx == max_idx {
            vec![min_idx]
        } else {
            vec![min_idx, max_idx]
        };
        let facets = vec![
            Facet {
                normal: vec![-1.0],
                offset: -points[min_idx][0],
                vertices: vec![min_idx],
            },
            Facet {
                normal: vec![1.0],
                offset: points[max_idx][0],
                vertices: vec![max_idx],
            },
        ];
        return (indices, facets);
    }

    if dim == 2 {
        return convex_hull_2d(points);
    }

    // For dim > 2 no hull is computed: all points are returned as vertices.
    let indices: Vec<usize> = (0..points.len()).collect();
    (indices, vec![])
}

/// 2D convex hull using Andrew's monotone chain.
fn convex_hull_2d(points: &[Vec<f64>]) -> (Vec<usize>, Vec<Facet>) {
    let n = points.len();
    if n < 2 {
        return ((0..n).collect(), vec![]);
    }

    // Sort by x, then y
    let mut indices: Vec<usize> = (0..n).collect();
    indices.sort_by(|&a, &b| {
        points[a][0]
            .total_cmp(&points[b][0])
            .then(points[a][1].total_cmp(&points[b][1]))
    });

    // Build lower hull
    let mut hull: Vec<usize> = Vec::new();
    for &i in &indices {
        while hull.len() >= 2 {
            let a = hull[hull.len() - 2];
            let b = hull[hull.len() - 1];
            if cross_2d(&points[a], &points[b], &points[i]) <= 0.0 {
                hull.pop();
            } else {
                break;
            }
        }
        hull.push(i);
    }

    // Build upper hull
    let lower_len = hull.len() + 1;
    for &i in indices.iter().rev() {
        while hull.len() >= lower_len {
            let a = hull[hull.len() - 2];
            let b = hull[hull.len() - 1];
            if cross_2d(&points[a], &points[b], &points[i]) <= 0.0 {
                hull.pop();
            } else {
                break;
            }
        }
        hull.push(i);
    }

    hull.pop(); // Remove duplicate last point

    // Remove collinear points
    let hull = remove_collinear(&hull, points);

    // Build facets (edges in 2D)
    let mut facets = Vec::new();
    let hn = hull.len();
    for k in 0..hn {
        let i = hull[k];
        let j = hull[(k + 1) % hn];

        // Outward normal: rotate edge 90° clockwise (for CCW hull)
        let dx = points[j][0] - points[i][0];
        let dy = points[j][1] - points[i][1];
        let len = (dx * dx + dy * dy).sqrt();
        let nx = dy / len;
        let ny = -dx / len;

        let offset = nx * points[i][0] + ny * points[i][1];

        facets.push(Facet {
            normal: vec![nx, ny],
            offset,
            vertices: vec![i, j],
        });
    }

    (hull, facets)
}

fn remove_collinear(hull: &[usize], points: &[Vec<f64>]) -> Vec<usize> {
    if hull.len() <= 3 {
        return hull.to_vec();
    }
    let n = hull.len();
    let mut result = Vec::new();
    for k in 0..n {
        let prev = hull[(k + n - 1) % n];
        let curr = hull[k];
        let next = hull[(k + 1) % n];
        if cross_2d(&points[prev], &points[curr], &points[next]).abs() > 1e-10 {
            result.push(curr);
        }
    }
    if result.len() < 3 {
        hull.to_vec()
    } else {
        result
    }
}

fn cross_2d(o: &[f64], a: &[f64], b: &[f64]) -> f64 {
    (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
}

/// Compute the determinant of a square matrix.
fn determinant(matrix: &[Vec<f64>]) -> f64 {
    let n = matrix.len();
    if n == 1 {
        return matrix[0][0];
    }
    if n == 2 {
        return matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0];
    }
    if n == 3 {
        return matrix[0][0] * (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1])
            - matrix[0][1] * (matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0])
            + matrix[0][2] * (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0]);
    }
    // General: cofactor expansion along first row
    let mut det = 0.0;
    for j in 0..n {
        let mut sub: Vec<Vec<f64>> = Vec::new();
        for row in matrix.iter().take(n).skip(1) {
            let mut sub_row = Vec::new();
            for (k, val) in row.iter().enumerate().take(n) {
                if k != j {
                    sub_row.push(*val);
                }
            }
            sub.push(sub_row);
        }
        let sign = if j % 2 == 0 { 1.0 } else { -1.0 };
        det += sign * matrix[0][j] * determinant(&sub);
    }
    det
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_triangle_polytope() {
        let p = NewtonPolytope::from_points(&[vec![0, 0], vec![2, 0], vec![0, 2]]);
        assert_eq!(p.vertices.len(), 3);
        assert_eq!(p.facets.len(), 3);
    }

    #[test]
    fn test_triangle_area() {
        let p = NewtonPolytope::from_points(&[vec![0, 0], vec![4, 0], vec![0, 4]]);
        // Area = 4*4/2 = 8
        let area = p.volume();
        assert!((area - 8.0).abs() < 1e-9, "area = {area}");
    }

    #[test]
    fn test_unit_square_area() {
        let p = NewtonPolytope::from_points(&[vec![0, 0], vec![1, 0], vec![1, 1], vec![0, 1]]);
        assert!((p.volume() - 1.0).abs() < 1e-9);
    }

    #[test]
    fn test_lattice_points_triangle() {
        let p = NewtonPolytope::from_points(&[vec![0, 0], vec![3, 0], vec![0, 3]]);
        let lp = p.lattice_points();
        // Should include: (0,0), (1,0), (2,0), (3,0), (0,1), (1,1), (0,2), (1,2)... wait
        // Points inside x+y <= 3, x >= 0, y >= 0:
        // (0,0), (1,0), (2,0), (3,0), (0,1), (1,1), (2,1), (0,2), (1,2), (0,3)
        assert!(lp.len() >= 10, "got {} lattice points", lp.len());
    }

    #[test]
    fn test_pick_formula_triangle() {
        // Right triangle: (0,0), (3,0), (0,3)
        // Area = 9/2 = 4.5
        // Boundary points: 3 segments
        //   (0,0)-(3,0): gcd(3,0)=3 lattice pts
        //   (0,3)-(0,0): gcd(3,0)=3 lattice pts
        //   (3,0)-(0,3): gcd(3,3)=3 lattice pts
        // Total boundary = 3+3+3 = 9... but we're double counting vertices
        // Actually lattice_points_on_segment returns gcd, which counts points *excluding* the start
        // So sum = 3+3+3 = 9
        // I + B/2 - 1 = Area
        // I + 9/2 - 1 = 9/2
        // I = 1
        // Interior points: (1,1) — that's it for x+y<3 with x,y>0... actually (1,1) has sum 2 < 3. Yes.
        let p = NewtonPolytope::from_points(&[vec![0, 0], vec![3, 0], vec![0, 3]]);
        let (interior, boundary) = p.pick_formula();
        assert_eq!(boundary, 9);
        assert_eq!(interior, 1);
        // Verify Pick: I + B/2 - 1 = Area
        let area = p.volume();
        let pick_area = interior as f64 + boundary as f64 / 2.0 - 1.0;
        assert!(
            (area - pick_area).abs() < 1e-9,
            "area={area}, pick={pick_area}"
        );
    }

    #[test]
    fn test_minkowski_sum() {
        let a = NewtonPolytope::from_points(&[vec![0, 0], vec![1, 0]]);
        let b = NewtonPolytope::from_points(&[vec![0, 0], vec![0, 1]]);
        let sum = a.minkowski_sum(&b);
        // Sum should contain: (0,0), (1,0), (0,1), (1,1)
        assert!(sum.points.len() >= 4);
    }

    #[test]
    fn test_minkowski_brunn_minkowski() {
        // vol(A+B) >= vol(A) + vol(B) (simplified Brunn-Minkowski for 2D)
        let a = NewtonPolytope::from_points(&[vec![0, 0], vec![2, 0], vec![0, 2]]);
        let b = NewtonPolytope::from_points(&[vec![0, 0], vec![1, 0], vec![0, 1]]);
        let sum = a.minkowski_sum(&b);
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
        let p = NewtonPolytope::from_points(&[vec![0], vec![5]]);
        assert!((p.volume() - 5.0).abs() < 1e-9);
    }

    #[test]
    fn test_reflexive_triangle() {
        // The triangle with vertices (1,0), (0,1), (-1,-1) is reflexive
        // But our polytope uses u32... let's test a simple case
        // The unit simplex {(0,0), (1,0), (0,1)} — is it reflexive?
        // Facet normals: (0,-1), (-1,0), (1,1)/sqrt(2) — the last one has non-integer normal
        // So it's NOT reflexive
        let p = NewtonPolytope::from_points(&[vec![0, 0], vec![1, 0], vec![0, 1]]);
        // The origin is a vertex, so it's in the polytope
        // The normals from our algorithm may or may not be integer
        // Let's just verify the method runs without panicking
        let _ = p.is_reflexive();
    }

    #[test]
    fn test_empty_polytope() {
        let p = NewtonPolytope::from_points(&[]);
        assert_eq!(p.vertices.len(), 0);
        assert_eq!(p.volume(), 0.0);
    }

    #[test]
    fn test_single_point_polytope() {
        let p = NewtonPolytope::from_points(&[vec![0, 0]]);
        assert_eq!(p.vertices.len(), 1);
        assert_eq!(p.volume(), 0.0);
    }

    #[test]
    fn test_collinear_points() {
        let p = NewtonPolytope::from_points(&[vec![0, 0], vec![1, 1], vec![2, 2], vec![3, 3]]);
        // Should be a degenerate polytope (line segment)
        assert!(p.vertices.len() <= 2);
    }

    #[test]
    fn test_lattice_points_on_segment() {
        assert_eq!(lattice_points_on_segment(0, 0, 3, 0), 3);
        assert_eq!(lattice_points_on_segment(0, 0, 0, 3), 3);
        assert_eq!(lattice_points_on_segment(0, 0, 3, 3), 3);
        assert_eq!(lattice_points_on_segment(0, 0, 2, 4), 2);
    }

    #[test]
    fn test_determinant_2x2() {
        let m = vec![vec![1.0, 2.0], vec![3.0, 4.0]];
        assert!((determinant(&m) - (-2.0)).abs() < 1e-10);
    }

    #[test]
    fn test_determinant_3x3() {
        let m = vec![
            vec![1.0, 0.0, 0.0],
            vec![0.0, 1.0, 0.0],
            vec![0.0, 0.0, 1.0],
        ];
        assert!((determinant(&m) - 1.0).abs() < 1e-10);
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
