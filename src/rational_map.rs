use crate::polynomial::TropicalPolynomial;
use serde::{Deserialize, Serialize};

/// A tropical rational map: numerator / denominator in the tropical sense.
///
/// Evaluates as `num.evaluate(p) - denom.evaluate(p)` (tropical division =
/// ordinary subtraction). Every difference of two convex piecewise-linear
/// functions with integer slopes has this form; in particular every
/// feed-forward ReLU network with integer weights computes one
/// (Zhang–Naitzat–Lim 2018). The crate does not convert networks into maps.
///
/// Convention: if the denominator is the empty polynomial it evaluates to
/// `−∞` and the map evaluates to `+∞` (or NaN if the numerator is also
/// empty) — IEEE arithmetic, no check.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TropicalRationalMap {
    /// Numerator `f` in `f ⊘ g = f − g`.
    pub numerator: TropicalPolynomial,
    /// Denominator `g` in `f ⊘ g = f − g`.
    pub denominator: TropicalPolynomial,
}

impl TropicalRationalMap {
    /// Create a new tropical rational map.
    pub fn new(numerator: TropicalPolynomial, denominator: TropicalPolynomial) -> Self {
        Self {
            numerator,
            denominator,
        }
    }

    /// Evaluate at a point: `num(point) - denom(point)`.
    pub fn evaluate(&self, point: &[f64]) -> f64 {
        self.numerator.evaluate(point) - self.denominator.evaluate(point)
    }

    /// `true` iff both numerator and denominator have total degree ≤ 1.
    ///
    /// This is a degree test on the representation, not a test that the
    /// function is affine: `max(x, 0) − 0` passes and is piecewise linear
    /// with a kink at `x = 0`.
    pub fn is_linear(&self) -> bool {
        self.numerator.degree() <= 1 && self.denominator.degree() <= 1
    }

    /// `true` iff `point` is on the corner locus of the numerator **or** of
    /// the denominator.
    ///
    /// This contains the non-differentiability locus of the map but can be
    /// larger: kinks of numerator and denominator can cancel (`f ⊘ f`).
    pub fn corner_locus(&self, point: &[f64]) -> bool {
        self.numerator.corner_locus(point) || self.denominator.corner_locus(point)
    }

    /// Symbolic composition `self ∘ inner`, i.e. the map `x ↦ self(inner(x))`.
    ///
    /// Requires `self` to be univariate (numerator and denominator have at
    /// most 1 variable); `inner` may have any number of variables. With
    /// `inner = P ⊘ Q`, `self = N ⊘ D`, `N = max_k (c_k + a_k t)`,
    /// `D = max_l (d_l + b_l t)`, `A = max a_k`, `B = max b_l`, the result is
    ///
    /// `[max_k (c_k + a_k P + (A − a_k) Q) + B·Q] ⊘ [max_l (d_l + b_l P + (B − b_l) Q) + A·Q]`,
    ///
    /// which equals `self(inner(x))` pointwise wherever `inner(x)` is finite
    /// (pinned by a sweep test). Monomial counts grow multiplicatively.
    ///
    /// Returns `None` if `self` has more than 1 variable, if either part of
    /// `self` is empty, or if an exponent overflows `u32`.
    pub fn try_compose(&self, inner: &TropicalRationalMap) -> Option<TropicalRationalMap> {
        if self.numerator.num_variables() > 1 || self.denominator.num_variables() > 1 {
            return None;
        }
        if self.numerator.is_empty() || self.denominator.is_empty() {
            return None;
        }
        let p = &inner.numerator;
        let q = &inner.denominator;
        let deg0 =
            |m: &crate::monomial::TropicalMonomial| m.exponents.first().copied().unwrap_or(0);
        let a_max = self.numerator.monomials.iter().map(deg0).max()?;
        let b_max = self.denominator.monomials.iter().map(deg0).max()?;
        // max_k (c_k + a_k P + (top - a_k) Q)
        let expand = |poly: &TropicalPolynomial, top: u32| -> Option<TropicalPolynomial> {
            let mut terms = Vec::new();
            for m in &poly.monomials {
                let a = deg0(m);
                let c = TropicalPolynomial::new(vec![crate::monomial::TropicalMonomial::constant(
                    m.coeff,
                )]);
                let t = c.try_mul(&p.try_pow(a)?)?.try_mul(&q.try_pow(top - a)?)?;
                terms.extend(t.monomials);
            }
            let mut out = TropicalPolynomial::new(terms);
            out.simplify();
            Some(out)
        };
        let num = expand(&self.numerator, a_max)?.try_mul(&q.try_pow(b_max)?)?;
        let den = expand(&self.denominator, b_max)?.try_mul(&q.try_pow(a_max)?)?;
        Some(TropicalRationalMap::new(num, den))
    }

    /// Composition `self ∘ inner` (see [`try_compose`](Self::try_compose)).
    ///
    /// Earlier releases returned `self.clone()` here, silently ignoring
    /// `inner`; that is fixed.
    ///
    /// # Panics
    ///
    /// Panics when [`try_compose`](Self::try_compose) returns `None`: `self`
    /// has more than 1 variable, has an empty numerator or denominator, or
    /// an exponent overflows `u32`.
    pub fn compose(&self, inner: &TropicalRationalMap) -> TropicalRationalMap {
        match self.try_compose(inner) {
            Some(m) => m,
            None => panic!(
                "TropicalRationalMap::compose: outer map must be univariate with non-empty parts"
            ),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::monomial::TropicalMonomial;

    #[test]
    fn test_evaluate_rational() {
        // num = max(x, 0), denom = max(y, 0)
        let num = TropicalPolynomial::new(vec![
            TropicalMonomial::new(0.0, vec![1, 0]),
            TropicalMonomial::constant(0.0),
        ]);
        let denom = TropicalPolynomial::new(vec![
            TropicalMonomial::new(0.0, vec![0, 1]),
            TropicalMonomial::constant(0.0),
        ]);
        let map = TropicalRationalMap::new(num, denom);

        // At (3, 1): num = max(3, 0) = 3, denom = max(1, 0) = 1, result = 2
        assert_eq!(map.evaluate(&[3.0, 1.0]), 2.0);
        // At (-2, -1): num = max(-2, 0) = 0, denom = max(-1, 0) = 0, result = 0
        assert_eq!(map.evaluate(&[-2.0, -1.0]), 0.0);
    }

    #[test]
    fn test_is_linear() {
        let num = TropicalPolynomial::new(vec![TropicalMonomial::new(1.0, vec![1, 0])]);
        let denom = TropicalPolynomial::new(vec![TropicalMonomial::new(0.0, vec![0, 1])]);
        let map = TropicalRationalMap::new(num, denom);
        assert!(map.is_linear());
    }

    #[test]
    fn test_is_not_linear() {
        let num = TropicalPolynomial::new(vec![TropicalMonomial::new(0.0, vec![2, 0])]);
        let denom = TropicalPolynomial::new(vec![TropicalMonomial::new(0.0, vec![0, 1])]);
        let map = TropicalRationalMap::new(num, denom);
        assert!(!map.is_linear());
    }

    #[test]
    fn test_corner_locus() {
        // num = max(x, y, 0) — has corner at (0,0)
        // denom = max(0) — constant, no corner locus
        let num = TropicalPolynomial::new(vec![
            TropicalMonomial::new(0.0, vec![1, 0]),
            TropicalMonomial::new(0.0, vec![0, 1]),
            TropicalMonomial::constant(0.0),
        ]);
        let denom = TropicalPolynomial::new(vec![TropicalMonomial::constant(0.0)]);
        let map = TropicalRationalMap::new(num, denom);

        assert!(map.corner_locus(&[0.0, 0.0]));
        assert!(!map.corner_locus(&[5.0, 3.0]));
    }

    #[test]
    fn test_rational_single_variable() {
        // num = max(x, 0), denom = max(2x, 0)
        let num = TropicalPolynomial::new(vec![
            TropicalMonomial::new(0.0, vec![1]),
            TropicalMonomial::constant(0.0),
        ]);
        let denom = TropicalPolynomial::new(vec![
            TropicalMonomial::new(0.0, vec![2]),
            TropicalMonomial::constant(0.0),
        ]);
        let map = TropicalRationalMap::new(num, denom);

        // At x=3: num=max(3,0)=3, denom=max(6,0)=6, result=-3
        assert_eq!(map.evaluate(&[3.0]), -3.0);
        // At x=-1: num=max(-1,0)=0, denom=max(-2,0)=0, result=0
        assert_eq!(map.evaluate(&[-1.0]), 0.0);
    }

    #[test]
    fn test_compose() {
        let map1 = TropicalRationalMap::new(
            TropicalPolynomial::new(vec![TropicalMonomial::new(0.0, vec![1])]),
            TropicalPolynomial::new(vec![TropicalMonomial::constant(0.0)]),
        );
        let map2 = TropicalRationalMap::new(
            TropicalPolynomial::new(vec![TropicalMonomial::new(1.0, vec![1])]),
            TropicalPolynomial::new(vec![TropicalMonomial::constant(0.0)]),
        );
        let _composed = map1.compose(&map2);
    }

    #[test]
    fn test_rational_identity() {
        // num = x, denom = 0 => f(x) = x - 0 = x
        let map = TropicalRationalMap::new(
            TropicalPolynomial::new(vec![TropicalMonomial::new(0.0, vec![1])]),
            TropicalPolynomial::new(vec![TropicalMonomial::constant(0.0)]),
        );
        assert_eq!(map.evaluate(&[5.0]), 5.0);
        assert_eq!(map.evaluate(&[-3.0]), -3.0);
    }

    #[test]
    fn test_rational_zero_map() {
        // num = 0, denom = 0 => f(x) = 0 - 0 = 0
        let map = TropicalRationalMap::new(
            TropicalPolynomial::new(vec![TropicalMonomial::constant(0.0)]),
            TropicalPolynomial::new(vec![TropicalMonomial::constant(0.0)]),
        );
        assert_eq!(map.evaluate(&[42.0]), 0.0);
        assert!(map.is_linear());
    }
}
