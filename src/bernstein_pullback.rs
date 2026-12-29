//! Shared exact homogeneous Bernstein pullback for native rational cells.
//! Mathematical equality in real arithmetic; bounded floating-point work.
use crate::{nurbs::Surface, Error, Point};

#[derive(Clone)]
struct Bernstein {
    u: usize,
    v: usize,
    coefficients: Vec<f64>,
}
pub(crate) fn choose(n: usize, k: usize) -> f64 {
    (0..k).fold(1.0, |x, j| x * (n - j) as f64 / (j + 1) as f64)
}
impl Bernstein {
    fn scalar(value: f64) -> Self {
        Self {
            u: 0,
            v: 0,
            coefficients: vec![value],
        }
    }
    fn multiply(&self, b: &Self) -> Self {
        let u = self.u + b.u;
        let v = self.v + b.v;
        let mut coefficients = vec![0.; (u + 1) * (v + 1)];
        for j in 0..=self.v {
            for i in 0..=self.u {
                let a = self.coefficients[j * (self.u + 1) + i];
                for l in 0..=b.v {
                    let fv = choose(self.v, j) * choose(b.v, l) / choose(v, j + l);
                    for k in 0..=b.u {
                        let fu = choose(self.u, i) * choose(b.u, k) / choose(u, i + k);
                        coefficients[(j + l) * (u + 1) + i + k] +=
                            a * b.coefficients[l * (b.u + 1) + k] * fu * fv;
                    }
                }
            }
        }
        Self { u, v, coefficients }
    }
    fn pow(&self, n: usize) -> Self {
        (0..n).fold(Self::scalar(1.), |a, _| a.multiply(self))
    }
}

/// Construct homogeneous numerator for a normalized support coordinate and
/// its complement. For a rational pcurve, numerator and complement are
/// both multiplied by the common pcurve denominator; hence the composed
/// surface numerator naturally includes a common W^(p+q) factor.
fn coordinate(
    points: &[[f64; 2]],
    weights: &[f64],
    k: usize,
    offset: f64,
) -> (Bernstein, Bernstein) {
    let v = usize::from(offset != 0.);
    let u = points.len() - 1;
    let mut numerator = vec![];
    let mut complement = vec![];
    for row in 0..=v {
        for (p, w) in points.iter().zip(weights) {
            let x = p[k] + row as f64 * offset;
            numerator.push(x * w);
            complement.push((1. - x) * w);
        }
    }
    (
        Bernstein {
            u,
            v,
            coefficients: numerator,
        },
        Bernstein {
            u,
            v,
            coefficients: complement,
        },
    )
}
fn basis(n: usize, numerator: &Bernstein, complement: &Bernstein) -> Vec<Bernstein> {
    (0..=n)
        .map(|i| {
            let mut value = numerator.pow(i).multiply(&complement.pow(n - i));
            let k = choose(n, i);
            for c in &mut value.coefficients {
                *c *= k;
            }
            value
        })
        .collect()
}

/// Compose the rational Bezier support with a bounded rational UV curve
/// and optional linear transverse offset. UV polynomial coordinates are
/// normalized to the source cell. Returned homogeneous XYZ is relative
/// to the supplied common origin; the denominator is unchanged.
pub(crate) fn compose_bezier_homogeneous(
    cell: &Surface,
    normalized: &[[f64; 2]],
    weights: &[f64],
    offset: [f64; 2],
    origin: Point,
) -> Result<Vec<[f64; 4]>, Error> {
    let p = cell.axes().0.degree();
    let q = cell.axes().1.degree();
    if normalized.len() < 2
        || normalized.len() != weights.len()
        || cell.axes().0.pole_count() != p + 1
        || cell.axes().1.pole_count() != q + 1
        || normalized.iter().flatten().any(|x| !x.is_finite())
        || weights.iter().any(|x| !x.is_finite() || *x <= 0.)
        || offset.iter().chain(&origin).any(|x| !x.is_finite())
    {
        return Err(Error::InvalidInput);
    }
    let d = normalized.len() - 1;
    let u_degree = d * (p + q);
    let v_degree = usize::from(offset[0] != 0.) * p + usize::from(offset[1] != 0.) * q;
    if u_degree > 36 || v_degree > 12 {
        return Err(Error::InvalidInput);
    }
    let (a, ac) = coordinate(normalized, weights, 0, offset[0]);
    let (b, bc) = coordinate(normalized, weights, 1, offset[1]);
    let u_basis = basis(p, &a, &ac);
    let v_basis = basis(q, &b, &bc);
    let mut homogeneous = vec![[0.; 4]; (u_degree + 1) * (v_degree + 1)];
    for (j, v) in v_basis.iter().enumerate() {
        for (i, u) in u_basis.iter().enumerate() {
            let x = u.multiply(v);
            let index = j * (p + 1) + i;
            let w = cell.weights()[index];
            let pole = cell.poles()[index];
            for (h, c) in homogeneous.iter_mut().zip(&x.coefficients) {
                let factor = c * w;
                for k in 0..3 {
                    h[k] += factor * (pole[k] - origin[k]);
                }
                h[3] += factor;
            }
        }
    }
    if homogeneous
        .iter()
        .any(|h| h.iter().any(|x| !x.is_finite()) || h[3] <= 0.)
    {
        return Err(Error::ConstraintViolation);
    }
    Ok(homogeneous)
}
