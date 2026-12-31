//! Bounded native high-degree tensor-boundary paired evidence. Unlike
//! general composition, one lift is selected directly from the original
//! degree-(9,2) clamped tensor boundary, and its mate is a native
//! unit-weight bilinear chart composed with an original degree 2 or 5
//! rational Bezier pcurve. Every operation in the homogeneous difference
//! bound is outward rounded. No interior or shell embedding claim follows.
use super::{PcurveError, PcurveEvidence};
use crate::{
    distance,
    nurbs::{Axis, IsoCurve, Surface},
    trim::UvCurve,
    Point,
};

type Result<T> = std::result::Result<T, PcurveError>;

#[derive(Clone, Copy)]
struct Iv {
    lo: f64,
    hi: f64,
}
impl Iv {
    fn exact(x: f64) -> Result<Self> {
        if !x.is_finite() {
            return Err(PcurveError::InvalidInput);
        }
        Ok(Self { lo: x, hi: x })
    }
    fn round(lo: f64, hi: f64) -> Result<Self> {
        let lo = lo.next_down();
        let hi = hi.next_up();
        if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
            return Err(PcurveError::InvalidInput);
        }
        Ok(Self { lo, hi })
    }
    fn add(self, b: Self) -> Result<Self> {
        Self::round(self.lo + b.lo, self.hi + b.hi)
    }
    fn sub(self, b: Self) -> Result<Self> {
        Self::round(self.lo - b.hi, self.hi - b.lo)
    }
    fn mul(self, b: Self) -> Result<Self> {
        let products = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        if products.iter().any(|x| !x.is_finite()) {
            return Err(PcurveError::InvalidInput);
        }
        Self::round(
            products.into_iter().fold(f64::INFINITY, f64::min),
            products.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
    fn div_pos(self, b: Self) -> Result<Self> {
        if b.lo <= 0. {
            return Err(PcurveError::InvalidInput);
        }
        let quotients = [
            self.lo / b.lo,
            self.lo / b.hi,
            self.hi / b.lo,
            self.hi / b.hi,
        ];
        if quotients.iter().any(|x| !x.is_finite()) {
            return Err(PcurveError::InvalidInput);
        }
        Self::round(
            quotients.into_iter().fold(f64::INFINITY, f64::min),
            quotients.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
    fn abs_upper(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
}
type H = [Iv; 4];

fn binomial(n: usize, k: usize) -> u64 {
    (0..k).fold(1_u64, |v, i| v * (n - i) as u64 / (i + 1) as u64)
}
fn bernstein_factor(m: usize, n: usize, i: usize, j: usize) -> Result<Iv> {
    // All indices bounded by 20 below; exact integer choose values/products
    // fit the binary64 significand.
    Iv::exact((binomial(m, i) * binomial(n, j)) as f64)?
        .div_pos(Iv::exact(binomial(m + n, i + j) as f64)?)
}
fn multiply(a: &[Iv], b: &[Iv]) -> Result<Vec<Iv>> {
    let (m, n) = (a.len() - 1, b.len() - 1);
    if m + n > 20 {
        return Err(PcurveError::UnsupportedDegree);
    }
    let mut q = vec![Iv::exact(0.)?; m + n + 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            q[i + j] = q[i + j].add(bernstein_factor(m, n, i, j)?.mul(*x)?.mul(*y)?)?;
        }
    }
    Ok(q)
}
fn relative(p: Point, origin: Point) -> Result<[Iv; 3]> {
    let mut q = [Iv::exact(0.)?; 3];
    for i in 0..3 {
        q[i] = Iv::exact(p[i])?.sub(Iv::exact(origin[i])?)?;
    }
    Ok(q)
}
fn weighted(p: Point, w: f64, origin: Point) -> Result<H> {
    let weight = Iv::exact(w)?;
    if weight.lo <= 0. {
        return Err(PcurveError::InvalidInput);
    }
    let mut h = [weight; 4];
    for (i, x) in relative(p, origin)?.into_iter().enumerate() {
        h[i] = x.mul(weight)?;
    }
    Ok(h)
}
fn unit_clamped(a: &Axis, d: usize) -> bool {
    a.degree() == d
        && a.pole_count() == d + 1
        && a.knots()[..=d].iter().all(|x| *x == 0.)
        && a.knots()[d + 1..].iter().all(|x| *x == 1.)
}
fn tensor_indices(s: &Surface, c: &UvCurve) -> Option<Vec<usize>> {
    let (u, v) = s.axes();
    if !unit_clamped(u, 9)
        || !unit_clamped(v, 2)
        || !unit_clamped(c.axis(), 1)
        || c.weights() != [1., 1.]
    {
        return None;
    }
    Some(match (c.poles()[0], c.poles()[1]) {
        ([0., 0.], [1., 0.]) => (0..10).collect(),
        ([1., 0.], [0., 0.]) => (0..10).rev().collect(),
        ([0., 1.], [1., 1.]) => (20..30).collect(),
        ([1., 1.], [0., 1.]) => (20..30).rev().collect(),
        ([0., 0.], [0., 1.]) => vec![0, 10, 20],
        ([0., 1.], [0., 0.]) => vec![20, 10, 0],
        ([1., 0.], [1., 1.]) => vec![9, 19, 29],
        ([1., 1.], [1., 0.]) => vec![29, 19, 9],
        _ => return None,
    })
}

/// True original boundary control points, in original pcurve direction.
/// The IsoCurve constructor normalizes positive weights; its stored
/// curve is independently checked by the same interval proof before use.
pub(crate) fn original_tensor_boundary(s: &Surface, c: &UvCurve) -> Option<IsoCurve> {
    let ix = tensor_indices(s, c)?;
    let degree = ix.len() - 1;
    let axis = Axis::new(
        degree,
        [vec![0.; degree + 1], vec![1.; degree + 1]].concat(),
    )
    .ok()?;
    IsoCurve::new(
        axis,
        ix.iter().map(|&i| s.poles()[i]).collect(),
        ix.iter().map(|&i| s.weights()[i]).collect(),
    )
    .ok()
}
fn tensor_lift(s: &Surface, c: &UvCurve, origin: Point) -> Option<Result<Vec<H>>> {
    let ix = tensor_indices(s, c)?;
    Some(
        ix.into_iter()
            .map(|i| weighted(s.poles()[i], s.weights()[i], origin))
            .collect(),
    )
}
fn bilinear_lift(s: &Surface, c: &UvCurve, origin: Point) -> Result<Vec<H>> {
    let (u, v) = s.axes();
    let degree = c.axis().degree();
    if !unit_clamped(u, 1)
        || !unit_clamped(v, 1)
        || s.weights() != [1.; 4]
        || ![2, 5].contains(&degree)
        || !unit_clamped(c.axis(), degree)
        || c.poles()
            .iter()
            .flatten()
            .any(|&x| !(0.0..=1.0).contains(&x))
    {
        return Err(PcurveError::UnsupportedDegree);
    }
    // Stored transformed corners need not satisfy an exactly affine
    // equality in binary64. Use the actual bilinear polynomial, no
    // affine snap. U,V,W contain the original rational UV numerators
    // and denominator. The four basis numerators are products of
    // U,V,W-U,W-V. Their denominator is W².
    let w = c
        .weights()
        .iter()
        .copied()
        .map(Iv::exact)
        .collect::<Result<Vec<_>>>()?;
    let mut uu = Vec::new();
    let mut vv = Vec::new();
    let mut um = Vec::new();
    let mut vm = Vec::new();
    for (&p, &w) in c.poles().iter().zip(&w) {
        if w.lo <= 0. {
            return Err(PcurveError::InvalidInput);
        }
        let x = w.mul(Iv::exact(p[0])?)?;
        let y = w.mul(Iv::exact(p[1])?)?;
        uu.push(x);
        vv.push(y);
        um.push(w.sub(x)?);
        vm.push(w.sub(y)?);
    }
    let basis = [
        multiply(&um, &vm)?,
        multiply(&uu, &vm)?,
        multiply(&um, &vv)?,
        multiply(&uu, &vv)?,
    ];
    let den = multiply(&w, &w)?;
    let mut out = Vec::with_capacity(2 * degree + 1);
    let positions = s
        .poles()
        .iter()
        .copied()
        .map(|p| relative(p, origin))
        .collect::<Result<Vec<_>>>()?;
    for (j, &wi) in den.iter().enumerate() {
        let mut p = [Iv::exact(0.)?; 4];
        p[3] = wi;
        for (row, position) in basis.iter().zip(&positions) {
            for i in 0..3 {
                p[i] = p[i].add(row[j].mul(position[i])?)?;
            }
        }
        out.push(p);
    }
    Ok(out)
}
fn lift(s: &Surface, c: &UvCurve, origin: Point) -> Result<Vec<H>> {
    tensor_lift(s, c, origin).unwrap_or_else(|| bilinear_lift(s, c, origin))
}
fn certify(
    a: &[H],
    b: &[H],
    tol: f64,
    sample: impl Fn(f64) -> Result<(Point, Point)>,
) -> Result<PcurveEvidence> {
    if !(tol.is_finite() && tol > 0. && tol <= 0.01) {
        return Err(PcurveError::InvalidInput);
    }
    let (m, n) = (a.len() - 1, b.len() - 1);
    if m + n > 20 {
        return Err(PcurveError::UnsupportedDegree);
    }
    let mut num = vec![[Iv::exact(0.)?; 3]; m + n + 1];
    let mut den = vec![Iv::exact(0.)?; m + n + 1];
    for (i, a) in a.iter().enumerate() {
        for (j, b) in b.iter().enumerate() {
            let w = bernstein_factor(m, n, i, j)?;
            den[i + j] = den[i + j].add(w.mul(a[3])?.mul(b[3])?)?;
            for k in 0..3 {
                num[i + j][k] = num[i + j][k].add(w.mul(a[k].mul(b[3])?.sub(b[k].mul(a[3])?)?)?)?;
            }
        }
    }
    let (mut bound, mut margin, mut dmin) = (0.0_f64, 0.0_f64, f64::INFINITY);
    for (p, w) in num.iter().zip(den) {
        if w.lo <= 0. {
            return Err(PcurveError::InvalidInput);
        }
        dmin = dmin.min(w.lo);
        let (mut l1, mut width) = (Iv::exact(0.)?, Iv::exact(0.)?);
        for x in p {
            l1 = l1.add(Iv::exact(x.abs_upper())?)?;
            width = width.add(Iv::exact(x.hi)?.sub(Iv::exact(x.lo)?)?)?;
        }
        bound = bound.max(l1.div_pos(w)?.hi);
        let wl = Iv::exact(w.lo)?;
        let dw = Iv::exact(w.hi)?.sub(wl)?;
        margin = margin.max(
            width
                .div_pos(wl)?
                .add(l1.mul(dw)?.div_pos(wl.mul(wl)?)?)?
                .hi,
        );
    }
    let mut sampled = 0.0_f64;
    const STATIONS: usize = 17;
    for i in 0..STATIONS {
        let (p, q) = sample(i as f64 / (STATIONS - 1) as f64)?;
        let gap = distance(p, q);
        if !gap.is_finite() {
            return Err(PcurveError::InvalidInput);
        }
        sampled = sampled.max(gap);
    }
    // The mathematical bound already covers actual stored homogeneous
    // source geometry. Include the independently observed evaluator
    // discrepancy as additional reporting allowance, not as the proof.
    if sampled > bound {
        let higher = sampled.next_up();
        margin = Iv::exact(margin)?
            .add(Iv::exact(higher)?.sub(Iv::exact(bound)?)?)?
            .hi;
        bound = higher;
    }
    if bound > tol {
        return Err(PcurveError::Tolerance {
            lift_gap_bound_mm: bound,
            max_sample_gap_mm: sampled,
            target_mm: tol,
        });
    }
    Ok(PcurveEvidence {
        lift_gap_bound_mm: bound,
        max_sample_gap_mm: sampled,
        denominator_lower_bound: dmin,
        floating_margin_mm: margin,
        stations: STATIONS,
    })
}
fn point(s: &Surface, c: &UvCurve, t: f64) -> Result<Point> {
    let uv = c.jet(t)?[0];
    Ok(s.jet_ordered(uv[0], uv[1], 0)?[0][0])
}
/// Revalidate actual paired source lifts. At least one must be the full
/// supported high-order tensor boundary, irrespective of its face/edge ID.
pub(crate) fn validate_tensor_boundary_pair(
    a: &Surface,
    b: &Surface,
    ca: &UvCurve,
    cb: &UvCurve,
    tol: f64,
) -> Result<PcurveEvidence> {
    if tensor_indices(a, ca).is_some() == tensor_indices(b, cb).is_some() {
        return Err(PcurveError::UnsupportedDegree);
    }
    let origin = a.poles()[0];
    let h = lift(a, ca, origin)?;
    let g = lift(b, cb, origin)?;
    certify(&h, &g, tol, |t| Ok((point(a, ca, t)?, point(b, cb, t)?)))
}
/// Independently validate the STEP shared curve against an original
/// high-order boundary or its bounded bilinear mate. The reader separately
/// requires the high tensor boundary to exist on at least one side.
pub(crate) fn validate_tensor_step_edge(
    s: &Surface,
    c: &UvCurve,
    edge: &IsoCurve,
    tol: f64,
) -> Result<PcurveEvidence> {
    let d = edge.axis().degree();
    if ![2, 9].contains(&d) || !unit_clamped(edge.axis(), d) {
        return Err(PcurveError::UnsupportedDegree);
    }
    let origin = s.poles()[0];
    let h = lift(s, c, origin)?;
    let g = edge
        .poles()
        .iter()
        .copied()
        .zip(edge.weights().iter().copied())
        .map(|(p, w)| weighted(p, w, origin))
        .collect::<Result<Vec<_>>>()?;
    certify(&h, &g, tol, |t| {
        Ok((point(s, c, t)?, edge.jet_ordered(t, 0)?[0]))
    })
}
