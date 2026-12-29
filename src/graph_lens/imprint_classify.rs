//! Native point classification on the actual C18 enclosed curved shell.
//! Strict world conic membership plus outward-enclosed evaluation of
//! original unit-weight knot surfaces. No Euclidean nearest-point band.
use super::{
    slab_partial::{exact_add, exact_mul, exact_sub},
    EmbeddedImprintShell, GraphLensPointLocation,
};
use crate::{
    nurbs::{Axis, Surface},
    Point,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ImprintFootprint {
    pub center: [f64; 2],
    pub radii: [f64; 2],
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ImprintProjectionLocation {
    Inside,
    Outside,
    ExactSeam,
    Unresolved,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ImprintHeightEvidence {
    pub original_face_id: u64,
    pub shell_face_id: u64,
    pub native_uv: [[f64; 2]; 2],
    pub height_mm: [f64; 2],
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ImprintPointReport {
    pub location: GraphLensPointLocation,
    pub projection: ImprintProjectionLocation,
    /// Outward interval for dx² ry² + dy² rx² - rx² ry² (mm^4).
    /// Absent for points already outside the original source rectangle.
    pub conic_residual_mm4: Option<[f64; 2]>,
    pub lower: Option<ImprintHeightEvidence>,
    pub upper: Option<ImprintHeightEvidence>,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ImprintClassifyError {
    InvalidInput,
    InvalidCertifiedProfile,
    NumericRange,
}
type R<T> = Result<T, ImprintClassifyError>;
#[derive(Clone, Copy, Debug)]
struct I {
    lo: f64,
    hi: f64,
}
impl I {
    fn exact(x: f64) -> Self {
        Self { lo: x, hi: x }
    }
    fn checked(lo: f64, hi: f64) -> R<Self> {
        if !lo.is_finite() || !hi.is_finite() || lo > hi {
            return Err(ImprintClassifyError::NumericRange);
        }
        Ok(Self { lo, hi })
    }
    fn outward(lo: f64, hi: f64) -> R<Self> {
        Self::checked(lo.next_down(), hi.next_up())
    }
    fn singleton(self) -> bool {
        self.lo == self.hi
    }
    fn bounds(self) -> [f64; 2] {
        [self.lo, self.hi]
    }
    fn add(self, b: Self) -> R<Self> {
        if self.singleton() && b.singleton() {
            if let Some(x) = exact_add(self.lo, b.lo) {
                return Ok(Self::exact(x));
            }
        }
        Self::outward(self.lo + b.lo, self.hi + b.hi)
    }
    fn sub(self, b: Self) -> R<Self> {
        if self.singleton() && b.singleton() {
            if let Some(x) = exact_sub(self.lo, b.lo) {
                return Ok(Self::exact(x));
            }
        }
        Self::outward(self.lo - b.hi, self.hi - b.lo)
    }
    fn mul(self, b: Self) -> R<Self> {
        if self.singleton() && b.singleton() {
            if let Some(x) = exact_mul(self.lo, b.lo) {
                return Ok(Self::exact(x));
            }
        }
        let v = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        if v.iter().any(|x| !x.is_finite()) {
            return Err(ImprintClassifyError::NumericRange);
        }
        Self::outward(
            v.into_iter().fold(f64::INFINITY, f64::min),
            v.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
    fn div(self, b: Self) -> R<Self> {
        if b.lo <= 0. {
            return Err(ImprintClassifyError::NumericRange);
        }
        if self.singleton() && b.singleton() {
            let q = self.lo / b.lo;
            if exact_mul(q, b.lo) == Some(self.lo) {
                return Self::checked(q, q);
            }
        }
        let v = [
            self.lo / b.lo,
            self.lo / b.hi,
            self.hi / b.lo,
            self.hi / b.hi,
        ];
        if v.iter().any(|x| !x.is_finite()) {
            return Err(ImprintClassifyError::NumericRange);
        }
        Self::outward(
            v.into_iter().fold(f64::INFINITY, f64::min),
            v.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
    fn sq(self) -> R<Self> {
        if self.singleton() {
            return self.mul(self);
        }
        let hi = self.lo.abs().max(self.hi.abs());
        let lo = if self.lo <= 0. && self.hi >= 0. {
            0.
        } else {
            self.lo.abs().min(self.hi.abs())
        };
        Self::checked((lo * lo).next_down().max(0.), (hi * hi).next_up())
    }
    fn intersect(self, b: Self) -> Option<Self> {
        let lo = self.lo.max(b.lo);
        let hi = self.hi.min(b.hi);
        (lo <= hi).then_some(Self { lo, hi })
    }
    fn union(self, b: Self) -> Self {
        Self {
            lo: self.lo.min(b.lo),
            hi: self.hi.max(b.hi),
        }
    }
}
fn residual(f: ImprintFootprint, p: Point) -> R<I> {
    let x = I::exact(p[0]).sub(I::exact(f.center[0]))?.sq()?;
    let y = I::exact(p[1]).sub(I::exact(f.center[1]))?.sq()?;
    let rx = I::exact(f.radii[0]).sq()?;
    let ry = I::exact(f.radii[1]).sq()?;
    x.mul(ry)?.add(y.mul(rx)?)?.sub(rx.mul(ry)?)
}
fn chart(s: &Surface) -> R<[[f64; 2]; 2]> {
    let [u, v] = [s.axes().0, s.axes().1];
    if !(3..=4).contains(&u.degree())
        || !(3..=4).contains(&v.degree())
        || s.weights().iter().any(|w| *w != 1.)
    {
        return Err(ImprintClassifyError::InvalidCertifiedProfile);
    }
    let n = u.pole_count();
    let m = v.pole_count();
    let x = [s.poles()[0][0], s.poles()[n - 1][0]];
    let y = [s.poles()[0][1], s.poles()[(m - 1) * n][1]];
    if x[0] >= x[1] || y[0] >= y[1] {
        return Err(ImprintClassifyError::InvalidCertifiedProfile);
    }
    Ok([x, y])
}
fn inverse(x: f64, world: [f64; 2], native: [f64; 2]) -> R<I> {
    // Exact affine XY source chart is proved by C15/C16. These operations
    // only enclose the query's true native parameter, without refitting.
    let q = I::exact(x)
        .sub(I::exact(world[0]))?
        .div(I::exact(world[1]).sub(I::exact(world[0]))?)?;
    let uv = I::exact(native[0]).add(q.mul(I::exact(native[1]).sub(I::exact(native[0]))?)?)?;
    uv.intersect(I::checked(native[0], native[1])?)
        .ok_or(ImprintClassifyError::NumericRange)
}
fn curve(axis: &Axis, values: &[I], t: I) -> R<I> {
    // Interval de Boor in every intersected nonzero original knot span.
    // At a knot the closed intervals evaluate both adjacent polynomial
    // limits. The C15 certificate guarantees actual continuous joins.
    let p = axis.degree();
    let k = axis.knots();
    let n = axis.pole_count();
    if values.len() != n {
        return Err(ImprintClassifyError::InvalidCertifiedProfile);
    }
    let mut out: Option<I> = None;
    for span in p..n {
        if k[span] >= k[span + 1] {
            continue;
        }
        let Some(t) = t.intersect(I::checked(k[span], k[span + 1])?) else {
            continue;
        };
        let mut d = values[span - p..=span].to_vec();
        for r in 1..=p {
            for j in (r..=p).rev() {
                let i = span - p + j;
                let denominator = I::exact(k[i + p - r + 1]).sub(I::exact(k[i]))?;
                let alpha = t
                    .sub(I::exact(k[i]))?
                    .div(denominator)?
                    .intersect(I::checked(0., 1.)?)
                    .ok_or(ImprintClassifyError::NumericRange)?;
                let one = I::exact(1.)
                    .sub(alpha)?
                    .intersect(I::checked(0., 1.)?)
                    .ok_or(ImprintClassifyError::NumericRange)?;
                d[j] = d[j - 1].mul(one)?.add(d[j].mul(alpha)?)?;
            }
        }
        out = Some(out.map_or(d[p], |x| x.union(d[p])));
    }
    out.ok_or(ImprintClassifyError::NumericRange)
}
fn height(s: &Surface, uv: [I; 2]) -> R<I> {
    let [u, v] = [s.axes().0, s.axes().1];
    let n = u.pole_count();
    let mut rows = Vec::with_capacity(v.pole_count());
    for row in s.poles().chunks_exact(n) {
        let coefficients = row.iter().map(|p| I::exact(p[2])).collect::<Vec<_>>();
        rows.push(curve(u, &coefficients, uv[0])?);
    }
    curve(v, &rows, uv[1])
}
fn evidence(shell: &EmbeddedImprintShell, reversed: bool, p: Point) -> R<ImprintHeightEvidence> {
    let mut faces = shell
        .shell()
        .faces()
        .iter()
        .filter(|f| f.reversed == reversed);
    let f = faces
        .next()
        .ok_or(ImprintClassifyError::InvalidCertifiedProfile)?;
    if faces.next().is_some() {
        return Err(ImprintClassifyError::InvalidCertifiedProfile);
    }
    let source = shell
        .sources()
        .iter()
        .find(|s| s.shell_face_id == f.id)
        .ok_or(ImprintClassifyError::InvalidCertifiedProfile)?;
    let s = f.region.surface();
    let world = chart(s)?;
    let uv = [
        inverse(p[0], world[0], s.axes().0.domain())?,
        inverse(p[1], world[1], s.axes().1.domain())?,
    ];
    let h = height(s, uv)?;
    Ok(ImprintHeightEvidence {
        original_face_id: source.original_face_id,
        shell_face_id: f.id,
        native_uv: uv.map(I::bounds),
        height_mm: h.bounds(),
    })
}
fn margin(a: f64, b: f64) -> R<f64> {
    Ok(I::exact(a).sub(I::exact(b))?.lo)
}
fn near(z: f64, h: [f64; 2], tol: f64) -> R<bool> {
    let l = I::exact(z).sub(I::exact(h[0]))?;
    let u = I::exact(z).sub(I::exact(h[1]))?;
    Ok(l.lo.abs().max(l.hi.abs()).max(u.lo.abs()).max(u.hi.abs()) <= tol)
}
impl EmbeddedImprintShell {
    /// Classify the actual immutable C18 certified closed component.
    /// Projection has no tolerance expansion. Boundary means a proven
    /// vertical distance band on an actual native graph (or exactly
    /// proven conic seam), not closest Euclidean distance. A conic-sign
    /// ambiguity or threshold-overlapping height bracket is Unresolved.
    pub fn classify_point(&self, p: Point, tolerance_mm: f64) -> R<ImprintPointReport> {
        use GraphLensPointLocation as L;
        use ImprintProjectionLocation as P;
        if p.iter().any(|x| !x.is_finite())
            || !tolerance_mm.is_finite()
            || !(0.0..=0.01).contains(&tolerance_mm)
        {
            return Err(ImprintClassifyError::InvalidInput);
        }
        let s = self
            .shell()
            .faces()
            .first()
            .ok_or(ImprintClassifyError::InvalidCertifiedProfile)?
            .region
            .surface();
        let world = chart(s)?;
        let outside = |residual| ImprintPointReport {
            location: L::Outside,
            projection: P::Outside,
            conic_residual_mm4: residual,
            lower: None,
            upper: None,
        };
        if !(world[0][0]..=world[0][1]).contains(&p[0])
            || !(world[1][0]..=world[1][1]).contains(&p[1])
        {
            return Ok(outside(None));
        }
        let res = residual(self.footprint(), p)?;
        if res.lo > 0. {
            return Ok(outside(Some(res.bounds())));
        }
        let projection = if res.hi < 0. {
            P::Inside
        } else if res.lo == 0. && res.hi == 0. {
            P::ExactSeam
        } else {
            P::Unresolved
        };
        let lower = evidence(self, true, p)?;
        let upper = evidence(self, false, p)?;
        let l = lower.height_mm;
        let h = upper.height_mm;
        let z = p[2];
        if l[0] > h[1] && projection == P::Inside {
            return Err(ImprintClassifyError::NumericRange);
        }
        if projection == P::ExactSeam && (l[0] > h[1] || h[0] > l[1]) {
            return Err(ImprintClassifyError::NumericRange);
        }
        let location = if margin(l[0], z)? > tolerance_mm || margin(z, h[1])? > tolerance_mm {
            L::Outside
        } else {
            match projection {
                P::Outside => L::Outside,
                P::Unresolved => L::Unresolved,
                P::ExactSeam => {
                    if near(z, l, tolerance_mm)? && near(z, h, tolerance_mm)? {
                        L::Boundary
                    } else {
                        L::Unresolved
                    }
                }
                P::Inside => {
                    if margin(z, l[1])? > tolerance_mm && margin(h[0], z)? > tolerance_mm {
                        L::Inside
                    } else if near(z, l, tolerance_mm)? || near(z, h, tolerance_mm)? {
                        L::Boundary
                    } else {
                        L::Unresolved
                    }
                }
            }
        };
        Ok(ImprintPointReport {
            location,
            projection,
            conic_residual_mm4: Some(res.bounds()),
            lower: Some(lower),
            upper: Some(upper),
        })
    }
}
