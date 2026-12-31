//! Bounded interval SSI proof for exact affine positive-weight one-span
//! degree-(1,1) charts. Proves separation or root existence and uniqueness
//! for every value of a chosen native gauge over a caller-supplied box.
//! No claim is made outside that box, about curved trims or singular curves.
use super::TraceAxis;
use crate::{nurbs::Surface, Error};

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum AffineSsiProof {
    Separated {
        world_gap_lower_mm: f64,
    },
    /// Both endpoints enclose exact paired native parameters; along the
    /// gauge interval the root is affine, hence one complete local segment.
    UniqueTransverseTube {
        gauge: TraceAxis,
        gauge_interval: [f64; 2],
        endpoints: [[[f64; 2]; 4]; 2],
        contraction_upper: f64,
    },
    /// A zero may exist, but this box/gauge lacks an interior proof.
    Unresolved,
}
type R<T> = Result<T, Error>;
#[derive(Clone, Copy)]
struct I {
    lo: f64,
    hi: f64,
}
impl I {
    const ZERO: Self = Self { lo: 0., hi: 0. };
    fn new(lo: f64, hi: f64) -> R<Self> {
        if lo.is_finite() && hi.is_finite() && lo <= hi {
            Ok(Self { lo, hi })
        } else {
            Err(Error::Singular)
        }
    }
    fn p(x: f64) -> R<Self> {
        Self::new(x, x)
    }
    fn out(lo: f64, hi: f64) -> R<Self> {
        Self::new(lo.next_down(), hi.next_up())
    }
    fn zero(self) -> bool {
        self.lo == 0. && self.hi == 0.
    }
    fn add(self, b: Self) -> R<Self> {
        if self.zero() {
            Ok(b)
        } else if b.zero() {
            Ok(self)
        } else {
            Self::out(self.lo + b.lo, self.hi + b.hi)
        }
    }
    fn neg(self) -> Self {
        Self {
            lo: -self.hi,
            hi: -self.lo,
        }
    }
    fn sub(self, b: Self) -> R<Self> {
        if self.lo == self.hi && b.lo == b.hi && self.lo == b.lo {
            Ok(Self::ZERO)
        } else {
            self.add(b.neg())
        }
    }
    fn mul(self, b: Self) -> R<Self> {
        if self.zero() || b.zero() {
            return Ok(Self::ZERO);
        }
        let q = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        Self::out(
            q.into_iter().fold(f64::INFINITY, f64::min),
            q.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
    fn div_pos(self, b: Self) -> R<Self> {
        if b.lo <= 0. {
            Err(Error::Singular)
        } else {
            self.mul(Self::out(1. / b.hi, 1. / b.lo)?)
        }
    }
    fn mid(self) -> f64 {
        self.lo + (self.hi - self.lo) * 0.5
    }
    fn abs_upper(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
    fn abs_lower(self) -> f64 {
        if self.lo <= 0. && self.hi >= 0. {
            0.
        } else {
            self.lo.abs().min(self.hi.abs())
        }
    }
    fn range(self) -> [f64; 2] {
        [self.lo, self.hi]
    }
}
fn dot(a: [I; 3], b: [I; 3]) -> R<I> {
    a[0].mul(b[0])?.add(a[1].mul(b[1])?)?.add(a[2].mul(b[2])?)
}
fn two_sum(a: f64, b: f64) -> Option<(f64, f64)> {
    // Error-free TwoSum under IEEE nearest rounding, with finite intermediate
    // checks. Equality of high and low parts proves exact sum equality.
    let s = a + b;
    let v = s - a;
    let e = (a - (s - v)) + (b - v);
    [s, v, e].iter().all(|x| x.is_finite()).then_some((s, e))
}
struct Chart {
    p: [I; 3],
    d: [[I; 3]; 2],
    origin: [f64; 2],
}
fn chart(s: &Surface) -> R<Chart> {
    let axes = [s.axes().0, s.axes().1];
    let p = s.poles();
    let w = s.weights();
    if axes.iter().any(|x| x.degree() != 1 || x.pole_count() != 2)
        || p.len() != 4
        || w.len() != 4
        || w[0] <= 0.
        || w.iter().any(|&x| x != w[0])
    {
        return Err(Error::InvalidInput);
    }
    for k in 0..3 {
        let a = two_sum(p[0][k], p[3][k]);
        let b = two_sum(p[1][k], p[2][k]);
        if a.is_none() || a != b {
            return Err(Error::InvalidInput);
        }
    }
    let mut d = [[I::ZERO; 3]; 2];
    for (j, ax) in axes.iter().enumerate() {
        let [lo, hi] = ax.domain();
        let width = I::p(hi)?.sub(I::p(lo)?)?;
        for k in 0..3 {
            d[j][k] = I::p(p[j + 1][k])?.sub(I::p(p[0][k])?)?.div_pos(width)?;
        }
    }
    let mut regular = false;
    for k in 0..3 {
        let i = (k + 1) % 3;
        let j = (k + 2) % 3;
        if d[0][i]
            .mul(d[1][j])?
            .sub(d[0][j].mul(d[1][i])?)?
            .abs_lower()
            > 0.
        {
            regular = true;
        }
    }
    if !regular {
        return Err(Error::InvalidInput);
    }
    Ok(Chart {
        p: [I::p(p[0][0])?, I::p(p[0][1])?, I::p(p[0][2])?],
        d,
        origin: axes.map(|x| x.domain()[0]),
    })
}
fn inverse(m: [[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let mut a: [[f64; 6]; 3] = std::array::from_fn(|r| {
        std::array::from_fn(|c| {
            if c < 3 {
                m[r][c]
            } else {
                f64::from(c - 3 == r)
            }
        })
    });
    for c in 0..3 {
        let p = (c..3).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        a.swap(c, p);
        let v = a[c][c];
        if !v.is_finite() || v == 0. {
            return None;
        }
        for x in &mut a[c] {
            *x /= v;
        }
        let row = a[c];
        for (r, t) in a.iter_mut().enumerate() {
            if r != c {
                let q = t[c];
                for j in 0..6 {
                    t[j] -= q * row[j];
                }
            }
        }
    }
    a.iter()
        .flatten()
        .all(|x| x.is_finite())
        .then(|| std::array::from_fn(|r| std::array::from_fn(|c| a[r][c + 3])))
}
/// Each native range is ordered [low, high], in AU, AV, BU, BV order. For a
/// certified tube the free-root interval is strictly inside this box;
/// boundary-only, rank-deficient or ill-conditioned cases remain unresolved.
pub fn certify_affine_ssi_box(
    a: &Surface,
    b: &Surface,
    bounds: [[f64; 2]; 4],
    gauge: TraceAxis,
) -> R<AffineSsiProof> {
    let axes = [a.axes().0, a.axes().1, b.axes().0, b.axes().1];
    let mut box_i = [I::ZERO; 4];
    for (k, axis) in axes.iter().enumerate() {
        let [lo, hi] = axis.domain();
        if bounds[k][0] < lo || bounds[k][1] > hi || bounds[k][0] >= bounds[k][1] {
            return Err(Error::InvalidInput);
        }
        box_i[k] = I::new(bounds[k][0], bounds[k][1])?;
    }
    let ca = chart(a)?;
    let cb = chart(b)?;
    let cols = [ca.d[0], ca.d[1], cb.d[0].map(I::neg), cb.d[1].map(I::neg)];
    let origins = [ca.origin[0], ca.origin[1], cb.origin[0], cb.origin[1]];
    let f = |x: [I; 4]| -> R<[I; 3]> {
        let mut q = [I::ZERO; 3];
        for (k, v) in q.iter_mut().enumerate() {
            *v = ca.p[k].sub(cb.p[k])?;
            for j in 0..4 {
                *v = v.add(cols[j][k].mul(x[j].sub(I::p(origins[j])?)?)?)?;
            }
        }
        Ok(q)
    };
    let sep = f(box_i)?.into_iter().map(I::abs_lower).fold(0., f64::max);
    if sep > 0. {
        return Ok(AffineSsiProof::Separated {
            world_gap_lower_mm: sep,
        });
    }
    let g = gauge.index();
    let fv: Vec<_> = (0..4).filter(|&k| k != g).collect();
    let free = [fv[0], fv[1], fv[2]];
    let mid = std::array::from_fn(|r| std::array::from_fn(|c| cols[free[c]][r].mid()));
    let Some(inv) = inverse(mid) else {
        return Ok(AffineSsiProof::Unresolved);
    };
    let mut pre = [[I::ZERO; 3]; 3];
    let mut rem = [[I::ZERO; 3]; 3];
    let mut rho = 0_f64;
    for r in 0..3 {
        for c in 0..3 {
            pre[r][c] = I::p(inv[r][c])?;
        }
        let mut row = 0.;
        for (c, &k) in free.iter().enumerate() {
            rem[r][c] = I::p(f64::from(r == c))?.sub(dot(pre[r], cols[k])?)?;
            row = (row + rem[r][c].abs_upper()).next_up();
        }
        rho = rho.max(row);
    }
    if rho >= 1. || !rho.is_finite() {
        return Ok(AffineSsiProof::Unresolved);
    }
    // Apply the preconditioner to the affine coefficients before evaluating
    // the varying gauge. This preserves cancellation of correlated gauge
    // coordinates (e.g. a tilted line changing both world X and Z).
    let base = [
        ca.p[0].sub(cb.p[0])?,
        ca.p[1].sub(cb.p[1])?,
        ca.p[2].sub(cb.p[2])?,
    ];
    let mut pre_base = [I::ZERO; 3];
    let mut pre_cols = [[I::ZERO; 4]; 3];
    for r in 0..3 {
        pre_base[r] = dot(pre[r], base)?;
        for (j, col) in cols.iter().enumerate() {
            pre_cols[r][j] = dot(pre[r], *col)?;
        }
    }
    let center = free.map(|k| box_i[k].mid());
    let kraw = |g_range: I| -> R<Option<[[f64; 2]; 4]>> {
        let mut x = box_i;
        x[g] = g_range;
        for (m, &k) in free.iter().enumerate() {
            x[k] = I::p(center[m])?;
        }
        let mut output = x.map(I::range);
        for (r, &k) in free.iter().enumerate() {
            let mut af = pre_base[r];
            for j in 0..4 {
                af = af.add(pre_cols[r][j].mul(x[j].sub(I::p(origins[j])?)?)?)?;
            }
            let mut v = I::p(center[r])?.sub(af)?;
            for (c, &j) in free.iter().enumerate() {
                v = v.add(rem[r][c].mul(box_i[j].sub(I::p(center[c])?)?)?)?;
            }
            if !(box_i[k].lo < v.lo && v.hi < box_i[k].hi) {
                return Ok(None);
            }
            output[k] = v.range();
        }
        Ok(Some(output))
    };
    if kraw(box_i[g])?.is_none() {
        return Ok(AffineSsiProof::Unresolved);
    }
    let Some(p) = kraw(I::p(box_i[g].lo)?)? else {
        return Ok(AffineSsiProof::Unresolved);
    };
    let Some(q) = kraw(I::p(box_i[g].hi)?)? else {
        return Ok(AffineSsiProof::Unresolved);
    };
    Ok(AffineSsiProof::UniqueTransverseTube {
        gauge,
        gauge_interval: bounds[g],
        endpoints: [p, q],
        contraction_upper: rho,
    })
}
