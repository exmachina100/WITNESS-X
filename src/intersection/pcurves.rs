//! Continuous paired native UV curve construction with conservative whole
//! interval lift agreement on admitted rational Bezier cells. The bound
//! compares the two source lifts, not a proof of global intersection
//! topology or a Hausdorff bound to every true intersection component.
use super::{LoopTraceReport, LoopTraceStatus};
use crate::{
    bernstein_pullback::compose_bezier_homogeneous,
    distance, norm,
    nurbs::{Axis, Surface},
    refine::restrict_surface,
    trim::UvCurve,
    Error,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PcurveOptions {
    pub tolerance_mm: f64,
    pub max_segments: usize,
    pub max_subdivision_depth: usize,
}
impl Default for PcurveOptions {
    fn default() -> Self {
        Self {
            tolerance_mm: 0.01,
            max_segments: 8192,
            max_subdivision_depth: 8,
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PcurveEvidence {
    /// Positive-denominator Bernstein hull bound over the entire common
    /// normalized parameter interval, with an outward floating margin.
    pub lift_gap_bound_mm: f64,
    pub max_sample_gap_mm: f64,
    pub denominator_lower_bound: f64,
    pub floating_margin_mm: f64,
    pub stations: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub struct PairedPcurveSegment {
    pub a: UvCurve,
    pub b: UvCurve,
    pub evidence: PcurveEvidence,
}
#[derive(Clone, Debug, PartialEq)]
pub struct PairedPcurveLoop {
    pub segments: Vec<PairedPcurveSegment>,
    pub max_lift_gap_bound_mm: f64,
    pub max_sample_gap_mm: f64,
    /// Explicit periodic endpoint selection (original last to first)
    /// measured on both original source surfaces.
    pub closure_adjustment_mm: f64,
    pub normalized_closure_adjustment: f64,
    /// Maximum normalized UV first-derivative gap at consecutive joins.
    pub max_join_derivative_gap: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum PcurveError {
    InvalidInput,
    UnsupportedCell {
        side: usize,
    },
    UnsupportedDegree,
    Geometry(Error),
    Tolerance {
        lift_gap_bound_mm: f64,
        max_sample_gap_mm: f64,
        target_mm: f64,
    },
    Closure {
        world_gap_mm: f64,
        normalized_gap: f64,
    },
    SourceMismatch {
        station: usize,
        gap_mm: f64,
    },
    Budget {
        limit: usize,
    },
    DiscontinuousOutput,
    JoinDerivative {
        gap: f64,
        target: f64,
    },
}
impl From<Error> for PcurveError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
fn frac([a, b]: [f64; 2], f: f64) -> f64 {
    if f == 0. {
        a
    } else if f == 1. {
        b
    } else {
        a + (b - a) * f
    }
}
fn lift(s: &Surface, c: &UvCurve, f: f64) -> Result<[f64; 3], PcurveError> {
    let uv = c.jet(frac(c.axis().domain(), f))?[0];
    Ok(s.jet_ordered(uv[0], uv[1], 0)?[0][0])
}
fn valid_tolerance(t: f64) -> bool {
    t.is_finite() && 0. < t && t <= 0.01
}

// Exact affine restriction into one original native Bezier support cell,
// followed by canonical homogeneous substitution of the native UV path.
// Positive rational weights and Bezier control hull ensure the entire
// parameter curve remains inside this cell, not merely sampled points.
/// Homogeneous Bernstein poles of the lifted path, relative to `origin`.
pub(crate) fn pullback(
    s: &Surface,
    c: &UvCurve,
    side: usize,
    origin: [f64; 3],
) -> Result<Vec<[f64; 4]>, PcurveError> {
    if !(1..=3).contains(&c.axis().degree()) || c.poles().len() != c.axis().degree() + 1 {
        return Err(PcurveError::UnsupportedDegree);
    }
    let axes = [s.axes().0, s.axes().1];
    if axes.iter().any(|a| a.degree() > 6) {
        return Err(PcurveError::UnsupportedDegree);
    }
    let mut cell_bounds = [[0.; 2]; 2];
    for (i, axis) in axes.iter().enumerate() {
        let min = c.poles().iter().map(|p| p[i]).fold(f64::INFINITY, f64::min);
        let max = c
            .poles()
            .iter()
            .map(|p| p[i])
            .fold(-f64::INFINITY, f64::max);
        cell_bounds[i] = axis
            .knots()
            .windows(2)
            .find(|w| w[0] < w[1] && w[0] <= min && max <= w[1])
            .map(|w| [w[0], w[1]])
            .ok_or(PcurveError::UnsupportedCell { side })?;
    }
    let cell = restrict_surface(s, cell_bounds)?;
    if [cell.axes().0, cell.axes().1]
        .iter()
        .any(|a| a.pole_count() != a.degree() + 1)
    {
        return Err(PcurveError::UnsupportedCell { side });
    }
    let normalized = c
        .poles()
        .iter()
        .map(|p| {
            std::array::from_fn(|i| {
                (p[i] - cell_bounds[i][0]) / (cell_bounds[i][1] - cell_bounds[i][0])
            })
        })
        .collect::<Vec<_>>();
    let mut h = compose_bezier_homogeneous(&cell, &normalized, c.weights(), [0.; 2], origin)?;
    let max = h.iter().map(|p| p[3]).fold(0., f64::max);
    if !max.is_finite() || max <= 0. {
        return Err(PcurveError::Geometry(Error::Singular));
    }
    for p in &mut h {
        for x in p {
            *x /= max;
        }
    }
    Ok(h)
}

/// Outward-rounded IEEE 754 closed interval `[lo, hi]` with finite endpoints.
#[derive(Clone, Copy, Debug)]
struct Iv {
    lo: f64,
    hi: f64,
}

impl Iv {
    #[inline(always)]
    fn checked(lo: f64, hi: f64) -> Result<Self, PcurveError> {
        if !lo.is_finite() || !hi.is_finite() || lo > hi {
            return Err(PcurveError::Geometry(Error::Singular));
        }
        Ok(Self { lo, hi })
    }
    #[inline(always)]
    fn exact(x: f64) -> Result<Self, PcurveError> {
        Self::checked(x, x)
    }
    #[inline(always)]
    fn from_u128(v: u128) -> Self {
        let x = v as f64;
        if x as u128 == v {
            Self { lo: x, hi: x }
        } else {
            Self {
                lo: x.next_down(),
                hi: x.next_up(),
            }
        }
    }
    #[inline(always)]
    fn sub_f64(a: f64, b: f64) -> Result<Self, PcurveError> {
        let d = a - b;
        Self::checked(d.next_down(), d.next_up())
    }
    #[inline(always)]
    fn add(self, b: Self) -> Result<Self, PcurveError> {
        Self::checked((self.lo + b.lo).next_down(), (self.hi + b.hi).next_up())
    }
    #[inline(always)]
    fn sub(self, b: Self) -> Result<Self, PcurveError> {
        Self::checked((self.lo - b.hi).next_down(), (self.hi - b.lo).next_up())
    }
    #[inline(always)]
    fn mul(self, b: Self) -> Result<Self, PcurveError> {
        if self.lo == 0.0 && self.hi == 0.0 || b.lo == 0.0 && b.hi == 0.0 {
            return Ok(Self { lo: 0.0, hi: 0.0 });
        }
        let p0 = self.lo * b.lo;
        let p1 = self.lo * b.hi;
        let p2 = self.hi * b.lo;
        let p3 = self.hi * b.hi;
        let lo = p0.min(p1).min(p2).min(p3).next_down();
        let hi = p0.max(p1).max(p2).max(p3).next_up();
        Self::checked(lo, hi)
    }
    #[inline(always)]
    fn div_pos(self, b: Self) -> Result<Self, PcurveError> {
        if !b.lo.is_finite() || b.lo <= 0.0 || !b.hi.is_finite() {
            return Err(PcurveError::Geometry(Error::Singular));
        }
        let q0 = self.lo / b.lo;
        let q1 = self.lo / b.hi;
        let q2 = self.hi / b.lo;
        let q3 = self.hi / b.hi;
        let lo = q0.min(q1).min(q2).min(q3).next_down();
        let hi = q0.max(q1).max(q2).max(q3).next_up();
        Self::checked(lo, hi)
    }
    #[inline(always)]
    fn abs_max(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
    #[inline(always)]
    fn mid(self) -> f64 {
        0.5 * (self.lo + self.hi)
    }
    #[inline(always)]
    fn norm3_hi(v: [Self; 3]) -> f64 {
        let [x, y, z] = v.map(Self::abs_max);
        let s = (((x * x).next_up() + (y * y).next_up()).next_up() + (z * z).next_up()).next_up();
        s.sqrt().next_up()
    }
}

/// Exact `u128` binomial row `C(n, 0..=n)` converted outward to `Iv` (exact for `n <= 128`).
fn choose_row_iv(n: usize) -> Vec<Iv> {
    let mut row = Vec::with_capacity(n + 1);
    let mut val = 1_u128;
    row.push(Iv { lo: 1.0, hi: 1.0 });
    for k in 1..=n {
        val = val * (n - k + 1) as u128 / k as u128;
        row.push(Iv::from_u128(val));
    }
    row
}

#[derive(Clone)]
struct Bernstein1Iv {
    deg: usize,
    coeffs: Vec<Iv>,
}

impl Bernstein1Iv {
    fn scalar(v: Iv) -> Self {
        Self {
            deg: 0,
            coeffs: vec![v],
        }
    }
    fn multiply(&self, b: &Self) -> Result<Self, PcurveError> {
        let deg = self.deg + b.deg;
        let zero = Iv { lo: 0.0, hi: 0.0 };
        let mut coeffs = vec![zero; deg + 1];
        let ca_row = choose_row_iv(self.deg);
        let cb_row = choose_row_iv(b.deg);
        let cd_row = choose_row_iv(deg);
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a.lo == 0.0 && a.hi == 0.0 {
                continue;
            }
            let a_ca = a.mul(ca_row[i])?;
            for (j, &bc) in b.coeffs.iter().enumerate() {
                if bc.lo == 0.0 && bc.hi == 0.0 {
                    continue;
                }
                let term = a_ca.mul(bc.mul(cb_row[j])?)?;
                coeffs[i + j] = coeffs[i + j].add(term)?;
            }
        }
        for (c, &cd) in coeffs.iter_mut().zip(&cd_row) {
            *c = c.div_pos(cd)?;
        }
        Ok(Self { deg, coeffs })
    }
}

fn insert_h_iv(
    knots: &[f64],
    degree: usize,
    points: &[[Iv; 4]],
    t: f64,
) -> Result<Vec<[Iv; 4]>, PcurveError> {
    let span = knots.partition_point(|k| *k <= t).saturating_sub(1);
    let multiplicity = knots.iter().filter(|&&k| k == t).count();
    let one = Iv::exact(1.0)?;
    let mut out = Vec::with_capacity(points.len() + 1);
    for i in 0..=points.len() {
        let pt = if i <= span.saturating_sub(degree) {
            points[i]
        } else if i > span.saturating_sub(multiplicity) {
            points[i - 1]
        } else {
            let num = Iv::sub_f64(t, knots[i])?;
            let den = Iv::sub_f64(knots[i + degree], knots[i])?;
            let a = num.div_pos(den)?;
            if a.lo < -1e-12 || a.hi > 1.0 + 1e-12 {
                return Err(PcurveError::Geometry(Error::Singular));
            }
            let a = Iv::checked(a.lo.max(0.0), a.hi.min(1.0))?;
            let om = one.sub(a)?;
            let mut q = [Iv { lo: 0.0, hi: 0.0 }; 4];
            for k in 0..4 {
                q[k] = om.mul(points[i - 1][k])?.add(a.mul(points[i][k])?)?;
            }
            q
        };
        out.push(pt);
    }
    Ok(out)
}

fn restrict_line_iv(
    knots: &[f64],
    degree: usize,
    points: &[[Iv; 4]],
    lo: f64,
    hi: f64,
) -> Result<(Vec<f64>, Vec<[Iv; 4]>), PcurveError> {
    let mut ks = knots.to_vec();
    let mut pts = points.to_vec();
    let a = ks[degree];
    let b = ks[ks.len() - degree - 1];
    if lo > a {
        let m = ks.iter().filter(|&&k| k == lo).count();
        for _ in m..degree {
            pts = insert_h_iv(&ks, degree, &pts, lo)?;
            let pos = ks.partition_point(|&x| x <= lo);
            ks.insert(pos, lo);
        }
        let first = ks.partition_point(|&x| x < lo);
        let last = ks.partition_point(|&x| x <= lo);
        let left_poles = last - degree;
        let offset = left_poles - 1;
        let mut rk = vec![lo];
        rk.extend_from_slice(&ks[first..]);
        ks = rk;
        pts = pts[offset..].to_vec();
    }
    if hi < b {
        let m = ks.iter().filter(|&&k| k == hi).count();
        for _ in m..degree {
            pts = insert_h_iv(&ks, degree, &pts, hi)?;
            let pos = ks.partition_point(|&x| x <= hi);
            ks.insert(pos, hi);
        }
        let last = ks.partition_point(|&x| x <= hi);
        let left_poles = last - degree;
        let mut lk = ks[..last].to_vec();
        lk.push(hi);
        ks = lk;
        pts = pts[..left_poles].to_vec();
    }
    if pts.len() != degree + 1 {
        return Err(PcurveError::Geometry(Error::ConstraintViolation));
    }
    Ok((ks, pts))
}

fn restrict_surface_local_iv(
    s: &Surface,
    bounds: [[f64; 2]; 2],
    origin: [f64; 3],
) -> Result<Vec<[Iv; 4]>, PcurveError> {
    let (u_ax, v_ax) = s.axes();
    let (p, q) = (u_ax.degree(), v_ax.degree());
    let (nu, nv) = (u_ax.pole_count(), v_ax.pole_count());
    let mut grid = Vec::with_capacity(nu * nv);
    for (pole, &w_raw) in s.poles().iter().zip(s.weights()) {
        if !w_raw.is_finite() || w_raw <= 0.0 || pole.iter().any(|x| !x.is_finite()) {
            return Err(PcurveError::Geometry(Error::Singular));
        }
        let w = Iv::exact(w_raw)?;
        grid.push([
            Iv::sub_f64(pole[0], origin[0])?.mul(w)?,
            Iv::sub_f64(pole[1], origin[1])?.mul(w)?,
            Iv::sub_f64(pole[2], origin[2])?.mul(w)?,
            w,
        ]);
    }
    let u_dom = u_ax.domain();
    let v_dom = v_ax.domain();
    if nu == p + 1
        && nv == q + 1
        && bounds[0][0] == u_dom[0]
        && bounds[0][1] == u_dom[1]
        && bounds[1][0] == v_dom[0]
        && bounds[1][1] == v_dom[1]
    {
        return Ok(grid);
    }

    // Restrict along U for each V row.
    let mut u_restricted = Vec::with_capacity((p + 1) * nv);
    for j in 0..nv {
        let row = &grid[j * nu..(j + 1) * nu];
        let (_, r_row) = restrict_line_iv(u_ax.knots(), p, row, bounds[0][0], bounds[0][1])?;
        u_restricted.extend_from_slice(&r_row);
    }
    // Restrict along V for each U column.
    let mut cell = vec![[Iv { lo: 0.0, hi: 0.0 }; 4]; (p + 1) * (q + 1)];
    for i in 0..=p {
        let col: Vec<[Iv; 4]> = (0..nv).map(|j| u_restricted[j * (p + 1) + i]).collect();
        let (_, r_col) = restrict_line_iv(v_ax.knots(), q, &col, bounds[1][0], bounds[1][1])?;
        for j in 0..=q {
            cell[j * (p + 1) + i] = r_col[j];
        }
    }
    Ok(cell)
}

/// Outward-certified local-frame homogeneous Bernstein pullback of `s(c(t)) - origin`.
fn pullback_interval(
    s: &Surface,
    c: &UvCurve,
    side: usize,
    origin: [f64; 3],
) -> Result<Vec<[Iv; 4]>, PcurveError> {
    if !(1..=3).contains(&c.axis().degree()) || c.poles().len() != c.axis().degree() + 1 {
        return Err(PcurveError::UnsupportedDegree);
    }
    let axes = [s.axes().0, s.axes().1];
    if axes.iter().any(|a| a.degree() > 6) {
        return Err(PcurveError::UnsupportedDegree);
    }
    let mut cell_bounds = [[0.; 2]; 2];
    for (i, axis) in axes.iter().enumerate() {
        let min = c.poles().iter().map(|p| p[i]).fold(f64::INFINITY, f64::min);
        let max = c
            .poles()
            .iter()
            .map(|p| p[i])
            .fold(-f64::INFINITY, f64::max);
        cell_bounds[i] = axis
            .knots()
            .windows(2)
            .find(|w| w[0] < w[1] && w[0] <= min && max <= w[1])
            .map(|w| [w[0], w[1]])
            .ok_or(PcurveError::UnsupportedCell { side })?;
    }
    let cell = restrict_surface_local_iv(s, cell_bounds, origin)?;
    let p = axes[0].degree();
    let q = axes[1].degree();
    let d = c.poles().len() - 1;
    let u_degree = d * (p + q);
    if u_degree > 36 {
        return Err(PcurveError::Geometry(Error::InvalidInput));
    }

    let one = Iv::exact(1.0)?;
    let build_coord = |k: usize| -> Result<(Bernstein1Iv, Bernstein1Iv), PcurveError> {
        let du = Iv::sub_f64(cell_bounds[k][1], cell_bounds[k][0])?;
        let mut num = Vec::with_capacity(d + 1);
        let mut comp = Vec::with_capacity(d + 1);
        for (pt, &w_raw) in c.poles().iter().zip(c.weights()) {
            if !w_raw.is_finite() || w_raw <= 0.0 || !pt[k].is_finite() {
                return Err(PcurveError::Geometry(Error::InvalidInput));
            }
            let w = Iv::exact(w_raw)?;
            let x = Iv::sub_f64(pt[k], cell_bounds[k][0])?.div_pos(du)?;
            num.push(x.mul(w)?);
            comp.push(one.sub(x)?.mul(w)?);
        }
        Ok((
            Bernstein1Iv {
                deg: d,
                coeffs: num,
            },
            Bernstein1Iv {
                deg: d,
                coeffs: comp,
            },
        ))
    };
    let build_basis =
        |n: usize, a: &Bernstein1Iv, ac: &Bernstein1Iv| -> Result<Vec<Bernstein1Iv>, PcurveError> {
            let mut a_pow = Vec::with_capacity(n + 1);
            let mut ac_pow = Vec::with_capacity(n + 1);
            a_pow.push(Bernstein1Iv::scalar(Iv { lo: 1.0, hi: 1.0 }));
            ac_pow.push(Bernstein1Iv::scalar(Iv { lo: 1.0, hi: 1.0 }));
            for i in 1..=n {
                a_pow.push(a_pow[i - 1].multiply(a)?);
                ac_pow.push(ac_pow[i - 1].multiply(ac)?);
            }
            let c_row = choose_row_iv(n);
            let mut out = Vec::with_capacity(n + 1);
            for i in 0..=n {
                let mut val = a_pow[i].multiply(&ac_pow[n - i])?;
                let k = c_row[i];
                for c in &mut val.coeffs {
                    *c = c.mul(k)?;
                }
                out.push(val);
            }
            Ok(out)
        };

    let (a_num, a_comp) = build_coord(0)?;
    let (b_num, b_comp) = build_coord(1)?;
    let u_basis = build_basis(p, &a_num, &a_comp)?;
    let v_basis = build_basis(q, &b_num, &b_comp)?;

    let zero = Iv { lo: 0.0, hi: 0.0 };
    let mut homogeneous = vec![[zero; 4]; u_degree + 1];
    for (j, vb) in v_basis.iter().enumerate() {
        for (i, ub) in u_basis.iter().enumerate() {
            let prod = ub.multiply(vb)?;
            let pole_h = cell[j * (p + 1) + i];
            for (h, &c_iv) in homogeneous.iter_mut().zip(&prod.coeffs) {
                if c_iv.lo == 0.0 && c_iv.hi == 0.0 {
                    continue;
                }
                for k in 0..4 {
                    h[k] = h[k].add(c_iv.mul(pole_h[k])?)?;
                }
            }
        }
    }
    let max_w = homogeneous.iter().map(|h| h[3].hi).fold(0.0_f64, f64::max);
    if !max_w.is_finite() || max_w <= 0.0 {
        return Err(PcurveError::Geometry(Error::Singular));
    }
    let scale_w = Iv::exact(max_w)?;
    for h in &mut homogeneous {
        for x in h.iter_mut() {
            *x = x.div_pos(scale_w)?;
        }
        if h[3].lo <= 0.0 {
            return Err(PcurveError::Geometry(Error::Singular));
        }
    }
    Ok(homogeneous)
}

/// Validate two native positive-weight rational Bezier UV paths over
/// their respective (possibly different) native domains with a shared
/// normalized parameter. For admitted single source knot cells, compute
/// outward-certified local-frame homogeneous Bernstein lift enclosures
/// A=(Xa,Wa), B=(Xb,Wb) relative to a common reference point near the curve.
/// Their difference is rational (Xa*Wb-Xb*Wa)/(Wa*Wb); the outward-rounded
/// maximum norm of its positive-weight Euclidean interval coefficients
/// bounds every station in real arithmetic without world-scale drift.
pub fn validate_paired_pcurves(
    a: &Surface,
    b: &Surface,
    ca: &UvCurve,
    cb: &UvCurve,
    tolerance_mm: f64,
) -> Result<PcurveEvidence, PcurveError> {
    if !valid_tolerance(tolerance_mm) {
        return Err(PcurveError::InvalidInput);
    }
    let origin = lift(a, ca, 0.)?;
    let h = pullback_interval(a, ca, 0, origin)?;
    let g = pullback_interval(b, cb, 1, origin)?;
    let m = h.len() - 1;
    let n = g.len() - 1;
    let zero = Iv { lo: 0.0, hi: 0.0 };
    let mut num = vec![[zero; 3]; m + n + 1];
    let mut den = vec![zero; m + n + 1];
    let cm_row = choose_row_iv(m);
    let cn_row = choose_row_iv(n);
    let cd_row = choose_row_iv(m + n);
    for (i, x) in h.iter().enumerate() {
        let ci = cm_row[i];
        let xw = x[3];
        for (j, y) in g.iter().enumerate() {
            let cij = ci.mul(cn_row[j])?;
            let yw = y[3];
            den[i + j] = den[i + j].add(cij.mul(xw.mul(yw)?)?)?;
            for k in 0..3 {
                let diff = x[k].mul(yw)?.sub(y[k].mul(xw)?)?;
                num[i + j][k] = num[i + j][k].add(cij.mul(diff)?)?;
            }
        }
    }
    for (r, &cd) in cd_row.iter().enumerate() {
        den[r] = den[r].div_pos(cd)?;
        for nk in &mut num[r] {
            *nk = nk.div_pos(cd)?;
        }
    }
    let dmin = den.iter().map(|d| d.lo).fold(f64::INFINITY, f64::min);
    if !dmin.is_finite() || dmin <= 0.0 {
        return Err(PcurveError::Geometry(Error::Singular));
    }
    let mut bound = 0.0_f64;
    let mut mid_hull = 0.0_f64;
    for (p, &w) in num.iter().zip(&den) {
        let q = [p[0].div_pos(w)?, p[1].div_pos(w)?, p[2].div_pos(w)?];
        bound = bound.max(Iv::norm3_hi(q));
        mid_hull = mid_hull.max(norm(q.map(Iv::mid)));
    }
    if !bound.is_finite() || !mid_hull.is_finite() {
        return Err(PcurveError::Geometry(Error::ConstraintViolation));
    }
    let mut sample = 0.0_f64;
    const STATIONS: usize = 17;
    for i in 0..STATIONS {
        let f = i as f64 / (STATIONS - 1) as f64;
        sample = sample.max(distance(lift(a, ca, f)?, lift(b, cb, f)?));
    }
    // Independent original-surface `lift` evaluates in world coordinates, which
    // can introduce a few ULPs of evaluation rounding noise relative to the tight
    // local-frame interval bound. Fail closed if the sample disagrees beyond that
    // evaluation ULP allowance or if either bound or sample exceeds `tolerance_mm`.
    let world_scale = a
        .poles()
        .iter()
        .chain(b.poles())
        .flatten()
        .map(|x| x.abs())
        .fold(1.0_f64, f64::max);
    let eval_ulp = (32.0 * f64::EPSILON * world_scale).next_up();
    if !sample.is_finite()
        || sample > (bound + eval_ulp).next_up()
        || bound > tolerance_mm
        || sample > tolerance_mm
    {
        return Err(PcurveError::Tolerance {
            lift_gap_bound_mm: bound.max(sample),
            max_sample_gap_mm: sample,
            target_mm: tolerance_mm,
        });
    }
    let reported_bound = bound.max(sample);
    let margin = (reported_bound - mid_hull).max(0.0);
    Ok(PcurveEvidence {
        lift_gap_bound_mm: reported_bound,
        max_sample_gap_mm: sample,
        denominator_lower_bound: dmin,
        floating_margin_mm: margin,
        stations: STATIONS,
    })
}

fn validate_or_split(
    a: &Surface,
    b: &Surface,
    ca: UvCurve,
    cb: UvCurve,
    opts: PcurveOptions,
    depth: usize,
    out: &mut Vec<PairedPcurveSegment>,
) -> Result<(), PcurveError> {
    if out.len() >= opts.max_segments {
        return Err(PcurveError::Budget {
            limit: opts.max_segments,
        });
    }
    match validate_paired_pcurves(a, b, &ca, &cb, opts.tolerance_mm) {
        Ok(evidence) => {
            out.push(PairedPcurveSegment {
                a: ca,
                b: cb,
                evidence,
            });
            Ok(())
        }
        Err(e) => {
            if depth >= opts.max_subdivision_depth {
                return Err(e);
            }
            let retry = match e {
                PcurveError::UnsupportedCell { .. } => true,
                PcurveError::Tolerance {
                    max_sample_gap_mm, ..
                } => max_sample_gap_mm <= opts.tolerance_mm,
                _ => false,
            };
            if !retry {
                return Err(e);
            }
            let (al, ar) = ca.split_bezier(frac(ca.axis().domain(), 0.5))?;
            let (bl, br) = cb.split_bezier(frac(cb.axis().domain(), 0.5))?;
            validate_or_split(a, b, al, bl, opts, depth + 1, out)?;
            validate_or_split(a, b, ar, br, opts, depth + 1, out)
        }
    }
}

/// Construct shared-parameter, continuous native cubic UV Bezier spans
/// from a previously validated regular closed loop. The normalized 4D
/// tangent uses the reported parameter chord length as Hermite scale.
/// Periodic endpoint selection is explicit, measured on both original
/// surfaces and bounded by the preceding numerical closure tolerance.
/// Every returned pair must pass the whole-interval lift bound. No
/// approximate unvalidated fallback, source mutation, or B-rep topology.
pub fn construct_paired_closed_pcurves(
    a: &Surface,
    b: &Surface,
    trace: &LoopTraceReport,
    opts: PcurveOptions,
) -> Result<PairedPcurveLoop, PcurveError> {
    if trace.status != LoopTraceStatus::Closed
        || trace.samples.len() < 4
        || !valid_tolerance(opts.tolerance_mm)
        || !(1..=16384).contains(&opts.max_segments)
        || opts.max_subdivision_depth > 12
    {
        return Err(PcurveError::InvalidInput);
    }
    if trace.samples.len().saturating_sub(1) > opts.max_segments {
        return Err(PcurveError::Budget {
            limit: opts.max_segments,
        });
    }
    let domains = [
        a.axes().0.domain(),
        a.axes().1.domain(),
        b.axes().0.domain(),
        b.axes().1.domain(),
    ];
    let widths = domains.map(|d| d[1] - d[0]);
    let mut p = Vec::with_capacity(trace.samples.len());
    let mut tangent = Vec::with_capacity(trace.samples.len());
    for (i, s) in trace.samples.iter().enumerate() {
        let uv = [
            s.sample.a_uv[0],
            s.sample.a_uv[1],
            s.sample.b_uv[0],
            s.sample.b_uv[1],
        ];
        if uv
            .iter()
            .zip(domains)
            .any(|(&x, d)| !x.is_finite() || !(d[0]..=d[1]).contains(&x))
            || s.tangent_uv.iter().any(|x| !x.is_finite())
            || (s.tangent_uv.iter().map(|x| x * x).sum::<f64>() - 1.).abs() > 1e-7
        {
            return Err(PcurveError::InvalidInput);
        }
        let pa = a.jet_ordered(uv[0], uv[1], 0)?[0][0];
        let pb = b.jet_ordered(uv[2], uv[3], 0)?[0][0];
        let gap = distance(pa, pb)
            .max(distance(pa, s.sample.xyz_a))
            .max(distance(pb, s.sample.xyz_b));
        if gap > 1e-8 || !gap.is_finite() {
            return Err(PcurveError::SourceMismatch {
                station: i,
                gap_mm: gap,
            });
        }
        p.push(uv);
        tangent.push(std::array::from_fn::<_, 4, _>(|k| {
            s.tangent_uv[k] * widths[k]
        }));
    }
    let last = p.len() - 1;
    let start_a = a.jet_ordered(p[0][0], p[0][1], 0)?[0][0];
    let end_a = a.jet_ordered(p[last][0], p[last][1], 0)?[0][0];
    let start_b = b.jet_ordered(p[0][2], p[0][3], 0)?[0][0];
    let end_b = b.jet_ordered(p[last][2], p[last][3], 0)?[0][0];
    let closure = distance(start_a, end_a).max(distance(start_b, end_b));
    let normalized = (0..4)
        .map(|k| ((p[0][k] - p[last][k]) / widths[k]).powi(2))
        .sum::<f64>()
        .sqrt();
    if closure > 1e-8 || normalized > 1e-7 {
        return Err(PcurveError::Closure {
            world_gap_mm: closure,
            normalized_gap: normalized,
        });
    }
    // Exact periodic endpoint equality is an explicit construction choice
    // after checking the measured original closure tolerances.
    p[last] = p[0];
    tangent[last] = tangent[0];
    let mut segments = Vec::new();
    for i in 0..last {
        let t0 = trace.samples[i].accumulated_parameter_length;
        let t1 = trace.samples[i + 1].accumulated_parameter_length;
        let dt = t1 - t0;
        if !dt.is_finite() || dt <= 1e-12 {
            return Err(PcurveError::InvalidInput);
        }
        let poles = [
            p[i],
            std::array::from_fn(|k| p[i][k] + dt * tangent[i][k] / 3.),
            std::array::from_fn(|k| p[i + 1][k] - dt * tangent[i + 1][k] / 3.),
            p[i + 1],
        ];
        let axis = Axis::new(3, [vec![t0; 4], vec![t1; 4]].concat())?;
        let ca = UvCurve::new(
            axis.clone(),
            poles.iter().map(|x| [x[0], x[1]]).collect(),
            vec![1.; 4],
        )?;
        let cb = UvCurve::new(
            axis,
            poles.iter().map(|x| [x[2], x[3]]).collect(),
            vec![1.; 4],
        )?;
        validate_or_split(a, b, ca, cb, opts, 0, &mut segments)?;
    }
    let n = segments.len();
    if n == 0 {
        return Err(PcurveError::InvalidInput);
    }
    let mut max_join_derivative_gap = 0.0_f64;
    for i in 0..n {
        let next = &segments[(i + 1) % n];
        let current = &segments[i];
        if current.a.poles().last() != next.a.poles().first()
            || current.b.poles().last() != next.b.poles().first()
        {
            return Err(PcurveError::DiscontinuousOutput);
        }
        for (side, (end, start)) in [(&current.a, &next.a), (&current.b, &next.b)]
            .into_iter()
            .enumerate()
        {
            let d = end.jet(end.axis().domain()[1])?[1];
            let e = start.jet(start.axis().domain()[0])?[1];
            let gap =
                ((d[0] - e[0]) / widths[2 * side]).hypot((d[1] - e[1]) / widths[2 * side + 1]);
            if !gap.is_finite() || gap > 1e-7 {
                return Err(PcurveError::JoinDerivative { gap, target: 1e-7 });
            }
            max_join_derivative_gap = max_join_derivative_gap.max(gap);
        }
    }
    let max_lift_gap_bound_mm = segments
        .iter()
        .map(|x| x.evidence.lift_gap_bound_mm)
        .fold(0., f64::max);
    let max_sample_gap_mm = segments
        .iter()
        .map(|x| x.evidence.max_sample_gap_mm)
        .fold(0., f64::max);
    Ok(PairedPcurveLoop {
        segments,
        max_lift_gap_bound_mm,
        max_sample_gap_mm,
        closure_adjustment_mm: closure,
        normalized_closure_adjustment: normalized,
        max_join_derivative_gap,
    })
}
