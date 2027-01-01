//! Bounded homogeneous knot-cell proof for separable rational graph charts.
//! Original weights vary along V only. Projection X(u) is polynomial;
//! Y(v) is positive rational. Z may be any bounded stored control net.
//! Exact dyadic XY/weight extraction, outward Z intervals, strict
//! per-cell projected derivative sign and physical height slope bounds.
use crate::nurbs::{Axis, IsoCurve, Surface};
use crate::Point;

const MAX_CELLS: usize = 64;
const MAX_DEGREE: usize = 8;
const MAX_POLES: usize = 24;
const LIMIT: f64 = 1e6;

fn normal(x: f64) -> bool {
    x.is_finite() && (x == 0. || x.abs() >= 1e-200)
}
fn add(a: f64, b: f64) -> Option<f64> {
    let c = a + b;
    let p = c - a;
    ([a, b, c].iter().all(|x| normal(*x)) && (a - (c - p)) + (b - p) == 0.).then_some(c)
}
fn sub(a: f64, b: f64) -> Option<f64> {
    add(a, -b)
}
fn mul(a: f64, b: f64) -> Option<f64> {
    let c = a * b;
    ([a, b, c].iter().all(|x| normal(*x))
        && (a == 0. || b == 0. || c != 0.)
        && a.mul_add(b, -c) == 0.)
        .then_some(c)
}
fn div(a: f64, b: f64) -> Option<f64> {
    let q = a / b;
    (b != 0.
        && [a, b, q].iter().all(|x| normal(*x))
        && (a == 0. || q != 0.)
        && q.mul_add(b, -a) == 0.)
        .then_some(q)
}
#[derive(Clone, Copy)]
struct Interval {
    lo: f64,
    hi: f64,
}
impl Interval {
    fn exact(x: f64) -> Self {
        Self { lo: x, hi: x }
    }
    fn product(a: f64, b: f64) -> Self {
        if let Some(q) = mul(a, b) {
            Self::exact(q)
        } else {
            let q = a * b;
            Self {
                lo: q.next_down(),
                hi: q.next_up(),
            }
        }
    }
    fn add(self, b: Self) -> Self {
        Self {
            lo: (self.lo + b.lo).next_down(),
            hi: (self.hi + b.hi).next_up(),
        }
    }
    fn sub(self, b: Self) -> Self {
        Self {
            lo: (self.lo - b.hi).next_down(),
            hi: (self.hi - b.lo).next_up(),
        }
    }
    fn scale(self, a: f64) -> Self {
        if a == 0. {
            return Self::exact(0.);
        }
        if a > 0. {
            Self {
                lo: (self.lo * a).next_down(),
                hi: (self.hi * a).next_up(),
            }
        } else {
            Self {
                lo: (self.hi * a).next_down(),
                hi: (self.lo * a).next_up(),
            }
        }
    }
    fn abs(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
    fn finite(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite() && self.lo <= self.hi
    }
}
#[derive(Clone, Copy)]
struct H {
    x: f64,
    y: f64,
    z: Interval,
    w: f64,
}
impl H {
    fn new(p: Point, w: f64) -> Option<Self> {
        Some(Self {
            x: mul(p[0], w)?,
            y: mul(p[1], w)?,
            z: Interval::product(p[2], w),
            w,
        })
    }
    fn blend(a: Self, b: Self, t: f64) -> Option<Self> {
        let s = sub(1., t)?;
        Some(Self {
            x: add(mul(a.x, s)?, mul(b.x, t)?)?,
            y: add(mul(a.y, s)?, mul(b.y, t)?)?,
            z: a.z.scale(s).add(b.z.scale(t)),
            w: add(mul(a.w, s)?, mul(b.w, t)?)?,
        })
    }
}
struct AxisCells {
    degree: usize,
    knots: Vec<f64>,
    breaks: Vec<f64>,
}
impl AxisCells {
    fn new(a: &Axis) -> Option<Self> {
        let p = a.degree();
        let n = a.pole_count();
        let d = a.domain();
        if !(1..=MAX_DEGREE).contains(&p)
            || n > MAX_POLES
            || !(1e-6..=LIMIT).contains(&(d[1] - d[0]))
            || a.knots()[..=p].iter().any(|x| *x != d[0])
            || a.knots()[n..].iter().any(|x| *x != d[1])
            || a.knots().iter().any(|t| !normal(*t) || t.abs() > LIMIT)
        {
            return None;
        }
        let mut breaks = vec![d[0]];
        let knots = a.knots().to_vec();
        let mut i = p + 1;
        while i < n {
            let t = knots[i];
            if !(d[0] < t && t < d[1]) {
                return None;
            }
            let mut j = i + 1;
            while j < n && knots[j] == t {
                j += 1;
            }
            // Original at least C1 at interior knots; extraction adds knots,
            // but native optical derivatives always use the original surface.
            if j - i >= p || breaks.last().is_none_or(|b| t - *b < 1e-6) {
                return None;
            }
            breaks.push(t);
            i = j;
        }
        if d[1] - *breaks.last()? < 1e-6 {
            return None;
        }
        breaks.push(d[1]);
        Some(Self {
            degree: p,
            knots,
            breaks,
        })
    }
    fn count(&self) -> usize {
        self.knots.len() - self.degree - 1
    }
    fn cells(&self) -> usize {
        self.breaks.len() - 1
    }
}
/// Exact homogeneous Boehm single insertion on one tensor control line;
/// Z height is outward bounded through arithmetic rather than rounded as
/// a false exact extraction. Positive knot coefficients preserve weights.
fn insert_line(line: &[H], knots: &[f64], p: usize, k: usize, m: usize, t: f64) -> Option<Vec<H>> {
    let mut q = Vec::with_capacity(line.len() + 1);
    for i in 0..=line.len() {
        let h = if i <= k - p {
            line[i]
        } else if i > k - m {
            line[i - 1]
        } else {
            let denominator = sub(knots[i + p], knots[i])?;
            let a = div(sub(t, knots[i])?, denominator)?;
            if !(0. ..=1.).contains(&a) {
                return None;
            }
            H::blend(line[i - 1], line[i], a)?
        };
        if !h.z.finite() || h.w <= 0. || !h.w.is_finite() {
            return None;
        }
        q.push(h);
    }
    Some(q)
}
struct Net {
    u: AxisCells,
    v: AxisCells,
    poles: Vec<H>,
}
impl Net {
    fn extract_axis(&mut self, u: bool) -> Option<()> {
        let breaks = if u {
            self.u.breaks.clone()
        } else {
            self.v.breaks.clone()
        };
        for &t in &breaks[1..breaks.len() - 1] {
            loop {
                let axis = if u { &self.u } else { &self.v };
                let p = axis.degree;
                let m = axis.knots.iter().filter(|x| **x == t).count();
                if m == p {
                    break;
                }
                if m == 0 || m > p {
                    return None;
                }
                let k = axis.knots.iter().rposition(|x| *x == t)?;
                let nu = self.u.count();
                let nv = self.v.count();
                let next = if u {
                    let mut out = Vec::with_capacity((nu + 1) * nv);
                    for row in self.poles.chunks(nu) {
                        out.extend(insert_line(row, &axis.knots, p, k, m, t)?);
                    }
                    out
                } else {
                    let mut out = vec![self.poles[0]; nu * (nv + 1)];
                    for i in 0..nu {
                        let line = (0..nv).map(|j| self.poles[j * nu + i]).collect::<Vec<_>>();
                        for (j, h) in insert_line(&line, &axis.knots, p, k, m, t)?
                            .into_iter()
                            .enumerate()
                        {
                            out[j * nu + i] = h;
                        }
                    }
                    out
                };
                self.poles = next;
                if u {
                    self.u.knots.insert(k + 1, t);
                } else {
                    self.v.knots.insert(k + 1, t);
                }
            }
        }
        Some(())
    }
}
fn choose(n: usize, k: usize) -> usize {
    let k = k.min(n - k);
    (0..k).fold(1, |a, i| a * (n - i) / (i + 1))
}
/// Rational Bezier derivative numerator pair identity:
/// sum(i<j) (j-i)(A_j w_i-A_i w_j) B_i^q B_j^q/[t(1-t)].
/// Pair factors are positive Bernstein factors of degree 2q-2.
/// Positive coefficients certify strict projected Y derivative sign;
/// Z derivative numerator has the same denominator W², so Y's lower
/// coefficient bound divides Z's upper to bound physical dz/dy.
fn cell_slopes(cell: &[H], pu: usize, pv: usize, sign: [f64; 2]) -> Option<([f64; 2], [f64; 2])> {
    let nu = pu + 1;
    let nv = pv + 1;
    let x = (0..nu)
        .map(|i| div(cell[i].x, cell[i].w))
        .collect::<Option<Vec<_>>>()?;
    let w = (0..nv).map(|j| cell[j * nu].w).collect::<Vec<_>>();
    let y = (0..nv).map(|j| cell[j * nu].y).collect::<Vec<_>>();
    let minw = w.iter().copied().fold(f64::INFINITY, f64::min);
    let mut min_dx = f64::INFINITY;
    for a in x.windows(2) {
        let diff = sub(a[1], a[0])? * sign[0];
        if diff <= 0. {
            return None;
        }
        min_dx = min_dx.min((diff * pu as f64).next_down());
    }
    let mut zu = 0.0_f64;
    for j in 0..nv {
        for i in 0..nu {
            let h = cell[j * nu + i];
            // Exact cell-level separable projection and weight certificate.
            if h.w != w[j] || h.y != y[j] || mul(x[i], w[j])? != h.x {
                return None;
            }
            if i + 1 < nu {
                zu = zu.max(cell[j * nu + i + 1].z.sub(h.z).abs());
            }
        }
    }
    let slope_u = (((zu * pu as f64).next_up() / minw).next_up() / min_dx).next_up();
    let n = 2 * pv - 2;
    let mut y_coeff = vec![0.0_f64; n + 1];
    let mut z_coeff = vec![0.0_f64; n + 1];
    for i in 0..pv {
        for j in i + 1..=pv {
            let index = i + j - 1;
            let numerator = ((j - i) * choose(pv, i) * choose(pv, j)) as f64;
            let denominator = choose(n, index) as f64;
            let factor_lo = (numerator / denominator).next_down();
            let factor_hi = (numerator / denominator).next_up();
            let dy = Interval::product(y[j], w[i])
                .sub(Interval::product(y[i], w[j]))
                .scale(sign[1]);
            if dy.lo <= 0. || !dy.finite() {
                return None;
            }
            y_coeff[index] = (y_coeff[index] + (dy.lo * factor_lo).next_down()).next_down();
            let mut dz = 0.0_f64;
            for k in 0..nu {
                let z = cell[j * nu + k]
                    .z
                    .scale(w[i])
                    .sub(cell[i * nu + k].z.scale(w[j]));
                dz = dz.max(z.abs());
            }
            z_coeff[index] = (z_coeff[index] + (dz * factor_hi).next_up()).next_up();
        }
    }
    let lo = y_coeff.into_iter().fold(f64::INFINITY, f64::min);
    let hi = z_coeff.into_iter().fold(0., f64::max);
    let slope_v = (hi / lo).next_up();
    if !(lo > 0. && minw > 0. && min_dx > 0.) || !slope_u.is_finite() || !slope_v.is_finite() {
        return None;
    }
    // Lower physical projected derivative per local normalized knot cell.
    // A global normalized domain derivative is at least this lower bound
    // since every cell's native domain is no larger than the full axis.
    let maxw = w.iter().copied().fold(0., f64::max);
    let min_dy = (lo / (maxw * maxw).next_up()).next_down();
    if !min_dy.is_finite() || min_dy <= 0. {
        return None;
    }
    Some(([slope_u, slope_v], [min_dx, min_dy]))
}
pub(super) struct RationalChart {
    pub xy: [[f64; 2]; 2],
    pub domain: [[f64; 2]; 2],
    pub slope: [f64; 2],
    pub min_speed: [f64; 2],
    pub cells: usize,
    // Original native boundary curves; no generated cell UV replaces
    // the true surface parameters, and every hit is evaluated on source.
    curves: [IsoCurve; 2],
}
pub(super) fn certify_rational_chart(s: &Surface) -> Option<RationalChart> {
    let (u, v) = s.axes();
    let u_cells = AxisCells::new(u)?;
    let v_cells = AxisCells::new(v)?;
    let cells = u_cells.cells().checked_mul(v_cells.cells())?;
    if cells > MAX_CELLS {
        return None;
    }
    let nu = u.pole_count();
    let nv = v.pole_count();
    let p = s.poles();
    let w = s.weights();
    let xy = [[p[0][0], p[nu - 1][0]], [p[0][1], p[(nv - 1) * nu][1]]];
    let mut sign = [0.; 2];
    for k in 0..2 {
        let extent = sub(xy[k][1], xy[k][0])?;
        if !(1e-6..=LIMIT).contains(&extent.abs()) {
            return None;
        }
        sign[k] = extent.signum();
    }
    let mut h = Vec::with_capacity(p.len());
    for (j, row) in p.chunks(nu).enumerate() {
        for (i, &pt) in row.iter().enumerate() {
            let weight = w[j * nu + i];
            if pt.iter().any(|x| !normal(*x) || x.abs() > LIMIT)
                || !(1e-6..=1.).contains(&weight)
                || pt[0] != p[i][0]
                || pt[1] != p[j * nu][1]
                || weight != w[j * nu]
            {
                return None;
            }
            h.push(H::new(pt, weight)?);
        }
    }
    let mut net = Net {
        u: u_cells,
        v: v_cells,
        poles: h,
    };
    net.extract_axis(true)?;
    net.extract_axis(false)?;
    let pu = net.u.degree;
    let pv = net.v.degree;
    let nr = net.u.count();
    if nr != net.u.cells() * pu + 1 || net.v.count() != net.v.cells() * pv + 1 {
        return None;
    }
    let mut slope = [0.0_f64; 2];
    let mut min_speed = [f64::INFINITY; 2];
    for cv in 0..net.v.cells() {
        for cu in 0..net.u.cells() {
            let mut cell = Vec::with_capacity((pu + 1) * (pv + 1));
            for j in 0..=pv {
                let k = (cv * pv + j) * nr + cu * pu;
                cell.extend_from_slice(&net.poles[k..k + pu + 1]);
            }
            let (b, speed) = cell_slopes(&cell, pu, pv, sign)?;
            for k in 0..2 {
                slope[k] = slope[k].max(b[k]);
                min_speed[k] = min_speed[k].min(speed[k]);
            }
        }
    }
    // Original source row and column: mathematically the exact native
    // projection curves due to source weight/coordinate separability.
    let cu = IsoCurve::new(u.clone(), p[..nu].to_vec(), w[..nu].to_vec()).ok()?;
    let cv = IsoCurve::new(
        v.clone(),
        (0..nv).map(|j| p[j * nu]).collect(),
        (0..nv).map(|j| w[j * nu]).collect(),
    )
    .ok()?;
    Some(RationalChart {
        xy,
        domain: [u.domain(), v.domain()],
        slope,
        min_speed,
        cells,
        curves: [cu, cv],
    })
}
impl RationalChart {
    pub fn inverse(&self, point: Point) -> Option<[f64; 2]> {
        let mut uv = [0.; 2];
        for k in 0..2 {
            let [a, b] = self.xy[k];
            let f = (point[k] - a) / (b - a);
            if !(-1e-8..=1. + 1e-8).contains(&f) {
                return None;
            }
            let [mut lo, mut hi] = self.domain[k];
            if f <= 0. {
                uv[k] = lo;
                continue;
            }
            if f >= 1. {
                uv[k] = hi;
                continue;
            }
            let goal = point[k];
            let increasing = b > a;
            let curve = &self.curves[k];
            // Invert true original native projection through its whole
            // knot domain; no per-cell UV normalization is returned.
            for _ in 0..64 {
                let m = lo + (hi - lo) * 0.5;
                let x = curve.jet_ordered(m, 0).ok()?[0][k];
                if (x - goal).abs() <= 1e-12 || m == lo || m == hi {
                    lo = m;
                    hi = m;
                    break;
                }
                if (x < goal) == increasing {
                    lo = m;
                } else {
                    hi = m;
                }
            }
            let t = lo + (hi - lo) * 0.5;
            if (curve.jet_ordered(t, 0).ok()?[0][k] - goal).abs() > 1e-8 {
                return None;
            }
            uv[k] = t;
        }
        Some(uv)
    }
}

/// PHOTON-021: exact globally affine world-XY projection, on original
/// native knot cells. This is an additive secondary-light proof profile;
/// the existing primary camera route and extraction arithmetic are unchanged.
pub(super) struct SecondaryAffineCell {
    pub uv: [[f64; 2]; 2],
    pub degree: [usize; 2],
    pub hz: Vec<[f64; 2]>,
    pub weights: Vec<f64>,
}
pub(super) struct SecondaryAffineChart {
    pub xy: [[f64; 2]; 2],
    pub extent: [f64; 2],
    pub slope: [f64; 2],
    pub cells: Vec<SecondaryAffineCell>,
}

/// Exact coefficient identity in degree n+1:
/// elevate homogeneous X (or Y) on the left, multiply W by the affine
/// projected coordinate on the right. Multiplying both by n+1 removes
/// Bernstein rational coefficient denominators. All intermediate arithmetic
/// must be exactly representable in the existing conservative dyadic lane.
fn affine_homogeneous_line(h: &[H], axis: usize, ends: [f64; 2]) -> Option<()> {
    let n = h.len() - 1;
    let coordinate = |q: H| if axis == 0 { q.x } else { q.y };
    for k in 0..=n + 1 {
        let mut lhs = 0.;
        let mut rhs = 0.;
        if k <= n {
            let a = (n + 1 - k) as f64;
            lhs = add(lhs, mul(a, coordinate(h[k]))?)?;
            rhs = add(rhs, mul(a, mul(ends[0], h[k].w)?)?)?;
        }
        if k > 0 {
            let b = k as f64;
            lhs = add(lhs, mul(b, coordinate(h[k - 1]))?)?;
            rhs = add(rhs, mul(b, mul(ends[1], h[k - 1].w)?)?)?;
        }
        if lhs != rhs {
            return None;
        }
    }
    Some(())
}

pub(super) fn certify_secondary_affine_chart(s: &Surface) -> Option<SecondaryAffineChart> {
    let (u, v) = s.axes();
    if u.domain() != [0., 1.] || v.domain() != [0., 1.] {
        return None;
    }
    let uc = AxisCells::new(u)?;
    let vc = AxisCells::new(v)?;
    let count = uc.cells().checked_mul(vc.cells())?;
    if !(2..=MAX_CELLS).contains(&count) {
        return None;
    }
    let nu = u.pole_count();
    let nv = v.pole_count();
    let p = s.poles();
    let w = s.weights();
    let xy = [[p[0][0], p[nu - 1][0]], [p[0][1], p[(nv - 1) * nu][1]]];
    let extent = [sub(xy[0][1], xy[0][0])?, sub(xy[1][1], xy[1][0])?];
    if extent.iter().any(|x| !(1e-6..=LIMIT).contains(&x.abs())) {
        return None;
    }
    let sign = extent.map(f64::signum);
    let mut h = Vec::with_capacity(p.len());
    for (j, row) in p.chunks(nu).enumerate() {
        for (i, &pt) in row.iter().enumerate() {
            let weight = w[j * nu + i];
            // Same bounded separable dyadic extraction lane as primary.
            // Constant positive weights and V-only varying weights allowed.
            if pt.iter().any(|x| !normal(*x) || x.abs() > LIMIT)
                || !(1e-6..=1.).contains(&weight)
                || pt[0] != p[i][0]
                || pt[1] != p[j * nu][1]
                || weight != w[j * nu]
            {
                return None;
            }
            h.push(H::new(pt, weight)?);
        }
    }
    let mut net = Net {
        u: uc,
        v: vc,
        poles: h,
    };
    net.extract_axis(true)?;
    net.extract_axis(false)?;
    let [pu, pv] = [net.u.degree, net.v.degree];
    let nr = net.u.count();
    if nr != net.u.cells() * pu + 1 || net.v.count() != net.v.cells() * pv + 1 {
        return None;
    }
    let mut cells = Vec::with_capacity(count);
    let mut slope = [0.0_f64; 2];
    for cv in 0..net.v.cells() {
        for cu in 0..net.u.cells() {
            let uv = [
                [net.u.breaks[cu], net.u.breaks[cu + 1]],
                [net.v.breaks[cv], net.v.breaks[cv + 1]],
            ];
            let mut cell = Vec::with_capacity((pu + 1) * (pv + 1));
            for j in 0..=pv {
                let k = (cv * pv + j) * nr + cu * pu;
                cell.extend_from_slice(&net.poles[k..k + pu + 1]);
            }
            let ends = |axis: usize| -> Option<[f64; 2]> {
                Some([
                    add(xy[axis][0], mul(extent[axis], uv[axis][0])?)?,
                    add(xy[axis][0], mul(extent[axis], uv[axis][1])?)?,
                ])
            };
            let x = ends(0)?;
            let y = ends(1)?;
            for line in cell.chunks(pu + 1) {
                affine_homogeneous_line(line, 0, x)?;
            }
            for i in 0..=pu {
                let line = (0..=pv).map(|j| cell[j * (pu + 1) + i]).collect::<Vec<_>>();
                affine_homogeneous_line(&line, 1, y)?;
            }
            let (b, _) = cell_slopes(&cell, pu, pv, sign)?;
            for k in 0..2 {
                slope[k] = slope[k].max(b[k]);
            }
            cells.push(SecondaryAffineCell {
                uv,
                degree: [pu, pv],
                hz: cell.iter().map(|h| [h.z.lo, h.z.hi]).collect(),
                weights: cell.iter().map(|h| h.w).collect(),
            });
        }
    }
    Some(SecondaryAffineChart {
        xy,
        extent,
        slope,
        cells,
    })
}
