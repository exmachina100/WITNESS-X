//! Outward-rounded interval arithmetic directly on original rational B-spline
//! supports, conservative curved-trim exclusion, mean-value separation, and
//! Interval Implicit-Function Tube single-branch uniqueness certificates.
use crate::{
    enclosure::RefinedCandidate,
    intersection::PairedPcurveSegment,
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, TrimLocation},
    Error, Point,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Iv {
    pub lo: f64,
    pub hi: f64,
}

pub(super) type IvR<T> = Result<T, Error>;

impl Iv {
    pub const ZERO: Self = Self { lo: 0.0, hi: 0.0 };
    pub const ONE: Self = Self { lo: 1.0, hi: 1.0 };

    pub fn point(x: f64) -> IvR<Self> {
        Self::checked(x, x)
    }

    pub fn checked(lo: f64, hi: f64) -> IvR<Self> {
        if !lo.is_finite() || !hi.is_finite() || lo > hi {
            return Err(Error::Singular);
        }
        Ok(Self { lo, hi })
    }

    pub fn outward(lo: f64, hi: f64) -> IvR<Self> {
        Self::checked(lo.next_down(), hi.next_up())
    }

    pub fn is_zero(self) -> bool {
        self.lo == 0.0 && self.hi == 0.0
    }

    pub fn mid(self) -> f64 {
        self.lo + 0.5 * (self.hi - self.lo)
    }

    pub fn abs_max(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }

    pub fn abs_min(self) -> f64 {
        if self.lo <= 0.0 && self.hi >= 0.0 {
            0.0
        } else {
            self.lo.abs().min(self.hi.abs())
        }
    }

    pub fn add(self, rhs: Self) -> IvR<Self> {
        if self.is_zero() {
            return Ok(rhs);
        }
        if rhs.is_zero() {
            return Ok(self);
        }
        Self::outward(self.lo + rhs.lo, self.hi + rhs.hi)
    }

    pub fn sub(self, rhs: Self) -> IvR<Self> {
        if rhs.is_zero() {
            return Ok(self);
        }
        if self.lo == self.hi && rhs.lo == rhs.hi && self.lo == rhs.lo {
            return Ok(Self::ZERO);
        }
        Self::outward(self.lo - rhs.hi, self.hi - rhs.lo)
    }

    pub fn mul(self, rhs: Self) -> IvR<Self> {
        if self.is_zero() || rhs.is_zero() {
            return Ok(Self::ZERO);
        }
        let p = [
            self.lo * rhs.lo,
            self.lo * rhs.hi,
            self.hi * rhs.lo,
            self.hi * rhs.hi,
        ];
        if p.iter().any(|x| !x.is_finite()) {
            return Err(Error::Singular);
        }
        Self::outward(
            p.into_iter().fold(f64::INFINITY, f64::min),
            p.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }

    pub fn scale(self, c: f64) -> IvR<Self> {
        self.mul(Self::point(c)?)
    }

    pub fn div_pos(self, den: Self) -> IvR<Self> {
        if den.lo <= 0.0 {
            return Err(Error::Singular);
        }
        if self.is_zero() {
            return Ok(Self::ZERO);
        }
        self.mul(Self::outward(1.0 / den.hi, 1.0 / den.lo)?)
    }

    pub fn div_nonzero(self, den: Self) -> IvR<Self> {
        if den.lo <= 0.0 && den.hi >= 0.0 {
            return Err(Error::Singular);
        }
        if den.lo > 0.0 {
            self.div_pos(den)
        } else {
            let neg_self = Self::checked(-self.hi, -self.lo)?;
            let pos_den = Self::checked(-den.hi, -den.lo)?;
            neg_self.div_pos(pos_den)
        }
    }

    pub fn hull(self, rhs: Self) -> Self {
        Self {
            lo: self.lo.min(rhs.lo),
            hi: self.hi.max(rhs.hi),
        }
    }

    pub fn intersect(self, rhs: Self) -> IvR<Self> {
        Self::checked(self.lo.max(rhs.lo), self.hi.min(rhs.hi))
    }

    pub fn square(self) -> IvR<Self> {
        if self.is_zero() {
            return Ok(Self::ZERO);
        }
        let mn = self.abs_min();
        let mx = self.abs_max();
        Self::checked((mn * mn).next_down().max(0.0), (mx * mx).next_up())
    }
}

pub(super) fn add3(a: [Iv; 3], b: [Iv; 3]) -> IvR<[Iv; 3]> {
    Ok([a[0].add(b[0])?, a[1].add(b[1])?, a[2].add(b[2])?])
}

pub(super) fn sub3(a: [Iv; 3], b: [Iv; 3]) -> IvR<[Iv; 3]> {
    Ok([a[0].sub(b[0])?, a[1].sub(b[1])?, a[2].sub(b[2])?])
}

pub(super) fn scale3(a: [Iv; 3], s: Iv) -> IvR<[Iv; 3]> {
    Ok([a[0].mul(s)?, a[1].mul(s)?, a[2].mul(s)?])
}

pub(super) fn div3_pos(a: [Iv; 3], den: Iv) -> IvR<[Iv; 3]> {
    Ok([a[0].div_pos(den)?, a[1].div_pos(den)?, a[2].div_pos(den)?])
}

pub(super) fn dot3(a: [Iv; 3], b: [Iv; 3]) -> IvR<Iv> {
    a[0].mul(b[0])?.add(a[1].mul(b[1])?)?.add(a[2].mul(b[2])?)
}

pub(super) fn cross3(a: [Iv; 3], b: [Iv; 3]) -> IvR<[Iv; 3]> {
    Ok([
        a[1].mul(b[2])?.sub(a[2].mul(b[1])?)?,
        a[2].mul(b[0])?.sub(a[0].mul(b[2])?)?,
        a[0].mul(b[1])?.sub(a[1].mul(b[0])?)?,
    ])
}

fn xyz4(a: [Iv; 4]) -> [Iv; 3] {
    [a[0], a[1], a[2]]
}

fn euclidean_lower3(v: [Iv; 3]) -> f64 {
    let s0 = v[0].abs_min();
    let s1 = v[1].abs_min();
    let s2 = v[2].abs_min();
    if s0 == 0.0 && s1 == 0.0 && s2 == 0.0 {
        return 0.0;
    }
    let sq = (s0 * s0).next_down().max(0.0);
    let sq = (sq + (s1 * s1).next_down().max(0.0)).next_down().max(0.0);
    let sq = (sq + (s2 * s2).next_down().max(0.0)).next_down().max(0.0);
    sq.sqrt().next_down().max(0.0)
}

/// Active nonzero knot span indices `i` in `degree..pole_count` with `knots[i] < knots[i+1]`.
pub(super) fn active_span_indices(axis: &Axis) -> Vec<usize> {
    (axis.degree()..axis.pole_count())
        .filter(|&i| axis.knots()[i] < axis.knots()[i + 1])
        .collect()
}

/// 1D outward-rounded interval de Boor evaluation on active span `span` of `knots`
/// (`knots[span] <= t.lo <= t.hi <= knots[span + 1]`), where `pts` holds the `deg + 1`
/// local homogeneous control points `knots_idx = (span - deg)..=span`.
///
/// Uses `D_{k-1} + alpha * (D_k - D_{k-1})` intersected with `hull(D_{k-1}, D_k)` so
/// `alpha` appears once per step, preserving partition of unity identically on constants
/// and eliminating Cox-de Boor basis-sum overestimation.
fn de_boor_1d(pts: &[[Iv; 4]], knots: &[f64], span: usize, deg: usize, t: Iv) -> IvR<[Iv; 4]> {
    debug_assert_eq!(pts.len(), deg + 1);
    if deg == 0 {
        return Ok(pts[0]);
    }
    let first = span - deg;
    let mut stack_buf = [[Iv::ZERO; 4]; 8];
    let mut heap_buf;
    let d: &mut [[Iv; 4]] = if deg < 8 {
        stack_buf[..=deg].copy_from_slice(pts);
        &mut stack_buf[..=deg]
    } else {
        heap_buf = pts.to_vec();
        &mut heap_buf[..]
    };
    let unit_iv = Iv { lo: 0.0, hi: 1.0 };
    for r in 1..=deg {
        for k in (r..=deg).rev() {
            let left_k = knots[first + k];
            let right_k = knots[first + k + deg + 1 - r];
            let den = Iv::point(right_k)?.sub(Iv::point(left_k)?)?;
            let alpha = t
                .sub(Iv::point(left_k)?)?
                .div_pos(den)?
                .intersect(unit_iv)?;
            let prev_a = d[k - 1];
            let prev_b = d[k];
            for m in 0..4 {
                let diff = prev_b[m].sub(prev_a[m])?;
                let interp = prev_a[m].add(alpha.mul(diff)?)?;
                d[k][m] = interp.intersect(prev_a[m].hull(prev_b[m]))?;
            }
        }
    }
    Ok(d[deg])
}

#[derive(Clone)]
struct HomGrid {
    nu: usize,
    nv: usize,
    values: Vec<[Iv; 4]>,
}

impl HomGrid {
    fn derivative(&self, axis: usize, order: usize, original: &Axis, first: usize) -> IvR<Self> {
        let degree = original.degree();
        let step = if axis == 0 { 1 } else { self.nu };
        let nu = self.nu - usize::from(axis == 0);
        let nv = self.nv - usize::from(axis == 1);
        let knots = original.knots();
        let scales = (0..if axis == 0 { nu } else { nv })
            .map(|i| {
                let idx = first + i;
                let den =
                    Iv::point(knots[idx + degree + 1])?.sub(Iv::point(knots[idx + order + 1])?)?;
                Iv::point((degree - order) as f64)?.div_pos(den)
            })
            .collect::<IvR<Vec<_>>>()?;
        let mut values = Vec::with_capacity(nu * nv);
        for j in 0..nv {
            for i in 0..nu {
                let k = j * self.nu + i;
                let a = self.values[k];
                let b = self.values[k + step];
                let s = scales[if axis == 0 { i } else { j }];
                values.push([
                    b[0].sub(a[0])?.mul(s)?,
                    b[1].sub(a[1])?.mul(s)?,
                    b[2].sub(a[2])?.mul(s)?,
                    b[3].sub(a[3])?.mul(s)?,
                ]);
            }
        }
        Ok(Self { nu, nv, values })
    }

    #[allow(clippy::too_many_arguments)]
    fn evaluate_de_boor(
        &self,
        u: &Axis,
        iu: usize,
        ord_u: usize,
        tu: Iv,
        v: &Axis,
        iv: usize,
        ord_v: usize,
        tv: Iv,
    ) -> IvR<[Iv; 4]> {
        let ku = &u.knots()[ord_u..u.knots().len() - ord_u];
        let kv = &v.knots()[ord_v..v.knots().len() - ord_v];
        let deg_u = u.degree() - ord_u;
        let deg_v = v.degree() - ord_v;
        let sp_u = iu - ord_u;
        let sp_v = iv - ord_v;
        let mut row_vals = [[Iv::ZERO; 4]; 8];
        let mut row_vec;
        let rows: &mut [[Iv; 4]] = if self.nv <= 8 {
            &mut row_vals[..self.nv]
        } else {
            row_vec = vec![[Iv::ZERO; 4]; self.nv];
            &mut row_vec[..]
        };
        for (j, dst) in rows.iter_mut().enumerate() {
            let row_slice = &self.values[j * self.nu..(j + 1) * self.nu];
            *dst = de_boor_1d(row_slice, ku, sp_u, deg_u, tu)?;
        }
        de_boor_1d(rows, kv, sp_v, deg_v, tv)
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) struct BoxJets {
    pub point: [Iv; 3],
    pub du: [Iv; 3],
    pub dv: [Iv; 3],
    pub duu: [Iv; 3],
    pub duv: [Iv; 3],
    pub dvv: [Iv; 3],
}

/// Evaluate outward-rounded position and parametric derivatives (up to `max_order <= 2`)
/// of `surface` over `uv` inside a single active original knot span `span = [iu, iv]`.
///
/// Centers homogeneous coordinates around the sub-box midpoint estimate `c = S(u_mid, v_mid)`
/// so `S(u, v) - c = O(diam(uv))`, making rational quotient dependency bloat `O(diam(uv)^2)`
/// instead of `O(diam(uv))`.
pub(super) fn eval_surface_box_jets(
    surface: &Surface,
    span: [usize; 2],
    uv: [[f64; 2]; 2],
    max_order: usize,
) -> IvR<BoxJets> {
    let (u, v) = surface.axes();
    let [iu, iv] = span;
    let u0 = iu - u.degree();
    let v0 = iv - v.degree();
    let nu = u.pole_count();
    let first = v0 * nu + u0;
    let u_mid = (uv[0][0] + 0.5 * (uv[0][1] - uv[0][0])).clamp(u.knots()[iu], u.knots()[iu + 1]);
    let v_mid = (uv[1][0] + 0.5 * (uv[1][1] - uv[1][0])).clamp(v.knots()[iv], v.knots()[iv + 1]);
    let origin = surface
        .jet_ordered(u_mid, v_mid, 0)
        .ok()
        .map(|j| j[0][0])
        .filter(|pt| pt.iter().all(|x| x.is_finite()))
        .unwrap_or_else(|| surface.poles()[first]);
    let first_w = surface.weights()[first];
    let mut const_w = true;
    let mut pos_hull: Option<[Iv; 3]> = None;
    let mut values = Vec::with_capacity((u.degree() + 1) * (v.degree() + 1));
    for row in v0..=iv {
        for col in u0..=iu {
            let idx = row * nu + col;
            let w = surface.weights()[idx];
            const_w &= w == first_w;
            let p = surface.poles()[idx];
            let q = [
                Iv::point(p[0])?.sub(Iv::point(origin[0])?)?,
                Iv::point(p[1])?.sub(Iv::point(origin[1])?)?,
                Iv::point(p[2])?.sub(Iv::point(origin[2])?)?,
            ];
            values.push([
                q[0].scale(w)?,
                q[1].scale(w)?,
                q[2].scale(w)?,
                Iv::point(w)?,
            ]);
            pos_hull = Some(match pos_hull {
                Some(old) => std::array::from_fn(|n| old[n].hull(q[n])),
                None => q,
            });
        }
    }
    let grid = HomGrid {
        nu: u.degree() + 1,
        nv: v.degree() + 1,
        values,
    };
    let tu = Iv::checked(uv[0][0], uv[0][1])?;
    let tv = Iv::checked(uv[1][0], uv[1][1])?;

    let mut h = [[[Iv::ZERO; 4]; 3]; 3];
    for (a, h_a) in h.iter_mut().enumerate().take(max_order + 1) {
        for (b, slot) in h_a.iter_mut().enumerate().take((max_order - a) + 1) {
            if a > u.degree() || b > v.degree() {
                continue;
            }
            let mut red = grid.clone();
            for ord in 0..a {
                red = red.derivative(0, ord, u, u0)?;
            }
            for ord in 0..b {
                red = red.derivative(1, ord, v, v0)?;
            }
            *slot = red.evaluate_de_boor(u, iu, a, tu, v, iv, b, tv)?;
        }
    }
    if const_w {
        h[0][0][3] = Iv::point(first_w)?;
        for (a, h_a) in h.iter_mut().enumerate() {
            for (b, slot) in h_a.iter_mut().enumerate().take((2 - a) + 1) {
                if a + b > 0 {
                    slot[3] = Iv::ZERO;
                }
            }
        }
    }
    let w = h[0][0][3];
    let hull = pos_hull.ok_or(Error::InvalidInput)?;
    let mut p = div3_pos(xyz4(h[0][0]), w)?;
    for (entry, bound) in p.iter_mut().zip(hull) {
        *entry = entry.intersect(bound)?;
    }
    let point = add3(
        p,
        [
            Iv::point(origin[0])?,
            Iv::point(origin[1])?,
            Iv::point(origin[2])?,
        ],
    )?;
    if max_order == 0 {
        return Ok(BoxJets {
            point,
            du: [Iv::ZERO; 3],
            dv: [Iv::ZERO; 3],
            duu: [Iv::ZERO; 3],
            duv: [Iv::ZERO; 3],
            dvv: [Iv::ZERO; 3],
        });
    }
    let wu = h[1][0][3];
    let wv = h[0][1][3];
    let du = div3_pos(sub3(xyz4(h[1][0]), scale3(p, wu)?)?, w)?;
    let dv = div3_pos(sub3(xyz4(h[0][1]), scale3(p, wv)?)?, w)?;
    if max_order == 1 {
        return Ok(BoxJets {
            point,
            du,
            dv,
            duu: [Iv::ZERO; 3],
            duv: [Iv::ZERO; 3],
            dvv: [Iv::ZERO; 3],
        });
    }
    let duu = div3_pos(
        sub3(
            sub3(xyz4(h[2][0]), scale3(p, h[2][0][3])?)?,
            scale3(du, wu.scale(2.0)?)?,
        )?,
        w,
    )?;
    let dvv = div3_pos(
        sub3(
            sub3(xyz4(h[0][2]), scale3(p, h[0][2][3])?)?,
            scale3(dv, wv.scale(2.0)?)?,
        )?,
        w,
    )?;
    let duv = div3_pos(
        sub3(
            sub3(xyz4(h[1][1]), scale3(p, h[1][1][3])?)?,
            add3(scale3(du, wv)?, scale3(dv, wu)?)?,
        )?,
        w,
    )?;
    Ok(BoxJets {
        point,
        du,
        dv,
        duu,
        duv,
        dvv,
    })
}

/// Outward-padded conservative trim exclusion: proves `uv` lies strictly outside
/// the material of `region` without touching any outer or hole `UvCurve`.
pub(super) fn certified_trim_excludes(
    region: &FreeTrimRegion,
    uv: [[f64; 2]; 2],
) -> Result<bool, Error> {
    let center = uv.map(|r| r[0] + 0.5 * (r[1] - r[0]));
    if region.classify(center)? != TrimLocation::Outside {
        return Ok(false);
    }
    let (u, v) = region.surface().axes();
    let bounds = [u.domain(), v.domain()];
    let widths = bounds.map(|b| b[1] - b[0]);
    let pad = 2e-10;
    let target: [[f64; 2]; 2] = std::array::from_fn(|k| {
        let lo = ((uv[k][0] - bounds[k][0]) / widths[k] - pad).next_down();
        let hi = ((uv[k][1] - bounds[k][0]) / widths[k] + pad).next_up();
        [lo, hi]
    });
    for arc in region.loops().iter().flatten() {
        let (w_lo, w_hi) = arc
            .weights()
            .iter()
            .fold((f64::INFINITY, 0.0_f64), |(l, h), &w| (l.min(w), h.max(w)));
        let sub_margin = (64.0 * f64::EPSILON * (w_hi / w_lo.max(1e-12))).next_up();
        let mut stack = vec![(arc.clone(), 0usize)];
        while let Some((c, depth)) = stack.pop() {
            let cbox: [[f64; 2]; 2] = std::array::from_fn(|k| {
                let mut lo = f64::INFINITY;
                let mut hi = f64::NEG_INFINITY;
                for p in c.poles() {
                    let x = (p[k] - bounds[k][0]) / widths[k];
                    lo = lo.min(x);
                    hi = hi.max(x);
                }
                [
                    (lo - sub_margin * (depth + 1) as f64).next_down(),
                    (hi + sub_margin * (depth + 1) as f64).next_up(),
                ]
            });
            let separated = (0..2).any(|k| cbox[k][1] < target[k][0] || target[k][1] < cbox[k][0]);
            if separated {
                continue;
            }
            if depth >= 11 {
                return Ok(false);
            }
            let [lo, hi] = c.axis().domain();
            let mid = lo + 0.5 * (hi - lo);
            if mid <= lo || mid >= hi {
                return Ok(false);
            }
            let (l, r) = c.split_bezier(mid)?;
            stack.push((l, depth + 1));
            stack.push((r, depth + 1));
        }
    }
    Ok(true)
}

fn sub_unit_direction(v: Point) -> Option<Point> {
    let mx = v[0].abs().max(v[1].abs()).max(v[2].abs());
    if !mx.is_finite() || mx <= 0.0 {
        return None;
    }
    let s = v.map(|x| x / mx);
    // Upward-rounded norm ensures ||d||_2 <= 1 rigorously so |d . F| <= ||F||_2.
    let n2 = ((s[0] * s[0]).next_up() + (s[1] * s[1]).next_up()).next_up();
    let n2 = (n2 + (s[2] * s[2]).next_up()).next_up();
    let n = n2.sqrt().next_up();
    if !n.is_finite() || n <= 0.0 {
        return None;
    }
    Some(s.map(|x| x / n))
}

/// Rigorous real-arithmetic separation proof: returns `Ok(Some(gap_lower_mm))`
/// with `gap_lower_mm > 0.0` ONLY when `S_A(p_A) != S_B(p_B)` for ALL `(p_A, p_B)`
/// in `uv_a x uv_b`. Uses direct original B-spline interval hulls plus first-order
/// interval Mean-Value enclosures along coordinate and normal directions.
pub(super) fn certified_box_separation(
    a: &Surface,
    span_a: [usize; 2],
    uv_a: [[f64; 2]; 2],
    b: &Surface,
    span_b: [usize; 2],
    uv_b: [[f64; 2]; 2],
) -> IvR<Option<f64>> {
    let pa = eval_surface_box_jets(a, span_a, uv_a, 0)?.point;
    let pb = eval_surface_box_jets(b, span_b, uv_b, 0)?.point;
    let diff_direct = sub3(pa, pb)?;
    let direct_gap = euclidean_lower3(diff_direct);
    if direct_gap > 0.0 {
        return Ok(Some(direct_gap));
    }

    let ja = eval_surface_box_jets(a, span_a, uv_a, 1)?;
    let jb = eval_surface_box_jets(b, span_b, uv_b, 1)?;
    let ca = uv_a.map(|r| r[0] + 0.5 * (r[1] - r[0]));
    let cb = uv_b.map(|r| r[0] + 0.5 * (r[1] - r[0]));
    let fa_c = eval_surface_box_jets(a, span_a, [[ca[0], ca[0]], [ca[1], ca[1]]], 0)?.point;
    let fb_c = eval_surface_box_jets(b, span_b, [[cb[0], cb[0]], [cb[1], cb[1]]], 0)?.point;
    let fc = sub3(fa_c, fb_c)?;

    let cols: [[Iv; 3]; 4] = [
        ja.du,
        ja.dv,
        jb.du.map(|x| Iv {
            lo: -x.hi,
            hi: -x.lo,
        }),
        jb.dv.map(|x| Iv {
            lo: -x.hi,
            hi: -x.lo,
        }),
    ];
    let deltas = [
        Iv::checked(uv_a[0][0], uv_a[0][1])?.sub(Iv::point(ca[0])?)?,
        Iv::checked(uv_a[1][0], uv_a[1][1])?.sub(Iv::point(ca[1])?)?,
        Iv::checked(uv_b[0][0], uv_b[0][1])?.sub(Iv::point(cb[0])?)?,
        Iv::checked(uv_b[1][0], uv_b[1][1])?.sub(Iv::point(cb[1])?)?,
    ];

    let mut mvt = fc;
    for m in 0..4 {
        mvt = add3(mvt, scale3(cols[m], deltas[m])?)?;
    }
    let combined = [
        diff_direct[0].intersect(mvt[0])?,
        diff_direct[1].intersect(mvt[1])?,
        diff_direct[2].intersect(mvt[2])?,
    ];
    let mvt_gap = euclidean_lower3(combined);
    if mvt_gap > 0.0 {
        return Ok(Some(mvt_gap));
    }

    let mid3 = |v: [Iv; 3]| [v[0].mid(), v[1].mid(), v[2].mid()];
    let na = crate::cross(mid3(ja.du), mid3(ja.dv));
    let nb = crate::cross(mid3(jb.du), mid3(jb.dv));
    for cand in [mid3(fc), na, nb, crate::cross(na, nb)] {
        let Some(d) = sub_unit_direction(cand) else {
            continue;
        };
        let dv = [Iv::point(d[0])?, Iv::point(d[1])?, Iv::point(d[2])?];
        let mut s = dot3(dv, fc)?;
        for m in 0..4 {
            let slope = dot3(dv, cols[m])?;
            s = s.add(slope.mul(deltas[m])?)?;
        }
        if s.lo > 0.0 {
            return Ok(Some(s.lo));
        }
        if s.hi < 0.0 {
            return Ok(Some(-s.hi));
        }
    }
    Ok(None)
}

pub(super) fn invert_3x3(m: [[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let c00 = m[1][1] * m[2][2] - m[1][2] * m[2][1];
    let c01 = -(m[1][0] * m[2][2] - m[1][2] * m[2][0]);
    let c02 = m[1][0] * m[2][1] - m[1][1] * m[2][0];
    let c10 = -(m[0][1] * m[2][2] - m[0][2] * m[2][1]);
    let c11 = m[0][0] * m[2][2] - m[0][2] * m[2][0];
    let c12 = -(m[0][0] * m[2][1] - m[0][1] * m[2][0]);
    let c20 = m[0][1] * m[1][2] - m[0][2] * m[1][1];
    let c21 = -(m[0][0] * m[1][2] - m[0][2] * m[1][0]);
    let c22 = m[0][0] * m[1][1] - m[0][1] * m[1][0];
    let det = m[0][0] * c00 + m[0][1] * c01 + m[0][2] * c02;
    if !det.is_finite() || det.abs() <= 1e-15 {
        return None;
    }
    let inv = [
        [c00 / det, c10 / det, c20 / det],
        [c01 / det, c11 / det, c21 / det],
        [c02 / det, c12 / det, c22 / det],
    ];
    inv.iter().flatten().all(|x| x.is_finite()).then_some(inv)
}

pub(super) fn exact_pole_4d_box(seg: &PairedPcurveSegment) -> [[f64; 2]; 4] {
    let mut b = [[f64::INFINITY, f64::NEG_INFINITY]; 4];
    for p in seg.a.poles() {
        b[0][0] = b[0][0].min(p[0]);
        b[0][1] = b[0][1].max(p[0]);
        b[1][0] = b[1][0].min(p[1]);
        b[1][1] = b[1][1].max(p[1]);
    }
    for p in seg.b.poles() {
        b[2][0] = b[2][0].min(p[0]);
        b[2][1] = b[2][1].max(p[0]);
        b[3][0] = b[3][0].min(p[1]);
        b[3][1] = b[3][1].max(p[1]);
    }
    b
}

fn eval_paired_coord(seg: &PairedPcurveSegment, s: f64, axis: usize) -> IvR<f64> {
    if axis < 2 {
        Ok(seg.a.bezier_point(s)?[axis])
    } else {
        Ok(seg.b.bezier_point(s)?[axis - 2])
    }
}

fn eval_paired_point4(seg: &PairedPcurveSegment, s: f64) -> IvR<[f64; 4]> {
    let pa = seg.a.bezier_point(s)?;
    let pb = seg.b.bezier_point(s)?;
    Ok([pa[0], pa[1], pb[0], pb[1]])
}

fn split_cubic2_right(p: [[f64; 2]; 4], t: f64) -> [[f64; 2]; 4] {
    let lerp = |a: [f64; 2], b: [f64; 2]| [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])];
    let q0 = lerp(p[0], p[1]);
    let q1 = lerp(p[1], p[2]);
    let q2 = lerp(p[2], p[3]);
    let r0 = lerp(q0, q1);
    let r1 = lerp(q1, q2);
    let s0 = lerp(r0, r1);
    [s0, r1, q2, p[3]]
}

fn split_cubic2_left(p: [[f64; 2]; 4], t: f64) -> [[f64; 2]; 4] {
    let lerp = |a: [f64; 2], b: [f64; 2]| [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])];
    let q0 = lerp(p[0], p[1]);
    let q1 = lerp(p[1], p[2]);
    let q2 = lerp(p[2], p[3]);
    let r0 = lerp(q0, q1);
    let r1 = lerp(q1, q2);
    let s0 = lerp(r0, r1);
    [p[0], q0, r0, s0]
}

fn sub_cubic2_poles(p: [[f64; 2]; 4], [d0, d1]: [f64; 2], s_lo: f64, s_hi: f64) -> [[f64; 2]; 4] {
    let span = d1 - d0;
    if span <= 0.0 {
        return p;
    }
    let u0 = ((s_lo - d0) / span).clamp(0.0, 1.0);
    let u1 = ((s_hi - d0) / span).clamp(u0, 1.0);
    let right = if u0 > 0.0 {
        split_cubic2_right(p, u0)
    } else {
        p
    };
    if u1 < 1.0 && 1.0 - u0 > 1e-15 {
        let tau = ((u1 - u0) / (1.0 - u0)).clamp(0.0, 1.0);
        split_cubic2_left(right, tau)
    } else {
        right
    }
}

fn sub_segment_4d_hull(
    seg: &PairedPcurveSegment,
    s_lo: f64,
    s_hi: f64,
    pad: [f64; 4],
) -> IvR<[[f64; 2]; 4]> {
    let unsplit = exact_pole_4d_box(seg);
    let dom = seg.a.axis().domain();
    if s_lo <= dom[0] && s_hi >= dom[1] {
        return Ok(unsplit);
    }
    let pa = seg.a.poles();
    let pb = seg.b.poles();
    let ca = sub_cubic2_poles([pa[0], pa[1], pa[2], pa[3]], dom, s_lo, s_hi);
    let cb = sub_cubic2_poles([pb[0], pb[1], pb[2], pb[3]], dom, s_lo, s_hi);
    let mut b = [[f64::INFINITY, f64::NEG_INFINITY]; 4];
    for q in ca {
        b[0][0] = b[0][0].min(q[0]);
        b[0][1] = b[0][1].max(q[0]);
        b[1][0] = b[1][0].min(q[1]);
        b[1][1] = b[1][1].max(q[1]);
    }
    for q in cb {
        b[2][0] = b[2][0].min(q[0]);
        b[2][1] = b[2][1].max(q[0]);
        b[3][0] = b[3][0].min(q[1]);
        b[3][1] = b[3][1].max(q[1]);
    }
    // In exact real arithmetic, a unit-weight Bezier curve on `[s_lo, s_hi]` lies in BOTH
    // the outward-padded de Casteljau box `b +/- pad` AND `unsplit` (exact min/max of
    // stored poles, which have zero evaluation error). Intersecting both prevents artificial
    // spill across knot-cell or domain boundaries.
    Ok(std::array::from_fn(|k| {
        [
            (b[k][0] - pad[k]).next_down().max(unsplit[k][0]),
            (b[k][1] + pad[k]).next_up().min(unsplit[k][1]),
        ]
    }))
}

fn exact_endpoint_coord(seg: &PairedPcurveSegment, end: usize, axis: usize) -> f64 {
    let poles = if axis < 2 {
        seg.a.poles()
    } else {
        seg.b.poles()
    };
    let p = if end == 0 {
        poles[0]
    } else {
        poles[poles.len() - 1]
    };
    p[axis % 2]
}

fn segment_in_cell(seg: &PairedPcurveSegment, cell_bounds: [[f64; 2]; 4], pad: [f64; 4]) -> bool {
    let b = exact_pole_4d_box(seg);
    (0..4).all(|k| cell_bounds[k][0] - pad[k] <= b[k][0] && b[k][1] <= cell_bounds[k][1] + pad[k])
}

/// Extract an outward-padded 3D free-coordinate enclosure of `segments` over a
/// contiguous parameter sub-arc `[s_start, s_end]` inside `cell_bounds` whose gauge
/// coordinate `g` continuously spans `[t_lo, t_hi]` (`t(s_start) <= t_lo` and
/// `t(s_end) >= t_hi`, or reversed), selecting the spanning sub-arc that minimizes
/// the extended free-coordinate diameter `hull(free_ranges, Y_gamma)` so opposite
/// sides of a single-cell closed loop never shadow each other.
pub(super) type SpanningSubarc = ([[f64; 2]; 3], f64, [f64; 4]);

#[allow(clippy::too_many_arguments)]
pub(super) fn spanning_subarc_free_hull(
    segments: &[PairedPcurveSegment],
    closed: bool,
    cell_bounds: [[f64; 2]; 4],
    g: usize,
    free: [usize; 3],
    [t_lo, t_hi]: [f64; 2],
    free_ranges: [[f64; 2]; 3],
    pad: [f64; 4],
) -> IvR<Option<SpanningSubarc>> {
    let n = segments.len();
    if n == 0 {
        return Ok(None);
    }
    let pad_g = pad[g];
    let free_scale: [f64; 3] =
        free.map(|idx| (cell_bounds[idx][1] - cell_bounds[idx][0]).max(1e-12));
    let ext_cost = |fh: [[f64; 2]; 3]| -> f64 {
        (0..3)
            .map(|m| {
                let lo = free_ranges[m][0].min(fh[m][0]);
                let hi = free_ranges[m][1].max(fh[m][1]);
                (hi - lo) / free_scale[m]
            })
            .fold(0.0_f64, f64::max)
    };

    let mut best: Option<(f64, SpanningSubarc)> = None;

    for start_idx in 0..n {
        if !segment_in_cell(&segments[start_idx], cell_bounds, pad) {
            continue;
        }
        let h0 = exact_pole_4d_box(&segments[start_idx]);
        if h0[g][1] + pad_g < t_lo || h0[g][0] - pad_g > t_hi {
            continue;
        }
        let max_win = if closed {
            6.min(n)
        } else {
            6.min(n - start_idx)
        };
        for win in 1..=max_win {
            let end_idx = (start_idx + win - 1) % n;
            if !segment_in_cell(&segments[end_idx], cell_bounds, pad) {
                break;
            }
            if win >= 2 {
                let prev_idx = (start_idx + win - 2) % n;
                let joined = (0..4).all(|k| {
                    (exact_endpoint_coord(&segments[prev_idx], 1, k)
                        - exact_endpoint_coord(&segments[end_idx], 0, k))
                    .abs()
                        <= 4.0 * pad[k]
                });
                if !joined {
                    break;
                }
            }
            let s_first = &segments[start_idx];
            let s_last = &segments[end_idx];
            // Clamped Bezier curves equal their stored first/last poles identically
            // at domain endpoints in exact real arithmetic (zero evaluation error).
            let t_start = exact_endpoint_coord(s_first, 0, g);
            let t_end = exact_endpoint_coord(s_last, 1, g);
            let (inc, covers) = if t_start <= t_lo && t_end >= t_hi {
                (true, true)
            } else if t_start >= t_hi && t_end <= t_lo {
                (false, true)
            } else {
                (false, false)
            };
            if !covers {
                continue;
            }
            // Tighten `s_lo` inside `(a0, a1)` and `s_hi` inside `(b0, b1)` only
            // where outward-padded `eval_paired_coord` preserves coverage.
            let [a0, a1] = s_first.a.axis().domain();
            let mut s_lo = a0;
            let cand = if win == 1 {
                let mut hi_bound = a1;
                for _ in 0..24 {
                    let mid = s_lo + 0.5 * (hi_bound - s_lo);
                    if mid <= a0 || mid >= a1 {
                        break;
                    }
                    let val = eval_paired_coord(s_first, mid, g)?;
                    if (inc && val <= t_lo - pad_g) || (!inc && val >= t_hi + pad_g) {
                        s_lo = mid;
                    } else {
                        hi_bound = mid;
                    }
                }
                let mut s_hi = a1;
                let mut lo_bound = s_lo;
                for _ in 0..24 {
                    let mid = lo_bound + 0.5 * (s_hi - lo_bound);
                    if mid <= s_lo || mid >= a1 {
                        break;
                    }
                    let val = eval_paired_coord(s_first, mid, g)?;
                    if (inc && val >= t_hi + pad_g) || (!inc && val <= t_lo - pad_g) {
                        s_hi = mid;
                    } else {
                        lo_bound = mid;
                    }
                }
                let hull = sub_segment_4d_hull(s_first, s_lo, s_hi, pad)?;
                let clamped: [[f64; 2]; 4] = std::array::from_fn(|k| {
                    [
                        hull[k][0].clamp(cell_bounds[k][0], cell_bounds[k][1]),
                        hull[k][1].clamp(cell_bounds[k][0], cell_bounds[k][1]),
                    ]
                });
                let free_hull = free.map(|idx| clamped[idx]);
                let sample = eval_paired_point4(s_first, s_lo + 0.5 * (s_hi - s_lo))?;
                (free_hull, s_first.evidence.lift_gap_bound_mm, sample)
            } else {
                let mut hi_bound = a1;
                for _ in 0..20 {
                    let mid = s_lo + 0.5 * (hi_bound - s_lo);
                    if mid <= a0 || mid >= a1 {
                        break;
                    }
                    let val = eval_paired_coord(s_first, mid, g)?;
                    if (inc && val <= t_lo - pad_g) || (!inc && val >= t_hi + pad_g) {
                        s_lo = mid;
                    } else {
                        hi_bound = mid;
                    }
                }
                let [b0, b1] = s_last.a.axis().domain();
                let mut s_hi = b1;
                let mut lo_bound = b0;
                for _ in 0..20 {
                    let mid = lo_bound + 0.5 * (s_hi - lo_bound);
                    if mid <= b0 || mid >= b1 {
                        break;
                    }
                    let val = eval_paired_coord(s_last, mid, g)?;
                    if (inc && val >= t_hi + pad_g) || (!inc && val <= t_lo - pad_g) {
                        s_hi = mid;
                    } else {
                        lo_bound = mid;
                    }
                }
                let mut free_hull = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
                let mut max_lift = 0.0_f64;
                for step in 0..win {
                    let idx = (start_idx + step) % n;
                    let seg = &segments[idx];
                    let [d0, d1] = seg.a.axis().domain();
                    let l = if step == 0 { s_lo } else { d0 };
                    let r = if step + 1 == win { s_hi } else { d1 };
                    let h = sub_segment_4d_hull(seg, l, r, pad)?;
                    for (m, &f_idx) in free.iter().enumerate() {
                        let lo = h[f_idx][0].clamp(cell_bounds[f_idx][0], cell_bounds[f_idx][1]);
                        let hi = h[f_idx][1].clamp(cell_bounds[f_idx][0], cell_bounds[f_idx][1]);
                        free_hull[m][0] = free_hull[m][0].min(lo);
                        free_hull[m][1] = free_hull[m][1].max(hi);
                    }
                    max_lift = max_lift.max(seg.evidence.lift_gap_bound_mm);
                }
                let mid_seg = &segments[(start_idx + win / 2) % n];
                let [m0, m1] = mid_seg.a.axis().domain();
                let sample = eval_paired_point4(mid_seg, m0 + 0.5 * (m1 - m0))?;
                (free_hull, max_lift, sample)
            };
            let cost = ext_cost(cand.0);
            if best.as_ref().is_none_or(|(best_c, _)| cost < *best_c) {
                best = Some((cost, cand));
            }
            // Minimal covering window from `start_idx` found; wider windows from `start_idx`
            // only enlarge `free_hull`.
            break;
        }
    }
    Ok(best.map(|(_, c)| c))
}

/// Theorem (Interval Implicit-Function Tube Completeness):
/// Prove that inside `box4 = a_uv x b_uv` (contained in single smooth knot-cell pair
/// `cell_bounds`), a known certified branch `(segments, closed)` accounts for ALL
/// solutions of `S_A(u_A, v_A) = S_B(u_B, v_B)`.
///
/// Returns `Ok(Some(eta_normalized))` when:
/// 1. For some gauge coordinate `g in 0..4`, the branch has a continuous sub-arc
///    spanning `I_g` whose free coordinates lie in `Y_gamma`.
/// 2. The extended box `B_hat = I_g x hull(B_free, Y_gamma)` lies inside `cell_bounds`.
/// 3. For fixed matrix `A = (mid d_y F(B_hat))^{-1}`, the outward interval matrix
///    `R = I_3 - A * d_y F(B_hat)` satisfies `||R||_inf <= rho < 1`.
///
/// Then `y -> F(t, y)` is strictly injective on `hull(B_free, Y_gamma)` for EVERY
/// `t in I_g`, so NO second branch, small closed loop, or bifurcation can exist in
/// `box4`, and any exact root in `box4` lies within certified parametric bound `eta`.
#[allow(clippy::too_many_arguments)]
pub(super) fn certified_ift_tube_explains_box(
    a: &Surface,
    span_a: [usize; 2],
    b: &Surface,
    span_b: [usize; 2],
    cell_bounds: [[f64; 2]; 4],
    work: &RefinedCandidate,
    segments: &[PairedPcurveSegment],
    closed: bool,
) -> IvR<Option<f64>> {
    let ranges = [work.a_uv[0], work.a_uv[1], work.b_uv[0], work.b_uv[1]];
    let full_domains = [
        a.axes().0.domain(),
        a.axes().1.domain(),
        b.axes().0.domain(),
        b.axes().1.domain(),
    ];
    let pad: [f64; 4] = std::array::from_fn(|k| {
        let scale = full_domains[k][1]
            .abs()
            .max(full_domains[k][0].abs())
            .max(full_domains[k][1] - full_domains[k][0]);
        (128.0 * f64::EPSILON * scale).next_up()
    });
    let cell_w = cell_bounds.map(|r| r[1] - r[0]);
    let near: [f64; 4] = std::array::from_fn(|k| {
        (2.5 * (ranges[k][1] - ranges[k][0])).max(0.06 * cell_w[k]) + pad[k]
    });

    // Quick proximity filter: is any in-cell segment within the physical IFT tube neighborhood?
    let touches = segments.iter().any(|seg| {
        segment_in_cell(seg, cell_bounds, pad) && {
            let h = exact_pole_4d_box(seg);
            (0..4).all(|k| h[k][1] + near[k] >= ranges[k][0] && ranges[k][1] + near[k] >= h[k][0])
        }
    });
    if !touches {
        return Ok(None);
    }

    for g in 0..4 {
        let free_vec: Vec<usize> = (0..4).filter(|&i| i != g).collect();
        let free = [free_vec[0], free_vec[1], free_vec[2]];
        let free_ranges = free.map(|idx| ranges[idx]);
        let Some((y_gamma, lift_bound_mm, _)) = spanning_subarc_free_hull(
            segments,
            closed,
            cell_bounds,
            g,
            free,
            ranges[g],
            free_ranges,
            pad,
        )?
        else {
            continue;
        };
        let mut ext = ranges;
        let mut inside_cell = true;
        for (m, &idx) in free.iter().enumerate() {
            let lo = ranges[idx][0].min(y_gamma[m][0]);
            let hi = ranges[idx][1].max(y_gamma[m][1]);
            if lo < cell_bounds[idx][0] || hi > cell_bounds[idx][1] {
                inside_cell = false;
                break;
            }
            ext[idx] = [lo, hi];
        }
        if !inside_cell {
            continue;
        }

        let ja = eval_surface_box_jets(a, span_a, [ext[0], ext[1]], 1)?;
        let jb = eval_surface_box_jets(b, span_b, [ext[2], ext[3]], 1)?;
        let cols: [[Iv; 3]; 4] = [
            ja.du,
            ja.dv,
            jb.du.map(|x| Iv {
                lo: -x.hi,
                hi: -x.lo,
            }),
            jb.dv.map(|x| Iv {
                lo: -x.hi,
                hi: -x.lo,
            }),
        ];
        // Build 3x3 interval free Jacobian columns `j_cols[col_m][row] = cols[free[col_m]][row]`.
        let j_cols: [[Iv; 3]; 3] = free.map(|idx| cols[idx]);
        let j_mid: [[f64; 3]; 3] =
            std::array::from_fn(|r| std::array::from_fn(|c| j_cols[c][r].mid()));
        let Some(a_inv) = invert_3x3(j_mid) else {
            continue;
        };

        // Compute R = I_3 - A * J_free in outward interval arithmetic and ||R||_inf.
        let mut rho = 0.0_f64;
        let mut max_row_l2 = 0.0_f64;
        let mut valid = true;
        for (r, a_row) in a_inv.iter().enumerate() {
            let mut row_sum = 0.0_f64;
            let mut a_l2_sq = 0.0_f64;
            for &a_rk in a_row {
                a_l2_sq = (a_l2_sq + (a_rk * a_rk).next_up()).next_up();
            }
            max_row_l2 = max_row_l2.max(a_l2_sq.sqrt().next_up());
            for (c, j_col) in j_cols.iter().enumerate() {
                let mut prod = Iv::ZERO;
                for (&a_rk, &j_kc) in a_row.iter().zip(j_col) {
                    let term = Iv::point(a_rk)?.mul(j_kc)?;
                    prod = prod.add(term)?;
                }
                let entry = if r == c {
                    Iv::ONE.sub(prod)?
                } else {
                    Iv::ZERO.sub(prod)?
                };
                row_sum = (row_sum + entry.abs_max()).next_up();
                if !row_sum.is_finite() {
                    valid = false;
                    break;
                }
            }
            if !valid {
                break;
            }
            rho = rho.max(row_sum);
        }
        if !valid || !rho.is_finite() || rho >= 0.90 {
            continue;
        }
        let denom = (1.0 - rho).next_down();
        if denom <= 0.0 {
            continue;
        }
        let eta_native = ((max_row_l2 * lift_bound_mm).next_up() / denom).next_up();
        let min_width = free
            .into_iter()
            .map(|idx| full_domains[idx][1] - full_domains[idx][0])
            .fold(f64::INFINITY, f64::min);
        let eta_norm = (eta_native / min_width.max(1e-12)).next_up();
        if eta_norm.is_finite() {
            return Ok(Some(eta_norm));
        }
    }
    Ok(None)
}
