//! Bounded, unequal-radius intersecting top bands. The common native trim
//! uses a regular square-root height coordinate and independently bounded
//! cubic Hermite arcs. No general surface intersection solver is used.
use crate::{
    intersection::validate_paired_pcurves,
    nurbs::Surface,
    solid_fillet::{axis, Result, SolidFilletError, UV, W},
    trim::UvCurve,
};

#[derive(Clone, Copy, Debug)]
struct Iv {
    lo: f64,
    hi: f64,
}
impl Iv {
    fn exact(x: f64) -> Self {
        Self { lo: x, hi: x }
    }
    fn round(lo: f64, hi: f64) -> Self {
        Self {
            lo: lo.next_down(),
            hi: hi.next_up(),
        }
    }
    fn add(self, b: Self) -> Self {
        Self::round(self.lo + b.lo, self.hi + b.hi)
    }
    fn sub(self, b: Self) -> Self {
        Self::round(self.lo - b.hi, self.hi - b.lo)
    }
    fn valid(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite() && self.lo <= self.hi
    }
    fn mul(self, b: Self) -> Self {
        let p = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        if p.iter().any(|x| !x.is_finite()) {
            return Self::exact(f64::NAN);
        }
        Self::round(
            p.into_iter().fold(f64::INFINITY, f64::min),
            p.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
    fn div(self, b: Self) -> Result<Self> {
        if !self.valid() || !b.valid() || b.lo <= 0. {
            return Err(SolidFilletError::Geometry);
        }
        Ok(self.mul(Self::round(1. / b.hi, 1. / b.lo)))
    }
    fn sqrt(self) -> Result<Self> {
        if !self.valid() || self.lo <= 0. {
            return Err(SolidFilletError::Geometry);
        }
        Ok(Self::round(self.lo.sqrt(), self.hi.sqrt()))
    }
    fn abs(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
    fn mid(self) -> f64 {
        self.lo * 0.5 + self.hi * 0.5
    }
}

// Coefficients f^(k)/k!, k=0..4, over the entire parameter interval.
// Standard product, positive quotient and positive square-root series.
#[derive(Clone, Copy)]
struct Jet([Iv; 5]);
impl Jet {
    fn constant(x: Iv) -> Self {
        let mut q = [Iv::exact(0.); 5];
        q[0] = x;
        Self(q)
    }
    fn scalar(x: f64) -> Self {
        Self::constant(Iv::exact(x))
    }
    fn parameter(x: Iv) -> Self {
        let mut q = Self::constant(x);
        q.0[1] = Iv::exact(1.);
        q
    }
    fn add(self, b: Self) -> Self {
        Self(std::array::from_fn(|i| self.0[i].add(b.0[i])))
    }
    fn sub(self, b: Self) -> Self {
        Self(std::array::from_fn(|i| self.0[i].sub(b.0[i])))
    }
    fn mul(self, b: Self) -> Self {
        Self(std::array::from_fn(|n| {
            (0..=n).fold(Iv::exact(0.), |s, k| s.add(self.0[k].mul(b.0[n - k])))
        }))
    }
    fn div(self, b: Self) -> Result<Self> {
        let mut q = [Iv::exact(0.); 5];
        for n in 0..5 {
            let mut v = self.0[n];
            for k in 1..=n {
                v = v.sub(b.0[k].mul(q[n - k]));
            }
            q[n] = v.div(b.0[0])?;
        }
        Ok(Self(q))
    }
    fn sqrt(self) -> Result<Self> {
        let mut q = [Iv::exact(0.); 5];
        q[0] = self.0[0].sqrt()?;
        let den = q[0].mul(Iv::exact(2.));
        for n in 1..5 {
            let mut v = self.0[n];
            for k in 1..n {
                v = v.sub(q[k].mul(q[n - k]));
            }
            q[n] = v.div(den)?;
        }
        Ok(Self(q))
    }
}

// The common parameter t is normalized w / sqrt(min radius).
// Return native UV jets, south first, east second, top to junction.
fn chart(rs: f64, re: f64, a: f64, b: f64, t: Iv) -> Result<[[Jet; 2]; 2]> {
    let w = Jet::parameter(t).mul(Jet::constant(Iv::exact(rs.min(re)).sqrt()?));
    let ww = w.mul(w);
    let profile = |r: f64| -> Result<(Jet, Jet)> {
        let rd = Jet::scalar(r);
        let c = w.mul(Jet::scalar(2. * r).sub(ww).sqrt()?);
        let q = rd.sub(ww).div(rd.add(c))?;
        // Analytic rational quarter-circle parameter. The ideal weight
        // is outward enclosed; actual stored-weight error is bounded below.
        let wt = Jet::constant(Iv::exact(0.5).sqrt()?);
        let v = q.div(wt.add(Jet::scalar(1.).sub(wt).mul(q)))?;
        Ok((rd.sub(c), v))
    };
    let (ds, vs) = profile(rs)?;
    let (de, ve) = profile(re)?;
    Ok([
        [Jet::scalar(1.).sub(de.div(Jet::scalar(a))?), vs],
        [ds.div(Jet::scalar(b))?, ve],
    ])
}

fn endpoint(j: [[Jet; 2]; 2], t: f64, rs: f64, re: f64) -> [UV; 2] {
    let mut p = std::array::from_fn(|s| std::array::from_fn(|k| j[s][k].0[0].mid()));
    if t == 0. {
        p[0][1] = 1.;
        p[1][1] = 1.;
    } else if t == 1. {
        if rs < re {
            p[0][1] = 0.;
            p[1][0] = 0.;
        } else {
            p[1][1] = 0.;
            p[0][0] = 1.;
        }
    }
    p
}

// Return candidate controls and an upper bound on the exact analytic UV
// error. For cubic Hermite at both endpoints, |f-H| <= h^4 M4 /384,
// equivalently h^4 sup |f^(4)/4!| /16. The actual binary64 controls are
// additionally enclosed against the ideal interval Hermite controls.
fn controls(rs: f64, re: f64, a: f64, b: f64, lo: f64, hi: f64) -> Result<([[UV; 4]; 2], f64)> {
    let left = chart(rs, re, a, b, Iv::exact(lo))?;
    let right = chart(rs, re, a, b, Iv::exact(hi))?;
    let whole = chart(rs, re, a, b, Iv { lo, hi })?;
    let p = endpoint(left, lo, rs, re);
    let q = endpoint(right, hi, rs, re);
    let h = Iv::exact(hi).sub(Iv::exact(lo));
    let h3 = h.div(Iv::exact(3.))?;
    let h4 = h.mul(h).mul(h).mul(h);
    let mut c = [[[0.; 2]; 4]; 2];
    let mut bound = 0.0_f64;
    for s in 0..2 {
        let mut errors = [0.; 2];
        for k in 0..2 {
            let ideals = [
                left[s][k].0[0],
                left[s][k].0[0].add(h3.mul(left[s][k].0[1])),
                right[s][k].0[0].sub(h3.mul(right[s][k].0[1])),
                right[s][k].0[0],
            ];
            if ideals.iter().any(|x| !x.valid()) || !whole[s][k].0[4].valid() {
                return Err(SolidFilletError::Geometry);
            }
            let mut values = [p[s][k], ideals[1].mid(), ideals[2].mid(), q[s][k]];
            // Physical derivative vanishes at the smaller-radius band
            // onset for the other band's axial coordinate. Keep the exact
            // endpoint contact while validating the resulting control error.
            if hi == 1. && ((rs < re && s == 1 && k == 0) || (re < rs && s == 0 && k == 0)) {
                values[2] = values[3];
            }
            let roundoff = values
                .iter()
                .zip(ideals)
                .map(|(&x, y)| Iv::exact(x).sub(y).abs())
                .fold(0., f64::max);
            let rem = h4
                .mul(Iv::exact(whole[s][k].0[4].abs()))
                .div(Iv::exact(16.))?;
            errors[k] = Iv::exact(roundoff).add(rem).hi;
            for i in 0..4 {
                c[s][i][k] = values[i];
            }
            let monotone = values.windows(2).all(|v| {
                if s == 0 && k == 0 {
                    v[0] <= v[1]
                } else {
                    v[0] >= v[1]
                }
            });
            if !monotone
                || values
                    .iter()
                    .any(|v| !v.is_finite() || !(0. ..=1.).contains(v))
            {
                return Err(SolidFilletError::Geometry);
            }
        }
        // For this actual quarter-circle rational biquadratic, with positive
        // denominator >= W, a conservative derivative bound is 16*r in
        // the circular native axis. The axial derivative equals side length.
        let l = if s == 0 { a } else { b };
        let r = if s == 0 { rs } else { re };
        // Stored W differs from ideal sqrt(1/2) by <= this outward
        // bound. Rational barycenter perturbation is at most
        // 4*r*weight_error because the control diameter is sqrt(2)*r
        // and the actual positive denominator is >= W > 1/2.
        let weight_error = Iv::exact(W).sub(Iv::exact(0.5).sqrt()?).abs();
        let phys = Iv::exact(l)
            .mul(Iv::exact(errors[0]))
            .add(Iv::exact(16. * r).mul(Iv::exact(errors[1])))
            .add(Iv::exact(4. * r).mul(Iv::exact(weight_error)));
        if !phys.valid() {
            return Err(SolidFilletError::Geometry);
        }
        bound = bound.max(phys.hi);
    }
    Ok((c, bound))
}

/// Deterministic bounded subdivision; exact original paired native support
/// certificate is independently required after the true-map bound.
pub(super) fn miter_arcs(
    supports: [&Surface; 2],
    rs: f64,
    re: f64,
    a: f64,
    b: f64,
) -> Result<[Vec<UvCurve>; 2]> {
    let mut output = [Vec::new(), Vec::new()];
    let mut work = vec![(0., 1., 0)];
    while let Some((lo, hi, depth)) = work.pop() {
        let candidate = controls(rs, re, a, b, lo, hi).and_then(|(c, bound)| {
            // Reserve margin for both sides and existing paired lift.
            if !bound.is_finite() || bound > 2e-8 {
                return Err(SolidFilletError::Geometry);
            }
            let cubic = axis(3)?;
            let curves = c.map(|p| UvCurve::new(cubic.clone(), p.to_vec(), vec![1.; 4]));
            let [x, y] = curves;
            let x = x.map_err(|_| SolidFilletError::Geometry)?;
            let y = y.map_err(|_| SolidFilletError::Geometry)?;
            validate_paired_pcurves(supports[0], supports[1], &x, &y, 1e-7)
                .map_err(|_| SolidFilletError::Geometry)?;
            Ok([x, y])
        });
        match candidate {
            Ok([x, y]) => {
                output[0].push(x);
                output[1].push(y);
                if output[0].len() > 240 {
                    return Err(SolidFilletError::Geometry);
                }
            }
            Err(_) if depth < 9 => {
                let mid = (lo + hi) * 0.5;
                work.push((mid, hi, depth + 1));
                work.push((lo, mid, depth + 1));
            }
            Err(e) => return Err(e),
        }
    }
    Ok(output)
}

use super::{
    bottom, corner_point, preserve_side, side_line, side_quarter, tangent, top, BoxFillet,
    OrthogonalBoxSolid, CORNERS, SIDE_IDS,
};
use crate::{
    sewing::{sew_closed_native_region_shell, NativeSewFace},
    shell_boolean::measure_shell,
    solid_fillet::{line, SEAM},
};

fn rev(c: &UvCurve) -> Result<UvCurve> {
    c.reversed_bezier().map_err(|_| SolidFilletError::Geometry)
}
fn first(c: &UvCurve) -> UV {
    c.poles()[0]
}
fn last(c: &UvCurve) -> UV {
    *c.poles().last().expect("nonempty native arc")
}
fn band(source: &OrthogonalBoxSolid, k: usize, r: f64) -> Result<Surface> {
    let mut poles = Vec::with_capacity(6);
    let mut weights = Vec::with_capacity(6);
    for j in 0..3 {
        for c in [CORNERS[k], CORNERS[k + 1]] {
            let mut p = corner_point(source.min, source.max, c);
            p[2] = if j == 0 {
                source.max[2] - r
            } else {
                source.max[2]
            };
            if j == 2 {
                p[1 - k] += if k == 0 { r } else { -r };
            }
            poles.push(p);
        }
        weights.extend([if j == 1 { W } else { 1. }; 2]);
    }
    Surface::new(axis(1)?, axis(2)?, poles, weights).map_err(|_| SolidFilletError::Geometry)
}
fn side_arc_end(k: usize, c: &UvCurve) -> UV {
    let p = last(c);
    if k == 0 {
        [p[1], p[0]]
    } else {
        p
    }
}
fn add_side(
    source: &OrthogonalBoxSolid,
    faces: &mut Vec<NativeSewFace>,
    k: usize,
    curves: Vec<UvCurve>,
    vertices: Vec<u64>,
) -> Result<()> {
    faces.push(preserve_side(
        &source.shell.faces()[SIDE_IDS[k] - 1],
        curves,
        vertices,
    )?);
    Ok(())
}

pub(super) fn inset_at_w(r: f64, w: f64) -> f64 {
    if w >= r.sqrt() {
        0.
    } else {
        r - w * (2. * r - w * w).sqrt()
    }
}
pub(super) fn integral(f: impl Fn(f64) -> f64, lo: f64, hi: f64, cuts: &[f64]) -> f64 {
    let mut stations = vec![lo, hi];
    stations.extend(cuts.iter().copied().filter(|t| *t > lo && *t < hi));
    stations.sort_by(f64::total_cmp);
    stations.dedup();
    stations
        .windows(2)
        .map(|w| {
            const N: usize = 1024;
            let d = (w[1] - w[0]) / N as f64;
            let mut sum = f(w[0]) + f(w[1]);
            for i in 1..N {
                sum += if i % 2 == 0 { 2. } else { 4. } * f(w[0] + i as f64 * d);
            }
            sum * d / 3.
        })
        .sum()
}
fn physical_mass(a: f64, b: f64, h: f64, rs: f64, re: f64) -> [f64; 2] {
    let cuts = [rs.sqrt(), re.sqrt()];
    let x = |w| a - inset_at_w(re, w);
    let y = |w| b - inset_at_w(rs, w);
    let v = integral(|w| 2. * w * x(w) * y(w), 0., h.sqrt(), &cuts);
    let s = a * b
        + (a - re) * (b - rs)
        + integral(|w| 2. * w * x(w), rs.sqrt(), h.sqrt(), &cuts)
        + integral(|w| 2. * w * y(w), re.sqrt(), h.sqrt(), &cuts)
        + integral(|w| 2. * w * x(w), 0., h.sqrt(), &cuts)
        + integral(|w| 2. * w * y(w), 0., h.sqrt(), &cuts)
        + integral(
            |w| 2. * rs * x(w) / (2. * rs - w * w).sqrt(),
            0.,
            rs.sqrt(),
            &cuts,
        )
        + integral(
            |w| 2. * re * y(w) / (2. * re - w * w).sqrt(),
            0.,
            re.sqrt(),
            &cuts,
        );
    [v, s]
}

// Knuth TwoSum: refuse source coordinate or radius shifts that are not
// represented exactly at this bounded first source profile.
pub(super) fn exact_sum(a: f64, b: f64) -> bool {
    let z = a + b;
    let t = z - a;
    z.is_finite() && (a - (z - t)) + (b - t) == 0.
}

impl OrthogonalBoxSolid {
    /// Exactly two selected adjacent top edges: south and east. Independent
    /// radii, bounded physical miter (G0 between the two circular supports).
    /// The legacy equal-radius case delegates to the unchanged exact route.
    pub fn fillet_south_east_top_edges_unequal(&self, rs: f64, re: f64) -> Result<BoxFillet> {
        let [a, b, h]: [f64; 3] = std::array::from_fn(|i| self.max[i] - self.min[i]);
        let chosen = [true, true, false, false];
        if !rs.is_finite()
            || !re.is_finite()
            || rs <= 1e-4
            || re <= 1e-4
            || h - rs <= 1e-4
            || h - re <= 1e-4
            || a - re <= 1e-4
            || b - rs <= 1e-4
        {
            return Err(SolidFilletError::InvalidInput);
        }
        if rs == re {
            return self.fillet_top_edges(chosen, rs);
        }
        // Guarantee that ideal physical source poles and dimensions coincide
        // with their stored binary64 values; no hidden world translation or
        // shift roundoff is omitted from the analytic trim certificate.
        if (0..3).any(|i| !exact_sum(self.max[i], -self.min[i]))
            || !exact_sum(self.max[2], -rs)
            || !exact_sum(self.max[2], -re)
            || !exact_sum(self.min[1], rs)
            || !exact_sum(self.max[0], -re)
        {
            return Err(SolidFilletError::Geometry);
        }
        // Bounded source profile. Any out-of-budget trim proof refuses.
        let ss = band(self, 0, rs)?;
        let es = band(self, 1, re)?;
        let [sm, em] = miter_arcs([&ss, &es], rs, re, a, b)?;
        let n = sm.len();
        if n == 0 || em.len() != n {
            return Err(SolidFilletError::Geometry);
        }
        let st = first(&sm[0]);
        let et = first(&em[0]);
        let sj = last(&sm[n - 1]);
        let ej = last(&em[n - 1]);
        let (low, junction) = (tangent(1), 301);
        let ts = (h - rs) / h;
        let te = (h - re) / h;
        let mut faces = Vec::with_capacity(8);
        // South. The larger east band terminates on the original south
        // plane below the smaller band's onset, then meets the south band.
        let mut sc = vec![
            side_line(0, [0., 0.], [1., 0.])?,
            side_line(0, [1., 0.], [1., ts.min(te)])?,
        ];
        let mut sv = vec![bottom(0), bottom(1), low];
        if rs < re {
            let c = side_quarter(0, [[1., te], [1., 1.], [1. - re / a, 1.]])?
                .split_bezier(ej[1])
                .map_err(|_| SolidFilletError::Geometry)?
                .0;
            let m = side_arc_end(0, &c);
            sc.push(c);
            sc.push(side_line(0, m, [0., ts])?);
            sv.push(junction);
        } else {
            sc.push(side_line(0, [1., ts], [0., ts])?);
        }
        sc.push(side_line(0, [0., ts], [0., 0.])?);
        sv.push(tangent(0));
        add_side(self, &mut faces, 0, sc, sv)?;
        // East. Symmetric exact partial rational quarter arc when south is larger.
        let mut ec = vec![
            side_line(1, [0., 0.], [1., 0.])?,
            side_line(1, [1., 0.], [1., te])?,
        ];
        let mut ev = vec![bottom(1), bottom(2), tangent(2)];
        if rs > re {
            let c = side_quarter(1, [[0., ts], [0., 1.], [rs / b, 1.]])?
                .split_bezier(sj[1])
                .map_err(|_| SolidFilletError::Geometry)?
                .0;
            let m = side_arc_end(1, &c);
            ec.push(side_line(1, [1., te], m)?);
            ec.push(rev(&c)?);
            ev.push(junction);
        } else {
            ec.push(side_line(1, [1., te], [0., te])?);
        }
        ec.push(side_line(1, [0., ts.min(te)], [0., 0.])?);
        ev.push(low);
        add_side(self, &mut faces, 1, ec, ev)?;
        // North and west original planes; complete rational end arcs.
        add_side(
            self,
            &mut faces,
            2,
            vec![
                side_line(2, [0., 0.], [1., 0.])?,
                side_line(2, [1., 0.], [1., 1.])?,
                side_line(2, [1., 1.], [re / a, 1.])?,
                side_quarter(2, [[re / a, 1.], [0., 1.], [0., te]])?,
                side_line(2, [0., te], [0., 0.])?,
            ],
            vec![
                bottom(2),
                bottom(3),
                top(3, &chosen),
                top(2, &chosen),
                tangent(2),
            ],
        )?;
        add_side(
            self,
            &mut faces,
            3,
            vec![
                side_line(3, [0., 0.], [1., 0.])?,
                side_line(3, [1., 0.], [1., ts])?,
                side_quarter(3, [[1., ts], [1., 1.], [1. - rs / b, 1.]])?,
                side_line(3, [1. - rs / b, 1.], [0., 1.])?,
                side_line(3, [0., 1.], [0., 0.])?,
            ],
            vec![
                bottom(3),
                bottom(0),
                tangent(0),
                top(0, &chosen),
                top(3, &chosen),
            ],
        )?;
        faces.push(self.shell.faces()[4].clone());
        let upper = &self.shell.faces()[5];
        faces.push(super::super::keyed_face(
            upper.id,
            upper.region.surface().clone(),
            super::super::rect([
                [0., rs / b],
                [1. - re / a, rs / b],
                [1. - re / a, 1.],
                [0., 1.],
            ])?,
            &[
                top(0, &chosen),
                top(1, &chosen),
                top(2, &chosen),
                top(3, &chosen),
            ],
            upper.reversed,
        )?);
        // Allocate stable paired segment vertex IDs from top to junction.
        let shared: Vec<u64> = (0..=n)
            .map(|k| {
                if k == 0 {
                    top(1, &chosen)
                } else if k == n {
                    junction
                } else {
                    400 + k as u64
                }
            })
            .collect();
        let mut sb = vec![line([0., 0.], if rs < re { sj } else { [1., 0.] })?];
        let mut sbv = vec![tangent(0), if rs < re { junction } else { low }];
        if rs > re {
            sb.push(line([1., 0.], sj)?);
            sbv.push(junction);
        }
        for i in (0..n).rev() {
            sb.push(rev(&sm[i])?);
            sbv.push(shared[i]);
        }
        sb.push(line(st, [0., 1.])?);
        sbv.push(top(0, &chosen));
        sb.push(line([0., 1.], [0., 0.])?);
        faces.push(super::super::keyed_face(7, ss, sb, &sbv, false)?);
        let eb0 = if rs > re { ej } else { [0., 0.] };
        let mut eb = vec![
            line(eb0, [1., 0.])?,
            line([1., 0.], [1., 1.])?,
            line([1., 1.], et)?,
        ];
        let mut ebv = vec![
            if rs > re { junction } else { low },
            tangent(2),
            top(2, &chosen),
            top(1, &chosen),
        ];
        for i in 0..n {
            eb.push(em[i].clone());
            ebv.push(shared[i + 1]);
        }
        if rs < re {
            eb.push(line(ej, eb0)?);
        } else {
            ebv.pop();
        }
        faces.push(super::super::keyed_face(8, es, eb, &ebv, false)?);
        let shell =
            sew_closed_native_region_shell(&faces, SEAM).map_err(|_| SolidFilletError::Sewing)?;
        let m = measure_shell(&shell).map_err(|_| SolidFilletError::Measurement)?;
        let [v, s] = physical_mass(a, b, h, rs, re);
        if !m.volume_mm3.is_finite()
            || m.volume_mm3 <= 0.
            || !m.area_mm2.is_finite()
            || !v.is_finite()
            || !s.is_finite()
            || (m.volume_mm3 - v).abs() > 1e-7 * v.max(1.)
            || (m.area_mm2 - s).abs() > 1e-7 * s.max(1.)
        {
            return Err(SolidFilletError::Measurement);
        }
        Ok(BoxFillet {
            original: self.clone(),
            shell,
        })
    }
}
