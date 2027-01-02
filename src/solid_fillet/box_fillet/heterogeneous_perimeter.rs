//! Simultaneous bounded native top perimeter with independent radius laws.
use super::heterogeneous_miter::{exact_sum, inset_at_w, integral, miter_arcs};
use super::{
    bottom, corner_point, keyed_face, miter_uv, preserve_side, side_line, side_quarter, side_uv,
    tangent, top, BoxFillet, OrthogonalBoxSolid, CORNERS, SIDE_IDS,
};
use crate::{
    nurbs::Surface,
    sewing::sew_closed_native_region_shell,
    shell_boolean::measure_shell,
    solid_fillet::{axis, line, Result, SolidFilletError, P, SEAM, UV, W},
    trim::UvCurve,
};
fn rev(c: &UvCurve) -> Result<UvCurve> {
    c.reversed_bezier().map_err(|_| SolidFilletError::Geometry)
}
fn first(c: &UvCurve) -> UV {
    c.poles()[0]
}
fn last(c: &UvCurve) -> UV {
    *c.poles().last().expect("nonempty arc")
}
fn band(source: &OrthogonalBoxSolid, k: usize, r: f64) -> Result<Surface> {
    let mut poles = Vec::with_capacity(6);
    let mut weights = Vec::with_capacity(6);
    for j in 0..3 {
        for c in [CORNERS[k], CORNERS[(k + 1) % 4]] {
            let mut p = corner_point(source.min, source.max, c);
            p[2] = if j == 0 {
                source.max[2] - r
            } else {
                source.max[2]
            };
            if j == 2 {
                p[1 - k % 2] += if k == 0 || k == 3 { r } else { -r };
            }
            poles.push(p);
        }
        weights.extend([if j == 1 { W } else { 1. }; 2]);
    }
    Surface::new(axis(1)?, axis(2)?, poles, weights).map_err(|_| SolidFilletError::Geometry)
}
#[derive(Default)]
struct Path {
    curves: Vec<UvCurve>,
    ids: Vec<u64>,
}
impl Path {
    fn start(id: u64) -> Self {
        Self {
            curves: vec![],
            ids: vec![id],
        }
    }
    fn push(&mut self, c: UvCurve, end: u64) {
        self.curves.push(c);
        self.ids.push(end);
    }
    fn append(&mut self, p: &Self) -> Result<()> {
        if self.ids.last() != p.ids.first() {
            return Err(SolidFilletError::Geometry);
        }
        self.curves.extend(p.curves.iter().cloned());
        self.ids.extend_from_slice(&p.ids[1..]);
        Ok(())
    }
    fn reverse(&self) -> Result<Self> {
        Ok(Self {
            curves: self.curves.iter().rev().map(rev).collect::<Result<_>>()?,
            ids: self.ids.iter().rev().copied().collect(),
        })
    }
    fn closed(mut self) -> Result<(Vec<UvCurve>, Vec<u64>)> {
        if self.ids.pop() != self.ids.first().copied() {
            return Err(SolidFilletError::Geometry);
        }
        Ok((self.curves, self.ids))
    }
}
struct Corner {
    low: u64,
    low_z: f64,
    junction: u64,
    prev: Path,
    next: Path,
    prev_end_param: f64,
    next_end_param: f64,
}
fn corner(
    k: usize,
    r: [f64; 4],
    size: P,
    supports: &[Option<Surface>; 4],
    chosen: &[bool; 4],
    counter: &mut u64,
) -> Result<Corner> {
    let i = (k + 3) % 4;
    let a = r[i];
    let b = r[k];
    let hi = top(k, chosen);
    let low = if a.max(b) > 0. { tangent(k) } else { hi };
    let j = if a > 0. && b > 0. && a != b {
        300 + k as u64
    } else if a > 0. && b > 0. {
        low
    } else {
        hi
    };
    let mut prev = Path::start(low);
    let mut next = Path::start(low);
    let mut pv = 1.;
    let mut nv = 1.;
    if a > 0. && b > 0. {
        let [pm, nm] = if a == b {
            [
                vec![rev(&miter_uv(b / size[i % 2], true)?)?],
                vec![rev(&miter_uv(a / size[k % 2], false)?)?],
            ]
        } else {
            miter_arcs(
                [
                    supports[i].as_ref().ok_or(SolidFilletError::Geometry)?,
                    supports[k].as_ref().ok_or(SolidFilletError::Geometry)?,
                ],
                a,
                b,
                size[i % 2],
                size[k % 2],
            )?
        };
        if pm.is_empty() || pm.len() != nm.len() {
            return Err(SolidFilletError::Geometry);
        }
        let p = last(pm.last().unwrap());
        let n = last(nm.last().unwrap());
        pv = p[1];
        nv = n[1];
        if a > b {
            prev.push(line([1., 0.], p)?, j);
            next = Path::start(j);
        } else if b > a {
            next.push(line([0., 0.], n)?, j);
            prev = Path::start(j);
        }
        let mut ids = vec![hi];
        for _ in 1..pm.len() {
            if *counter >= 1000 {
                return Err(SolidFilletError::Geometry);
            }
            ids.push(*counter);
            *counter += 1;
        }
        ids.push(j);
        for l in (0..pm.len()).rev() {
            prev.push(rev(&pm[l])?, ids[l]);
            next.push(rev(&nm[l])?, ids[l]);
        }
    } else if a > 0. {
        prev.push(line([1., 0.], [1., 1.])?, hi);
    } else if b > 0. {
        next.push(line([0., 0.], [0., 1.])?, hi);
    }
    Ok(Corner {
        low,
        low_z: 1. - a.max(b) / size[2],
        junction: j,
        prev,
        next,
        prev_end_param: pv,
        next_end_param: nv,
    })
}
/// Original side-plane path from corner low to its retained horizontal boundary.
fn side_end(k: usize, left: bool, r: [f64; 4], size: P, c: &Corner) -> Result<(Path, UV)> {
    let other = if left { (k + 3) % 4 } else { (k + 1) % 4 };
    let x = if left { 0. } else { 1. };
    let mut p = Path::start(c.low);
    if r[other] <= r[k] {
        return Ok((p, side_uv(k, [x, c.low_z])));
    }
    let dx = r[other] / size[k % 2];
    let q = side_quarter(
        k,
        [[x, c.low_z], [x, 1.], [if left { dx } else { 1. - dx }, 1.]],
    )?;
    let t = if left {
        c.prev_end_param
    } else {
        c.next_end_param
    };
    let q = if r[k] == 0. {
        q
    } else {
        q.split_bezier(t).map_err(|_| SolidFilletError::Geometry)?.0
    };
    let end = last(&q);
    p.push(q, c.junction);
    Ok((p, end))
}
fn band_mid(k: usize, r: [f64; 4], size: P) -> f64 {
    let l = r[(k + 3) % 4] / size[k % 2];
    let h = 1. - r[(k + 1) % 4] / size[k % 2];
    0.5 * (l + h)
}
fn top_point(k: usize, t: f64, r: [f64; 4], size: P) -> UV {
    match k {
        0 => [t, r[0] / size[1]],
        1 => [1. - r[1] / size[0], t],
        2 => [1. - t, 1. - r[2] / size[1]],
        _ => [r[3] / size[0], 1. - t],
    }
}
fn side_mid(k: usize) -> u64 {
    310 + k as u64
}
fn top_mid(k: usize) -> u64 {
    320 + k as u64
}
fn physical_mass(size: P, r: [f64; 4]) -> [f64; 2] {
    let [a, b, h] = size;
    let cuts = r.map(f64::sqrt);
    let len = |k: usize, w: f64| {
        size[k % 2] - inset_at_w(r[(k + 1) % 4], w) - inset_at_w(r[(k + 3) % 4], w)
    };
    let v = integral(|w| 2. * w * len(0, w) * len(1, w), 0., h.sqrt(), &cuts);
    let mut s = a * b + len(0, 0.) * len(1, 0.);
    for k in 0..4 {
        s += integral(|w| 2. * w * len(k, w), cuts[k], h.sqrt(), &cuts);
        if r[k] > 0. {
            s += integral(
                |w| 2. * r[k] * len(k, w) / (2. * r[k] - w * w).sqrt(),
                0.,
                cuts[k],
                &cuts,
            );
        }
    }
    [v, s]
}
impl OrthogonalBoxSolid {
    /// Independently selected radii at south, east, north and west edges. Native
    /// G1 to original planes; inter-band miters are G0 (not a corner blend).
    pub fn fillet_top_edges_heterogeneous(&self, radii: [Option<f64>; 4]) -> Result<BoxFillet> {
        let size: P = std::array::from_fn(|i| self.max[i] - self.min[i]);
        let chosen = radii.map(|r| r.is_some());
        let r = radii.map(|r| r.unwrap_or(0.));
        if !chosen.iter().any(|&v| v)
            || radii
                .iter()
                .flatten()
                .any(|&x| !x.is_finite() || x <= 1e-4 || size[2] - x <= 1e-4)
            || size[0] - r[1] - r[3] <= 1e-4
            || size[1] - r[0] - r[2] <= 1e-4
        {
            return Err(SolidFilletError::InvalidInput);
        }
        let first_r = *radii
            .iter()
            .flatten()
            .next()
            .ok_or(SolidFilletError::InvalidInput)?;
        if radii.iter().flatten().all(|&v| v == first_r) {
            return self.fillet_top_edges(chosen, first_r);
        }
        if chosen == [true, true, false, false] {
            return self.fillet_south_east_top_edges_unequal(r[0], r[1]);
        }
        // Preserve the source coordinate and radius exact-sum guard of the old pair solver.
        if (0..3).any(|i| !exact_sum(self.max[i], -self.min[i]))
            || (0..4).any(|k| {
                chosen[k]
                    && (!exact_sum(self.max[2], -r[k])
                        || !exact_sum(
                            if k == 0 || k == 3 {
                                self.min[1 - k % 2]
                            } else {
                                self.max[1 - k % 2]
                            },
                            if k == 0 || k == 3 { r[k] } else { -r[k] },
                        ))
            })
        {
            return Err(SolidFilletError::Geometry);
        }
        let mut supports: [Option<Surface>; 4] = [None, None, None, None];
        for k in 0..4 {
            if chosen[k] {
                supports[k] = Some(band(self, k, r[k])?);
            }
        }
        let mut corners = Vec::with_capacity(4);
        let mut counter = 400;
        for k in 0..4 {
            corners.push(corner(k, r, size, &supports, &chosen, &mut counter)?);
        }
        let mut faces = Vec::with_capacity(10);
        for k in 0..4 {
            let next = (k + 1) % 4;
            let l = &corners[k];
            let rr = &corners[next];
            let (lp, lu) = side_end(k, true, r, size, l)?;
            let (rp, ru) = side_end(k, false, r, size, rr)?;
            let mut path = Path::start(bottom(k));
            path.push(side_line(k, [0., 0.], [1., 0.])?, bottom(next));
            path.push(side_line(k, [1., 0.], [1., rr.low_z])?, rr.low);
            path.append(&rp)?;
            if chosen[k] {
                let t = band_mid(k, r, size);
                let m = side_uv(k, [t, (size[2] - r[k]) / size[2]]);
                path.push(line(ru, m)?, side_mid(k));
                path.push(line(m, lu)?, *lp.ids.last().unwrap());
            } else {
                path.push(line(ru, lu)?, *lp.ids.last().unwrap());
            }
            path.append(&lp.reverse()?)?;
            path.push(side_line(k, [0., l.low_z], [0., 0.])?, bottom(k));
            let (cs, vs) = path.closed()?;
            faces.push(preserve_side(&self.shell.faces()[SIDE_IDS[k] - 1], cs, vs)?);
        }
        faces.push(self.shell.faces()[4].clone());
        let u = &self.shell.faces()[5];
        let upper = [
            [r[3] / size[0], r[0] / size[1]],
            [1. - r[1] / size[0], r[0] / size[1]],
            [1. - r[1] / size[0], 1. - r[2] / size[1]],
            [r[3] / size[0], 1. - r[2] / size[1]],
        ];
        let mut cap = Path::start(top(0, &chosen));
        for k in 0..4 {
            let mut begin = upper[k];
            let end = upper[(k + 1) % 4];
            if chosen[k] {
                let mid = top_point(k, band_mid(k, r, size), r, size);
                cap.push(line(begin, mid)?, top_mid(k));
                begin = mid;
            }
            cap.push(line(begin, end)?, top((k + 1) % 4, &chosen));
        }
        let (cs, vs) = cap.closed()?;
        faces.push(keyed_face(
            u.id,
            u.region.surface().clone(),
            cs,
            &vs,
            u.reversed,
        )?);
        for k in 0..4 {
            if !chosen[k] {
                continue;
            }
            let left = &corners[k].next;
            let right = &corners[(k + 1) % 4].prev;
            let lb = first(left.curves.first().ok_or(SolidFilletError::Geometry)?);
            let rb = first(right.curves.first().ok_or(SolidFilletError::Geometry)?);
            let lt = last(left.curves.last().unwrap());
            let rt = last(right.curves.last().unwrap());
            let mid = band_mid(k, r, size);
            let m0 = [mid, 0.];
            let m1 = [mid, 1.];
            // Exact axial separator lies inside every section because adjacent insets
            // increase monotonically to their top values. Both restrictions retain the
            // same immutable support; no new approximating surface or trim-cap change.
            let support = supports[k].take().ok_or(SolidFilletError::Geometry)?;
            let mut l = Path::start(left.ids[0]);
            l.push(line(lb, m0)?, side_mid(k));
            l.push(line(m0, m1)?, top_mid(k));
            l.push(line(m1, lt)?, *left.ids.last().unwrap());
            l.append(&left.reverse()?)?;
            let (cs, vs) = l.closed()?;
            faces.push(keyed_face(7 + k as u64, support.clone(), cs, &vs, false)?);
            let mut rr = Path::start(side_mid(k));
            rr.push(line(m0, rb)?, right.ids[0]);
            rr.append(right)?;
            rr.push(line(rt, m1)?, top_mid(k));
            rr.push(line(m1, m0)?, side_mid(k));
            let (cs, vs) = rr.closed()?;
            faces.push(keyed_face(11 + k as u64, support, cs, &vs, false)?);
        }
        let shell =
            sew_closed_native_region_shell(&faces, SEAM).map_err(|_| SolidFilletError::Sewing)?;
        let m = measure_shell(&shell).map_err(|_| SolidFilletError::Measurement)?;
        let [v, s] = physical_mass(size, r);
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
