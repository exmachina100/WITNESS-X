//! Bounded point winding on a verified two-cap extrusion. No sampled
//! classification, tolerance growth, shell mutation or general ray solver.
use super::normal_sign;
use crate::{
    sewing::{NativeHoledTrimShell, NativeSewFace},
    trim::UvCurve,
    Point,
};
use std::collections::BTreeSet;

#[derive(Clone, Copy)]
struct I {
    lo: f64,
    hi: f64,
}
impl I {
    fn point(x: f64) -> Option<Self> {
        x.is_finite().then_some(Self { lo: x, hi: x })
    }
    fn out(lo: f64, hi: f64) -> Option<Self> {
        let (lo, hi) = (lo.next_down(), hi.next_up());
        (lo.is_finite() && hi.is_finite() && lo <= hi).then_some(Self { lo, hi })
    }
    fn add(self, b: Self) -> Option<Self> {
        Self::out(self.lo + b.lo, self.hi + b.hi)
    }
    fn sub(self, b: Self) -> Option<Self> {
        Self::out(self.lo - b.hi, self.hi - b.lo)
    }
    fn mul(self, b: Self) -> Option<Self> {
        let p = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        if p.iter().any(|x| !x.is_finite()) {
            return None;
        }
        Self::out(
            p.into_iter().fold(f64::INFINITY, f64::min),
            p.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
    fn div_pos(self, b: Self) -> Option<Self> {
        (b.lo > 0.).then_some(())?;
        self.mul(Self::out(1. / b.hi, 1. / b.lo)?)
    }
    fn sign(self) -> Option<bool> {
        if self.lo > 0. {
            Some(true)
        } else if self.hi < 0. {
            Some(false)
        } else {
            None
        }
    }
}
type H = [I; 3]; // relative world X,W and Y,W; third coefficient is weight.
fn point(p: Point, q: Point, w: f64) -> Option<H> {
    let w = I::point(w)?;
    if w.lo <= 0. {
        return None;
    }
    Some([
        I::point(p[0])?.sub(I::point(q[0])?)?.mul(w)?,
        I::point(p[1])?.sub(I::point(q[1])?)?.mul(w)?,
        w,
    ])
}
fn avg(a: H, b: H) -> Option<H> {
    let h = I::point(0.5)?;
    Some([
        a[0].mul(h)?.add(b[0].mul(h)?)?,
        a[1].mul(h)?.add(b[1].mul(h)?)?,
        a[2].mul(h)?.add(b[2].mul(h)?)?,
    ])
}
fn split(mut p: Vec<H>) -> Option<(Vec<H>, Vec<H>)> {
    let mut l = vec![*p.first()?];
    let mut r = vec![*p.last()?];
    while p.len() > 1 {
        p = p
            .windows(2)
            .map(|w| avg(w[0], w[1]))
            .collect::<Option<_>>()?;
        l.push(*p.first()?);
        r.push(*p.last()?);
    }
    r.reverse();
    Some((l, r))
}
// Positive weights confine the complete rational arc to the hull of
// Cartesian controls. A common strict halfspace excludes the entire curve
// and its chord from the caller's closed world-space tolerance square.
fn clear(p: &[H], tol: f64) -> Option<bool> {
    let t = I::point(tol)?;
    let w = p.iter().map(|h| t.mul(h[2])).collect::<Option<Vec<_>>>()?;
    if p.iter().any(|h| h[2].lo <= 0.) {
        return None;
    }
    Some((0..2).any(|k| {
        p.iter().zip(&w).all(|(h, w)| h[k].lo > w.hi)
            || p.iter().zip(&w).all(|(h, w)| h[k].hi < -w.hi)
    }))
}
fn chords(p: Vec<H>, tol: f64, budget: &mut usize) -> Option<Vec<[H; 2]>> {
    let mut out = Vec::new();
    let mut todo = vec![(p, 0)];
    while let Some((p, depth)) = todo.pop() {
        *budget = budget.checked_sub(1)?;
        if clear(&p, tol)? {
            out.push([*p.first()?, *p.last()?]);
        } else {
            if depth >= 28 {
                return None;
            }
            let (l, r) = split(p)?;
            todo.push((r, depth + 1));
            todo.push((l, depth + 1));
        }
    }
    Some(out)
}
// Each certified chord is homotopic to its true arc away from the query.
// Apply a finite family of invertible ray directions; any uncertain endpoint
// sign or crossing determinant refuses that direction, never guesses.
fn winding(chords: &[[H; 2]], k: f64) -> Option<bool> {
    let k = I::point(k)?;
    let project =
        |h: H| -> Option<[I; 2]> { Some([h[0].add(h[1].mul(k)?)?, h[1].sub(h[0].mul(k)?)?]) };
    let mut inside = false;
    for &[a, b] in chords {
        let a = project(a)?;
        let b = project(b)?;
        let sa = a[1].sign()?;
        let sb = b[1].sign()?;
        if sa != sb {
            let det = a[0].mul(b[1])?.sub(a[1].mul(b[0])?)?.sign()?;
            if det == sb {
                inside = !inside;
            }
        }
    }
    Some(inside)
}
#[derive(Clone, Copy)]
struct Cap<'a> {
    face: &'a NativeSewFace,
    z: f64,
    origin: Point,
    end: [Point; 2],
    coord: [usize; 2],
    domain: [[f64; 2]; 2],
}
fn cap(f: &NativeSewFace) -> Option<Cap<'_>> {
    let s = f.region.surface();
    if s.axes().0.degree() != 1 || s.axes().1.degree() != 1 || s.weights() != [1.; 4] {
        return None;
    }
    let [a, b, c, d] = *<&[Point; 4]>::try_from(s.poles()).ok()?;
    let changed = |p: Point| -> Option<usize> {
        let mut x = (0..3).filter(|&k| p[k] != a[k]);
        let k = x.next()?;
        (k < 2 && x.next().is_none()).then_some(k)
    };
    let coord = [changed(b)?, changed(c)?];
    if coord[0] == coord[1]
        || d[coord[0]] != b[coord[0]]
        || d[coord[1]] != c[coord[1]]
        || d[2] != a[2]
    {
        return None;
    }
    Some(Cap {
        face: f,
        z: a[2],
        origin: a,
        end: [b, c],
        coord,
        domain: [s.axes().0.domain(), s.axes().1.domain()],
    })
}
impl Cap<'_> {
    fn positive(self) -> Option<bool> {
        let positive = (self.coord[0] == 0)
            == ((self.end[0][self.coord[0]] > self.origin[self.coord[0]])
                == (self.end[1][self.coord[1]] > self.origin[self.coord[1]]));
        Some(positive == (normal_sign(self.face).ok()? > 0.))
    }
    fn curve(self, c: &UvCurve, q: Point) -> Option<Vec<H>> {
        if c.axis().pole_count() != c.axis().degree() + 1 || c.axis().degree() > 3 {
            return None;
        }
        c.poles()
            .iter()
            .zip(c.weights())
            .map(|(p, &w)| {
                let w = I::point(w)?;
                if w.lo <= 0. {
                    return None;
                }
                let mut h = [w; 3];
                for i in 0..2 {
                    let k = self.coord[i];
                    let [a, b] = self.domain[i];
                    let t = I::point(p[i])?
                        .sub(I::point(a)?)?
                        .div_pos(I::point(b)?.sub(I::point(a)?)?)?;
                    h[k] = I::point(self.origin[k])?
                        .sub(I::point(q[k])?)?
                        .add(t.mul(I::point(self.end[i][k])?.sub(I::point(self.origin[k])?)?)?)?
                        .mul(w)?;
                }
                Some(h)
            })
            .collect()
    }
    fn inside(self, q: Point, tol: f64, budget: &mut usize) -> Option<bool> {
        let mut rings = Vec::new();
        for ring in self.face.region.loops() {
            let mut cs = Vec::new();
            for c in ring {
                cs.extend(chords(self.curve(c, q)?, tol, budget)?);
            }
            let hit = [0., 1., -1., 2., -2.]
                .into_iter()
                .find_map(|k| winding(&cs, k))?;
            rings.push(hit);
        }
        Some(*rings.first()? && !rings[1..].iter().any(|b| *b))
    }
}
// Vertical, single-cell degree-1/2 original support. The projected profile
// is unchanged along one complete linear native parameter; no new fitted
// or transformed geometry. Check original four-arc trim attachment and
// longitudinal order by its actual support and cap edge identities.
fn wall(
    f: &NativeSewFace,
    q: Point,
    tol: f64,
    caps: [&BTreeSet<u64>; 2],
    heights: [f64; 2],
    seen: &mut BTreeSet<u64>,
    budget: &mut usize,
) -> Option<()> {
    let s = f.region.surface();
    let axes = [s.axes().0, s.axes().1];
    let counts = axes.map(|a| a.pole_count());
    let [ring] = f.region.loops() else {
        return None;
    };
    if ring.len() != 4 || f.arcs.len() != 4 {
        return None;
    }
    for long in 0..2 {
        let transverse = 1 - long;
        if axes[long].degree() != 1
            || counts[long] != 2
            || axes[transverse].degree() > 2
            || counts[transverse] != axes[transverse].degree() + 1
        {
            continue;
        }
        let idx = |i: usize, j: usize| {
            if long == 0 {
                i * counts[0] + j
            } else {
                j * counts[0] + i
            }
        };
        let z = [s.poles()[idx(0, 0)][2], s.poles()[idx(0, 1)][2]];
        if z[0] == z[1]
            || (0..counts[transverse]).any(|i| {
                let (a, b) = (idx(i, 0), idx(i, 1));
                let p = s.poles()[a];
                let r = s.poles()[b];
                p[..2] != r[..2] || p[2] != z[0] || r[2] != z[1] || s.weights()[a] != s.weights()[b]
            })
        {
            continue;
        }
        let controls = (0..counts[transverse])
            .map(|i| {
                let j = idx(i, 0);
                point(s.poles()[j], q, s.weights()[j])
            })
            .collect::<Option<Vec<_>>>()?;
        chords(controls, tol, budget)?;
        let mut bounds = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
        for c in ring {
            if c.axis().degree() != 1 || c.poles().len() != 2 || c.weights() != [1.; 2] {
                return None;
            }
            for p in c.poles() {
                for k in 0..2 {
                    bounds[k][0] = bounds[k][0].min(p[k]);
                    bounds[k][1] = bounds[k][1].max(p[k]);
                }
            }
        }
        if bounds.iter().any(|b| b[0] >= b[1]) {
            return None;
        }
        // Arrangement can return an original straight cap-edge pcurve whose
        // longitudinal endpoint differs by a last bit. Do not replace it by an
        // ideal rectangle. Prove both actual endpoint lifts and, by affine
        // longitudinal coordinate, every point between them. Ray exclusion
        // already covers the full stored support, including the actual trim.
        let mut attachments = [None, None];
        let mut vertical = BTreeSet::new();
        let [d0, d1] = axes[long].domain();
        let lift_z = |t: f64, target: f64| -> Option<bool> {
            let f = I::point(t)?
                .sub(I::point(d0)?)?
                .div_pos(I::point(d1)?.sub(I::point(d0)?)?)?;
            let dz = I::point(z[0])?
                .sub(I::point(target)?)?
                .add(f.mul(I::point(z[1])?.sub(I::point(z[0])?)?)?)?;
            Some(dz.lo.abs().max(dz.hi.abs()) <= tol)
        };
        for (index, (c, a)) in ring.iter().zip(&f.arcs).enumerate() {
            let [p, r] = *<&[[f64; 2]; 2]>::try_from(c.poles()).ok()?;
            if let Some(k) = caps.iter().position(|c| c.contains(&a.edge_id)) {
                if p[transverse].min(r[transverse]) != bounds[transverse][0]
                    || p[transverse].max(r[transverse]) != bounds[transverse][1]
                    || !lift_z(p[long], heights[k])?
                    || !lift_z(r[long], heights[k])?
                    || attachments[k]
                        .replace((
                            index,
                            a.edge_id,
                            [p[long].min(r[long]), p[long].max(r[long])],
                        ))
                        .is_some()
                {
                    return None;
                }
            } else {
                if p[transverse] != r[transverse] || p[long] == r[long] {
                    return None;
                }
                let k = bounds[transverse]
                    .iter()
                    .position(|&v| v == p[transverse])?;
                if !vertical.insert(k) {
                    return None;
                }
            }
        }
        let [Some(low), Some(high)] = attachments else {
            return None;
        };
        if (low.0 + 2) % 4 != high.0
            || vertical.len() != 2
            || if z[1] > z[0] {
                low.2[1] >= high.2[0]
            } else {
                low.2[0] <= high.2[1]
            }
        {
            return None;
        }
        for id in [low.1, high.1] {
            if !seen.insert(id) {
                return None;
            }
        }
        return Some(());
    }
    None
}

pub(super) fn classify(shell: &NativeHoledTrimShell, q: Point, tol: f64) -> Option<bool> {
    if !tol.is_finite() || tol < 0. || q.iter().any(|x| !x.is_finite()) {
        return None;
    }
    let mut caps = shell.faces().iter().filter_map(cap).collect::<Vec<_>>();
    if caps.len() != 2 {
        return None;
    }
    caps.sort_by(|a, b| a.z.total_cmp(&b.z));
    let [lower, upper] = [caps[0], caps[1]];
    if lower.positive()?
        || !upper.positive()?
        || q[2] <= (lower.z + tol).next_up()
        || q[2] >= (upper.z - tol).next_down()
    {
        return None;
    }
    if shell
        .edges()
        .iter()
        .any(|e| !e.evidence.lift_gap_bound_mm.is_finite() || e.evidence.lift_gap_bound_mm > tol)
    {
        return None;
    }
    let low = lower
        .face
        .arcs
        .iter()
        .map(|a| a.edge_id)
        .collect::<BTreeSet<_>>();
    let high = upper
        .face
        .arcs
        .iter()
        .map(|a| a.edge_id)
        .collect::<BTreeSet<_>>();
    if low.len() != lower.face.arcs.len()
        || high.len() != upper.face.arcs.len()
        || !low.is_disjoint(&high)
    {
        return None;
    }
    let mut seen = BTreeSet::new();
    let mut budget = 32768;
    for f in shell.faces() {
        if f.id != lower.face.id && f.id != upper.face.id {
            wall(
                f,
                q,
                tol,
                [&low, &high],
                [lower.z, upper.z],
                &mut seen,
                &mut budget,
            )?;
        }
    }
    if seen.len() != low.len() + high.len() {
        return None;
    }
    let a = lower.inside(q, tol, &mut budget)?;
    let b = upper.inside(q, tol, &mut budget)?;
    (a == b).then_some(a)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{nurbs::Axis, solid_fillet::CylinderRimSolid, trim::FreeTrimRegion};
    #[test]
    fn mismatched_cap_height_on_an_original_side_is_refused_without_snapping() {
        let cyl = CylinderRimSolid::new([0., 0.], 0., 10., 20., 0.).unwrap();
        let shell = cyl.shell();
        let low = shell.faces()[4]
            .arcs
            .iter()
            .map(|a| a.edge_id)
            .collect::<BTreeSet<_>>();
        let high = shell.faces()[5]
            .arcs
            .iter()
            .map(|a| a.edge_id)
            .collect::<BTreeSet<_>>();
        let mut side = shell.faces()[0].clone();
        let q = [0., 0., 10.];
        let tol = 1e-6;
        assert!(wall(
            &side,
            q,
            tol,
            [&low, &high],
            [0., 20.],
            &mut BTreeSet::new(),
            &mut 32768
        )
        .is_some());
        let uv = [[0., 0.01], [1., 0.], [1., 1.], [0., 1.]];
        let ring = (0..4)
            .map(|i| {
                UvCurve::new(
                    Axis::new(1, vec![0., 0., 1., 1.]).unwrap(),
                    vec![uv[i], uv[(i + 1) % 4]],
                    vec![1.; 2],
                )
                .unwrap()
            })
            .collect();
        side.region = FreeTrimRegion::new(side.region.surface().clone(), ring, vec![]).unwrap();
        assert!(wall(
            &side,
            q,
            tol,
            [&low, &high],
            [0., 20.],
            &mut BTreeSet::new(),
            &mut 32768
        )
        .is_none());
    }
}

mod oblique;
pub(super) fn classify_oblique(shell: &NativeHoledTrimShell, q: Point, tol: f64) -> Option<bool> {
    oblique::classify(shell, q, tol)
}
