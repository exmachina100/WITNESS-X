//! Outward enclosure of original numeric STEP source for the stepped-pocket
//! axial-separation exception only. No parser representation or tolerance is
//! changed. A parsed number can differ from its decimal spelling; neighboring
//! binary floats safely enclose correctly rounded conversion. Every subsequent
//! operation is rounded outward, including unit conversion and normalization.
use super::super::{
    enumeration, invalid, length_measure, list, number, reference, xyz, StepError, StepFile, Value,
};
use super::ParsedFace;
use std::collections::BTreeSet;

#[derive(Clone, Copy)]
struct I {
    lo: f64,
    hi: f64,
}
impl I {
    fn p(x: f64) -> Self {
        Self { lo: x, hi: x }
    }
    fn raw(x: f64) -> Self {
        Self::out(x.next_down(), x.next_up())
    }
    fn out(lo: f64, hi: f64) -> Self {
        if lo.is_finite() && hi.is_finite() && lo <= hi {
            Self { lo, hi }
        } else {
            Self::bad()
        }
    }
    fn bad() -> Self {
        Self {
            lo: f64::NAN,
            hi: f64::NAN,
        }
    }
    fn valid(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite() && self.lo <= self.hi
    }
    fn add(self, b: Self) -> Self {
        if !self.valid() || !b.valid() {
            return Self::bad();
        }
        Self::out((self.lo + b.lo).next_down(), (self.hi + b.hi).next_up())
    }
    fn neg(self) -> Self {
        Self::out(-self.hi, -self.lo)
    }
    fn sub(self, b: Self) -> Self {
        self.add(b.neg())
    }
    fn mul(self, b: Self) -> Self {
        if !self.valid() || !b.valid() {
            return Self::bad();
        }
        let p = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        if p.iter().any(|x| !x.is_finite()) {
            return Self::bad();
        }
        Self::out(
            p.into_iter().fold(f64::INFINITY, f64::min).next_down(),
            p.into_iter().fold(f64::NEG_INFINITY, f64::max).next_up(),
        )
    }
    fn div(self, b: Self) -> Self {
        if !self.valid() || !b.valid() || b.lo <= 0. && b.hi >= 0. {
            return Self::bad();
        }
        self.mul(Self::out((1. / b.hi).next_down(), (1. / b.lo).next_up()))
    }
    fn square(self) -> Self {
        if !self.valid() {
            return Self::bad();
        }
        let a = self.lo * self.lo;
        let b = self.hi * self.hi;
        Self::out(
            if self.lo <= 0. && self.hi >= 0. {
                0.
            } else {
                a.min(b).next_down().max(0.)
            },
            a.max(b).next_up(),
        )
    }
    fn sqrt(self) -> Self {
        if !self.valid() || self.hi < 0. {
            return Self::bad();
        }
        Self::out(
            self.lo.max(0.).sqrt().next_down().max(0.),
            self.hi.sqrt().next_up(),
        )
    }
    fn hull(self, b: Self) -> Self {
        if !self.valid() || !b.valid() {
            return Self::bad();
        }
        Self::out(self.lo.min(b.lo), self.hi.max(b.hi))
    }
}
type V = [I; 3];
fn sub(a: V, b: V) -> V {
    std::array::from_fn(|k| a[k].sub(b[k]))
}
fn scale(a: V, b: I) -> V {
    a.map(|x| x.mul(b))
}
fn dot(a: V, b: V) -> I {
    (0..3).fold(I::p(0.), |v, k| v.add(a[k].mul(b[k])))
}
fn cross(a: V, b: V) -> V {
    std::array::from_fn(|k| {
        a[(k + 1) % 3]
            .mul(b[(k + 2) % 3])
            .sub(a[(k + 2) % 3].mul(b[(k + 1) % 3]))
    })
}
fn norm(a: V) -> I {
    a.into_iter()
        .fold(I::p(0.), |s, x| s.add(x.square()))
        .sqrt()
}
fn normalize(a: V) -> V {
    let n = norm(a);
    a.map(|x| x.div(n))
}
fn good(a: V) -> bool {
    a.into_iter().all(I::valid)
}

// Same already-validated unit records, recomputed using outward conversion
// intervals. Multiple accepted contexts are enclosed by their union.
fn unit(f: &StepFile, id: u64, active: &mut BTreeSet<u64>) -> Result<I, StepError> {
    if active.len() >= 32 || !active.insert(id) {
        return Err(invalid(id));
    }
    let e = f.entity(id)?;
    let v = if let Some(a) = e.component("SI_UNIT") {
        let [p, u] = a else {
            return Err(invalid(id));
        };
        if enumeration(u, id)? != "METRE" {
            return Err(invalid(id));
        }
        match p {
            Value::Omitted => I::p(1000.),
            Value::Enum(s) => match s.as_str() {
                "MILLI" => I::p(1.),
                "CENTI" => I::p(10.),
                "DECI" => I::p(100.),
                "MICRO" => I::raw(0.001),
                "NANO" => I::raw(1e-6),
                "KILO" => I::p(1e6),
                _ => return Err(invalid(id)),
            },
            _ => return Err(invalid(id)),
        }
    } else if let Some(a) = e.component("CONVERSION_BASED_UNIT") {
        let [_, m] = a else {
            return Err(invalid(id));
        };
        let mid = reference(m, id)?;
        let e = f.entity(mid)?;
        let m = if e.components.len() == 2
            && e.component("LENGTH_MEASURE_WITH_UNIT") == Some(&[][..])
        {
            e.component("MEASURE_WITH_UNIT")
                .filter(|x| x.len() == 2)
                .ok_or(invalid(mid))?
        } else {
            e.simple("LENGTH_MEASURE_WITH_UNIT", 2)?
        };
        let x = if e.components.len() == 1 && matches!(m[0], Value::Real(_) | Value::Integer(_)) {
            number(&m[0], mid)?
        } else {
            length_measure(&m[0], mid)?
        };
        I::raw(x).mul(unit(f, reference(&m[1], mid)?, active)?)
    } else {
        return Err(invalid(id));
    };
    active.remove(&id);
    if !v.valid() || v.lo <= 0. {
        return Err(invalid(id));
    }
    Ok(v)
}
fn units(f: &StepFile) -> Result<I, StepError> {
    let mut scale: Option<I> = None;
    for e in f.entities.values() {
        if let Some(a) = e.component("GLOBAL_UNIT_ASSIGNED_CONTEXT") {
            let [u] = a else {
                return Err(invalid(e.id));
            };
            for v in list(u, e.id)? {
                let id = reference(v, e.id)?;
                if f.entity(id)?.component("LENGTH_UNIT").is_some() {
                    let q = unit(f, id, &mut BTreeSet::new())?;
                    scale = Some(scale.map_or(q, |s| s.hull(q)));
                }
            }
        }
    }
    scale.ok_or(invalid(0))
}
fn point(f: &StepFile, id: u64, u: I) -> Result<V, StepError> {
    let a = f.entity(id)?.simple("CARTESIAN_POINT", 2)?;
    Ok(xyz(&a[1], id)?.map(|x| I::raw(x).mul(u)))
}
fn vertex(f: &StepFile, id: u64, u: I) -> Result<V, StepError> {
    let a = f.entity(id)?.simple("VERTEX_POINT", 2)?;
    point(f, reference(&a[1], id)?, u)
}
#[derive(Clone, Copy)]
struct Plane {
    origin: V,
    normal: V,
}
fn placement(f: &StepFile, id: u64, u: I) -> Result<Plane, StepError> {
    let a = f.entity(id)?.simple("AXIS2_PLACEMENT_3D", 4)?;
    let origin = point(f, reference(&a[1], id)?, u)?;
    let normal = if a[2] == Value::Omitted {
        [I::p(0.), I::p(0.), I::p(1.)]
    } else {
        let id = reference(&a[2], id)?;
        let d = f.entity(id)?.simple("DIRECTION", 2)?;
        normalize(xyz(&d[1], id)?.map(I::raw))
    };
    if !good(origin) || !good(normal) {
        return Err(invalid(id));
    }
    Ok(Plane { origin, normal })
}
fn plane(f: &StepFile, id: u64, u: I) -> Result<Plane, StepError> {
    let a = f.entity(id)?.simple("PLANE", 2)?;
    placement(f, reference(&a[1], id)?, u)
}
fn cylinder(f: &StepFile, id: u64, u: I) -> Result<(Plane, I), StepError> {
    let a = f.entity(id)?.simple("CYLINDRICAL_SURFACE", 3)?;
    Ok((
        placement(f, reference(&a[1], id)?, u)?,
        I::raw(number(&a[2], id)?).mul(u),
    ))
}
fn circle(f: &StepFile, eid: u64, u: I) -> Result<(Plane, I), StepError> {
    let a = f.entity(eid)?.simple("EDGE_CURVE", 5)?;
    let mut id = reference(&a[3], eid)?;
    let e = f.entity(id)?;
    if let Some(a) = e
        .component("SURFACE_CURVE")
        .or_else(|| e.component("SEAM_CURVE"))
    {
        id = reference(&a[1], id)?;
    }
    let a = f.entity(id)?.simple("CIRCLE", 3)?;
    Ok((
        placement(f, reference(&a[1], id)?, u)?,
        I::raw(number(&a[2], id)?).mul(u),
    ))
}

#[derive(Clone, Copy)]
pub(super) struct Frame {
    unit: I,
    origin: V,
    z: V,
}
impl Frame {
    fn project(self, p: V) -> I {
        dot(sub(p, self.origin), self.z)
    }
}
pub(super) fn frame(f: &StepFile, bot: &ParsedFace, top: &ParsedFace) -> Result<Frame, StepError> {
    let unit = units(f)?;
    let b = plane(f, bot.surface_id, unit)?;
    let t = plane(f, top.surface_id, unit)?;
    let z = if top.same_sense {
        t.normal
    } else {
        t.normal.map(I::neg)
    };
    Ok(Frame {
        unit,
        origin: b.origin,
        z,
    })
}

fn span(center: I, r: I) -> I {
    center.sub(r).hull(center.add(r))
}
fn circle_span(fr: Frame, c: Plane, r: I) -> I {
    span(fr.project(c.origin), r.mul(norm(cross(c.normal, fr.z))))
}
// Full projected disk on the source plane; use the actual circle center.
fn plane_disk(fr: Frame, p: Plane, c: Plane, r: I) -> I {
    let nz = dot(p.normal, fr.z);
    let center = fr
        .project(c.origin)
        .add(dot(p.normal, sub(p.origin, c.origin)).div(nz));
    let radial = r.mul(norm(cross(p.normal, fr.z))).div(nz.square().sqrt());
    span(center, radial)
}
// Exact linear functional on a cylinder-plane intersection: x=o+a*t+R*r,
// r perpendicular to unit a. Eliminate t using plane n.(x-p)=0. The axial
// radius is R*||z-a_z*n/(n.a)||, including cylinder axis offset and tilt.
fn cylinder_plane(fr: Frame, p: Plane, c: Plane, r: I) -> I {
    let az = dot(c.normal, fr.z);
    let k = az.div(dot(p.normal, c.normal));
    let center = fr
        .project(c.origin)
        .add(k.mul(dot(p.normal, sub(p.origin, c.origin))));
    let radial = r.mul(norm(sub(fr.z, scale(p.normal, k))));
    span(center, radial)
}

/// Bound entire finite original pocket in the original top-cap normal direction.
/// Include canonical floor supplied by the existing bounded lane, both source
/// rings and seam vertices, floor/cap plane disks and intersections of their
/// actual finite cylinder support. Unresolved arithmetic cannot earn an axial
/// exception; the original XY separation proof remains independent.
#[allow(clippy::too_many_arguments)]
pub(super) fn bounds(
    f: &StepFile,
    fr: Frame,
    cy: u64,
    floor: u64,
    cap: u64,
    floor_edge: u64,
    cap_edge: u64,
    floor_vertex: u64,
    cap_vertex: u64,
    canonical: f64,
) -> Option<(f64, f64)> {
    let (c, cr) = cylinder(f, cy, fr.unit).ok()?;
    let fl = plane(f, floor, fr.unit).ok()?;
    let cp = plane(f, cap, fr.unit).ok()?;
    let (fc, frad) = circle(f, floor_edge, fr.unit).ok()?;
    let (cc, crad) = circle(f, cap_edge, fr.unit).ok()?;
    let z = I::p(canonical)
        .hull(circle_span(fr, fc, frad))
        .hull(circle_span(fr, cc, crad))
        .hull(fr.project(vertex(f, floor_vertex, fr.unit).ok()?))
        .hull(fr.project(vertex(f, cap_vertex, fr.unit).ok()?))
        .hull(plane_disk(fr, fl, fc, frad))
        .hull(plane_disk(fr, cp, cc, crad))
        .hull(cylinder_plane(fr, fl, c, cr))
        .hull(cylinder_plane(fr, cp, c, cr));
    z.valid().then_some((z.lo, z.hi))
}
pub(super) fn strictly_separated(top_lo: f64, bot_hi: f64, gate: f64) -> bool {
    let d = I::p(top_lo).sub(I::p(bot_hi));
    d.valid() && d.lo > gate
}
