//! Exact capped full revolution of strictly axial-monotone positive-radius native meridians.
use super::{
    slab_partial::{exact_add, exact_mul, exact_sub},
    Positive,
};
use crate::{
    cross,
    differential::{compare_ordered, NormalAlignment},
    distance, norm,
    nurbs::{Axis, IsoCurve, Surface},
    sewing::{
        sew_closed_native_trim_shell, NativeSewArc, NativeSewError, NativeSewFace, NativeTrimShell,
    },
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ProfileRevolveSpec {
    pub axes: [usize; 3],
    pub base_center_mm: Point,
    pub position_tolerance_mm: f64,
    /// Absolute bound in the native first/second derivative units separately.
    pub jet_tolerance: f64,
    pub normal_tolerance_deg: f64,
    pub shape_tolerance_per_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum ProfileRevolveError {
    InvalidInput,
    UnsupportedProfile,
    InexactArithmetic,
    Geometry(Error),
    Sewing(NativeSewError),
    Residual {
        metric: &'static str,
        value: f64,
        target: f64,
    },
}
impl From<Error> for ProfileRevolveError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<NativeSewError> for ProfileRevolveError {
    fn from(e: NativeSewError) -> Self {
        Self::Sewing(e)
    }
}
impl std::fmt::Display for ProfileRevolveError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "capped profile revolve: {self:?}")
    }
}
impl std::error::Error for ProfileRevolveError {}
type R<T> = Result<T, ProfileRevolveError>;
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ProfileRevolveFaceSource {
    pub face_id: u64,
    pub original_span: [f64; 2],
    pub angular_quadrant: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ProfileRevolveResult {
    pub original_profile: IsoCurve,
    shell: NativeTrimShell,
    pub face_sources: Vec<ProfileRevolveFaceSource>,
    pub axial_derivative_lower_mm_per_native_parameter: f64,
    pub jacobian_lower_mm2_per_native_uv: f64,
    pub independent_position_and_jet_stations: usize,
    pub maximum_source_position_gap_mm: f64,
    pub maximum_source_jet_gap: f64,
    pub maximum_angular_normal_gap_deg: f64,
    pub maximum_angular_shape_gap_per_mm: f64,
    pub maximum_paired_lift_bound_mm: f64,
    volume: [f64; 2],
}
impl ProfileRevolveResult {
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
}
const Q: [[f64; 2]; 9] = [
    [1., 0.],
    [1., 1.],
    [0., 1.],
    [-1., 1.],
    [-1., 0.],
    [-1., -1.],
    [0., -1.],
    [1., -1.],
    [1., 0.],
];
const W: [f64; 9] = [0.5, 0.5, 1., 0.5, 0.5, 0.5, 1., 0.5, 0.5];
fn axis(d: usize, lo: f64, hi: f64) -> R<Axis> {
    Ok(Axis::new(d, [vec![lo; d + 1], vec![hi; d + 1]].concat())?)
}
fn point(x: f64, y: f64, z: f64, s: ProfileRevolveSpec) -> R<Point> {
    let mut p = s.base_center_mm;
    for (k, q) in [x, y, z].into_iter().enumerate() {
        p[s.axes[k]] = exact_add(p[s.axes[k]], q).ok_or(ProfileRevolveError::InexactArithmetic)?;
    }
    Ok(p)
}
fn uv(r: f64, i: usize) -> R<[f64; 2]> {
    Ok([
        exact_mul(r, Q[i][0]).ok_or(ProfileRevolveError::InexactArithmetic)?,
        exact_mul(r, Q[i][1]).ok_or(ProfileRevolveError::InexactArithmetic)?,
    ])
}
fn line(a: [f64; 2], b: [f64; 2]) -> R<UvCurve> {
    Ok(UvCurve::new(axis(1, 0., 1.)?, vec![a, b], vec![1.; 2])?)
}
fn vertex(m: usize, i: usize) -> u64 {
    1 + (4 * m + i % 4) as u64
}
fn capedge(m: usize, i: usize) -> u64 {
    vertex(m, i)
}
fn meridian(n: usize, m: usize, i: usize) -> u64 {
    1 + (4 * (n + 1) + 4 * m + i % 4) as u64
}
fn cap(s: ProfileRevolveSpec, m: usize, r: f64, z: f64, reversed: bool) -> R<NativeSewFace> {
    let mut p = vec![];
    for y in [-r, r] {
        for x in [-r, r] {
            p.push(point(x, y, z, s)?);
        }
    }
    let surface = Surface::new(axis(1, -r, r)?, axis(1, -r, r)?, p, vec![1.; 4])?;
    let rings = (0..4)
        .map(|i| {
            let p = (0..3).map(|j| uv(r, 2 * i + j)).collect::<R<Vec<_>>>()?;
            Ok(UvCurve::new(
                axis(2, i as f64, (i + 1) as f64)?,
                p,
                W[2 * i..=2 * i + 2].to_vec(),
            )?)
        })
        .collect::<R<Vec<_>>>()?;
    Ok(NativeSewFace {
        id: if m > 0 { 2 } else { 1 },
        region: FreeTrimRegion::new(surface, rings, vec![])?,
        reversed,
        arcs: (0..4)
            .map(|i| NativeSewArc {
                edge_id: capedge(m, i),
                vertices: [vertex(m, i), vertex(m, i + 1)],
            })
            .collect(),
    })
}

fn sub(a: f64, b: f64) -> R<f64> {
    exact_sub(a, b).ok_or(ProfileRevolveError::InexactArithmetic)
}
fn gate(metric: &'static str, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        return Err(ProfileRevolveError::Residual {
            metric,
            value,
            target,
        });
    }
    Ok(())
}
fn cell(c: &IsoCurve, m: usize, spans: &[f64]) -> R<IsoCurve> {
    let d = c.axis().degree();
    let range = m * d..=m * d + d;
    let w = c.weights()[range.clone()].to_vec();
    let local = IsoCurve::new(
        axis(d, spans[m], spans[m + 1])?,
        c.poles()[range].to_vec(),
        w.clone(),
    )?;
    if local.weights() != w {
        return Err(ProfileRevolveError::InexactArithmetic);
    }
    Ok(local)
}
fn side(
    c: &IsoCurve,
    s: ProfileRevolveSpec,
    m: usize,
    n: usize,
    i: usize,
    reversed: bool,
) -> R<NativeSewFace> {
    let v = c.axis().domain();
    let u = [i as f64, (i + 1) as f64];
    let mut p = vec![];
    let mut w = vec![];
    for (&src, &weight) in c.poles().iter().zip(c.weights()) {
        let r = sub(src[s.axes[0]], s.base_center_mm[s.axes[0]])?;
        let z = sub(src[s.axes[2]], s.base_center_mm[s.axes[2]])?;
        for k in 0..3 {
            let q = uv(r, 2 * i + k)?;
            p.push(point(q[0], q[1], z, s)?);
            w.push(exact_mul(weight, W[2 * i + k]).ok_or(ProfileRevolveError::InexactArithmetic)?);
        }
    }
    let sf = Surface::new(axis(2, u[0], u[1])?, c.axis().clone(), p, w.clone())?;
    if sf.weights() != w {
        return Err(ProfileRevolveError::InexactArithmetic);
    }
    let corners = [[u[0], v[0]], [u[1], v[0]], [u[1], v[1]], [u[0], v[1]]];
    let ring = (0..4)
        .map(|j| line(corners[j], corners[(j + 1) % 4]))
        .collect::<R<Vec<_>>>()?;
    let verts = [
        vertex(m, i),
        vertex(m, i + 1),
        vertex(m + 1, i + 1),
        vertex(m + 1, i),
    ];
    let ids = [
        capedge(m, i),
        meridian(n, m, i + 1),
        capedge(m + 1, i),
        meridian(n, m, i),
    ];
    Ok(NativeSewFace {
        id: 3 + (4 * m + i) as u64,
        region: FreeTrimRegion::new(sf, ring, vec![])?,
        reversed,
        arcs: (0..4)
            .map(|j| NativeSewArc {
                edge_id: ids[j],
                vertices: [verts[j], verts[(j + 1) % 4]],
            })
            .collect(),
    })
}
fn angular_jet(a: usize, t: f64) -> [[f64; 2]; 3] {
    let reverse = a % 2 == 1;
    let x = if reverse { 1. - t } else { t };
    let d = 1. + x * x;
    let f = [
        (1. - x * x) / d,
        -4. * x / (d * d),
        4. * (3. * x * x - 1.) / d.powi(3),
    ];
    let g = [
        2. * x / d,
        2. * (1. - x * x) / (d * d),
        -4. * x * (3. - x * x) / d.powi(3),
    ];
    let begin = Q[2 * a];
    let end = Q[2 * a + 2];
    std::array::from_fn(|k| {
        let p = if reverse { g[k] } else { f[k] };
        let q = if reverse { f[k] } else { g[k] };
        let flip = if reverse && k == 1 { -1. } else { 1. };
        [
            (begin[0] * p + end[0] * q) * flip,
            (begin[1] * p + end[1] * q) * flip,
        ]
    })
}

/// Exact capped disk-stack revolution. Strict ordered control axial coordinates give
/// rational monotonicity, positive radius and global embedding; no axis crossings.
/// Cell boundaries retain original one-sided jets without imposing smoothness.
pub fn revolve_native_capped_profile(
    original: &IsoCurve,
    s: ProfileRevolveSpec,
) -> R<ProfileRevolveResult> {
    use ProfileRevolveError::*;
    let mut a = s.axes;
    a.sort_unstable();
    if a != [0, 1, 2]
        || s.base_center_mm.iter().any(|v| !v.is_finite())
        || [
            s.position_tolerance_mm,
            s.jet_tolerance,
            s.normal_tolerance_deg,
            s.shape_tolerance_per_mm,
        ]
        .iter()
        .any(|v| !v.is_finite() || *v <= 0. || *v > 0.01)
    {
        return Err(InvalidInput);
    }
    let d = original.axis().degree();
    let knots = original.axis().knots();
    let mut spans = knots.to_vec();
    spans.dedup();
    if !(1..=3).contains(&d)
        || spans.len() < 2
        || spans.len() > 9
        || knots
            != spans
                .iter()
                .enumerate()
                .flat_map(|(i, &k)| {
                    vec![
                        k;
                        if i == 0 || i + 1 == spans.len() {
                            d + 1
                        } else {
                            d
                        }
                    ]
                })
                .collect::<Vec<_>>()
    {
        return Err(UnsupportedProfile);
    }
    let n = spans.len() - 1;
    let mut r = vec![];
    let mut z = vec![];
    for p in original.poles() {
        if p[s.axes[1]] != s.base_center_mm[s.axes[1]] {
            return Err(UnsupportedProfile);
        }
        r.push(sub(p[s.axes[0]], s.base_center_mm[s.axes[0]])?);
        z.push(sub(p[s.axes[2]], s.base_center_mm[s.axes[2]])?);
    }
    if r.iter().any(|&x| x <= 0.) || z.windows(2).any(|x| x[1] <= x[0]) {
        return Err(UnsupportedProfile);
    }
    let mut lower = f64::INFINITY;
    let mut jac = f64::INFINITY;
    let mut volume = Positive::exact(0.);
    let inv = (s.axes[0] > s.axes[1]) as usize
        + (s.axes[0] > s.axes[2]) as usize
        + (s.axes[1] > s.axes[2]) as usize;
    let rev = inv.is_multiple_of(2);
    let mut faces = vec![
        cap(s, 0, r[0], z[0], rev)?,
        cap(s, n, *r.last().unwrap(), *z.last().unwrap(), !rev)?,
    ];
    let mut cells = vec![];
    let mut maps = vec![];
    for m in 0..n {
        let c = cell(original, m, &spans)?;
        let rr = &r[m * d..=m * d + d];
        let zz = &z[m * d..=m * d + d];
        let rmin = rr.iter().copied().fold(f64::INFINITY, f64::min);
        let rmax = rr.iter().copied().fold(0., f64::max);
        let minw = c.weights().iter().copied().fold(1., f64::min);
        // Nonnegative pair terms in rational Bernstein derivative; min w² times
        // the same polynomial derivative, divided by W² <=1. Entire span.
        let dz = zz
            .windows(2)
            .map(|v| Positive::difference(v[1], v[0]).lo)
            .fold(f64::INFINITY, f64::min);
        let span = Positive::difference(spans[m + 1], spans[m]);
        let lb = Positive::exact(dz)
            .mul(Positive::exact(d as f64))
            .mul(Positive::exact(minw))
            .mul(Positive::exact(minw))
            .div_exact(span.hi)
            .lo;
        lower = lower.min(lb);
        jac = jac.min(
            Positive::exact(lb)
                .mul(Positive::exact(rmin))
                .div_exact(2.)
                .lo,
        );
        let rh = Positive { lo: rmin, hi: rmax };
        volume = volume.add(rh.mul(rh).mul(Positive::difference(zz[d], zz[0])));
        for i in 0..4 {
            let face = side(&c, s, m, n, i, !rev)?;
            maps.push(ProfileRevolveFaceSource {
                face_id: face.id,
                original_span: c.axis().domain(),
                angular_quadrant: i,
            });
            faces.push(face);
        }
        cells.push(c);
    }
    let vol = volume.mul(Positive {
        lo: std::f64::consts::PI.next_down(),
        hi: std::f64::consts::PI.next_up(),
    });
    if lower <= 0. || jac <= 0. || !jac.is_finite() || vol.lo <= 0. || !vol.hi.is_finite() {
        return Err(InexactArithmetic);
    }
    let shell = sew_closed_native_trim_shell(&faces, s.position_tolerance_mm)?;
    if shell.faces().len() != 4 * n + 2
        || shell.edges().len() != 8 * n + 4
        || shell.vertex_count() != 4 * (n + 1)
        || shell.genus() != 0
        || shell.euler_characteristic() != 2
    {
        return Err(InexactArithmetic);
    }
    let mut result = ProfileRevolveResult {
        original_profile: original.clone(),
        shell,
        face_sources: maps,
        axial_derivative_lower_mm_per_native_parameter: lower,
        jacobian_lower_mm2_per_native_uv: jac,
        independent_position_and_jet_stations: 0,
        maximum_source_position_gap_mm: 0.,
        maximum_source_jet_gap: 0.,
        maximum_angular_normal_gap_deg: 0.,
        maximum_angular_shape_gap_per_mm: 0.,
        maximum_paired_lift_bound_mm: 0.,
        volume: [vol.lo, vol.hi],
    };
    for (f, map) in result.shell.faces()[2..].iter().zip(&result.face_sources) {
        let j = map.angular_quadrant;
        let m = (map.face_id as usize - 3) / 4;
        let c = &cells[m];
        let [lo, hi] = map.original_span;
        // Actual original source jets at off-grid stations; local one-sided jets
        // at cell endpoints (global native evaluator may choose the other side).
        for k in 0..=12 {
            let t = if k == 0 {
                lo
            } else if k == 12 {
                hi
            } else {
                lo + (hi - lo) * (k as f64 - 0.317) / 12.
            };
            let p = c.jet_ordered(t, 2)?;
            let g = original.jet_ordered(t, if k == 0 || k == 12 { 0 } else { 2 })?;
            if k != 0 && k != 12 {
                for order in 1..=2 {
                    gate(
                        "original_source_cell_jet",
                        distance(p[order], g[order]),
                        s.jet_tolerance,
                    )?;
                }
            }
            gate(
                "original_source",
                distance(p[0], g[0]),
                s.position_tolerance_mm,
            )?;
            for h in 0..=10 {
                let u = j as f64
                    + if h == 0 {
                        0.
                    } else if h == 10 {
                        1.
                    } else {
                        (h as f64 - 0.217) / 10.
                    };
                let a = angular_jet(j, u - j as f64);
                let mut want = p[0];
                let rho = p[0][s.axes[0]] - s.base_center_mm[s.axes[0]];
                want[s.axes[0]] = s.base_center_mm[s.axes[0]] + rho * a[0][0];
                want[s.axes[1]] = s.base_center_mm[s.axes[1]] + rho * a[0][1];
                let got = f.region.surface().jet_ordered(u, t, 2)?;
                let gap = distance(got[0][0], want);
                gate("source_position", gap, s.position_tolerance_mm)?;
                let mut jetgap: f64 = 0.;
                for order in 1..=2 {
                    let mut want = p[order];
                    want[s.axes[0]] = p[order][s.axes[0]] * a[0][0];
                    want[s.axes[1]] = p[order][s.axes[0]] * a[0][1];
                    jetgap = jetgap.max(distance(got[0][order], want));
                }
                gate("source_jet", jetgap, s.jet_tolerance)?;
                if norm(cross(got[1][0], got[0][1])) < jac {
                    return Err(InexactArithmetic);
                }
                result.independent_position_and_jet_stations += 1;
                result.maximum_source_position_gap_mm =
                    result.maximum_source_position_gap_mm.max(gap);
                result.maximum_source_jet_gap = result.maximum_source_jet_gap.max(jetgap);
            }
        }
    }
    for e in result.shell.edges() {
        result.maximum_paired_lift_bound_mm = result
            .maximum_paired_lift_bound_mm
            .max(e.evidence.lift_gap_bound_mm);
        if e.id <= 4 * (n + 1) as u64 {
            continue;
        }
        let [a, b] = e.uses;
        let fa = &result.shell.faces()[a.face_id as usize - 1];
        let fb = &result.shell.faces()[b.face_id as usize - 1];
        let ca = &fa.region.loops()[0][a.arc_index];
        let cb = &fb.region.loops()[0][b.arc_index];
        let same = fa.arcs[a.arc_index].vertices == fb.arcs[b.arc_index].vertices;
        for k in 0..=16 {
            let t = k as f64 / 16.;
            let [a, b] = ca.axis().domain();
            let x = ca.jet(a + (b - a) * t)?[0];
            let [a, b] = cb.axis().domain();
            let y = cb.jet(a + (b - a) * if same { t } else { 1. - t })?[0];
            let p = fa.region.surface().jet_ordered(x[0], x[1], 2)?;
            let q = fb.region.surface().jet_ordered(y[0], y[1], 2)?;
            let cmp = compare_ordered(&p, &q, NormalAlignment::Same, 2)?;
            let angle = cmp.normal_angle_deg.ok_or(InexactArithmetic)?;
            let shape = cmp.shape_operator_gap.ok_or(InexactArithmetic)?;
            gate("angular_normal", angle, s.normal_tolerance_deg)?;
            gate("angular_shape", shape, s.shape_tolerance_per_mm)?;
            result.maximum_angular_normal_gap_deg =
                result.maximum_angular_normal_gap_deg.max(angle);
            result.maximum_angular_shape_gap_per_mm =
                result.maximum_angular_shape_gap_per_mm.max(shape);
        }
    }
    Ok(result)
}
