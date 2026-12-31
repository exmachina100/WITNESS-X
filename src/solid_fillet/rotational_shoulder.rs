//! Exact closed rolling-ball shoulder on a certified two-line coaxial
//! revolution. Unlike a terminal cylinder/plane rim, both adjacent original
//! supports are curved cylinder/cone charts. Original source nets are retained.
use crate::{
    cross,
    differential::certify_rational_bezier_normal,
    distance,
    graph_lens::{revolve_native_capped_profile, ProfileRevolveResult, ProfileRevolveSpec},
    norm,
    nurbs::{Axis, Surface},
    sewing::{
        sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewArc, NativeSewError,
        NativeSewFace,
    },
    shell_boolean::measure_shell,
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};

const SEAM: f64 = 1e-7;
const MIN_LENGTH: f64 = 1e-4;
const SHARP: [u64; 4] = [5, 6, 7, 8];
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

#[derive(Clone, Debug, PartialEq)]
pub enum RotationalShoulderError {
    InvalidInput,
    UnsupportedSource,
    IncompatibleSelectedRim,
    NonConvexOrTangent,
    InsufficientClearance,
    Geometry(Error),
    Sewing(NativeSewError),
    Residual {
        metric: &'static str,
        value: f64,
        target: f64,
    },
}
impl From<Error> for RotationalShoulderError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<NativeSewError> for RotationalShoulderError {
    fn from(e: NativeSewError) -> Self {
        Self::Sewing(e)
    }
}
impl std::fmt::Display for RotationalShoulderError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "native rotational shoulder: {self:?}")
    }
}
impl std::error::Error for RotationalShoulderError {}
type R<T> = Result<T, RotationalShoulderError>;

#[derive(Clone, Debug, PartialEq)]
pub struct RotationalShoulderFillet {
    original: ProfileRevolveResult,
    shell: NativeHoledTrimShell,
    center: [f64; 2],
    contacts: [[f64; 2]; 2],
    radius: f64,
    normal_min: f64,
    seam: f64,
    g1_angle_deg: f64,
}
impl RotationalShoulderFillet {
    pub fn shell(&self) -> &NativeHoledTrimShell {
        &self.shell
    }
    pub fn original(&self) -> &ProfileRevolveResult {
        &self.original
    }
    pub fn matches_source(&self, source: &ProfileRevolveResult) -> bool {
        &self.original == source
    }
    /// Center (radius, axial height) relative to the original revolution frame.
    pub fn center_meridian(&self) -> [f64; 2] {
        self.center
    }
    pub fn contact_meridians(&self) -> [[f64; 2]; 2] {
        self.contacts
    }
    pub fn fillet_radius_mm(&self) -> f64 {
        self.radius
    }
    pub fn minimum_projected_normal(&self) -> f64 {
        self.normal_min
    }
    pub fn max_whole_seam_mm(&self) -> f64 {
        self.seam
    }
    pub fn max_measured_g1_angle_deg(&self) -> f64 {
        self.g1_angle_deg
    }
}
fn axis(d: usize, a: f64, b: f64) -> R<Axis> {
    Ok(Axis::new(d, [vec![a; d + 1], vec![b; d + 1]].concat())?)
}
fn line(a: [f64; 2], b: [f64; 2]) -> R<UvCurve> {
    Ok(UvCurve::new(axis(1, 0., 1.)?, vec![a, b], vec![1.; 2])?)
}
fn face(
    id: u64,
    s: Surface,
    v: [f64; 2],
    edges: [u64; 4],
    verts: [u64; 4],
    reversed: bool,
) -> R<NativeSewFace> {
    let u = s.axes().0.domain();
    let uv = [[u[0], v[0]], [u[1], v[0]], [u[1], v[1]], [u[0], v[1]]];
    let ring = (0..4)
        .map(|i| line(uv[i], uv[(i + 1) % 4]))
        .collect::<R<Vec<_>>>()?;
    Ok(NativeSewFace {
        id,
        reversed,
        region: FreeTrimRegion::new(s, ring, vec![])?,
        arcs: (0..4)
            .map(|i| NativeSewArc {
                edge_id: edges[i],
                vertices: [verts[i], verts[(i + 1) % 4]],
            })
            .collect(),
    })
}
fn world(s: ProfileRevolveSpec, r: f64, z: f64, d: [f64; 2]) -> Point {
    let mut p = s.base_center_mm;
    p[s.axes[0]] += r * d[0];
    p[s.axes[1]] += r * d[1];
    p[s.axes[2]] += z;
    p
}
/// Sufficient exact stored-net embedding certificate for one quadrant:
/// angular coordinates have monotone positive rational control polygons,
/// axial controls are strictly increasing, and weights factor exactly.
/// Thus axial v is independent of u and strictly increasing; at fixed v
/// the two signed radial coordinates are strictly ordered in opposite
/// directions. Distinct quadrants have disjoint interiors.
fn certify_product_chart(
    s: &Surface,
    spec: ProfileRevolveSpec,
    quadrant: usize,
    weight: f64,
    angular_weights: &[f64],
) -> R<()> {
    use RotationalShoulderError::UnsupportedSource;
    let mut previous = f64::NEG_INFINITY;
    for row in 0..3 {
        let p = &s.poles()[3 * row..3 * row + 3];
        let z = p[0][spec.axes[2]];
        if z <= previous || p.iter().any(|q| q[spec.axes[2]] != z) {
            return Err(UnsupportedSource);
        }
        previous = z;
        let coord = |q: &Point, d: [f64; 2]| {
            d[0] * (q[spec.axes[0]] - spec.base_center_mm[spec.axes[0]])
                + d[1] * (q[spec.axes[1]] - spec.base_center_mm[spec.axes[1]])
        };
        let a = Q[2 * quadrant];
        let b = Q[2 * quadrant + 2];
        let q: [[f64; 2]; 3] = std::array::from_fn(|j| [coord(&p[j], a), coord(&p[j], b)]);
        if !(q[0][0] > 0.
            && q[0][1] == 0.
            && q[1][0] == q[0][0]
            && q[1][1] == q[2][1]
            && q[2][0] == 0.
            && q[2][1] > 0.)
        {
            return Err(UnsupportedSource);
        }
        let w = if row == 1 { weight } else { 1. };
        if (0..3).any(|j| s.weights()[3 * row + j] != w * angular_weights[j]) {
            return Err(UnsupportedSource);
        }
    }
    Ok(())
}
fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(a, b)| a * b).sum()
}
fn gate(metric: &'static str, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        Err(RotationalShoulderError::Residual {
            metric,
            value,
            target,
        })
    } else {
        Ok(())
    }
}
#[derive(Clone, Copy)]
struct Law {
    p: [[f64; 2]; 3],
    center: [f64; 2],
    contacts: [[f64; 2]; 2],
    theta: [f64; 2],
    weight: f64,
    radius: f64,
    arc_middle: [f64; 2],
    source_circle: Option<[f64; 2]>, // axial center, radius (upper)
    lower_circle: Option<[f64; 2]>,
}
impl Law {
    fn new(p: [[f64; 2]; 3], radius: f64) -> R<Self> {
        use RotationalShoulderError::*;
        if p.iter().flatten().any(|v| !v.is_finite())
            || p.iter().any(|q| q[0] <= MIN_LENGTH)
            || p.windows(2).any(|q| q[1][1] - q[0][1] <= MIN_LENGTH)
        {
            return Err(InvalidInput);
        }
        let normals: [[f64; 2]; 2] = std::array::from_fn(|i| {
            let dr = p[i + 1][0] - p[i][0];
            let dz = p[i + 1][1] - p[i][1];
            let length = dr.hypot(dz);
            [dz / length, -dr / length]
        });
        let [a, b] = normals;
        let turn = a[0] * b[1] - a[1] * b[0];
        let d = a[0] * b[0] + a[1] * b[1];
        // Positive turn is exactly decreasing meridian slope (convex);
        // near-zero and nearly opposite normals are outside the bounded
        // regular patch profile, not silently turned into an approximation.
        if !turn.is_finite() || turn <= 1e-6 || 1. + d <= 1e-8 {
            return Err(NonConvexOrTangent);
        }
        let center = std::array::from_fn(|i| p[1][i] - radius * (a[i] + b[i]) / (1. + d));
        let contacts = normals.map(|n| std::array::from_fn(|i| center[i] + radius * n[i]));
        let [l, h] = contacts;
        if center.iter().any(|x| !x.is_finite())
            || center[0] - radius <= MIN_LENGTH
            || l[1] - p[0][1] <= MIN_LENGTH
            || p[1][1] - l[1] <= MIN_LENGTH
            || h[1] - p[1][1] <= MIN_LENGTH
            || p[2][1] - h[1] <= MIN_LENGTH
            || contacts.iter().flatten().any(|x| !x.is_finite())
        {
            return Err(InsufficientClearance);
        }
        let theta = normals.map(|n| n[1].atan2(n[0]));
        if theta.iter().any(|x| !x.is_finite()) || theta[0] >= theta[1] {
            return Err(NonConvexOrTangent);
        }
        Ok(Self {
            p,
            center,
            contacts,
            theta,
            weight: ((1. + d) * 0.5).sqrt(),
            radius,
            arc_middle: p[1],
            source_circle: None,
            lower_circle: None,
        })
    }
    fn native_measure_targets(self) -> (f64, f64) {
        let [a, _, b] = self.p;
        let [l, h] = self.contacts;
        let pi = std::f64::consts::PI;
        let vlinear = |x: [f64; 2], y: [f64; 2]| {
            pi * (y[1] - x[1]) * (x[0] * x[0] + x[0] * y[0] + y[0] * y[0]) / 3.
        };
        let alinear =
            |x: [f64; 2], y: [f64; 2]| pi * (x[0] + y[0]) * (y[0] - x[0]).hypot(y[1] - x[1]);
        let r = self.radius;
        let c = self.center[0];
        let primitive = |t: f64| {
            let s = t.sin();
            pi * r * (c * c * s + c * r * (t + s * t.cos()) + r * r * (s - s.powi(3) / 3.))
        };
        let (vupper, aupper) = if let Some([z0, r0]) = self.source_circle {
            let x = h[1] - z0;
            let y = b[1] - z0;
            (
                pi * (r0 * r0 * (y - x) - (y.powi(3) - x.powi(3)) / 3.),
                2. * pi * r0 * (y - x),
            )
        } else {
            (vlinear(h, b), alinear(h, b))
        };
        let (vlower, alower) = if let Some([z0, r0]) = self.lower_circle {
            let x = a[1] - z0;
            let y = l[1] - z0;
            (
                pi * (r0 * r0 * (y - x) - (y.powi(3) - x.powi(3)) / 3.),
                2. * pi * r0 * (y - x),
            )
        } else {
            (vlinear(a, l), alinear(a, l))
        };
        let v = vlower + vupper + primitive(self.theta[1]) - primitive(self.theta[0]);
        let band = 2.
            * pi
            * r
            * (c * (self.theta[1] - self.theta[0])
                + r * (self.theta[1].sin() - self.theta[0].sin()));
        (v, alower + aupper + band + pi * (a[0] * a[0] + b[0] * b[0]))
    }
}

/// Complete exact rolling shoulder on the actual certified capped profile
/// with exactly two piecewise-linear positive-radius meridian spans. The
/// original selected sharp circle is retired; both original curved side
/// supports, their native chart domains, caps and protected IDs are kept.
/// Convex turn only, no arbitrary nonlinear meridian or interacting chain.
pub fn fillet_native_rotational_shoulder(
    source: &ProfileRevolveResult,
    spec: ProfileRevolveSpec,
    mut selected: [u64; 4],
    radius: f64,
) -> R<RotationalShoulderFillet> {
    use RotationalShoulderError::*;
    if !radius.is_finite() || radius <= MIN_LENGTH {
        return Err(InvalidInput);
    }
    selected.sort_unstable();
    if selected != SHARP {
        return Err(IncompatibleSelectedRim);
    }
    let c = &source.original_profile;
    let mut axes = spec.axes;
    axes.sort_unstable();
    if axes != [0, 1, 2]
        || c.axis().degree() != 1
        || c.poles().len() != 3
        || c.weights() != [1.; 3]
        || source.shell().faces().len() != 10
        || source.shell().edges().len() != 20
        || source.shell().vertex_count() != 12
        || source.shell().genus() != 0
    {
        return Err(UnsupportedSource);
    }
    // Public profile/face-source metadata can be mutated by a caller.
    // Reconstruct the admitted original and require exact immutable
    // source support, topology, trim and provenance agreement.
    let verified = revolve_native_capped_profile(c, spec).map_err(|_| UnsupportedSource)?;
    if verified.shell() != source.shell() || verified.face_sources != source.face_sources {
        return Err(UnsupportedSource);
    }
    let p: [[f64; 2]; 3] = std::array::from_fn(|j| {
        [
            c.poles()[j][spec.axes[0]] - spec.base_center_mm[spec.axes[0]],
            c.poles()[j][spec.axes[2]] - spec.base_center_mm[spec.axes[2]],
        ]
    });
    let law = Law::new(p, radius)?;
    emit_shoulder(source, spec, law)
}
/// Exact-degree quadratic meridian with an original straight lower span and
/// an axial-center rational circular upper span (spherical support).
/// Refuses noncircular, ambiguous, nonconvex and out-of-domain offsets.
/// Separate additive API; the earlier linear shoulder contract is unchanged.
pub fn fillet_native_circular_meridian_shoulder(
    source: &ProfileRevolveResult,
    spec: ProfileRevolveSpec,
    mut selected: [u64; 4],
    radius: f64,
) -> R<RotationalShoulderFillet> {
    use RotationalShoulderError::*;
    if !radius.is_finite() || radius <= MIN_LENGTH {
        return Err(InvalidInput);
    }
    selected.sort_unstable();
    if selected != SHARP {
        return Err(IncompatibleSelectedRim);
    }
    let c = &source.original_profile;
    if c.axis().degree() != 2
        || c.poles().len() != 5
        || c.weights()[..3] != [1.; 3]
        || c.weights()[4] != 1.
        || source.shell().faces().len() != 10
        || source.shell().edges().len() != 20
        || source.shell().vertex_count() != 12
        || source.shell().genus() != 0
    {
        return Err(UnsupportedSource);
    }
    let mut axes = spec.axes;
    axes.sort_unstable();
    if axes != [0, 1, 2] {
        return Err(UnsupportedSource);
    }
    let verified = revolve_native_capped_profile(c, spec).map_err(|_| UnsupportedSource)?;
    if verified.shell() != source.shell() || verified.face_sources != source.face_sources {
        return Err(UnsupportedSource);
    }
    let p: [[f64; 2]; 5] = std::array::from_fn(|i| {
        [
            c.poles()[i][spec.axes[0]] - spec.base_center_mm[spec.axes[0]],
            c.poles()[i][spec.axes[2]] - spec.base_center_mm[spec.axes[2]],
        ]
    });
    if p[1] != std::array::from_fn(|i| (p[0][i] + p[2][i]) * 0.5) {
        return Err(UnsupportedSource);
    }
    let law = circular_law(p, c.weights()[3], radius)?;
    emit_shoulder(source, spec, law)
}

// Outward interval operations for the degree-four stored-float identity.
// No sampling or floating point residual without a rounding bound.
#[derive(Clone, Copy)]
struct CircleInterval([f64; 2]);
impl CircleInterval {
    fn exact(v: f64) -> Self {
        Self([v; 2])
    }
    fn add(self, b: Self) -> Self {
        Self([
            (self.0[0] + b.0[0]).next_down(),
            (self.0[1] + b.0[1]).next_up(),
        ])
    }
    fn sub(self, b: Self) -> Self {
        Self([
            (self.0[0] - b.0[1]).next_down(),
            (self.0[1] - b.0[0]).next_up(),
        ])
    }
    fn mul(self, b: Self) -> Self {
        let terms = [
            self.0[0] * b.0[0],
            self.0[0] * b.0[1],
            self.0[1] * b.0[0],
            self.0[1] * b.0[1],
        ];
        Self([
            terms.into_iter().fold(f64::INFINITY, f64::min).next_down(),
            terms
                .into_iter()
                .fold(f64::NEG_INFINITY, f64::max)
                .next_up(),
        ])
    }
    fn div_positive(self, d: f64) -> Self {
        Self([(self.0[0] / d).next_down(), (self.0[1] / d).next_up()])
    }
    fn magnitude(self) -> f64 {
        self.0[0].abs().max(self.0[1].abs())
    }
}
fn certified_axial_circle(p: [[f64; 2]; 3], w: f64) -> R<[f64; 2]> {
    use RotationalShoulderError::*;
    let [b, m, h] = p;
    // Recover the axial-center circle from both actual endpoints. Only
    // this analytic class is admitted; do not fit a general rational conic.
    let dz = h[1] - b[1];
    let z0 = b[1] + ((h[0] - b[0]) * (h[0] + b[0]) + dz * dz) / (2. * dz);
    let r0 = b[0].hypot(b[1] - z0);
    if !r0.is_finite()
        || r0 <= MIN_LENGTH
        || !(0. < w && w < 1.)
        || p.iter().flatten().any(|x| !x.is_finite())
        || p.iter().any(|q| q[0] <= MIN_LENGTH)
        || p.windows(2).any(|q| q[1][1] - q[0][1] <= MIN_LENGTH)
    {
        return Err(UnsupportedSource);
    }
    let q = [[b[0], b[1] - z0], [m[0], m[1] - z0], [h[0], h[1] - z0]];
    // Entire homogeneous polynomial X^2+Z^2-R^2 W^2, all five
    // Bernstein coefficients, with positive denominator >= w. Allow
    // only arithmetic roundoff-sized identity residual, not a shape fit.
    let weights = [1., w, 1.];
    let bin2 = [1., 2., 1.];
    let bin4 = [1., 4., 6., 4., 1.];
    let exact = CircleInterval::exact;
    let qi = [b, m, h].map(|v| [exact(v[0]), exact(v[1]).sub(exact(z0))]);
    let mut coeff = [exact(0.); 5];
    let scale = q.iter().flatten().map(|x| x.abs()).fold(r0, f64::max);
    let budget = 256. * f64::EPSILON * scale * scale;
    for i in 0..3 {
        for j in 0..3 {
            let term = qi[i][0]
                .mul(qi[j][0])
                .add(qi[i][1].mul(qi[j][1]))
                .sub(exact(r0).mul(exact(r0)))
                .mul(exact(weights[i]))
                .mul(exact(weights[j]))
                .mul(exact(bin2[i] * bin2[j]))
                .div_positive(bin4[i + j]);
            coeff[i + j] = coeff[i + j].add(term);
        }
    }
    let resid = coeff
        .into_iter()
        .map(CircleInterval::magnitude)
        .fold(0., f64::max);
    let denom = (w * w).next_down();
    let radial_bound = (resid / denom).next_up() / r0;
    if !resid.is_finite()
        || !budget.is_finite()
        || resid > budget
        || !radial_bound.is_finite()
        || radial_bound.next_up() > 1e-10
    {
        return Err(UnsupportedSource);
    }
    // Tangency to the original quadratic's endpoint control directions.
    // The axial positive control polygon guarantees one-to-one station.
    let tangent0 = [m[0] - b[0], m[1] - b[1]];
    let tangent1 = [h[0] - m[0], h[1] - m[1]];
    let scalar = |u: [f64; 2], v: [f64; 2]| u[0] * v[0] + u[1] * v[1];
    if scalar(q[0], tangent0).abs() > budget || scalar(q[2], tangent1).abs() > budget {
        return Err(UnsupportedSource);
    }
    Ok([z0, r0])
}
fn circular_law(p: [[f64; 2]; 5], w: f64, radius: f64) -> R<Law> {
    use RotationalShoulderError::*;
    let [a, _, b, m, h] = p;
    // Preserve previous lower-line validity guard after extracting
    // common exact three-pole original circular identity certification.
    if p.iter().flatten().any(|x| !x.is_finite())
        || p.iter().any(|q| q[0] <= MIN_LENGTH)
        || p.windows(2).any(|q| q[1][1] - q[0][1] <= MIN_LENGTH)
    {
        return Err(UnsupportedSource);
    }
    let [z0, r0] = certified_axial_circle([b, m, h], w)?;
    let q0 = [b[0], b[1] - z0];
    let scalar = |u: [f64; 2], v: [f64; 2]| u[0] * v[0] + u[1] * v[1];
    let dr = b[0] - a[0];
    let dz = b[1] - a[1];
    let len = dr.hypot(dz);
    let n = [dz / len, -dr / len];
    let n_joint = q0.map(|v| v / r0);
    let cross2 = |x: [f64; 2], y: [f64; 2]| x[0] * y[1] - x[1] * y[0];
    if cross2(n, n_joint) <= 1e-6 {
        return Err(NonConvexOrTangent);
    }
    if radius >= r0 {
        return Err(InsufficientClearance);
    }
    let inner = r0 - radius;
    // C relative to circle origin. dot(n,C)=dot(n,P-O)-rho;
    // intersection with |C|=R-rho yields two candidates.
    let k = scalar(n, q0) - radius;
    let disc = inner * inner - k * k;
    if !disc.is_finite() || disc <= 0. {
        return Err(InsufficientClearance);
    }
    let s = disc.sqrt();
    let mut candidates = vec![];
    for sign in [-1., 1.] {
        let c = [k * n[0] - sign * s * n[1], k * n[1] + sign * s * n[0]];
        let ns = c.map(|v| v / inner);
        let center = [c[0], c[1] + z0];
        let l = [center[0] + radius * n[0], center[1] + radius * n[1]];
        let upper = [r0 * ns[0], z0 + r0 * ns[1]];
        let turn = cross2(n, ns);
        let d = scalar(n, ns);
        if center[0] - radius <= MIN_LENGTH
            || l[1] - a[1] <= MIN_LENGTH
            || b[1] - l[1] <= MIN_LENGTH
            || upper[1] - b[1] <= MIN_LENGTH
            || h[1] - upper[1] <= MIN_LENGTH
            || turn <= 1e-6
            || 1. + d <= 1e-8
            || ns[0] <= 0.
        {
            continue;
        }
        let middle = std::array::from_fn(|i| center[i] + radius * (n[i] + ns[i]) / (1. + d));
        if !(l[1] < middle[1] && middle[1] < upper[1]) {
            continue;
        }
        candidates.push(Law {
            p: [a, b, h],
            center,
            contacts: [l, upper],
            theta: [n[1].atan2(n[0]), ns[1].atan2(ns[0])],
            weight: ((1. + d) * 0.5).sqrt(),
            radius,
            arc_middle: middle,
            source_circle: Some([z0, r0]),
            lower_circle: None,
        });
    }
    if candidates.len() != 1 {
        return Err(InsufficientClearance);
    }
    Ok(candidates[0])
}

/// Exact-degree quadratic profile with two original axial-center rational
/// circular meridians. Both adjacent supports are spherical; their axial
/// centers must be distinct and the selected shared circle convex.
/// Additive API distinct from the line/circle and previous linear contracts.
pub fn fillet_native_double_spherical_shoulder(
    source: &ProfileRevolveResult,
    spec: ProfileRevolveSpec,
    mut selected: [u64; 4],
    radius: f64,
) -> R<RotationalShoulderFillet> {
    use RotationalShoulderError::*;
    if !radius.is_finite() || radius <= MIN_LENGTH {
        return Err(InvalidInput);
    }
    selected.sort_unstable();
    if selected != SHARP {
        return Err(IncompatibleSelectedRim);
    }
    let c = &source.original_profile;
    let mut axes = spec.axes;
    axes.sort_unstable();
    if axes != [0, 1, 2]
        || c.axis().degree() != 2
        || c.poles().len() != 5
        || c.weights()[0] != 1.
        || c.weights()[2] != 1.
        || c.weights()[4] != 1.
        || source.shell().faces().len() != 10
        || source.shell().edges().len() != 20
        || source.shell().vertex_count() != 12
        || source.shell().genus() != 0
    {
        return Err(UnsupportedSource);
    }
    let verified = revolve_native_capped_profile(c, spec).map_err(|_| UnsupportedSource)?;
    if verified.shell() != source.shell() || verified.face_sources != source.face_sources {
        return Err(UnsupportedSource);
    }
    let p: [[f64; 2]; 5] = std::array::from_fn(|i| {
        [
            c.poles()[i][spec.axes[0]] - spec.base_center_mm[spec.axes[0]],
            c.poles()[i][spec.axes[2]] - spec.base_center_mm[spec.axes[2]],
        ]
    });
    let lower = certified_axial_circle([p[0], p[1], p[2]], c.weights()[1])?;
    let upper = certified_axial_circle([p[2], p[3], p[4]], c.weights()[3])?;
    let law = double_spherical_law([p[0], p[2], p[4]], lower, upper, radius)?;
    emit_shoulder(source, spec, law)
}
fn double_spherical_law(p: [[f64; 2]; 3], lower: [f64; 2], upper: [f64; 2], radius: f64) -> R<Law> {
    use RotationalShoulderError::*;
    let [a, j, b] = p;
    let [za, ra] = lower;
    let [zb, rb] = upper;
    let cross2 = |x: [f64; 2], y: [f64; 2]| x[0] * y[1] - x[1] * y[0];
    let n0 = [j[0] / ra, (j[1] - za) / ra];
    let n1 = [j[0] / rb, (j[1] - zb) / rb];
    let dz = zb - za;
    if dz.abs() <= MIN_LENGTH || cross2(n0, n1) <= 1e-6 {
        return Err(NonConvexOrTangent);
    }
    if radius >= ra.min(rb) {
        return Err(InsufficientClearance);
    }
    // Subtract inward circle equations relative to the lower center.
    // Only positive physical radial root is admissible. The strict
    // discriminant allows no zero-radius or tangent-axis singularity.
    let aa = ra - radius;
    let bb = rb - radius;
    let local = ((aa - bb) * (aa + bb) + dz * dz) / (2. * dz);
    let rad2 = (aa - local) * (aa + local);
    if !rad2.is_finite() || rad2 <= 0. {
        return Err(InsufficientClearance);
    }
    let center = [rad2.sqrt(), za + local];
    let n = [
        [center[0] / aa, local / aa],
        [center[0] / bb, (local - dz) / bb],
    ];
    let d = n[0][0] * n[1][0] + n[0][1] * n[1][1];
    let l = [ra * n[0][0], za + ra * n[0][1]];
    let h = [rb * n[1][0], zb + rb * n[1][1]];
    if center[0] - radius <= MIN_LENGTH
        || l[1] - a[1] <= MIN_LENGTH
        || j[1] - l[1] <= MIN_LENGTH
        || h[1] - j[1] <= MIN_LENGTH
        || b[1] - h[1] <= MIN_LENGTH
        || cross2(n[0], n[1]) <= 1e-6
        || 1. + d <= 1e-8
        || [center, l, h].iter().flatten().any(|x| !x.is_finite())
    {
        return Err(InsufficientClearance);
    }
    // Actual stored rolling disk is bounded by both original circles.
    // Independent numerical closure/inward tangency is checked before
    // building any replacement supports.
    gate(
        "lower_offset_radius_mm",
        (center[0].hypot(local) - aa).abs(),
        1e-10,
    )?;
    gate(
        "upper_offset_radius_mm",
        (center[0].hypot(local - dz) - bb).abs(),
        1e-10,
    )?;
    let middle = std::array::from_fn(|i| center[i] + radius * (n[0][i] + n[1][i]) / (1. + d));
    let theta = n.map(|v| v[1].atan2(v[0]));
    if !(l[1] < middle[1] && middle[1] < h[1] && theta[0] < theta[1]) {
        return Err(InsufficientClearance);
    }
    Ok(Law {
        p,
        center,
        contacts: [l, h],
        theta,
        weight: ((1. + d) * 0.5).sqrt(),
        radius,
        arc_middle: middle,
        source_circle: Some(upper),
        lower_circle: Some(lower),
    })
}
// Safeguarded inversion of the actual source chart, no reparameterization.
fn invert_axial(s: &Surface, spec: ProfileRevolveSpec, target: f64) -> R<f64> {
    let [mut lo, mut hi] = s.axes().1.domain();
    let u = s.axes().0.domain()[0];
    for _ in 0..64 {
        let mid = lo + (hi - lo) * 0.5;
        let z = s.jet_ordered(u, mid, 0)?[0][0][spec.axes[2]] - spec.base_center_mm[spec.axes[2]];
        if z < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Ok(lo + (hi - lo) * 0.5)
}

fn emit_shoulder(
    source: &ProfileRevolveResult,
    spec: ProfileRevolveSpec,
    law: Law,
) -> R<RotationalShoulderFillet> {
    use RotationalShoulderError::*;
    let p = law.p;
    let radius = law.radius;
    let mut faces = source.shell().faces()[..2].to_vec();
    let mut normal_min = f64::INFINITY;
    let [l, h] = law.contacts;
    let vertices = |base: u64, i: usize| base + (i % 4) as u64;
    for i in 0..4 {
        let lower = &source.shell().faces()[2 + i];
        let upper = &source.shell().faces()[6 + i];
        let ls = lower.region.surface();
        let hs = upper.region.surface();
        let lv = ls.axes().1.domain();
        let hv = hs.axes().1.domain();
        let lower_v = if law.lower_circle.is_some() {
            invert_axial(ls, spec, l[1])?
        } else {
            lv[0] + (lv[1] - lv[0]) * (l[1] - p[0][1]) / (p[1][1] - p[0][1])
        };
        let upper_v = if law.source_circle.is_some() {
            invert_axial(hs, spec, h[1])?
        } else {
            hv[0] + (hv[1] - hv[0]) * (h[1] - p[1][1]) / (p[2][1] - p[1][1])
        };
        if lower.reversed != upper.reversed
            || ls.axes().0 != hs.axes().0
            || !(lv[0] < lower_v && lower_v < lv[1] && hv[0] < upper_v && upper_v < hv[1])
        {
            return Err(UnsupportedSource);
        }
        let li = vertices(13, i);
        let ln = vertices(13, i + 1);
        let hi = vertices(17, i);
        let hn = vertices(17, i + 1);
        let le = vertices(21, i);
        let he = vertices(25, i);
        let la = lower.arcs.as_slice();
        let ha = upper.arcs.as_slice();
        faces.push(face(
            lower.id,
            ls.clone(),
            [lv[0], lower_v],
            [la[0].edge_id, la[1].edge_id, le, la[3].edge_id],
            [la[0].vertices[0], la[0].vertices[1], ln, li],
            lower.reversed,
        )?);
        faces.push(face(
            upper.id,
            hs.clone(),
            [upper_v, hv[1]],
            [he, ha[1].edge_id, ha[2].edge_id, ha[3].edge_id],
            [hi, hn, ha[2].vertices[0], ha[2].vertices[1]],
            upper.reversed,
        )?);
        // Use the original exact angular basis and control weights. The
        // actual source reconstruction proves the same analytic quadrant.
        let mut angular = [[0.; 2]; 3];
        for (j, d) in angular.iter_mut().enumerate() {
            let pole = ls.poles()[j];
            *d = [
                (pole[spec.axes[0]] - spec.base_center_mm[spec.axes[0]]) / p[0][0],
                (pole[spec.axes[1]] - spec.base_center_mm[spec.axes[1]]) / p[0][0],
            ];
            if *d != Q[2 * i + j] {
                return Err(UnsupportedSource);
            }
        }
        let mut poles = vec![];
        let mut weights = vec![];
        for (section, w) in [(l, 1.), (law.arc_middle, law.weight), (h, 1.)] {
            for (j, &d) in angular.iter().enumerate() {
                poles.push(world(spec, section[0], section[1], d));
                weights.push(w * ls.weights()[j]);
            }
        }
        let blend = Surface::new(ls.axes().0.clone(), axis(2, 0., 1.)?, poles, weights)?;
        certify_product_chart(&blend, spec, i, law.weight, &ls.weights()[..3])?;
        let u = blend.axes().0.domain();
        let jet = blend.jet_ordered((u[0] + u[1]) * 0.5, 0.5, 1)?;
        let mut direction = [0.; 3];
        direction[spec.axes[0]] = angular[1][0];
        direction[spec.axes[1]] = angular[1][1];
        if dot(cross(jet[1][0], jet[0][1]), direction) < 0. {
            direction = direction.map(|x| -x);
        }
        let cert = certify_rational_bezier_normal(&blend, direction)?;
        normal_min = normal_min.min(cert.lower_bound);
        // Positive exact meridian controls, strictly increasing axial
        // poles and analytic circular arc inside both supporting lines
        // give the admitted embedded rotational shell. Replay sampled
        // sphere radius/envelope on the actual stored rational surface.
        for a in 0..=8 {
            let t = u[0] + (u[1] - u[0]) * a as f64 / 8.;
            let original = ls.jet_ordered(t, lv[0], 0)?[0][0];
            let d = [
                (original[spec.axes[0]] - spec.base_center_mm[spec.axes[0]]) / p[0][0],
                (original[spec.axes[1]] - spec.base_center_mm[spec.axes[1]]) / p[0][0],
            ];
            let center = world(spec, law.center[0], law.center[1], d);
            let mut tangent = [0.; 3];
            tangent[spec.axes[0]] = -d[1];
            tangent[spec.axes[1]] = d[0];
            for b in 0..=8 {
                let q = blend.jet_ordered(t, b as f64 / 8., 1)?;
                let delta = std::array::from_fn(|k| q[0][0][k] - center[k]);
                gate("rolling_radius_mm", (norm(delta) - radius).abs(), SEAM)?;
                gate("rolling_envelope_mm", dot(delta, tangent).abs(), SEAM)?;
                let n = cross(q[1][0], q[0][1]);
                gate(
                    "rolling_normal_sine",
                    norm(cross(n, delta)) / (norm(n) * radius),
                    1e-7,
                )?;
                let z = q[0][0][spec.axes[2]] - spec.base_center_mm[spec.axes[2]];
                let r = (q[0][0][spec.axes[0]] - spec.base_center_mm[spec.axes[0]])
                    .hypot(q[0][0][spec.axes[1]] - spec.base_center_mm[spec.axes[1]]);
                for [z0, r0] in [law.lower_circle, law.source_circle].into_iter().flatten() {
                    // Whole analytic rolling disk is internally tangent to
                    // original circle and inward tangent to original line.
                    // Replay on stored actual surface (not a support fit).
                    gate(
                        "rolling_original_circle_mm",
                        (r.hypot(z - z0) - r0).max(0.),
                        SEAM,
                    )?;
                }
                for (j, circle) in [law.lower_circle, law.source_circle]
                    .into_iter()
                    .enumerate()
                {
                    if circle.is_some() {
                        continue;
                    }
                    let m = (p[j + 1][0] - p[j][0]) / (p[j + 1][1] - p[j][1]);
                    gate(
                        "rolling_original_halfplane_mm",
                        (r - p[j][0] - m * (z - p[j][1])).max(0.) / (1. + m * m).sqrt(),
                        SEAM,
                    )?;
                }
            }
        }
        faces.push(face(
            11 + i as u64,
            blend,
            [0., 1.],
            [le, vertices(29, i + 1), he, vertices(29, i)],
            [li, ln, hn, hi],
            lower.reversed,
        )?);
    }
    // Stable original IDs, canonical ordering and no proximity welding.
    faces.sort_by_key(|f| f.id);
    let shell = sew_closed_native_region_shell(&faces, SEAM)?;
    if (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        shell.genus(),
        shell.euler_characteristic(),
    ) != (14, 28, 16, 0, 2)
    {
        return Err(UnsupportedSource);
    }
    let mut max_normal = 0_f64;
    let seam = shell
        .edges()
        .iter()
        .map(|e| e.evidence.lift_gap_bound_mm)
        .fold(0., f64::max);
    // Analytic tangency along whole rotational meridian is G1 by the
    // common outward normals. Replay original actual world normal pairs
    // on the eight new contact rings and four rolling angular seams.
    let target = spec.normal_tolerance_deg.min(1e-6);
    for edge in shell.edges().iter().filter(|e| e.id >= 21) {
        let [a, b] = edge.uses;
        let fa = &shell.faces()[(a.face_id - 1) as usize];
        let fb = &shell.faces()[(b.face_id - 1) as usize];
        let ca = &fa.region.loops()[0][a.arc_index];
        let cb = &fb.region.loops()[0][b.arc_index];
        let same = fa.arcs[a.arc_index].vertices == fb.arcs[b.arc_index].vertices;
        for k in 0..=16 {
            let f = k as f64 / 16.;
            let eval = |face: &NativeSewFace, c: &UvCurve, f: f64| -> R<(Point, Point)> {
                let [lo, hi] = c.axis().domain();
                let uv = c.jet(lo + (hi - lo) * f)?[0];
                let q = face.region.surface().jet_ordered(uv[0], uv[1], 1)?;
                let n = cross(q[1][0], q[0][1]);
                Ok((q[0][0], n))
            };
            let (p, n) = eval(fa, ca, f)?;
            let (q, m) = eval(fb, cb, if same { f } else { 1. - f })?;
            gate("original_contact_mm", distance(p, q), SEAM)?;
            let angle = norm(cross(n, m)).atan2(dot(n, m)).to_degrees();
            gate("original_G1_angle_deg", angle, target)?;
            max_normal = max_normal.max(angle);
        }
    }
    let measure = measure_shell(&shell)?;
    let (volume, area) = law.native_measure_targets();
    if volume <= 0. || area <= 0. || measure.volume_mm3 <= 0. {
        return Err(InsufficientClearance);
    }
    gate(
        "analytic_volume_mm3",
        (measure.volume_mm3 - volume).abs(),
        1e-7 * volume.max(1.),
    )?;
    gate(
        "analytic_area_mm2",
        (measure.area_mm2 - area).abs(),
        1e-7 * area.max(1.),
    )?;
    Ok(RotationalShoulderFillet {
        original: source.clone(),
        shell,
        center: law.center,
        contacts: law.contacts,
        radius,
        normal_min,
        seam,
        g1_angle_deg: max_normal,
    })
}
