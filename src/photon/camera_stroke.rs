//! PHOTON-007: calibrated camera stroke -> visible native UV -> coupled optics.
//! Exact affine polynomial fast path and bounded positive rational multispan graph chart.
//! No arbitrary NURBS ray tracing, image-space substitute, or production UI.
use super::{
    camera_rational_chart::{certify_rational_chart, RationalChart},
    connected::polynomial_cell,
    coupled::{preview_coupled_panels, CoupledEdit, CoupledOptions, CoupledPreview},
    dot, projected, unit, LightBar, LightBarTarget, PoleVariable, ProjectedTarget,
};
use crate::{cross, network::Seam, norm, nurbs::Surface, Error, Point};
use std::collections::BTreeSet;
const MAX_STROKE: usize = 128;
const WORLD_LIMIT: f64 = 1e6;
const RAY_GAP_MM: f64 = 1e-7;
const DEPTH_TIE_MM: f64 = 4e-7;

#[derive(Clone, Debug, PartialEq)]
pub enum CameraStrokeError {
    InvalidCalibration,
    InvalidStroke,
    UnsupportedPanel {
        panel: usize,
    },
    UnresolvedRay {
        sample: usize,
        panel: usize,
    },
    Miss {
        sample: usize,
    },
    Ambiguous {
        sample: usize,
        nearest: usize,
        other: usize,
        gap_mm: f64,
    },
    PanelChanged {
        sample: usize,
        before: usize,
        after: usize,
    },
    Drift {
        sample: usize,
        gap_px: f64,
        limit_px: f64,
    },
    InsufficientImprovement {
        before: f64,
        after: f64,
        required_reduction: f64,
    },
    Kernel(Error),
    ReplayMismatch,
}
impl From<Error> for CameraStrokeError {
    fn from(e: Error) -> Self {
        Self::Kernel(e)
    }
}
impl std::fmt::Display for CameraStrokeError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "PHOTON camera stroke: {self:?}")
    }
}
impl std::error::Error for CameraStrokeError {}
type R<T> = Result<T, CameraStrokeError>;

/// Camera axes are right/up/forward, with right×up = -forward.
/// Pixels are x-right, y-down; intrinsics are in pixels; depths are
/// measured parallel to forward, in world millimetres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PinholeCalibration {
    pub origin_mm: Point,
    pub right: Point,
    pub up: Point,
    pub forward: Point,
    pub focal_px: [f64; 2],
    pub principal_px: [f64; 2],
    pub viewport_px: [usize; 2],
    pub depth_range_mm: [f64; 2],
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PinholeCamera {
    calibration: PinholeCalibration,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CameraProjection {
    pub pixel: [f64; 2],
    pub depth_mm: f64,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CameraRay {
    pub origin_mm: Point,
    pub direction: Point,
    pub distance_range_mm: [f64; 2],
}
fn bounded(p: Point) -> bool {
    p.iter().all(|v| v.is_finite() && v.abs() <= WORLD_LIMIT)
}
fn pixel_gap(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}
impl PinholeCamera {
    pub fn new(c: PinholeCalibration) -> R<Self> {
        let axes = [c.right, c.up, c.forward];
        if !bounded(c.origin_mm)
            || axes
                .iter()
                .any(|a| !bounded(*a) || (norm(*a) - 1.).abs() > 1e-12)
            || dot(c.right, c.up).abs() > 1e-12
            || dot(c.right, c.forward).abs() > 1e-12
            || dot(c.up, c.forward).abs() > 1e-12
            || norm(std::array::from_fn(|i| {
                cross(c.right, c.up)[i] + c.forward[i]
            })) > 1e-12
            || c.viewport_px.iter().any(|n| !(2..=16384).contains(n))
            || c.focal_px.iter().any(|x| !(1. ..=1e6).contains(x))
            || c.principal_px
                .iter()
                .zip(c.viewport_px)
                .any(|(x, n)| !x.is_finite() || *x < 0. || *x > n as f64)
            || !(1e-5..=1e6).contains(&c.depth_range_mm[0])
            || !(c.depth_range_mm[0]..=1e6).contains(&c.depth_range_mm[1])
            || c.depth_range_mm[0] == c.depth_range_mm[1]
        {
            return Err(CameraStrokeError::InvalidCalibration);
        }
        Ok(Self { calibration: c })
    }
    pub fn calibration(&self) -> PinholeCalibration {
        self.calibration
    }
    pub fn project(&self, p: Point) -> R<CameraProjection> {
        let c = self.calibration;
        if !bounded(p) {
            return Err(CameraStrokeError::InvalidStroke);
        }
        let q = std::array::from_fn(|k| p[k] - c.origin_mm[k]);
        let z = dot(q, c.forward);
        if !(c.depth_range_mm[0]..=c.depth_range_mm[1]).contains(&z) {
            return Err(CameraStrokeError::InvalidStroke);
        }
        let pixel = [
            c.principal_px[0] + c.focal_px[0] * dot(q, c.right) / z,
            c.principal_px[1] - c.focal_px[1] * dot(q, c.up) / z,
        ];
        if pixel.iter().any(|x| !x.is_finite()) {
            return Err(CameraStrokeError::InvalidStroke);
        }
        Ok(CameraProjection { pixel, depth_mm: z })
    }
    pub fn ray(&self, pixel: [f64; 2]) -> R<CameraRay> {
        let c = self.calibration;
        if pixel
            .iter()
            .zip(c.viewport_px)
            .any(|(x, n)| !x.is_finite() || *x < 0. || *x >= n as f64)
        {
            return Err(CameraStrokeError::InvalidStroke);
        }
        let xy = [
            (pixel[0] - c.principal_px[0]) / c.focal_px[0],
            (c.principal_px[1] - pixel[1]) / c.focal_px[1],
        ];
        let direction = unit(std::array::from_fn(|k| {
            c.forward[k] + xy[0] * c.right[k] + xy[1] * c.up[k]
        }))?;
        let projection = dot(direction, c.forward);
        if !projection.is_finite() || projection < 1e-3 {
            return Err(CameraStrokeError::InvalidStroke);
        }
        Ok(CameraRay {
            origin_mm: c.origin_mm,
            direction,
            distance_range_mm: c.depth_range_mm.map(|d| d / projection),
        })
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CameraGraphChartKind {
    AffinePolynomial,
    SeparableRationalSpline,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CameraPanelHit {
    pub panel: usize,
    pub native_uv: [f64; 2],
    pub point_mm: Point,
    pub ray_distance_mm: f64,
    pub camera_depth_mm: f64,
    pub ray_gap_mm: f64,
    pub projection_gap_px: f64,
    /// Gap to the next actual admitted hit along this ray, if any.
    pub next_hit_clearance_mm: Option<f64>,
    pub graph_chart: CameraGraphChartKind,
    /// Original native knot cell containing the returned UV; at a knot,
    /// use the right incident cell (left at the final domain endpoint).
    pub native_knot_cell: [[f64; 2]; 2],
    pub proven_chart_cells: usize,
    /// Strict ray direction margin over the global cell height-rate bound.
    pub ray_monotone_margin: f64,
}
// Error-free binary64 subtraction for exact affine coefficient admission.
// Coordinates are bounded and subnormal operands not admitted in this proof.
fn exact_difference(a: f64, b: f64) -> Option<f64> {
    let q = a - b;
    let bp = q - a;
    let e = (a - (q - bp)) + (-b - bp);
    (e == 0. && q.is_finite() && [a, b, q].iter().all(|v| *v == 0. || v.abs() >= 1e-200))
        .then_some(q)
}
struct Chart {
    xy: [[f64; 2]; 2],
    domain: [[f64; 2]; 2],
    slope: [f64; 2],
    min_speed: [f64; 2],
    rational: Option<RationalChart>,
}
fn affine_chart(surface: &Surface) -> Option<Chart> {
    let (u, v) = surface.axes();
    if !polynomial_cell(surface)
        || [u, v].iter().any(|a| {
            let [lo, hi] = a.domain();
            let d = a.degree();
            d == 0
                || !(1e-6..=WORLD_LIMIT).contains(&(hi - lo))
                || a.knots()[..=d].iter().any(|t| *t != lo)
                || a.knots()[d + 1..].iter().any(|t| *t != hi)
        })
        || surface.poles().iter().any(|p| !bounded(*p))
    {
        return None;
    }
    let (nu, nv) = (u.pole_count(), v.pole_count());
    let p = surface.poles();
    let xs = (0..nu).map(|i| p[i][0]).collect::<Vec<_>>();
    let ys = (0..nv).map(|j| p[j * nu][1]).collect::<Vec<_>>();
    let grid = |axis: &[f64]| -> Option<[f64; 2]> {
        let first = exact_difference(axis[1], axis[0])?;
        if first == 0.
            || axis
                .windows(2)
                .any(|w| exact_difference(w[1], w[0]) != Some(first))
        {
            return None;
        }
        let end = *axis.last()?;
        let extent = exact_difference(end, axis[0])?;
        if !(1e-6..=WORLD_LIMIT).contains(&extent.abs()) {
            return None;
        }
        // Exact equal adjacent differences prove an affine Bernstein coordinate.
        Some([axis[0], end])
    };
    let xy = [grid(&xs)?, grid(&ys)?];
    let mut du = 0.0_f64;
    let mut dv = 0.0_f64;
    for (j, &y) in ys.iter().enumerate() {
        for (i, &x) in xs.iter().enumerate() {
            let k = j * nu + i;
            if p[k][0] != x || p[k][1] != y {
                return None;
            }
            if i + 1 < nu {
                du = du.max((p[k + 1][2] - p[k][2]).abs().next_up());
            }
            if j + 1 < nv {
                dv = dv.max((p[k + nu][2] - p[k][2]).abs().next_up());
            }
        }
    }
    let slope = [
        ((du * u.degree() as f64).next_up() / (xy[0][1] - xy[0][0]).abs()).next_up(),
        ((dv * v.degree() as f64).next_up() / (xy[1][1] - xy[1][0]).abs()).next_up(),
    ];
    slope.iter().all(|x| x.is_finite()).then_some(Chart {
        xy,
        domain: [u.domain(), v.domain()],
        slope,
        min_speed: xy.map(|d| (d[1] - d[0]).abs()),
        rational: None,
    })
}
fn chart(surface: &Surface) -> Option<Chart> {
    if let Some(c) = affine_chart(surface) {
        return Some(c);
    }
    let c = certify_rational_chart(surface)?;
    Some(Chart {
        xy: c.xy,
        domain: c.domain,
        slope: c.slope,
        min_speed: c.min_speed,
        rational: Some(c),
    })
}
fn ray_point(ray: &CameraRay, t: f64) -> Point {
    std::array::from_fn(|k| ray.origin_mm[k] + ray.direction[k] * t)
}
fn chart_eval(
    surface: &Surface,
    c: &Chart,
    ray: &CameraRay,
    t: f64,
) -> Option<([f64; 2], Point, f64)> {
    let q = ray_point(ray, t);
    let uv = if let Some(r) = &c.rational {
        r.inverse(q)?
    } else {
        let mut uv = [0.; 2];
        for k in 0..2 {
            let f = (q[k] - c.xy[k][0]) / (c.xy[k][1] - c.xy[k][0]);
            if !(-1e-8..=1. + 1e-8).contains(&f) {
                return None;
            }
            let f = f.clamp(0., 1.);
            uv[k] = if f == 0. {
                c.domain[k][0]
            } else if f == 1. {
                c.domain[k][1]
            } else {
                c.domain[k][0] + (c.domain[k][1] - c.domain[k][0]) * f
            };
        }
        uv
    };
    let p = surface.jet_ordered(uv[0], uv[1], 0).ok()?[0][0];
    let f = p[2] - q[2];
    (bounded(p) && f.is_finite()).then_some((uv, p, f))
}
/// Each eligible chart admits at most one ray root: Bernstein derivative
/// bounds globally dominate the two in-plane height rate terms, and
/// strict ray-Z dominance proves a nonzero sign of d(height-ray_z)/dt.
/// Conservative finite precision margins and actual lift checks are
/// applied; unresolved/grazing charts fail closed, not skipped.
fn native_cell(axis: &crate::nurbs::Axis, t: f64) -> Option<[f64; 2]> {
    let upper = axis.domain()[1];
    axis.knots()
        .windows(2)
        .find(|w| w[0] < w[1] && t >= w[0] && (t < w[1] || (t == upper && w[1] == upper)))
        .map(|w| [w[0], w[1]])
}
fn hit_chart(
    surface: &Surface,
    c: &Chart,
    ray: &CameraRay,
    camera: &PinholeCamera,
    pixel: [f64; 2],
    panel: usize,
    projection_frame: Option<super::SecondaryCoordinateProjection>,
) -> Result<Option<CameraPanelHit>, ()> {
    let mut interval = ray.distance_range_mm;
    for k in 0..2 {
        let [a, b] = c.xy[k];
        let (lo, hi) = (a.min(b), a.max(b));
        let d = ray.direction[k];
        let o = ray.origin_mm[k];
        if d == 0. {
            if o < lo || o > hi {
                if (o - lo).abs().min((o - hi).abs()) < RAY_GAP_MM {
                    return Err(());
                }
                return Ok(None);
            }
        } else {
            // Bound subtraction and division separately; never clip an
            // exact candidate solely from a rounded intersection endpoint.
            let quotient = |x: f64| {
                let n = x - o;
                let a = n.next_down() / d;
                let b = n.next_up() / d;
                [a.min(b).next_down(), a.max(b).next_up()]
            };
            let a = quotient(lo);
            let b = quotient(hi);
            interval[0] = interval[0].max(a[0].min(b[0]));
            interval[1] = interval[1].min(a[1].max(b[1]));
        }
    }
    if interval[0] > interval[1] {
        return Ok(None);
    }
    let rate = ((c.slope[0] * ray.direction[0].abs()).next_up()
        + (c.slope[1] * ray.direction[1].abs()).next_up())
    .next_up();
    if !rate.is_finite() || ray.direction[2].abs() <= rate * (1. + 1e-12) + 1e-12 {
        return Err(());
    }
    let (mut lo, mut hi) = (interval[0], interval[1]);
    let (_, _, mut a) = chart_eval(surface, c, ray, lo).ok_or(())?;
    let (_, _, b) = chart_eval(surface, c, ray, hi).ok_or(())?;
    let t = if a.abs() <= 1e-11 {
        lo
    } else if b.abs() <= 1e-11 {
        hi
    } else if a.is_sign_positive() == b.is_sign_positive() {
        // A near-zero endpoint is not safely distinguishable from
        // a clipped/boundary hit, so it must never be discarded.
        if a.abs().min(b.abs()) <= RAY_GAP_MM {
            return Err(());
        }
        return Ok(None);
    } else {
        for _ in 0..96 {
            let m = lo + (hi - lo) * 0.5;
            let (_, _, f) = chart_eval(surface, c, ray, m).ok_or(())?;
            if f.abs() <= 1e-11 || m == lo || m == hi {
                lo = m;
                hi = m;
                break;
            }
            if f.is_sign_positive() == a.is_sign_positive() {
                lo = m;
                a = f;
            } else {
                hi = m;
            }
        }
        lo + (hi - lo) * 0.5
    };
    let (native_uv, point_mm, _) = chart_eval(surface, c, ray, t).ok_or(())?;
    let q = ray_point(ray, t);
    let ray_gap_mm = norm(std::array::from_fn(|k| point_mm[k] - q[k]));
    let point_mm = projection_frame.map_or(point_mm, |p| p.world(point_mm));
    let projection = camera.project(point_mm).map_err(|_| ())?;
    let projection_gap_px = pixel_gap(pixel, projection.pixel);
    if !ray_gap_mm.is_finite()
        || ray_gap_mm > RAY_GAP_MM
        || !projection_gap_px.is_finite()
        || projection_gap_px > 1e-5
    {
        return Err(());
    }
    Ok(Some(CameraPanelHit {
        panel,
        native_uv,
        point_mm,
        ray_distance_mm: t,
        camera_depth_mm: projection.depth_mm,
        ray_gap_mm,
        projection_gap_px,
        next_hit_clearance_mm: None,
        graph_chart: if c.rational.is_some() {
            CameraGraphChartKind::SeparableRationalSpline
        } else {
            CameraGraphChartKind::AffinePolynomial
        },
        native_knot_cell: [
            native_cell(surface.axes().0, native_uv[0]).ok_or(())?,
            native_cell(surface.axes().1, native_uv[1]).ok_or(())?,
        ],
        proven_chart_cells: c.rational.as_ref().map_or(1, |r| r.cells),
        ray_monotone_margin: ray.direction[2].abs() - rate,
    }))
}
/// Original support hit and a conservative normalized UV boundary
/// exclusion margin for native trim classification. The bound derives
/// from actual lift residual, cell projection derivative lower bounds
/// and strict graph ray monotonic margin, with an explicit numerical
/// safety pad. This is not an interval certificate of every native
/// floating-point evaluation; near or unresolved trims refuse.
#[derive(Clone, Copy)]
pub(super) struct CameraSupportHit {
    pub hit: CameraPanelHit,
    pub trim_guard: Option<f64>,
}
fn trim_guard(chart: &Chart, ray: &CameraRay, hit: &CameraPanelHit) -> Option<f64> {
    let scale = ray
        .origin_mm
        .iter()
        .chain(&hit.point_mm)
        .map(|x| x.abs())
        .fold(hit.ray_distance_mm.abs().max(1.), f64::max);
    let spatial = (hit.ray_gap_mm + 1e-9 * scale).next_up();
    let height = (spatial * (1. + chart.slope[0] + chart.slope[1])).next_up();
    let along = (height / hit.ray_monotone_margin).next_up();
    let mut guard = 1e-6_f64;
    for k in 0..2 {
        let d =
            ((spatial + ray.direction[k].abs() * along).next_up() / chart.min_speed[k]).next_up();
        if !d.is_finite() {
            return None;
        }
        guard = guard.max(d + 1e-10);
    }
    (guard <= 0.05).then_some(guard)
}
pub(super) fn camera_support_hits(
    camera: &PinholeCamera,
    surfaces: &[Surface],
    pixels: &[[f64; 2]],
) -> R<Vec<Vec<CameraSupportHit>>> {
    if surfaces.is_empty() || surfaces.len() > 8 || pixels.is_empty() || pixels.len() > MAX_STROKE {
        return Err(CameraStrokeError::InvalidStroke);
    }
    let charts = surfaces
        .iter()
        .enumerate()
        .map(|(panel, s)| chart(s).ok_or(CameraStrokeError::UnsupportedPanel { panel }))
        .collect::<R<Vec<_>>>()?;
    let mut out = Vec::with_capacity(pixels.len());
    for (sample, &pixel) in pixels.iter().enumerate() {
        let ray = camera.ray(pixel)?;
        let mut hits = Vec::new();
        for (panel, (s, c)) in surfaces.iter().zip(&charts).enumerate() {
            if let Some(hit) = hit_chart(s, c, &ray, camera, pixel, panel, None)
                .map_err(|()| CameraStrokeError::UnresolvedRay { sample, panel })?
            {
                hits.push(CameraSupportHit {
                    hit,
                    trim_guard: trim_guard(c, &ray, &hit),
                });
            }
        }
        hits.sort_by(|a, b| a.hit.ray_distance_mm.total_cmp(&b.hit.ray_distance_mm));
        out.push(hits);
    }
    Ok(out)
}
/// Exact per-support coordinate views with one original camera world ray.
/// The local coordinate map is an index permutation only; retain original
/// ray distance and project the inverse-permuted world point in the original
/// calibrated camera (never construct a differently handed camera frame).
pub(super) fn camera_support_hits_with_coordinate_projections(
    camera: &PinholeCamera,
    originals: &[Surface],
    local_surfaces: &[Surface],
    projections: &[super::SecondaryCoordinateProjection],
    pixels: &[[f64; 2]],
) -> R<Vec<Vec<CameraSupportHit>>> {
    if originals.is_empty()
        || originals.len() > 8
        || originals.len() != local_surfaces.len()
        || originals.len() != projections.len()
        || pixels.is_empty()
        || pixels.len() > MAX_STROKE
    {
        return Err(CameraStrokeError::InvalidStroke);
    }
    let charts = local_surfaces
        .iter()
        .enumerate()
        .map(|(panel, s)| chart(s).ok_or(CameraStrokeError::UnsupportedPanel { panel }))
        .collect::<R<Vec<_>>>()?;
    let mut out = Vec::with_capacity(pixels.len());
    for (sample, &pixel) in pixels.iter().enumerate() {
        let ray = camera.ray(pixel)?;
        let mut hits = Vec::new();
        for (panel, ((s, c), &projection)) in local_surfaces
            .iter()
            .zip(&charts)
            .zip(projections)
            .enumerate()
        {
            let local_ray = CameraRay {
                origin_mm: projection.local(ray.origin_mm),
                direction: projection.local(ray.direction),
                distance_range_mm: ray.distance_range_mm,
            };
            let fail = || CameraStrokeError::UnresolvedRay { sample, panel };
            if let Some(hit) = hit_chart(s, c, &local_ray, camera, pixel, panel, Some(projection))
                .map_err(|()| fail())?
            {
                let actual = originals[panel]
                    .jet_ordered(hit.native_uv[0], hit.native_uv[1], 0)
                    .map_err(|_| fail())?[0][0];
                // Identity is tested on actual original native coordinates,
                // not just the private permuted chart.
                if actual
                    .iter()
                    .zip(hit.point_mm)
                    .any(|(a, b)| a.to_bits() != b.to_bits())
                {
                    return Err(fail());
                }
                let mut local = hit;
                local.point_mm = projection.local(hit.point_mm);
                hits.push(CameraSupportHit {
                    hit,
                    trim_guard: trim_guard(c, &local_ray, &local),
                });
            }
        }
        hits.sort_by(|a, b| a.hit.ray_distance_mm.total_cmp(&b.hit.ray_distance_mm));
        out.push(hits);
    }
    Ok(out)
}
pub(super) fn select_frontmost(sample: usize, hits: &[CameraSupportHit]) -> R<CameraPanelHit> {
    let mut nearest = hits.first().ok_or(CameraStrokeError::Miss { sample })?.hit;
    if let Some(other) = hits.get(1) {
        let gap = other.hit.ray_distance_mm - nearest.ray_distance_mm;
        if gap <= DEPTH_TIE_MM {
            return Err(CameraStrokeError::Ambiguous {
                sample,
                nearest: nearest.panel,
                other: other.hit.panel,
                gap_mm: gap,
            });
        }
        nearest.next_hit_clearance_mm = Some(gap);
    }
    Ok(nearest)
}
/// Intersect all supplied graph supports, select front-most unique native
/// hit. Unsupported or unresolved potentially visible chart refuses the
/// complete pixel sequence. No visibility claim for omitted geometry.
pub fn map_camera_stroke(
    camera: &PinholeCamera,
    surfaces: &[Surface],
    pixels: &[[f64; 2]],
) -> R<Vec<CameraPanelHit>> {
    camera_support_hits(camera, surfaces, pixels)?
        .iter()
        .enumerate()
        .map(|(sample, h)| select_frontmost(sample, h))
        .collect()
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CameraStrokeSample {
    pub pixel: [f64; 2],
    pub desired_bar_fraction: f64,
    pub weight: f64,
}
/// Assign finite-bar fractions to a drawn polyline by cumulative pixel
/// arclength between two explicitly selected interior bar endpoints.
/// Preserves sample order and supports reverse traversal; no UV input.
pub fn stroke_samples_along_bar(
    pixels: &[[f64; 2]],
    fraction_span: [f64; 2],
) -> R<Vec<CameraStrokeSample>> {
    if !(2..=MAX_STROKE).contains(&pixels.len())
        || fraction_span
            .iter()
            .any(|f| !(1e-8..=1. - 1e-8).contains(f))
        || fraction_span[0] == fraction_span[1]
        || pixels
            .iter()
            .flatten()
            .any(|x| !x.is_finite() || x.abs() > 32768.)
    {
        return Err(CameraStrokeError::InvalidStroke);
    }
    let mut lengths = vec![0.];
    for segment in pixels.windows(2) {
        let delta = pixel_gap(segment[0], segment[1]);
        if delta < 1e-8 || !delta.is_finite() {
            return Err(CameraStrokeError::InvalidStroke);
        }
        lengths.push(lengths.last().copied().unwrap_or_default() + delta);
    }
    let total = *lengths.last().ok_or(CameraStrokeError::InvalidStroke)?;
    Ok(pixels
        .iter()
        .zip(lengths)
        .map(|(&pixel, length)| {
            let f = length / total;
            CameraStrokeSample {
                pixel,
                desired_bar_fraction: if f == 0. {
                    fraction_span[0]
                } else if f == 1. {
                    fraction_span[1]
                } else {
                    (1. - f) * fraction_span[0] + f * fraction_span[1]
                },
                weight: 1.,
            }
        })
        .collect())
}

#[derive(Clone, Debug, PartialEq)]
pub struct CameraStrokeRequest {
    pub camera: PinholeCamera,
    pub bar: LightBar,
    pub gap_scale_mm: f64,
    pub samples: Vec<CameraStrokeSample>,
    /// Hard bound on reprojection drift of the original mapped material point.
    pub max_material_drift_px: f64,
    /// Required fractional RMS improvement when the actual candidate
    /// is intersected anew with the original camera rays.
    pub min_screen_rms_reduction: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct CameraStrokeControls {
    /// Only world-Z coordinate edits are admitted, preserving proven XY charts.
    pub variables: Vec<PoleVariable>,
    pub hardpoints: Vec<[f64; 2]>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct CameraStrokePreview {
    pub original_hits: Vec<CameraPanelHit>,
    pub candidate_hits: Vec<CameraPanelHit>,
    pub coupled: CoupledPreview,
    /// Re-raycast at the same actual pixel, not a fixed UV loss proxy.
    pub screen_rms_before: f64,
    pub screen_rms_after: f64,
    pub max_material_drift_px: f64,
}
fn target(req: &CameraStrokeRequest, idx: usize, hit: &CameraPanelHit) -> R<ProjectedTarget> {
    weighted_target(req, idx, hit, req.samples[idx].weight)
}
pub(super) fn weighted_target(
    req: &CameraStrokeRequest,
    idx: usize,
    hit: &CameraPanelHit,
    weight: f64,
) -> R<ProjectedTarget> {
    let s = req.samples[idx];
    Ok(ProjectedTarget::Bar(LightBarTarget::new(
        hit.native_uv,
        req.camera.calibration.origin_mm,
        req.bar,
        s.desired_bar_fraction,
        req.gap_scale_mm,
        weight,
    )?))
}
pub(super) fn screen_rms(
    surfaces: &[Surface],
    req: &CameraStrokeRequest,
    hits: &[CameraPanelHit],
) -> R<f64> {
    let max = req.samples.iter().map(|s| s.weight).fold(0., f64::max);
    let mut sum = 0.;
    let mut weights = 0.;
    for (i, h) in hits.iter().enumerate() {
        let t = target(req, i, h)?;
        let w = req.samples[i].weight / max;
        if w == 0. || !w.is_finite() {
            return Err(CameraStrokeError::InvalidStroke);
        }
        let r = projected::residual(&surfaces[h.panel], &t)?;
        sum += w * projected::dot4(r, r);
        weights += w;
    }
    let rms = (sum / weights).sqrt();
    if !rms.is_finite() {
        return Err(CameraStrokeError::InvalidStroke);
    }
    Ok(rms)
}
pub(super) fn validate_stroke_inputs(
    surfaces: &[Surface],
    req: &CameraStrokeRequest,
    controls: &[CameraStrokeControls],
) -> R<()> {
    if !(2..=8).contains(&surfaces.len())
        || controls.len() != surfaces.len()
        || !(2..=MAX_STROKE).contains(&req.samples.len())
        || !(1e-6..=8.).contains(&req.max_material_drift_px)
        || !(0. ..1.).contains(&req.min_screen_rms_reduction)
        || controls
            .iter()
            .flat_map(|c| &c.variables)
            .any(|v| v.axis != 2)
        || req.samples.iter().any(|s| {
            !(1e-8..=1. - 1e-8).contains(&s.desired_bar_fraction)
                || !s.weight.is_finite()
                || s.weight <= 0.
        })
        || req
            .samples
            .windows(2)
            .any(|s| pixel_gap(s[0].pixel, s[1].pixel) < 1e-8)
    {
        return Err(CameraStrokeError::InvalidStroke);
    }
    Ok(())
}
pub(super) fn prepare_stroke(
    surfaces: &[Surface],
    req: &CameraStrokeRequest,
    controls: &[CameraStrokeControls],
) -> R<Vec<CameraPanelHit>> {
    validate_stroke_inputs(surfaces, req, controls)?;
    let pixels = req.samples.iter().map(|s| s.pixel).collect::<Vec<_>>();
    map_camera_stroke(&req.camera, surfaces, &pixels)
}
pub(super) struct StrokeAudit {
    pub candidate_hits: Vec<CameraPanelHit>,
    pub screen_rms_after: f64,
    pub max_material_drift_px: f64,
}
pub(super) fn audit_stroke(
    candidate: &[Surface],
    req: &CameraStrokeRequest,
    original_hits: &[CameraPanelHit],
) -> R<StrokeAudit> {
    let pixels = req.samples.iter().map(|s| s.pixel).collect::<Vec<_>>();
    let candidate_hits = map_camera_stroke(&req.camera, candidate, &pixels)?;
    let mut max_material_drift_px = 0.0_f64;
    for (i, (a, b)) in original_hits.iter().zip(&candidate_hits).enumerate() {
        if a.panel != b.panel {
            return Err(CameraStrokeError::PanelChanged {
                sample: i,
                before: a.panel,
                after: b.panel,
            });
        }
        let p = candidate[a.panel].jet_ordered(a.native_uv[0], a.native_uv[1], 0)?[0][0];
        let drift = pixel_gap(req.samples[i].pixel, req.camera.project(p)?.pixel);
        if !drift.is_finite() || drift > req.max_material_drift_px {
            return Err(CameraStrokeError::Drift {
                sample: i,
                gap_px: drift,
                limit_px: req.max_material_drift_px,
            });
        }
        max_material_drift_px = max_material_drift_px.max(drift);
    }
    Ok(StrokeAudit {
        screen_rms_after: screen_rms(candidate, req, &candidate_hits)?,
        candidate_hits,
        max_material_drift_px,
    })
}
pub(super) fn required_improvement(before: f64, after: f64, min_reduction: f64) -> bool {
    after < before && after <= before * (1. - min_reduction)
}
/// A complete bounded two/multi-panel inverse stroke. The stroke provides
/// pixels and desired fractions along one actual finite studio bar,
/// never UVs. Freeze original correspondences for one coupled solve,
/// then re-raycast candidate pixels and reject panel swaps, material drift,
/// ambiguous visibility or insufficient actual screen-space improvement.
/// It is not a general dynamic-correspondence/global optical solve.
pub fn preview_camera_stroke(
    surfaces: &[Surface],
    seams: &[Seam],
    req: &CameraStrokeRequest,
    controls: &[CameraStrokeControls],
    options: CoupledOptions,
) -> R<CameraStrokePreview> {
    let original_hits = prepare_stroke(surfaces, req, controls)?;
    if original_hits
        .iter()
        .map(|h| h.panel)
        .collect::<BTreeSet<_>>()
        .len()
        < 2
    {
        return Err(CameraStrokeError::InvalidStroke);
    }
    let mut edits = controls
        .iter()
        .map(|c| CoupledEdit {
            variables: c.variables.clone(),
            targets: vec![],
            hardpoints: c.hardpoints.clone(),
        })
        .collect::<Vec<_>>();
    for (i, h) in original_hits.iter().enumerate() {
        edits[h.panel].targets.push(target(req, i, h)?);
    }
    let screen_rms_before = screen_rms(surfaces, req, &original_hits)?;
    let coupled = preview_coupled_panels(surfaces, seams, &edits, options)?;
    let audit = audit_stroke(&coupled.surfaces, req, &original_hits)?;
    if !required_improvement(
        screen_rms_before,
        audit.screen_rms_after,
        req.min_screen_rms_reduction,
    ) {
        return Err(CameraStrokeError::InsufficientImprovement {
            before: screen_rms_before,
            after: audit.screen_rms_after,
            required_reduction: req.min_screen_rms_reduction,
        });
    }
    Ok(CameraStrokePreview {
        original_hits,
        candidate_hits: audit.candidate_hits,
        coupled,
        screen_rms_before,
        screen_rms_after: audit.screen_rms_after,
        max_material_drift_px: audit.max_material_drift_px,
    })
}
