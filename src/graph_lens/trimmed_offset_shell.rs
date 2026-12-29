//! Exact corner-clipped directional offset graph shell, with a retained
//! original diagonal side support and original slab side supports.
use super::{
    shell_graph_surface,
    slab_partial::{exact_add, exact_mul, exact_sub},
    GraphOffsetMode, GraphSlabOffsetError, GraphSlabOffsetSpec, Positive,
};
use crate::{
    intersection::{
        trace_open_intersection_pcurves, validate_paired_pcurves, OpenIntersectionPcurves,
        OpenPcurveError, OpenPcurveOptions, PairedPcurveSegment, PcurveError, TraceAxis,
        TraceOptions,
    },
    nurbs::{Axis, Surface},
    sewing::{
        sew_closed_native_trim_shell, NativeSewArc, NativeSewError, NativeSewFace, NativeTrimShell,
    },
    trim::{FreeTrimRegion, UvCurve},
    Error,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ClippedOffsetSpec {
    /// Retain x+y <= 1+cut on the unit native/world XY square, 0<cut<1.
    pub cut: f64,
    pub delta_mm: f64,
    pub mode: GraphOffsetMode,
    pub tolerance_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum ClippedOffsetError {
    InvalidInput,
    UnsupportedGraph,
    UnsupportedOriginalSide,
    InexactArithmetic,
    Offset(GraphSlabOffsetError),
    Trace(OpenPcurveError),
    Lift(PcurveError),
    TraceCorrespondence { gap: f64, target: f64 },
    Geometry(Error),
    Sewing(NativeSewError),
    Topology,
}
impl From<Error> for ClippedOffsetError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl std::fmt::Display for ClippedOffsetError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "clipped offset shell: {self:?}")
    }
}
impl std::error::Error for ClippedOffsetError {}
#[derive(Clone, Debug, PartialEq)]
pub struct ClippedOffsetShell {
    shell: NativeTrimShell,
    spec: ClippedOffsetSpec,
    /// Lower and upper exact cap/diagonal-original-side paired UV seams.
    pub cut_seams: [PairedPcurveSegment; 2],
    /// Independent numerical continuation on the actual original cut side.
    pub traces: [OpenIntersectionPcurves; 2],
    /// Maximum normalized UV difference between the numerical continuation
    /// and analytic exact seams at endpoint-inclusive off-grid stations.
    pub max_trace_correspondence_gap: f64,
    pub trace_correspondence_stations: usize,
    projected_area: f64,
    volume: [f64; 2],
}
impl ClippedOffsetShell {
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn spec(&self) -> ClippedOffsetSpec {
        self.spec
    }
    pub fn projected_area_mm2(&self) -> f64 {
        self.projected_area
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    pub fn original_graph_face_id(&self) -> u64 {
        if self.spec.delta_mm > 0. {
            1
        } else {
            2
        }
    }
    pub fn offset_graph_face_id(&self) -> u64 {
        if self.spec.delta_mm > 0. {
            2
        } else {
            1
        }
    }
    pub fn original_cut_side_face_id(&self) -> u64 {
        5
    }
}
type R<T> = Result<T, ClippedOffsetError>;
fn add(a: f64, b: f64) -> R<f64> {
    exact_add(a, b).ok_or(ClippedOffsetError::InexactArithmetic)
}
fn sub(a: f64, b: f64) -> R<f64> {
    exact_sub(a, b).ok_or(ClippedOffsetError::InexactArithmetic)
}
fn mul(a: f64, b: f64) -> R<f64> {
    exact_mul(a, b).ok_or(ClippedOffsetError::InexactArithmetic)
}
fn axis(d: usize) -> Result<Axis, Error> {
    Axis::new(d, [vec![0.; d + 1], vec![1.; d + 1]].concat())
}
fn curve(p: Vec<[f64; 2]>) -> R<UvCurve> {
    let n = p.len();
    Ok(UvCurve::new(axis(n - 1)?, p, vec![1.; n])?)
}
fn line(a: [f64; 2], b: [f64; 2]) -> R<UvCurve> {
    curve(vec![a, b])
}
// Exact binary64 coefficient proof of a separable quadratic height on
// the unit world/native XY chart. No sampled polynomial fitting.
fn height_coefficients(s: &Surface) -> R<[[f64; 3]; 2]> {
    let (u, v) = s.axes();
    if [u, v]
        .iter()
        .any(|a| a.degree() != 2 || a.pole_count() != 3 || a.domain() != [0., 1.])
        || s.weights().iter().any(|&w| w != 1.)
    {
        return Err(ClippedOffsetError::UnsupportedGraph);
    }
    let poles = s.poles();
    let x = [poles[0][2], poles[1][2], poles[2][2]];
    let y = [0., sub(poles[3][2], x[0])?, sub(poles[6][2], x[0])?];
    for (j, &yj) in y.iter().enumerate() {
        for (i, &xi) in x.iter().enumerate() {
            let p = poles[j * 3 + i];
            if p[0] != i as f64 * 0.5 || p[1] != j as f64 * 0.5 || p[2] != add(xi, yj)? {
                return Err(ClippedOffsetError::UnsupportedGraph);
            }
        }
    }
    Ok([x, y])
}
fn lerp(a: f64, b: f64, t: f64) -> R<f64> {
    add(mul(a, sub(1., t)?)?, mul(b, t)?)
}
fn blossom(q: [f64; 3], a: f64, b: f64) -> R<f64> {
    lerp(lerp(q[0], q[1], a)?, lerp(q[1], q[2], a)?, b)
}
fn height_blossom(q: [[f64; 3]; 2], a: [f64; 2], b: [f64; 2]) -> R<f64> {
    add(blossom(q[0], a[0], b[0])?, blossom(q[1], a[1], b[1])?)
}
fn exact_side(s: &Surface, a: [f64; 2], b: [f64; 2]) -> R<[f64; 2]> {
    let (u, v) = s.axes();
    let z = v.domain();
    if !(z[1] - z[0]).is_finite()
        || z[0] >= z[1]
        || u.degree() != 1
        || v.degree() != 1
        || u.pole_count() != 2
        || v.pole_count() != 2
        || u.domain() != [0., 1.]
        || s.weights().iter().any(|&w| w != 1.)
        || s.poles()
            != [
                [a[0], a[1], z[0]],
                [b[0], b[1], z[0]],
                [a[0], a[1], z[1]],
                [b[0], b[1], z[1]],
            ]
    {
        return Err(ClippedOffsetError::UnsupportedOriginalSide);
    }
    Ok(z)
}
fn seam(
    cap: &Surface,
    side: &Surface,
    a: [f64; 2],
    b: [f64; 2],
    tolerance: f64,
) -> R<PairedPcurveSegment> {
    let q = height_coefficients(cap)?;
    let z = [
        height_blossom(q, a, a)?,
        height_blossom(q, a, b)?,
        height_blossom(q, b, b)?,
    ];
    let z_range = side.axes().1.domain();
    if z.iter().any(|h| *h < z_range[0] || *h > z_range[1]) {
        return Err(ClippedOffsetError::UnsupportedOriginalSide);
    }
    let x = line(a, b)?;
    let y = curve(vec![[0., z[0]], [0.5, z[1]], [1., z[2]]])?;
    let evidence =
        validate_paired_pcurves(cap, side, &x, &y, tolerance).map_err(ClippedOffsetError::Lift)?;
    Ok(PairedPcurveSegment {
        a: x,
        b: y,
        evidence,
    })
}
fn trace(
    cap: &Surface,
    side: &Surface,
    s: &PairedPcurveSegment,
    tolerance: f64,
) -> R<(OpenIntersectionPcurves, f64, usize)> {
    let a = s.a.poles()[0];
    let b = s.a.poles()[1];
    let p = s.b.poles()[0];
    let width = sub(a[0], b[0])?;
    let z = side.axes().1.domain();
    let opts = OpenPcurveOptions {
        trace: TraceOptions {
            max_step: 0.25,
            ..TraceOptions::default()
        },
        curves: crate::intersection::PcurveOptions {
            tolerance_mm: tolerance,
            max_segments: 128,
            ..Default::default()
        },
    };
    let r = trace_open_intersection_pcurves(
        cap,
        side,
        [a[0], a[1], p[0], p[1]],
        TraceAxis::AU,
        b[0],
        opts,
    )
    .map_err(ClippedOffsetError::Trace)?;
    let mut gap: f64 = 0.;
    let mut n = 0;
    for seg in &r.segments {
        let [lo, hi] = seg.a.axis().domain();
        for f in [0., 0.137, 0.419, 0.731, 1.] {
            let t = if f == 1. { hi } else { lo + (hi - lo) * f };
            let fraction = t / width;
            if !fraction.is_finite() || !(-1e-12..=1. + 1e-12).contains(&fraction) {
                return Err(ClippedOffsetError::TraceCorrespondence {
                    gap: (fraction - fraction.clamp(0., 1.)).abs(),
                    target: 1e-12,
                });
            }
            let normalized = fraction.clamp(0., 1.);
            let x = s.a.jet(normalized)?[0];
            let y = s.b.jet(normalized)?[0];
            let u = seg.a.jet(t)?[0];
            let v = seg.b.jet(t)?[0];
            let d = (x[0] - u[0])
                .abs()
                .max((x[1] - u[1]).abs())
                .max((y[0] - v[0]).abs())
                .max((y[1] - v[1]).abs() / (z[1] - z[0]));
            if !d.is_finite() {
                return Err(ClippedOffsetError::TraceCorrespondence {
                    gap: d,
                    target: 1e-7,
                });
            }
            gap = gap.max(d);
            n += 1;
        }
    }
    if !gap.is_finite() || gap > 1e-7 {
        return Err(ClippedOffsetError::TraceCorrespondence { gap, target: 1e-7 });
    }
    Ok((r, gap, n))
}
fn vertex(upper: bool, k: usize) -> u64 {
    100 + 5 * u64::from(upper) + k as u64
}
fn edge(upper: bool, k: usize) -> u64 {
    10 + 5 * u64::from(upper) + k as u64
}
fn arc(id: u64, a: u64, b: u64) -> NativeSewArc {
    NativeSewArc {
        edge_id: id,
        vertices: [a, b],
    }
}
fn cap_face(s: &Surface, p: &[[f64; 2]; 5], upper: bool) -> R<NativeSewFace> {
    let mut curves = Vec::with_capacity(5);
    let mut arcs = Vec::with_capacity(5);
    for k in 0..5 {
        let j = (k + 1) % 5;
        curves.push(line(p[k], p[j])?);
        arcs.push(arc(edge(upper, k), vertex(upper, k), vertex(upper, j)));
    }
    Ok(NativeSewFace {
        id: if upper { 2 } else { 1 },
        region: FreeTrimRegion::new(s.clone(), curves, vec![])?,
        arcs,
        reversed: !upper,
    })
}
fn wall_face(s: &Surface, k: usize, curves: Vec<UvCurve>) -> R<NativeSewFace> {
    let j = (k + 1) % 5;
    Ok(NativeSewFace {
        id: 3 + k as u64,
        region: FreeTrimRegion::new(s.clone(), curves, vec![])?,
        arcs: vec![
            arc(edge(false, k), vertex(false, k), vertex(false, j)),
            arc(20 + j as u64, vertex(false, j), vertex(true, j)),
            arc(edge(true, k), vertex(true, j), vertex(true, k)),
            arc(20 + k as u64, vertex(true, k), vertex(false, k)),
        ],
        reversed: false,
    })
}
fn wall_rectangle(s: &Surface, k: usize, range: [f64; 2]) -> R<NativeSewFace> {
    let [a, b] = range;
    let p = [[a, 0.], [b, 0.], [b, 1.], [a, 1.]];
    wall_face(
        s,
        k,
        (0..4)
            .map(|i| line(p[i], p[(i + 1) % 4]))
            .collect::<R<Vec<_>>>()?,
    )
}
fn find(s: &NativeTrimShell, id: u64) -> R<&Surface> {
    s.faces()
        .iter()
        .find(|f| f.id == id)
        .map(|f| f.region.surface())
        .ok_or(ClippedOffsetError::Topology)
}
/// Actual seven-face closed manifold on the pentagonal footprint
/// [0,0],[1,0],[1,cut],[cut,1],[0,1]. The unchanged original diagonal
/// side is a linear vertical chart from [1,cut] to [cut,1] with native
/// U=[0,1], V=world Z. Four original slab side supports are retained;
/// two are trimmed to a shorter native rectangle, never refit. Caps
/// retain the full original/translated native supports and exact five
/// line trims. Graph must be a separable quadratic on unit native/world
/// XY, and exact dyadic operations must succeed. The common graph
/// thickness is |delta|, so projected polygon injectivity and positive
/// area prove the enclosure, independently of native sewing.
pub fn build_clipped_offset_shell(
    original: &Surface,
    original_side: &Surface,
    spec: ClippedOffsetSpec,
) -> R<ClippedOffsetShell> {
    use ClippedOffsetError::*;
    let c = spec.cut;
    let d = spec.delta_mm;
    let tol = spec.tolerance_mm;
    if !c.is_finite()
        || !(0. < c && c < 1.)
        || !d.is_finite()
        || d == 0.
        || !tol.is_finite()
        || !(0. < tol && tol <= 0.01)
    {
        return Err(InvalidInput);
    }
    height_coefficients(original)?;
    let p = [[0., 0.], [1., 0.], [1., c], [c, 1.], [0., 1.]];
    exact_side(original_side, p[2], p[3])?;
    let w = sub(1., c)?;
    let area = sub(1., mul(0.5, mul(w, w)?)?)?;
    let volume = Positive::exact(area).mul(Positive::exact(d.abs()));
    if area <= 0. || !volume.lo.is_finite() || !volume.hi.is_finite() || volume.lo <= 0. {
        return Err(InexactArithmetic);
    }
    let slab = shell_graph_surface(
        original,
        [0, 1, 2],
        GraphSlabOffsetSpec {
            lower_delta_mm: d.min(0.),
            upper_delta_mm: d.max(0.),
            mode: spec.mode,
        },
        tol,
    )
    .map_err(Offset)?;
    let base = slab.solid.shell();
    let l = find(base, 1)?;
    let u = find(base, 2)?;
    let lower = seam(l, original_side, p[2], p[3], tol)?;
    let upper = seam(u, original_side, p[2], p[3], tol)?;
    let (lt, lg, ln) = trace(l, original_side, &lower, tol)?;
    let (ut, ug, un) = trace(u, original_side, &upper, tol)?;
    let a = lower.b.poles();
    let b = upper.b.poles();
    let cut = wall_face(
        original_side,
        2,
        vec![
            lower.b.clone(),
            line(a[2], b[2])?,
            upper.b.reversed_bezier()?,
            line(b[0], a[0])?,
        ],
    )?;
    let faces = vec![
        cap_face(l, &p, false)?,
        cap_face(u, &p, true)?,
        wall_rectangle(find(base, 3)?, 0, [0., 1.])?,
        wall_rectangle(find(base, 4)?, 1, [0., c])?,
        cut,
        wall_rectangle(find(base, 5)?, 3, [w, 1.])?,
        wall_rectangle(find(base, 6)?, 4, [0., 1.])?,
    ];
    let shell = sew_closed_native_trim_shell(&faces, tol).map_err(Sewing)?;
    if shell.faces().len() != 7
        || shell.edges().len() != 15
        || shell.vertex_count() != 10
        || shell.euler_characteristic() != 2
        || shell.genus() != 0
    {
        return Err(Topology);
    }
    Ok(ClippedOffsetShell {
        shell,
        spec,
        cut_seams: [lower, upper],
        traces: [lt, ut],
        max_trace_correspondence_gap: lg.max(ug),
        trace_correspondence_stations: ln + un,
        projected_area: area,
        volume: [volume.lo, volume.hi],
    })
}
