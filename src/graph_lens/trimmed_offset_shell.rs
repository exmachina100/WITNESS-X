//! Exact corner-clipped directional offset graph shell, with a retained
//! original diagonal side support and original slab side supports.
use super::{
    build_graph_slab, shell_graph_surface,
    slab_partial::{exact_add, exact_mul, exact_sub},
    GraphOffsetMode, GraphSlabError, GraphSlabOffsetError, GraphSlabOffsetSpec, Positive,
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
    Slab(GraphSlabError),
    DisplacementSign { pole: usize, value_mm: f64 },
    ConstantDisplacement,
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
    let geometry = clipped_geometry(slab.solid.shell(), original_side, c, tol)?;
    Ok(ClippedOffsetShell {
        shell: geometry.shell,
        spec,
        cut_seams: geometry.cut_seams,
        traces: geometry.traces,
        max_trace_correspondence_gap: geometry.max_trace_correspondence_gap,
        trace_correspondence_stations: geometry.trace_correspondence_stations,
        projected_area: area,
        volume: [volume.lo, volume.hi],
    })
}

// Shared exact native topology, without any assumption of constant thickness.
struct ClippedGeometry {
    shell: NativeTrimShell,
    cut_seams: [PairedPcurveSegment; 2],
    traces: [OpenIntersectionPcurves; 2],
    max_trace_correspondence_gap: f64,
    trace_correspondence_stations: usize,
}
fn clipped_geometry(
    base: &NativeTrimShell,
    original_side: &Surface,
    c: f64,
    tol: f64,
) -> R<ClippedGeometry> {
    use ClippedOffsetError::*;
    let p = [[0., 0.], [1., 0.], [1., c], [c, 1.], [0., 1.]];
    exact_side(original_side, p[2], p[3])?;
    let w = sub(1., c)?;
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
    Ok(ClippedGeometry {
        shell,
        cut_seams: [lower, upper],
        traces: [lt, ut],
        max_trace_correspondence_gap: lg.max(ug),
        trace_correspondence_stations: ln + un,
    })
}

/// A separable quadratic Bernstein displacement in world +Z, not a normal
/// offset. The actual signed field is h(u,v)=sum_i a_i B_i^2(u) +
/// sum_j b_j B_j^2(v) on the original unit native/world XY chart.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VariableClippedOffsetSpec {
    pub cut: f64,
    pub displacement_u_mm: [f64; 3],
    pub displacement_v_mm: [f64; 3],
    pub tolerance_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct VariableClippedOffsetShell {
    shell: NativeTrimShell,
    spec: VariableClippedOffsetSpec,
    signed_displacement: [[f64; 3]; 3],
    min_thickness: f64,
    max_thickness: f64,
    projected_area: f64,
    volume: [f64; 2],
    pub cut_seams: [PairedPcurveSegment; 2],
    pub traces: [OpenIntersectionPcurves; 2],
    pub max_trace_correspondence_gap: f64,
    pub trace_correspondence_stations: usize,
}
impl VariableClippedOffsetShell {
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    pub fn spec(&self) -> VariableClippedOffsetSpec {
        self.spec
    }
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn projected_area_mm2(&self) -> f64 {
        self.projected_area
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    /// Exact signed Bernstein coefficients in V-major, U-minor order.
    pub fn signed_displacement_coefficients_mm(&self) -> [[f64; 3]; 3] {
        self.signed_displacement
    }
    /// Conservative positive lower/upper thickness bounds over the whole
    /// original square (and hence the clipped region). Not normal distance.
    pub fn thickness_bounds_mm(&self) -> [f64; 2] {
        [self.min_thickness, self.max_thickness]
    }
    pub fn original_graph_face_id(&self) -> u64 {
        if self.signed_displacement[0][0] > 0. {
            1
        } else {
            2
        }
    }
    pub fn offset_graph_face_id(&self) -> u64 {
        if self.signed_displacement[0][0] > 0. {
            2
        } else {
            1
        }
    }
    pub fn original_cut_side_face_id(&self) -> u64 {
        5
    }
}

// Integral weights of each degree-two Bernstein basis on an admitted
// native interval. Exact blossom restriction and outward positive terms.
fn interval_weights(range: [f64; 2]) -> R<[Positive; 3]> {
    let [a, b] = range;
    let length = sub(b, a)?;
    let mut out = [Positive::exact(0.); 3];
    for (i, weight) in out.iter_mut().enumerate() {
        let q = std::array::from_fn(|j| if i == j { 1. } else { 0. });
        let r = [blossom(q, a, a)?, blossom(q, a, b)?, blossom(q, b, b)?];
        *weight = Positive::exact(r[0])
            .add(Positive::exact(r[1]))
            .add(Positive::exact(r[2]))
            .mul(Positive::exact(length))
            .div_exact(3.);
    }
    Ok(out)
}
fn rectangle_volume(h: [[f64; 3]; 3], u: [f64; 2], v: [f64; 2]) -> R<Positive> {
    let wu = interval_weights(u)?;
    let wv = interval_weights(v)?;
    let mut volume = Positive::exact(0.);
    for (j, &v_weight) in wv.iter().enumerate() {
        for (i, &u_weight) in wu.iter().enumerate() {
            volume = volume.add(Positive::exact(h[j][i]).mul(u_weight).mul(v_weight));
        }
    }
    Ok(volume)
}
// The footprint decomposes into [0,c]x[0,1], [c,1]x[0,c], and
// the right triangle [c,c],[1,c],[c,1]. For separable h=f(u)+g(v),
// the triangular height integral equals integral_c^1 (1-u)h(u,u)du
// by symmetry. Restrict its positive diagonal degree-two coefficients
// exactly, then integrate with weights 1/4, 1/6, 1/12 times (1-c)^2.
// No cancellation from subtracting an approximate removed volume.
fn clipped_variable_volume(h: [[f64; 3]; 3], c: f64) -> R<Positive> {
    let rect0 = rectangle_volume(h, [0., c], [0., 1.])?;
    let rect1 = rectangle_volume(h, [c, 1.], [0., c])?;
    let q = [h[0][0], h[1][1], h[2][2]];
    let r = [blossom(q, c, c)?, blossom(q, c, 1.)?, blossom(q, 1., 1.)?];
    let w = sub(1., c)?;
    let triangle = Positive::exact(r[0])
        .div_exact(4.)
        .add(Positive::exact(r[1]).div_exact(6.))
        .add(Positive::exact(r[2]).div_exact(12.))
        .mul(Positive::exact(mul(w, w)?));
    Ok(rect0.add(rect1).add(triangle))
}

/// Build a genuinely variable-thickness closed seven-face clipped graph
/// solid. Both original and displaced quadratic supports are retained,
/// including the unchanged original diagonal cut-side support. The nine
/// exact separable displacement coefficients must have one strict sign,
/// making the graph intervals positive on the entire square; zero, mixed
/// coefficient signs, constant fields, inexact operations and unsupported
/// source/side profiles fail closed. Positive Bernstein integration
/// establishes the nonconstant enclosed volume independently of sewing.
/// No claim of true normal-offset geometry is made.
pub fn build_variable_clipped_offset_shell(
    original: &Surface,
    original_side: &Surface,
    spec: VariableClippedOffsetSpec,
) -> R<VariableClippedOffsetShell> {
    use ClippedOffsetError::*;
    let c = spec.cut;
    let tol = spec.tolerance_mm;
    if !c.is_finite()
        || !(0. < c && c < 1.)
        || !tol.is_finite()
        || !(0. < tol && tol <= 0.01)
        || spec
            .displacement_u_mm
            .iter()
            .chain(&spec.displacement_v_mm)
            .any(|x| !x.is_finite())
    {
        return Err(InvalidInput);
    }
    height_coefficients(original)?;
    exact_side(original_side, [1., c], [c, 1.])?;
    let first = add(spec.displacement_u_mm[0], spec.displacement_v_mm[0])?;
    if first == 0. {
        return Err(DisplacementSign {
            pole: 0,
            value_mm: first,
        });
    }
    let mut signed = [[0.; 3]; 3];
    let mut positive = [[0.; 3]; 3];
    let mut poles = original.poles().to_vec();
    let mut min = f64::INFINITY;
    let mut max = 0.0_f64;
    let mut nonconstant = false;
    for (j, &v) in spec.displacement_v_mm.iter().enumerate() {
        for (i, &u) in spec.displacement_u_mm.iter().enumerate() {
            let d = add(u, v)?;
            let k = 3 * j + i;
            if d == 0. || d.is_sign_positive() != first.is_sign_positive() {
                return Err(DisplacementSign {
                    pole: k,
                    value_mm: d,
                });
            }
            nonconstant |= d != first;
            signed[j][i] = d;
            positive[j][i] = d.abs();
            min = min.min(d.abs());
            max = max.max(d.abs());
            poles[k][2] = add(poles[k][2], d)?;
        }
    }
    if !nonconstant {
        return Err(ConstantDisplacement);
    }
    let offset = Surface::new(
        original.axes().0.clone(),
        original.axes().1.clone(),
        poles,
        original.weights().to_vec(),
    )?;
    height_coefficients(&offset)?;
    let (lower, upper) = if first > 0. {
        (original, &offset)
    } else {
        (&offset, original)
    };
    let slab = build_graph_slab(lower, upper, [0, 1, 2], tol).map_err(Slab)?;
    let w = sub(1., c)?;
    let area = sub(1., mul(0.5, mul(w, w)?)?)?;
    let volume = clipped_variable_volume(positive, c)?;
    if area <= 0.
        || !volume.lo.is_finite()
        || !volume.hi.is_finite()
        || volume.lo <= 0.
        || volume.lo > volume.hi
    {
        return Err(InexactArithmetic);
    }
    let geometry = clipped_geometry(slab.shell(), original_side, c, tol)?;
    Ok(VariableClippedOffsetShell {
        shell: geometry.shell,
        spec,
        signed_displacement: signed,
        min_thickness: min,
        max_thickness: max,
        projected_area: area,
        volume: [volume.lo, volume.hi],
        cut_seams: geometry.cut_seams,
        traces: geometry.traces,
        max_trace_correspondence_gap: geometry.max_trace_correspondence_gap,
        trace_correspondence_stations: geometry.trace_correspondence_stations,
    })
}

// C06 exact polynomial XYZ edge coefficients for only the admitted clipped
// shell profiles. These are coefficient constructions, not sampled fitting.
pub(crate) fn clipped_step_edge_poles(s: &Surface, c: &UvCurve) -> R<Vec<crate::Point>> {
    use ClippedOffsetError::*;
    let (u, v) = s.axes();
    let domain = [u.domain(), v.domain()];
    if [u, v].iter().any(|a| a.pole_count() != a.degree() + 1)
        || s.weights().iter().any(|&w| w != 1.)
        || c.weights().iter().any(|&w| w != 1.)
        || c.axis().pole_count() != c.axis().degree() + 1
        || c.poles()
            .iter()
            .any(|p| (0..2).any(|k| p[k] < domain[k][0] || p[k] > domain[k][1]))
    {
        return Err(UnsupportedGraph);
    }
    match [u.degree(), v.degree()] {
        [2, 2] => {
            let q = height_coefficients(s)?;
            let [a, b] = c.poles() else {
                return Err(UnsupportedGraph);
            };
            let midpoint = [lerp(a[0], b[0], 0.5)?, lerp(a[1], b[1], 0.5)?];
            Ok(vec![
                [a[0], a[1], height_blossom(q, *a, *a)?],
                [midpoint[0], midpoint[1], height_blossom(q, *a, *b)?],
                [b[0], b[1], height_blossom(q, *b, *b)?],
            ])
        }
        [2, 1] => {
            if domain != [[0., 1.]; 2] {
                return Err(UnsupportedGraph);
            }
            let [a, b] = c.poles() else {
                return Err(UnsupportedGraph);
            };
            let row = |j: usize, x: f64, y: f64| -> R<crate::Point> {
                let p = s.poles();
                let mut out = [0.; 3];
                for (k, o) in out.iter_mut().enumerate() {
                    *o = blossom([p[3 * j][k], p[3 * j + 1][k], p[3 * j + 2][k]], x, y)?;
                }
                Ok(out)
            };
            if a[1] == b[1] && (a[1] == 0. || a[1] == 1.) && a[0] != b[0] {
                let j = usize::from(a[1] == 1.);
                Ok(vec![
                    row(j, a[0], a[0])?,
                    row(j, a[0], b[0])?,
                    row(j, b[0], b[0])?,
                ])
            } else if a[0] == b[0] && [a[1].min(b[1]), a[1].max(b[1])] == [0., 1.] {
                Ok(vec![
                    row(usize::from(a[1] == 1.), a[0], a[0])?,
                    row(usize::from(b[1] == 1.), b[0], b[0])?,
                ])
            } else {
                Err(UnsupportedGraph)
            }
        }
        [1, 1] => {
            let cut = s.poles()[0][1];
            exact_side(s, [1., cut], [cut, 1.])?;
            if !(1..=2).contains(&c.axis().degree()) {
                return Err(UnsupportedOriginalSide);
            }
            c.poles()
                .iter()
                .map(|q| Ok([lerp(1., cut, q[0])?, lerp(cut, 1., q[0])?, q[1]]))
                .collect()
        }
        _ => Err(UnsupportedGraph),
    }
}

// Exact winding for the generated five-line caps and rectangular side
// subloops, plus the original cut-side lower/upper quadratic graph strips.
pub(crate) fn clipped_step_ring_ccw(f: &NativeSewFace) -> R<bool> {
    use ClippedOffsetError::*;
    let [ring] = f.region.loops() else {
        return Err(Topology);
    };
    if ring.iter().all(|c| {
        c.axis().degree() == 1 && c.poles().len() == 2 && c.weights().iter().all(|&w| w == 1.)
    }) {
        let mut twice = 0.;
        for c in ring {
            let [a, b] = c.poles() else {
                return Err(Topology);
            };
            twice = add(twice, sub(mul(a[0], b[1])?, mul(a[1], b[0])?)?)?;
        }
        if twice == 0. {
            return Err(Topology);
        }
        return Ok(twice > 0.);
    }
    let [lower, right, upper, left] = ring.as_slice() else {
        return Err(Topology);
    };
    let l = lower.poles();
    let r = right.poles();
    let u = upper.poles();
    let a = left.poles();
    if lower.axis().degree() != 2
        || upper.axis().degree() != 2
        || right.axis().degree() != 1
        || left.axis().degree() != 1
        || l.len() != 3
        || u.len() != 3
        || r.len() != 2
        || a.len() != 2
        || ring.iter().any(|c| c.weights().iter().any(|&w| w != 1.))
        || [l[0][0], l[1][0], l[2][0]] != [0., 0.5, 1.]
        || [u[2][0], u[1][0], u[0][0]] != [0., 0.5, 1.]
        || r != [l[2], u[0]]
        || a != [u[2], l[0]]
        || (0..3).any(|i| u[2 - i][1] <= l[i][1])
    {
        return Err(Topology);
    }
    Ok(true)
}

// Infer the canonical separable displacement solely from the two actually
// parsed graph supports and unchanged original diagonal support. No trust
// in an exporter-side field/volume value or a hidden geometry certificate.
pub(crate) fn infer_variable_clipped_step_spec(
    original: &Surface,
    offset: &Surface,
    side: &Surface,
    tolerance_mm: f64,
) -> R<VariableClippedOffsetSpec> {
    use ClippedOffsetError::*;
    height_coefficients(original)?;
    height_coefficients(offset)?;
    if original.axes() != offset.axes() || original.weights() != offset.weights() {
        return Err(UnsupportedGraph);
    }
    let mut d = [[0.; 3]; 3];
    for (k, (a, b)) in original.poles().iter().zip(offset.poles()).enumerate() {
        if a[..2] != b[..2] {
            return Err(UnsupportedGraph);
        }
        d[k / 3][k % 3] = sub(b[2], a[2])?;
    }
    let u = d[0];
    let v = [0., sub(d[1][0], u[0])?, sub(d[2][0], u[0])?];
    for (j, &y) in v.iter().enumerate() {
        for (i, &x) in u.iter().enumerate() {
            if d[j][i] != add(x, y)? {
                return Err(UnsupportedGraph);
            }
        }
    }
    let p = side.poles().first().ok_or(UnsupportedOriginalSide)?;
    let c = p[1];
    exact_side(side, [1., c], [c, 1.])?;
    Ok(VariableClippedOffsetSpec {
        cut: c,
        displacement_u_mm: u,
        displacement_v_mm: v,
        tolerance_mm,
    })
}
