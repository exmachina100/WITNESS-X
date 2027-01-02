//! Closed native extrusion of an actual planar rational trim region.
//! Strict original star-shaped boundary proof, exact side supports,
//! independently sewn topology and outward rational Green volume bounds.
use super::{
    slab_partial::{exact_add, exact_mul, exact_sub},
    Positive,
};
use crate::{
    cross, distance, norm,
    nurbs::{Axis, Surface},
    sewing::{
        sew_closed_native_trim_shell, NativeSewArc, NativeSewError, NativeSewFace, NativeTrimShell,
    },
    trim::{FreeTrimRegion, TrimLocation, UvCurve},
    Error, Point,
};
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativePlanarExtrusionSpec {
    /// World components corresponding to native U, native V and extrusion axis.
    pub axes: [usize; 3],
    pub uv_signs: [i8; 2],
    pub signed_distance_mm: f64,
    /// Original interior UV winding/gauge witness.
    pub interior_witness_uv: [f64; 2],
    pub position_tolerance_mm: f64,
    pub jet_tolerance_mm_per_native_parameter: f64,
    pub volume_relative_tolerance: f64,
    pub max_area_subdivision_depth: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub enum NativePlanarExtrusionError {
    InvalidInput,
    UnsupportedSourcePlane,
    UnsupportedTrimRings,
    InvalidInteriorWitness,
    UnsupportedArc {
        arc: usize,
    },
    UnprovedStarRegularity {
        arc: usize,
    },
    InexactArithmetic,
    AreaResolution {
        arc: usize,
        depth: usize,
        area_bounds_mm2: [f64; 2],
    },
    AreaBudget,
    VolumeTolerance {
        volume_bounds_mm3: [f64; 2],
        relative_target: f64,
    },
    Geometry(Error),
    Sewing(NativeSewError),
    Residual {
        metric: &'static str,
        value: f64,
        target: f64,
    },
}
impl From<Error> for NativePlanarExtrusionError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<NativeSewError> for NativePlanarExtrusionError {
    fn from(e: NativeSewError) -> Self {
        Self::Sewing(e)
    }
}
impl std::fmt::Display for NativePlanarExtrusionError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "native planar extrusion: {self:?}")
    }
}
impl std::error::Error for NativePlanarExtrusionError {}
type R<T> = Result<T, NativePlanarExtrusionError>;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeExtrusionSideSource {
    pub face_id: u64,
    pub original_ring: usize,
    pub original_arc: usize,
    pub original_native_parameter: [f64; 2],
    pub jacobian_lower_mm2_per_native_uv: f64,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativePlanarExtrusionEvidence {
    pub side_stations: usize,
    pub source_boundary_stations: usize,
    pub seam_stations: usize,
    pub max_source_extrusion_gap_mm: f64,
    pub max_original_first_jet_gap_mm_per_native_parameter: f64,
    pub max_axial_jet_gap: f64,
    pub max_seam_gap_mm: f64,
    pub max_paired_lift_bound_mm: f64,
    pub min_observed_side_jacobian_mm2_per_native_uv: f64,
    pub area_subintervals: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedNativePlanarExtrusion {
    source: FreeTrimRegion,
    shell: NativeTrimShell,
    spec: NativePlanarExtrusionSpec,
    area: [f64; 2],
    volume: [f64; 2],
    evidence: NativePlanarExtrusionEvidence,
    side_sources: Vec<NativeExtrusionSideSource>,
}
impl EmbeddedNativePlanarExtrusion {
    pub fn spec(&self) -> NativePlanarExtrusionSpec {
        self.spec
    }
    pub fn source(&self) -> &FreeTrimRegion {
        &self.source
    }
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn profile_area_bounds_mm2(&self) -> [f64; 2] {
        self.area
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    pub fn evidence(&self) -> NativePlanarExtrusionEvidence {
        self.evidence
    }
    pub fn side_sources(&self) -> &[NativeExtrusionSideSource] {
        &self.side_sources
    }
    pub fn initial_cap_id(&self) -> u64 {
        1
    }
    pub fn terminal_cap_id(&self) -> u64 {
        2
    }
    /// Exact native source planar projection and signed axial interval.
    /// No tolerance-based extension of the certified solid.
    pub fn classify_point(&self, p: Point) -> R<TrimLocation> {
        if p.iter().any(|x| !x.is_finite()) {
            return Err(NativePlanarExtrusionError::InvalidInput);
        }
        let s = self.source.surface();
        let origin = s.poles()[0];
        let d = diff(p[self.spec.axes[2]], origin[self.spec.axes[2]])?;
        let l = self.spec.signed_distance_mm;
        let z = d * l.signum();
        if z < 0. || z > l.abs() {
            return Ok(TrimLocation::Outside);
        }
        let domain = [s.axes().0.domain(), s.axes().1.domain()];
        let mut uv = [0.; 2];
        for k in 0..2 {
            uv[k] = add(
                domain[k][0],
                f64::from(self.spec.uv_signs[k])
                    * diff(p[self.spec.axes[k]], origin[self.spec.axes[k]])?,
            )?;
        }
        let loc = self.source.classify(uv)?;
        Ok(match loc {
            TrimLocation::Inside if z == 0. || z == l.abs() => TrimLocation::Boundary,
            other => other,
        })
    }
}
fn add(a: f64, b: f64) -> R<f64> {
    exact_add(a, b).ok_or(NativePlanarExtrusionError::InexactArithmetic)
}
fn diff(a: f64, b: f64) -> R<f64> {
    exact_sub(a, b).ok_or(NativePlanarExtrusionError::InexactArithmetic)
}
fn mul(a: f64, b: f64) -> R<f64> {
    exact_mul(a, b).ok_or(NativePlanarExtrusionError::InexactArithmetic)
}
fn check_metric(metric: &'static str, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        return Err(NativePlanarExtrusionError::Residual {
            metric,
            value,
            target,
        });
    }
    Ok(())
}
fn lift(source: &Surface, uv: [f64; 2], spec: NativePlanarExtrusionSpec) -> R<Point> {
    let mut p = source.poles()[0];
    let domain = [source.axes().0.domain(), source.axes().1.domain()];
    for i in 0..2 {
        p[spec.axes[i]] = add(
            p[spec.axes[i]],
            mul(f64::from(spec.uv_signs[i]), diff(uv[i], domain[i][0])?)?,
        )?;
    }
    Ok(p)
}
fn check_plane(s: &Surface, spec: NativePlanarExtrusionSpec) -> R<()> {
    let (u, v) = s.axes();
    if u.degree() != 1
        || v.degree() != 1
        || u.pole_count() != 2
        || v.pole_count() != 2
        || s.weights() != [1.; 4]
    {
        return Err(NativePlanarExtrusionError::UnsupportedSourcePlane);
    }
    for (j, b) in v.domain().into_iter().enumerate() {
        for (i, a) in u.domain().into_iter().enumerate() {
            if s.poles()[j * 2 + i] != lift(s, [a, b], spec)? {
                return Err(NativePlanarExtrusionError::UnsupportedSourcePlane);
            }
        }
    }
    Ok(())
}
fn translate(p: Point, spec: NativePlanarExtrusionSpec) -> R<Point> {
    let mut q = p;
    q[spec.axes[2]] = add(q[spec.axes[2]], spec.signed_distance_mm)?;
    Ok(q)
}
fn choose(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.;
    }
    (0..k).fold(1_u32, |a, j| a * (n - j) as u32 / (j + 1) as u32) as f64
}
fn cross2(a: [f64; 2], b: [f64; 2]) -> R<f64> {
    diff(mul(a[0], b[1])?, mul(a[1], b[0])?)
}
struct ArcProof {
    numerator: Vec<Positive>,
    weights: Vec<Positive>,
    area_lower_mm2_per_native_uv: f64,
}
/// Exact positive rational angular derivative numerator around the declared
/// interior witness; every control pair contributes a strictly positive
/// cross-product. This proves strict star direction and regularity for
/// every point, not sampling alone. Source simple loop already validated.
fn prove_arc(c: &UvCurve, witness: [f64; 2], arc: usize) -> R<ArcProof> {
    use NativePlanarExtrusionError::*;
    let n = c.axis().degree();
    if !(1..=3).contains(&n) || c.poles().len() != n + 1 || !c.weights().contains(&1.) {
        return Err(UnsupportedArc { arc });
    }
    let p = c
        .poles()
        .iter()
        .map(|q| Ok([diff(q[0], witness[0])?, diff(q[1], witness[1])?]))
        .collect::<R<Vec<_>>>()?;
    let w = c.weights();
    let mut num = vec![Positive::exact(0.); 2 * n - 1];
    for i in 1..=n {
        for j in 0..i {
            let cp = cross2(p[j], p[i])?;
            if cp <= 0. {
                return Err(UnprovedStarRegularity { arc });
            }
            let k = i + j - 1;
            let c = Positive::exact(cp)
                .mul(Positive::exact(w[i]))
                .mul(Positive::exact(w[j]))
                .mul(Positive::exact((i - j) as f64))
                .mul(Positive::exact(choose(n, i)))
                .mul(Positive::exact(choose(n, j)))
                .div_exact(choose(2 * n - 2, k));
            num[k] = num[k].add(c);
        }
    }
    if num
        .iter()
        .any(|v| !v.lo.is_finite() || !v.hi.is_finite() || v.lo <= 0.)
    {
        return Err(UnprovedStarRegularity { arc });
    }
    let [a, b] = c.axis().domain();
    let span = diff(b, a)?;
    let rho = p
        .iter()
        .map(|p| {
            Positive::exact(p[0].abs())
                .add(Positive::exact(p[1].abs()))
                .hi
        })
        .fold(0., f64::max);
    let lower = num.iter().map(|c| c.lo).fold(f64::INFINITY, f64::min);
    let area_lower = Positive::exact(lower).div_exact(span).div_exact(rho).lo;
    if !area_lower.is_finite() || area_lower <= 0. {
        return Err(UnprovedStarRegularity { arc });
    }
    Ok(ArcProof {
        numerator: num,
        weights: w.iter().map(|&x| Positive::exact(x)).collect(),
        area_lower_mm2_per_native_uv: area_lower,
    })
}
/// Interval de Casteljau subdivision of actual positive homogeneous
/// derivative/weight coefficient enclosures. No reconstructed curve poles
/// or parameter samples are used for the area/volume proof.
fn split(v: &[Positive]) -> (Vec<Positive>, Vec<Positive>) {
    let mut level = v.to_vec();
    let mut a = vec![level[0]];
    let mut b = vec![level[level.len() - 1]];
    while level.len() > 1 {
        level = level
            .windows(2)
            .map(|p| {
                p[0].mul(Positive::exact(0.5))
                    .add(p[1].mul(Positive::exact(0.5)))
            })
            .collect();
        a.push(level[0]);
        b.push(level[level.len() - 1]);
    }
    b.reverse();
    (a, b)
}
fn area_interval(num: &[Positive], w: &[Positive], scale: f64) -> R<Positive> {
    let wlo = w.iter().map(|x| x.lo).fold(f64::INFINITY, f64::min);
    let whi = w.iter().map(|x| x.hi).fold(0., f64::max);
    let denominator = Positive::rounded(wlo, whi).mul(Positive::rounded(wlo, whi));
    let integrand = num
        .iter()
        .fold(Positive::exact(0.), |s, x| s.add(*x))
        .div_exact(num.len() as f64)
        .mul(Positive::exact(scale))
        .div_exact(2.);
    if denominator.lo <= 0. || !denominator.hi.is_finite() || !integrand.hi.is_finite() {
        return Err(NativePlanarExtrusionError::InexactArithmetic);
    }
    let a = Positive::rounded(integrand.lo / denominator.hi, integrand.hi / denominator.lo);
    if a.lo <= 0. || !a.hi.is_finite() {
        return Err(NativePlanarExtrusionError::InexactArithmetic);
    }
    Ok(a)
}
fn integrate_arc(
    proof: &ArcProof,
    arc: usize,
    spec: NativePlanarExtrusionSpec,
    budget: &mut usize,
) -> R<(Positive, usize)> {
    let mut stack = vec![(proof.numerator.clone(), proof.weights.clone(), 1., 0)];
    let mut total = Positive::exact(0.);
    let mut count = 0;
    while let Some((num, w, scale, depth)) = stack.pop() {
        *budget = budget
            .checked_sub(1)
            .ok_or(NativePlanarExtrusionError::AreaBudget)?;
        let a = area_interval(&num, &w, scale)?;
        if (a.hi - a.lo).next_up() <= (spec.volume_relative_tolerance * 0.5 * a.lo).next_down() {
            total = total.add(a);
            count += 1;
            continue;
        }
        if depth >= spec.max_area_subdivision_depth {
            return Err(NativePlanarExtrusionError::AreaResolution {
                arc,
                depth,
                area_bounds_mm2: [a.lo, a.hi],
            });
        }
        let (n0, n1) = split(&num);
        let (w0, w1) = split(&w);
        stack.push((n1, w1, scale * 0.5, depth + 1));
        stack.push((n0, w0, scale * 0.5, depth + 1));
    }
    Ok((total, count))
}
fn line(a: [f64; 2], b: [f64; 2]) -> R<UvCurve> {
    Ok(UvCurve::new(
        Axis::new(1, vec![0., 0., 1., 1.])?,
        vec![a, b],
        vec![1.; 2],
    )?)
}
fn vertex(n: usize, i: usize, upper: bool) -> u64 {
    1 + (i % n + if upper { n } else { 0 }) as u64
}
fn cap_edge(n: usize, i: usize, upper: bool) -> u64 {
    1 + (i % n + if upper { n } else { 0 }) as u64
}
fn side_edge(n: usize, i: usize) -> u64 {
    1 + (2 * n + i % n) as u64
}
fn side(source: &Surface, c: &UvCurve, spec: NativePlanarExtrusionSpec) -> R<FreeTrimRegion> {
    let mut p = c
        .poles()
        .iter()
        .map(|&q| lift(source, q, spec))
        .collect::<R<Vec<_>>>()?;
    let top = p
        .iter()
        .map(|&p| translate(p, spec))
        .collect::<R<Vec<_>>>()?;
    p.extend(top);
    let mut weights = c.weights().to_vec();
    weights.extend(c.weights());
    let length = spec.signed_distance_mm.abs();
    let [lo, hi] = c.axis().domain();
    let surface = Surface::new(
        c.axis().clone(),
        Axis::new(1, vec![0., 0., length, length])?,
        p,
        weights.clone(),
    )?;
    if surface.weights() != weights {
        return Err(NativePlanarExtrusionError::InexactArithmetic);
    }
    let corners = [[lo, 0.], [hi, 0.], [hi, length], [lo, length]];
    let ring = (0..4)
        .map(|i| line(corners[i], corners[(i + 1) % 4]))
        .collect::<R<Vec<_>>>()?;
    Ok(FreeTrimRegion::new(surface, ring, vec![])?)
}
fn curve_parameter([lo, hi]: [f64; 2], i: usize, last: usize, shift: f64) -> f64 {
    if i == 0 {
        lo
    } else if i == last {
        hi
    } else {
        lo + (hi - lo) * (i as f64 - shift) / last as f64
    }
}
/// Source is actual native planar trim-region, physical signed-axis affine
/// U,V gauge, exactly preserved base cap. Regular simple CCW outer ring,
/// 3..32 actual native rational Bézier arcs with strict positive angular
/// derivative about an interior witness. This certifies star boundary,
/// nonzero side derivatives and positive Green area integral. Exact
/// extrusion follows perpendicular native axis, preserving every original
/// arc's weights, parameter span and source identity. Closed n+2 faces,
/// 3n edges and 2n vertices; embedded Cartesian-product region certified.
/// Original holes, nonstar, oblique/nonaffine source, generic vector or
/// self-intersecting/uncertified requests are refused (not silently healed).
pub fn extrude_native_planar_region(
    source: &FreeTrimRegion,
    spec: NativePlanarExtrusionSpec,
) -> R<EmbeddedNativePlanarExtrusion> {
    let ring = validate_profile(source, spec)?;
    let n = ring.len();
    let mut lower_bounds = Vec::with_capacity(n);
    let mut area = Positive::exact(0.);
    let mut count = 0;
    let mut budget = 1_000_000usize;
    for (i, c) in ring.iter().enumerate() {
        let proof = prove_arc(c, spec.interior_witness_uv, i)?;
        let (a, st) = integrate_arc(&proof, i, spec, &mut budget)?;
        area = area.add(a);
        count += st;
        lower_bounds.push(proof.area_lower_mm2_per_native_uv);
    }
    build_extrusion(source, spec, ring, area, count, &lower_bounds)
}

fn validate_profile(source: &FreeTrimRegion, spec: NativePlanarExtrusionSpec) -> R<&[UvCurve]> {
    use NativePlanarExtrusionError::*;
    let mut axes = spec.axes;
    axes.sort_unstable();
    if axes != [0, 1, 2]
        || spec.uv_signs.iter().any(|&x| x != 1 && x != -1)
        || !spec.signed_distance_mm.is_finite()
        || spec.signed_distance_mm == 0.
        || spec.interior_witness_uv.iter().any(|x| !x.is_finite())
        || !(2..=18).contains(&spec.max_area_subdivision_depth)
        || [
            spec.position_tolerance_mm,
            spec.jet_tolerance_mm_per_native_parameter,
            spec.volume_relative_tolerance,
        ]
        .iter()
        .any(|&x| !x.is_finite() || x <= 0. || x > 0.01)
    {
        return Err(InvalidInput);
    }
    check_plane(source.surface(), spec)?;
    let [ring] = source.loops() else {
        return Err(UnsupportedTrimRings);
    };
    if !(3..=32).contains(&ring.len()) {
        return Err(UnsupportedTrimRings);
    }
    if source.classify(spec.interior_witness_uv)? != TrimLocation::Inside {
        return Err(InvalidInteriorWitness);
    }
    Ok(ring)
}

/// Common exact positive-volume product construction. Admission proofs are
/// supplied explicitly by the selected native profile; no fallback or source
/// alteration occurs here.
fn build_extrusion(
    source: &FreeTrimRegion,
    spec: NativePlanarExtrusionSpec,
    ring: &[UvCurve],
    area: Positive,
    count: usize,
    lower_bounds: &[f64],
) -> R<EmbeddedNativePlanarExtrusion> {
    use NativePlanarExtrusionError::*;
    let n = ring.len();
    if lower_bounds.len() != n {
        return Err(InexactArithmetic);
    }
    let vol = area.mul(Positive::exact(spec.signed_distance_mm.abs()));
    if !vol.hi.is_finite()
        || vol.lo <= 0.
        || (vol.hi - vol.lo).next_up() > (spec.volume_relative_tolerance * vol.lo).next_down()
    {
        return Err(VolumeTolerance {
            volume_bounds_mm3: [vol.lo, vol.hi],
            relative_target: spec.volume_relative_tolerance,
        });
    }
    let s = source.surface();
    let translated = Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        s.poles()
            .iter()
            .map(|&p| translate(p, spec))
            .collect::<R<Vec<_>>>()?,
        s.weights().to_vec(),
    )?;
    let top = FreeTrimRegion::new(translated, ring.to_vec(), vec![])?;
    let inversions = (spec.axes[0] > spec.axes[1]) as usize
        + (spec.axes[0] > spec.axes[2]) as usize
        + (spec.axes[1] > spec.axes[2]) as usize;
    let plane_positive = inversions % 2 == 0;
    let uv_positive = spec.uv_signs[0] * spec.uv_signs[1] == 1;
    let cap_normal_positive = plane_positive == uv_positive;
    let cap_reversed = cap_normal_positive == (spec.signed_distance_mm > 0.);
    let mut faces = vec![];
    for (upper, region) in [(false, source.clone()), (true, top)] {
        let arcs = (0..n)
            .map(|i| NativeSewArc {
                edge_id: cap_edge(n, i, upper),
                vertices: [vertex(n, i, upper), vertex(n, i + 1, upper)],
            })
            .collect();
        faces.push(NativeSewFace {
            id: if upper { 2 } else { 1 },
            region,
            reversed: cap_reversed != upper,
            arcs,
        });
    }
    let mut side_sources = vec![];
    for (i, c) in ring.iter().enumerate() {
        let ids = [
            cap_edge(n, i, false),
            side_edge(n, i + 1),
            cap_edge(n, i, true),
            side_edge(n, i),
        ];
        let v = [
            vertex(n, i, false),
            vertex(n, i + 1, false),
            vertex(n, i + 1, true),
            vertex(n, i, true),
        ];
        let arcs = (0..4)
            .map(|k| NativeSewArc {
                edge_id: ids[k],
                vertices: [v[k], v[(k + 1) % 4]],
            })
            .collect();
        faces.push(NativeSewFace {
            id: 3 + i as u64,
            region: side(s, c, spec)?,
            reversed: !cap_reversed,
            arcs,
        });
        side_sources.push(NativeExtrusionSideSource {
            face_id: 3 + i as u64,
            original_ring: 0,
            original_arc: i,
            original_native_parameter: c.axis().domain(),
            jacobian_lower_mm2_per_native_uv: lower_bounds[i],
        });
    }
    let shell = sew_closed_native_trim_shell(&faces, spec.position_tolerance_mm)?;
    if shell.faces().len() != n + 2
        || shell.edges().len() != 3 * n
        || shell.vertex_count() != 2 * n
        || shell.euler_characteristic() != 2
        || shell.genus() != 0
    {
        return Err(InexactArithmetic);
    }
    let mut e = NativePlanarExtrusionEvidence {
        side_stations: 0,
        source_boundary_stations: 0,
        seam_stations: 0,
        max_source_extrusion_gap_mm: 0.,
        max_original_first_jet_gap_mm_per_native_parameter: 0.,
        max_axial_jet_gap: 0.,
        max_seam_gap_mm: 0.,
        max_paired_lift_bound_mm: 0.,
        min_observed_side_jacobian_mm2_per_native_uv: f64::INFINITY,
        area_subintervals: count,
    };
    let length = spec.signed_distance_mm.abs();
    let mut axial = [0.; 3];
    axial[spec.axes[2]] = spec.signed_distance_mm.signum();
    for src in &side_sources {
        let face = &shell.faces()[(src.face_id - 1) as usize].region;
        for j in 0..=16 {
            let u = curve_parameter(src.original_native_parameter, j, 16, 0.281);
            let original = source.boundary_jet(0, src.original_arc, u)?;
            for k in 0..=12 {
                let v = curve_parameter([0., length], k, 12, 0.397);
                let mut expected = original[0];
                expected[spec.axes[2]] += axial[spec.axes[2]] * v;
                let p = face.surface().jet_ordered(u, v, 1)?;
                let pg = distance(p[0][0], expected);
                let jet = distance(p[1][0], original[1]);
                let dv = distance(p[0][1], axial);
                let area = norm(cross(p[1][0], p[0][1]));
                check_metric("source_extrusion_mm", pg, spec.position_tolerance_mm)?;
                check_metric(
                    "original_first_jet",
                    jet,
                    spec.jet_tolerance_mm_per_native_parameter,
                )?;
                check_metric("axial_jet", dv, spec.jet_tolerance_mm_per_native_parameter)?;
                if !area.is_finite() || area < src.jacobian_lower_mm2_per_native_uv {
                    return Err(InexactArithmetic);
                }
                e.side_stations += 1;
                if k == 0 {
                    e.source_boundary_stations += 1;
                }
                e.max_source_extrusion_gap_mm = e.max_source_extrusion_gap_mm.max(pg);
                e.max_original_first_jet_gap_mm_per_native_parameter = e
                    .max_original_first_jet_gap_mm_per_native_parameter
                    .max(jet);
                e.max_axial_jet_gap = e.max_axial_jet_gap.max(dv);
                e.min_observed_side_jacobian_mm2_per_native_uv =
                    e.min_observed_side_jacobian_mm2_per_native_uv.min(area);
            }
        }
    }
    for edge in shell.edges() {
        let [a, b] = edge.uses;
        let fa = &shell.faces()[(a.face_id - 1) as usize];
        let fb = &shell.faces()[(b.face_id - 1) as usize];
        let ca = &fa.region.loops()[0][a.arc_index];
        let cb = &fb.region.loops()[0][b.arc_index];
        let same = fa.arcs[a.arc_index].vertices == fb.arcs[b.arc_index].vertices;
        for i in 0..=12 {
            let f = curve_parameter([0., 1.], i, 12, 0.317);
            let x = curve_parameter(ca.axis().domain(), i, 12, 0.317);
            let [lo, hi] = cb.axis().domain();
            let y = if same {
                lo + (hi - lo) * f
            } else {
                lo + (hi - lo) * (1. - f)
            };
            let a = ca.jet(x)?[0];
            let b = cb.jet(y)?[0];
            let pa = fa.region.surface().jet_ordered(a[0], a[1], 0)?[0][0];
            let pb = fb.region.surface().jet_ordered(b[0], b[1], 0)?[0][0];
            let gap = distance(pa, pb);
            check_metric("seam_mm", gap, spec.position_tolerance_mm)?;
            e.seam_stations += 1;
            e.max_seam_gap_mm = e.max_seam_gap_mm.max(gap);
        }
        e.max_paired_lift_bound_mm = e
            .max_paired_lift_bound_mm
            .max(edge.evidence.lift_gap_bound_mm);
    }
    Ok(EmbeddedNativePlanarExtrusion {
        source: source.clone(),
        shell,
        spec,
        area: [area.lo, area.hi],
        volume: [vol.lo, vol.hi],
        evidence: e,
        side_sources,
    })
}

/// Validate an original unit-weight linear orthogonal polygon independently
/// of a radial witness. Axis-aligned closed segment intersection is exactly
/// interval intersection on the two stored coordinate axes. Strict positive
/// signed shoelace area, simple Jordan cycle, and positive side derivative
/// prove an embedded perpendicular Cartesian product, including nonstar
/// outlines. Every arithmetic operation of the signed shoelace is exact on
/// the admitted represented binary64 inputs; a nonrepresentable intermediate
/// refuses rather than widening a physical acceptance gate.
fn orthogonal_polygon_bounds(ring: &[UvCurve], witness: [f64; 2]) -> R<(Positive, Vec<f64>)> {
    use NativePlanarExtrusionError::*;
    let mut segments = Vec::with_capacity(ring.len());
    let mut lower = Vec::with_capacity(ring.len());
    for (i, c) in ring.iter().enumerate() {
        if c.axis().degree() != 1 || c.poles().len() != 2 || c.weights() != [1., 1.] {
            return Err(UnsupportedArc { arc: i });
        }
        let [a, b] = [c.poles()[0], c.poles()[1]];
        let d = [diff(b[0], a[0])?, diff(b[1], a[1])?];
        // Exactly one nonzero component. Unit weights make the native
        // derivative constant over the entire original parameter span.
        if (d[0] == 0.) == (d[1] == 0.) {
            return Err(UnsupportedArc { arc: i });
        }
        let [lo, hi] = c.axis().domain();
        let span = diff(hi, lo)?;
        // Half the outward lower derivative is also a rigorous positive
        // lower bound; reserve numerical headroom for the independent
        // original-surface jet station veto (not an admission tolerance).
        let bound = Positive::exact(d[0].abs().max(d[1].abs()))
            .div_exact(span)
            .mul(Positive::exact(0.5))
            .lo;
        if !bound.is_finite() || bound <= 0. {
            return Err(InexactArithmetic);
        }
        segments.push([a, b]);
        lower.push(bound);
    }
    let n = segments.len();
    let mut twice_area = 0.;
    for i in 0..n {
        let [a, b] = segments[i];
        if b != segments[(i + 1) % n][0] {
            return Err(InexactArithmetic);
        }
        let a0 = [diff(a[0], witness[0])?, diff(a[1], witness[1])?];
        let b0 = [diff(b[0], witness[0])?, diff(b[1], witness[1])?];
        twice_area = add(twice_area, cross2(a0, b0)?)?;
        for (j, &[c, d]) in segments.iter().enumerate().skip(i + 1) {
            let lo = std::array::from_fn::<_, 2, _>(|k| a[k].min(b[k]).max(c[k].min(d[k])));
            let hi = std::array::from_fn::<_, 2, _>(|k| a[k].max(b[k]).min(c[k].max(d[k])));
            let common = lo[0] <= hi[0] && lo[1] <= hi[1];
            let expected = if j == i + 1 {
                Some(b)
            } else if i == 0 && j + 1 == n {
                Some(a)
            } else {
                None
            };
            match expected {
                Some(p) if common && lo == p && hi == p => {}
                None if !common => {}
                // Nonadjacent touch/crossing, adjacent overlap, or a
                // wrong endpoint cannot enter the product constructor.
                _ => return Err(InexactArithmetic),
            }
        }
    }
    let area = mul(twice_area, 0.5)?;
    if !area.is_finite() || area <= 0. {
        return Err(InexactArithmetic);
    }
    Ok((Positive::exact(area), lower))
}

/// Opt-in exact perpendicular extrusion of a simple CCW orthogonal polygon
/// with one original outer ring of 3..32 unit-weight degree-one native arcs.
/// Supports nonstar outlines without relaxing the existing star-profile API.
/// Holes, non-axis-aligned curves, invalid winding/contact or uncertifiable
/// arithmetic refuse. Original supports, curves, source IDs, topology,
/// signed axial classifier and whole paired-lift checks stay native.
pub fn extrude_native_orthogonal_polygon_region(
    source: &FreeTrimRegion,
    spec: NativePlanarExtrusionSpec,
) -> R<EmbeddedNativePlanarExtrusion> {
    let ring = validate_profile(source, spec)?;
    let (area, lower) = orthogonal_polygon_bounds(ring, spec.interior_witness_uv)?;
    build_extrusion(source, spec, ring, area, ring.len(), &lower)
}

#[cfg(test)]
mod orthogonal_polygon_proof_tests {
    use super::*;

    fn ring(points: &[[f64; 2]]) -> Vec<UvCurve> {
        (0..points.len())
            .map(|i| line(points[i], points[(i + 1) % points.len()]).unwrap())
            .collect()
    }

    #[test]
    fn orthogonal_polygon_proof_rejects_crossings_touch_and_overlap() {
        for bad in [
            // Non-adjacent crossing of two orthogonal segments.
            vec![
                [0., 0.],
                [4., 0.],
                [4., 4.],
                [2., 4.],
                [2., -2.],
                [-2., -2.],
                [-2., 2.],
                [0., 2.],
            ],
            // Non-adjacent contact at an already used vertex.
            vec![
                [0., 0.],
                [4., 0.],
                [4., 4.],
                [2., 4.],
                [2., 2.],
                [0., 2.],
                [0., 4.],
                [-2., 4.],
                [-2., 2.],
                [0., 2.],
            ],
            // Adjacent collinear backtracking overlap.
            vec![[0., 0.], [4., 0.], [2., 0.], [2., 2.], [0., 2.]],
        ] {
            assert!(orthogonal_polygon_bounds(&ring(&bad), [1., 1.]).is_err());
        }
        let p = [[0., 0.], [4., 0.], [4., 4.], [0., 4.]];
        let (a, lower) = orthogonal_polygon_bounds(&ring(&p), [2., 2.]).unwrap();
        assert_eq!([a.lo, a.hi], [16., 16.]);
        assert!(lower.into_iter().all(|b| b > 0. && b <= 4.));
    }
}
