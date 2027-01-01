//! Native C2 interpolation through three or more original rational sections.
//! Fixed monotone axial gauge, exact original source rows, not a sweep alias.
use super::{
    slab_partial::{exact_add, exact_mul, exact_sub},
    Positive,
};
use crate::{
    cross, distance, norm,
    nurbs::{Axis, IsoCurve, Surface},
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};
#[derive(Clone, Debug, PartialEq)]
pub struct NativeLoftSection {
    pub station: f64,
    pub curve: IsoCurve,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeRationalLoftSpec {
    pub axial_gauge_axis: usize,
    pub axial_gauge_sign: i8,
    /// Signed monotone projection in the section planes, [-1,0,+1].
    pub section_projection: [i8; 3],
    pub position_tolerance_mm: f64,
    pub first_jet_tolerance_mm_per_native_parameter: f64,
    pub second_jet_tolerance_mm_per_native_parameter_squared: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum NativeRationalLoftError {
    InvalidInput,
    UnsupportedSection {
        index: usize,
    },
    IncompatibleSectionBasis {
        index: usize,
    },
    IncompatibleSectionWeights {
        index: usize,
    },
    NonplanarSection {
        index: usize,
    },
    IncompatibleGaugeStation {
        index: usize,
    },
    UnprovedSectionMonotonicity {
        index: usize,
    },
    /// The exact corresponding control nets differ only by translation.
    /// Such a request belongs to the separate native sweep operation.
    TranslateOnly,
    InexactArithmetic,
    Geometry(Error),
    Residual {
        metric: &'static str,
        value: f64,
        target: f64,
    },
}
impl From<Error> for NativeRationalLoftError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl std::fmt::Display for NativeRationalLoftError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "native rational loft: {self:?}")
    }
}
impl std::error::Error for NativeRationalLoftError {}
type R<T> = Result<T, NativeRationalLoftError>;
mod multispan;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeRationalLoftCertificate {
    pub section_count: usize,
    pub native_v_cells: usize,
    /// Actual exact C2 normal and tangent matching at every interior station,
    /// despite conservative knot multiplicity 5 in the native basis.
    pub exact_interior_c2_joins: usize,
    pub section_projection_derivative_lower_mm_per_native_u: f64,
    pub jacobian_area_lower_mm2_per_native_uv: f64,
    pub exact_station_rows: usize,
    pub injective_axial_gauge: bool,
    pub nontranslational_source_shapes: bool,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeRationalLoftEvidence {
    pub stations: usize,
    pub original_section_stations: usize,
    pub interior_station_jet_comparisons: usize,
    pub boundary_stations: usize,
    pub max_position_gap_mm: f64,
    pub max_first_jet_gap_mm_per_native_parameter: f64,
    pub max_second_jet_gap_mm_per_native_parameter_squared: f64,
    pub max_mixed_jet_gap_mm_per_native_uv: f64,
    pub max_original_station_gap_mm: f64,
    pub max_boundary_position_gap_mm: f64,
    pub minimum_observed_jacobian_area_mm2_per_native_uv: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeRationalLoftBoundaries {
    pub initial_section: IsoCurve,
    pub terminal_section: IsoCurve,
    pub section_start_rail: IsoCurve,
    pub section_end_rail: IsoCurve,
    /// Ring order initial, section-end rail, terminal, section-start rail.
    pub ring_forward: [bool; 4],
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeRationalLoft {
    pub original_sections: Vec<NativeLoftSection>,
    pub region: FreeTrimRegion,
    pub boundaries: NativeRationalLoftBoundaries,
    pub certificate: NativeRationalLoftCertificate,
    pub evidence: NativeRationalLoftEvidence,
}
fn point_difference(a: Point, b: Point) -> R<Point> {
    let mut out = [0.; 3];
    for (k, x) in out.iter_mut().enumerate() {
        *x = exact_sub(a[k], b[k]).ok_or(NativeRationalLoftError::InexactArithmetic)?;
    }
    Ok(out)
}
fn projection(p: Point, origin: Point, dir: [i8; 3]) -> R<f64> {
    let mut q = 0.;
    for (k, d) in dir.into_iter().enumerate() {
        if d != 0 {
            let v = exact_sub(p[k], origin[k]).ok_or(NativeRationalLoftError::InexactArithmetic)?;
            q = exact_add(q, f64::from(d) * v).ok_or(NativeRationalLoftError::InexactArithmetic)?;
        }
    }
    Ok(q)
}
fn line(a: [f64; 2], b: [f64; 2]) -> R<UvCurve> {
    Ok(UvCurve::new(
        Axis::new(1, vec![0., 0., 1., 1.])?,
        vec![a, b],
        vec![1.; 2],
    )?)
}
fn gate(metric: &'static str, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        return Err(NativeRationalLoftError::Residual {
            metric,
            value,
            target,
        });
    }
    Ok(())
}
fn station_parameter([lo, hi]: [f64; 2], i: usize, last: usize, shift: f64) -> f64 {
    if i == 0 {
        lo
    } else if i == last {
        hi
    } else {
        lo + (hi - lo) * (i as f64 - shift) / last as f64
    }
}
/// Construct exact native tensor-product surface with original U axis and
/// weights and a quintic piecewise V basis. Original station coordinates
/// must be affinely equal to the signed world gauge axis (physical native
/// station parameter). Every interval requires exactly representable 1/5
/// gauge subdivision. Three transverse left control rows and three right
/// rows establish h(t)=10t³-15t⁴+6t⁵. Axial coordinate remains linear.
/// Both first and second transverse V derivatives vanish at every seam;
/// all actual through-order-2 derivatives agree at original section joins.
/// Identical rational U weights factor, so original section interpolation
/// is exact and all monotone projection control differences stay ≥ min_d.
/// For each positive rational Bézier section degree n, its projected
/// derivative numerator Bernstein terms pair i>j: (i-j) wi wj Δp_ij
/// times C(n,i)C(n,j)/C(2n-2,i+j-1). Every coefficient has a positive pair;
/// all Δp_ij≥min_d, wi,wj≥min_w, denominator ≤2^(2n-2).
/// Thus positive whole derivative bound min_d*min_w²/(2^(2n-2)*Uspan).
/// Axial gauge uniquely recovers V and section projection recovers U;
/// Jacobian area ≥ projected derivative/2. The bounded common multi-span
/// extension uses certificate-only exact scalar homogeneous extraction at
/// original C2 U knots with all pair determinants positive in every cell.
/// It preserves the original output U basis and every rational weight.
/// No generic mixed-weight, arbitrary oriented-section, closed,
/// self-intersecting or solid loft.
pub fn loft_native_rational_sections(
    sections: &[NativeLoftSection],
    spec: NativeRationalLoftSpec,
) -> R<NativeRationalLoft> {
    use NativeRationalLoftError::*;
    if !(3..=16).contains(&sections.len())
        || spec.axial_gauge_axis >= 3
        || ![-1, 1].contains(&spec.axial_gauge_sign)
        || spec.section_projection == [0; 3]
        || spec
            .section_projection
            .iter()
            .any(|&x| !(-1..=1).contains(&x))
        || spec.section_projection[spec.axial_gauge_axis] != 0
        || sections.iter().any(|s| !s.station.is_finite())
        || sections.windows(2).any(|w| w[0].station >= w[1].station)
        || [
            spec.position_tolerance_mm,
            spec.first_jet_tolerance_mm_per_native_parameter,
            spec.second_jet_tolerance_mm_per_native_parameter_squared,
        ]
        .iter()
        .any(|&x| !x.is_finite() || x <= 0. || x > 0.01)
    {
        return Err(InvalidInput);
    }
    let first = &sections[0].curve;
    let axis = first.axis();
    let degree = axis.degree();
    let nu = axis.pole_count();
    if !(1..=6).contains(&degree) || !first.weights().contains(&1.) {
        return Err(UnsupportedSection { index: 0 });
    }
    // Retain the exact original single-cell route. The added profile only
    // certifies a bounded common C2-or-better U axis; actual source basis and
    // weights are never refined/replaced.
    let multi_cells = if nu == degree + 1 {
        None
    } else {
        Some(multispan::profile(axis)?)
    };
    let gauge = spec.axial_gauge_axis;
    let sign = f64::from(spec.axial_gauge_sign);
    let origin_gauge = first.poles()[0][gauge];
    let v0 = sections[0].station;
    let mut min_diff = f64::INFINITY;
    let mut multi_projection_bound = f64::INFINITY;
    let mut nontranslate = false;
    for (index, s) in sections.iter().enumerate() {
        let c = &s.curve;
        if c.axis() != axis {
            return Err(IncompatibleSectionBasis { index });
        }
        if c.weights() != first.weights() {
            return Err(IncompatibleSectionWeights { index });
        }
        let z = c.poles()[0][gauge];
        if c.poles().iter().any(|p| p[gauge] != z) {
            return Err(NonplanarSection { index });
        }
        let span = exact_sub(s.station, v0).ok_or(InexactArithmetic)?;
        if exact_add(origin_gauge, sign * span) != Some(z) {
            return Err(IncompatibleGaugeStation { index });
        }
        let values = c
            .poles()
            .iter()
            .map(|&p| projection(p, c.poles()[0], spec.section_projection))
            .collect::<R<Vec<_>>>()?;
        for p in values.windows(2) {
            let d = exact_sub(p[1], p[0]).ok_or(InexactArithmetic)?;
            if d <= 0. {
                return Err(UnprovedSectionMonotonicity { index });
            }
            min_diff = min_diff.min(d);
        }
        if let Some(cells) = &multi_cells {
            multi_projection_bound = multi_projection_bound.min(multispan::projection_lower(
                axis,
                cells,
                &values,
                c.weights(),
                index,
            )?);
        }
        let offset = point_difference(c.poles()[0], first.poles()[0])?;
        for (&p, &q) in c.poles().iter().zip(first.poles()) {
            if point_difference(p, q)? != offset {
                nontranslate = true;
            }
        }
    }
    if !nontranslate {
        return Err(TranslateOnly);
    }
    let wmin = first
        .weights()
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min);
    let ud = axis.domain();
    let uspan = exact_sub(ud[1], ud[0]).ok_or(InexactArithmetic)?;
    let projection_bound = if multi_cells.is_some() {
        multi_projection_bound
    } else {
        Positive::exact(min_diff)
            .mul(Positive::exact(wmin))
            .mul(Positive::exact(wmin))
            .div_exact((1_u32 << (2 * degree - 2)) as f64)
            .div_exact(uspan)
            .lo
    };
    let area_bound = Positive::exact(projection_bound).div_exact(2.).lo;
    if !projection_bound.is_finite()
        || projection_bound <= 0.
        || !area_bound.is_finite()
        || area_bound <= 0.
    {
        return Err(InexactArithmetic);
    }
    let mut vknots = vec![v0; 6];
    for s in &sections[1..sections.len() - 1] {
        vknots.extend([s.station; 5]);
    }
    let vend = sections.last().ok_or(InvalidInput)?.station;
    vknots.extend([vend; 6]);
    let va = Axis::new(5, vknots)?;
    let mut poles = vec![];
    let mut weights = vec![];
    for (cell, pair) in sections.windows(2).enumerate() {
        let [a, b] = [&pair[0], &pair[1]];
        let span = exact_sub(b.station, a.station).ok_or(InexactArithmetic)?;
        let step = span / 5.;
        if exact_mul(step, 5.) != Some(span) {
            return Err(InexactArithmetic);
        }
        let az = a.curve.poles()[0][gauge];
        for k in if cell == 0 { 0..6 } else { 1..6 } {
            let delta = exact_mul(step, k as f64).ok_or(InexactArithmetic)?;
            let z = exact_add(az, sign * delta).ok_or(InexactArithmetic)?;
            let src = if k < 3 { &a.curve } else { &b.curve };
            if (k == 0 || k == 5) && src.poles()[0][gauge] != z {
                return Err(InexactArithmetic);
            }
            for (&p, &w) in src.poles().iter().zip(first.weights()) {
                let mut q = p;
                q[gauge] = z;
                poles.push(q);
                weights.push(w);
            }
        }
    }
    let expected_rows = 5 * (sections.len() - 1) + 1;
    if va.pole_count() != expected_rows || poles.len() != nu * expected_rows {
        return Err(InexactArithmetic);
    }
    let surface = Surface::new(axis.clone(), va.clone(), poles, weights.clone())?;
    if surface.weights() != weights {
        return Err(InexactArithmetic);
    }
    let corners = [[ud[0], v0], [ud[1], v0], [ud[1], vend], [ud[0], vend]];
    let ring = (0..4)
        .map(|k| line(corners[k], corners[(k + 1) % 4]))
        .collect::<R<Vec<_>>>()?;
    let rails = [0, nu - 1].map(|col| {
        IsoCurve::new(
            va.clone(),
            (0..expected_rows)
                .map(|row| surface.poles()[row * nu + col])
                .collect(),
            vec![1.; expected_rows],
        )
    });
    let [rail0, rail1] = rails;
    let boundaries = NativeRationalLoftBoundaries {
        initial_section: first.clone(),
        terminal_section: sections.last().ok_or(InvalidInput)?.curve.clone(),
        section_start_rail: rail0?,
        section_end_rail: rail1?,
        ring_forward: [true, true, false, false],
    };
    let region = FreeTrimRegion::new(surface, ring, vec![])?;
    let mut e = NativeRationalLoftEvidence {
        stations: 0,
        original_section_stations: 0,
        interior_station_jet_comparisons: 0,
        boundary_stations: 0,
        max_position_gap_mm: 0.,
        max_first_jet_gap_mm_per_native_parameter: 0.,
        max_second_jet_gap_mm_per_native_parameter_squared: 0.,
        max_mixed_jet_gap_mm_per_native_uv: 0.,
        max_original_station_gap_mm: 0.,
        max_boundary_position_gap_mm: 0.,
        minimum_observed_jacobian_area_mm2_per_native_uv: f64::INFINITY,
    };
    // Preserve the old single-cell diagnostic stations exactly. Check
    // each actual new U cell, every original knot and both adjacent
    // representable one-sided stations; analytic C2 follows independently
    // from the native multiplicity restrictions and exact original axis.
    let u_stations = if let Some(cells) = &multi_cells {
        let mut q = Vec::new();
        for (i, &cell) in cells.iter().enumerate() {
            q.extend((0..=14).map(|j| station_parameter(cell, j, 14, 0.297)));
            if i + 1 < cells.len() {
                let knot = cell[1];
                if knot.next_down() > cell[0] {
                    q.push(knot.next_down());
                }
                if knot.next_up() < cells[i + 1][1] {
                    q.push(knot.next_up());
                }
            }
        }
        q.sort_by(f64::total_cmp);
        q.dedup();
        q
    } else {
        (0..=14)
            .map(|i| station_parameter(ud, i, 14, 0.297))
            .collect()
    };
    // Existing callers use the exact same old order for a single U cell.
    for (k, pair) in sections.windows(2).enumerate() {
        let [a, b] = [&pair[0], &pair[1]];
        let span = b.station - a.station;
        for &u in &u_stations {
            let x = a.curve.jet_ordered(u, 2)?;
            let y = b.curve.jet_ordered(u, 2)?;
            for j in 0..=12 {
                let v = station_parameter([a.station, b.station], j, 12, 0.361);
                let t = (v - a.station) / span;
                let h = t * t * t * (10. + t * (-15. + 6. * t));
                let dh = 30. * t * t * (1. - t) * (1. - t) / span;
                let ddh = 60. * t * (1. - t) * (1. - 2. * t) / (span * span);
                let mut pos = std::array::from_fn(|m| x[0][m] * (1. - h) + y[0][m] * h);
                let mut du = std::array::from_fn(|m| x[1][m] * (1. - h) + y[1][m] * h);
                let mut dv = std::array::from_fn(|m| (y[0][m] - x[0][m]) * dh);
                let mut duu = std::array::from_fn(|m| x[2][m] * (1. - h) + y[2][m] * h);
                let mut dvv = std::array::from_fn(|m| (y[0][m] - x[0][m]) * ddh);
                let mut duv = std::array::from_fn(|m| (y[1][m] - x[1][m]) * dh);
                pos[gauge] = origin_gauge + sign * (v - v0);
                du[gauge] = 0.;
                dv[gauge] = sign;
                duu[gauge] = 0.;
                dvv[gauge] = 0.;
                duv[gauge] = 0.;
                let s = region.surface().jet_ordered(u, v, 2)?;
                let pgap = distance(pos, s[0][0]);
                let fg = distance(du, s[1][0]).max(distance(dv, s[0][1]));
                let sg = distance(duu, s[2][0]).max(distance(dvv, s[0][2]));
                let mg = distance(duv, s[1][1]);
                gate("position_mm", pgap, spec.position_tolerance_mm)?;
                gate(
                    "first_jet_mm_per_native_parameter",
                    fg,
                    spec.first_jet_tolerance_mm_per_native_parameter,
                )?;
                gate(
                    "second_jet_mm_per_native_parameter_squared",
                    sg,
                    spec.second_jet_tolerance_mm_per_native_parameter_squared,
                )?;
                gate(
                    "mixed_jet_mm_per_native_uv",
                    mg,
                    spec.second_jet_tolerance_mm_per_native_parameter_squared,
                )?;
                let area = norm(cross(s[1][0], s[0][1]));
                if !area.is_finite() || area < area_bound {
                    return Err(InexactArithmetic);
                }
                e.stations += 1;
                e.max_position_gap_mm = e.max_position_gap_mm.max(pgap);
                e.max_first_jet_gap_mm_per_native_parameter =
                    e.max_first_jet_gap_mm_per_native_parameter.max(fg);
                e.max_second_jet_gap_mm_per_native_parameter_squared =
                    e.max_second_jet_gap_mm_per_native_parameter_squared.max(sg);
                e.max_mixed_jet_gap_mm_per_native_uv = e.max_mixed_jet_gap_mm_per_native_uv.max(mg);
                e.minimum_observed_jacobian_area_mm2_per_native_uv =
                    e.minimum_observed_jacobian_area_mm2_per_native_uv.min(area);
                if j == 0 || j == 12 {
                    let original = if j == 0 { x } else { y };
                    let gap = distance(original[0], s[0][0]);
                    gate("original_station_mm", gap, spec.position_tolerance_mm)?;
                    e.original_section_stations += 1;
                    e.max_original_station_gap_mm = e.max_original_station_gap_mm.max(gap);
                    if (j == 0 && k > 0) || (j == 12 && k + 1 < sections.len() - 1) {
                        e.interior_station_jet_comparisons += 1;
                    }
                }
                for (on, c, t) in [
                    (k == 0 && j == 0, &boundaries.initial_section, u),
                    (
                        k + 1 == sections.len() - 1 && j == 12,
                        &boundaries.terminal_section,
                        u,
                    ),
                    (u == ud[0], &boundaries.section_start_rail, v),
                    (u == ud[1], &boundaries.section_end_rail, v),
                ] {
                    if on {
                        let gap = distance(c.jet_ordered(t, 0)?[0], s[0][0]);
                        gate("boundary_position_mm", gap, spec.position_tolerance_mm)?;
                        e.boundary_stations += 1;
                        e.max_boundary_position_gap_mm = e.max_boundary_position_gap_mm.max(gap);
                    }
                }
            }
        }
    }
    Ok(NativeRationalLoft {
        original_sections: sections.to_vec(),
        region,
        boundaries,
        evidence: e,
        certificate: NativeRationalLoftCertificate {
            section_count: sections.len(),
            native_v_cells: sections.len() - 1,
            exact_interior_c2_joins: sections.len() - 2,
            section_projection_derivative_lower_mm_per_native_u: projection_bound,
            jacobian_area_lower_mm2_per_native_uv: area_bound,
            exact_station_rows: sections.len(),
            injective_axial_gauge: true,
            nontranslational_source_shapes: true,
        },
    })
}
