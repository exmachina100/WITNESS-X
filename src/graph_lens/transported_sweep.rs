//! Native rotation-minimizing frame sweep along an actual rational circular quarter rail.
//! Exact planar-rail transport, no general Frenet/space-curve approximation.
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
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TransportedSweepSpec {
    pub axes: [usize; 3],
    pub rail_center_mm: Point,
    pub turn_sign: i8,
    /// Strict source-section projection in local radial/axial plane.
    pub section_monotone_axis: usize,
    pub section_monotone_sign: i8,
    pub position_tolerance_mm: f64,
    pub first_jet_tolerance: f64,
    pub second_jet_tolerance: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum TransportedSweepError {
    InvalidInput,
    UnsupportedRail,
    UnsupportedSection,
    AxisContact,
    InexactArithmetic,
    Geometry(Error),
    Residual {
        metric: &'static str,
        value: f64,
        target: f64,
    },
}
impl From<Error> for TransportedSweepError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl std::fmt::Display for TransportedSweepError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "native transported sweep: {self:?}")
    }
}
impl std::error::Error for TransportedSweepError {}
type R<T> = Result<T, TransportedSweepError>;
#[derive(Clone, Debug, PartialEq)]
pub struct NativeTransportedSweep {
    pub source_section: IsoCurve,
    pub source_rail: IsoCurve,
    pub region: FreeTrimRegion,
    pub terminal_section: IsoCurve,
    pub start_endpoint_rail: IsoCurve,
    pub end_endpoint_rail: IsoCurve,
    pub native_section_domain: [f64; 2],
    pub native_rail_domain: [f64; 2],
    pub whole_jacobian_lower_mm2_per_native_uv: f64,
    pub whole_section_derivative_lower: f64,
    pub independent_stations: usize,
    pub max_position_gap_mm: f64,
    pub max_first_jet_gap: f64,
    pub max_second_jet_gap: f64,
    pub max_rail_frame_orthogonality_error: f64,
    pub max_frame_spin_about_rail_tangent: f64,
}
fn add(a: f64, b: f64) -> R<f64> {
    exact_add(a, b).ok_or(TransportedSweepError::InexactArithmetic)
}
fn sub(a: f64, b: f64) -> R<f64> {
    exact_sub(a, b).ok_or(TransportedSweepError::InexactArithmetic)
}
fn mul(a: f64, b: f64) -> R<f64> {
    exact_mul(a, b).ok_or(TransportedSweepError::InexactArithmetic)
}
fn gate(metric: &'static str, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        Err(TransportedSweepError::Residual {
            metric,
            value,
            target,
        })
    } else {
        Ok(())
    }
}
fn point(spec: TransportedSweepSpec, rho: f64, z: f64, q: [f64; 2]) -> R<Point> {
    let mut p = spec.rail_center_mm;
    p[spec.axes[0]] = add(p[spec.axes[0]], mul(rho, q[0])?)?;
    p[spec.axes[1]] = add(p[spec.axes[1]], mul(rho, q[1])?)?;
    p[spec.axes[2]] = z;
    Ok(p)
}
fn line(a: [f64; 2], b: [f64; 2]) -> R<UvCurve> {
    Ok(UvCurve::new(
        Axis::new(1, vec![0., 0., 1., 1.])?,
        vec![a, b],
        vec![1.; 2],
    )?)
}
/// Exact rotation-minimizing moving frame N (radial), B (fixed rail-plane
/// normal) along the admitted original rational quarter of a circle.
/// The radial vector derivative is along tangent, B constant, so no frame
/// spin about tangent. Original section in the initial normal plane, actual
/// original position/derivatives and original rail native parameter retained.
/// Positive radius and strict monotone section projection imply geometric
/// regularity and injectivity; no axis cases or unrestricted spatial rail.
pub fn sweep_native_rotation_minimizing_quarter(
    section: &IsoCurve,
    rail: &IsoCurve,
    s: TransportedSweepSpec,
) -> R<NativeTransportedSweep> {
    use TransportedSweepError::*;
    let mut axes = s.axes;
    axes.sort_unstable();
    if axes != [0, 1, 2]
        || ![-1, 1].contains(&s.turn_sign)
        || ![-1, 1].contains(&s.section_monotone_sign)
        || ![s.axes[0], s.axes[2]].contains(&s.section_monotone_axis)
        || s.rail_center_mm.iter().any(|x| !x.is_finite())
        || [
            s.position_tolerance_mm,
            s.first_jet_tolerance,
            s.second_jet_tolerance,
        ]
        .iter()
        .any(|v| !v.is_finite() || *v <= 0. || *v > 0.01)
    {
        return Err(InvalidInput);
    }
    let [x, y, z] = s.axes;
    let turn = f64::from(s.turn_sign);
    let q = [[1., 0.], [1., turn], [0., turn]];
    let r = sub(rail.poles()[0][x], s.rail_center_mm[x])?;
    if r <= 0.
        || rail.axis().degree() != 2
        || rail.axis().pole_count() != 3
        || rail.weights() != [0.5, 0.5, 1.]
    {
        return Err(UnsupportedRail);
    }
    for (p, dir) in rail.poles().iter().zip(q) {
        if *p != point(s, r, s.rail_center_mm[z], dir)? {
            return Err(UnsupportedRail);
        }
    }
    let d = section.axis().degree();
    if !(1..=3).contains(&d)
        || section.axis().pole_count() != d + 1
        || section.poles().iter().any(|p| p[y] != s.rail_center_mm[y])
    {
        return Err(UnsupportedSection);
    }
    let rho = section
        .poles()
        .iter()
        .map(|p| sub(p[x], s.rail_center_mm[x]))
        .collect::<R<Vec<_>>>()?;
    let rmin = rho.iter().copied().fold(f64::INFINITY, f64::min);
    if rmin <= 0. {
        return Err(AxisContact);
    }
    let mut minstep = f64::INFINITY;
    for pair in section.poles().windows(2) {
        let delta = mul(
            sub(
                pair[1][s.section_monotone_axis],
                pair[0][s.section_monotone_axis],
            )?,
            f64::from(s.section_monotone_sign),
        )?;
        if delta <= 0. {
            return Err(UnsupportedSection);
        }
        minstep = minstep.min(delta);
    }
    let wmin = section.weights().iter().copied().fold(1., f64::min);
    let ud = section.axis().domain();
    let vd = rail.axis().domain();
    let ub = Positive::exact(minstep)
        .mul(Positive::exact(d as f64))
        .mul(Positive::exact(wmin))
        .mul(Positive::exact(wmin))
        .div_exact(Positive::difference(ud[1], ud[0]).hi)
        .lo;
    let jac = Positive::exact(ub)
        .mul(Positive::exact(rmin))
        .div_exact(Positive::difference(vd[1], vd[0]).hi)
        .div_exact(2.)
        .lo;
    if ub <= 0. || jac <= 0. || !jac.is_finite() {
        return Err(InexactArithmetic);
    }
    let mut poles = vec![];
    let mut weights = vec![];
    for (j, dir) in q.into_iter().enumerate() {
        for (i, p) in section.poles().iter().enumerate() {
            poles.push(point(s, rho[i], p[z], dir)?);
            weights.push(mul(section.weights()[i], rail.weights()[j])?);
        }
    }
    let sf = Surface::new(
        section.axis().clone(),
        rail.axis().clone(),
        poles,
        weights.clone(),
    )?;
    if sf.weights() != weights {
        return Err(InexactArithmetic);
    }
    let end = IsoCurve::new(
        section.axis().clone(),
        section
            .poles()
            .iter()
            .zip(&rho)
            .map(|(p, &rr)| point(s, rr, p[z], q[2]))
            .collect::<R<Vec<_>>>()?,
        section.weights().to_vec(),
    )?;
    let endpoint = |k: usize| -> R<IsoCurve> {
        Ok(IsoCurve::new(
            rail.axis().clone(),
            q.iter()
                .map(|&dir| point(s, rho[k], section.poles()[k][z], dir))
                .collect::<R<Vec<_>>>()?,
            rail.weights().to_vec(),
        )?)
    };
    let start_rail = endpoint(0)?;
    let end_rail = endpoint(rho.len() - 1)?;
    let corners = [
        [ud[0], vd[0]],
        [ud[1], vd[0]],
        [ud[1], vd[1]],
        [ud[0], vd[1]],
    ];
    let ring = (0..4)
        .map(|i| line(corners[i], corners[(i + 1) % 4]))
        .collect::<R<Vec<_>>>()?;
    let region = FreeTrimRegion::new(sf, ring, vec![])?;
    let mut result = NativeTransportedSweep {
        source_section: section.clone(),
        source_rail: rail.clone(),
        region,
        terminal_section: end,
        start_endpoint_rail: start_rail,
        end_endpoint_rail: end_rail,
        native_section_domain: ud,
        native_rail_domain: vd,
        whole_jacobian_lower_mm2_per_native_uv: jac,
        whole_section_derivative_lower: ub,
        independent_stations: 0,
        max_position_gap_mm: 0.,
        max_first_jet_gap: 0.,
        max_second_jet_gap: 0.,
        max_rail_frame_orthogonality_error: 0.,
        max_frame_spin_about_rail_tangent: 0.,
    };
    for i in 0..=16 {
        let u = if i == 16 {
            ud[1]
        } else if i == 0 {
            ud[0]
        } else {
            ud[0] + (ud[1] - ud[0]) * (i as f64 - 0.231) / 16.
        };
        let a = section.jet_ordered(u, 2)?;
        for j in 0..=16 {
            let v = if j == 16 {
                vd[1]
            } else if j == 0 {
                vd[0]
            } else {
                vd[0] + (vd[1] - vd[0]) * (j as f64 - 0.317) / 16.
            };
            let b = rail.jet_ordered(v, 2)?;
            let n = [
                (b[0][x] - s.rail_center_mm[x]) / r,
                (b[0][y] - s.rail_center_mm[y]) / r,
            ];
            let np = [b[1][x] / r, b[1][y] / r];
            let npp = [b[2][x] / r, b[2][y] / r];
            let rr = a[0][x] - s.rail_center_mm[x];
            let make = |pair: [f64; 2], scale: f64, axial: f64| -> Point {
                let mut p = [0.; 3];
                p[x] = pair[0] * scale;
                p[y] = pair[1] * scale;
                p[z] = axial;
                p
            };
            let mut pos = make(n, rr, a[0][z]);
            pos[x] += s.rail_center_mm[x];
            pos[y] += s.rail_center_mm[y];
            let got = result.region.surface().jet_ordered(u, v, 2)?;
            let pg = distance(pos, got[0][0]);
            let fg = distance(make(n, a[1][x], a[1][z]), got[1][0])
                .max(distance(make(np, rr, 0.), got[0][1]));
            let sg = distance(make(n, a[2][x], a[2][z]), got[2][0])
                .max(distance(make(npp, rr, 0.), got[0][2]))
                .max(distance(make(np, a[1][x], 0.), got[1][1]));
            gate("source_transport_position", pg, s.position_tolerance_mm)?;
            gate("source_transport_first_jet", fg, s.first_jet_tolerance)?;
            gate("source_transport_second_jet", sg, s.second_jet_tolerance)?;
            let tnorm = np[0].hypot(np[1]);
            let tangent = [np[0] / tnorm, np[1] / tnorm];
            let orth = (n[0] * tangent[0] + n[1] * tangent[1])
                .abs()
                .max((n[0].hypot(n[1]) - 1.).abs());
            // Angular velocity of transported normal around tangent: dot(N',B), B fixed axial.
            let spin = (b[1][z] / r).abs();
            gate("frame_orthogonality", orth, 1e-10)?;
            gate("frame_spin", spin, 1e-10)?;
            if norm(cross(got[1][0], got[0][1])) < jac {
                return Err(InexactArithmetic);
            }
            for (on, c, t) in [
                (j == 0, section, u),
                (j == 16, &result.terminal_section, u),
                (i == 0, &result.start_endpoint_rail, v),
                (i == 16, &result.end_endpoint_rail, v),
            ] {
                if on {
                    gate(
                        "native_boundary",
                        distance(c.jet_ordered(t, 0)?[0], got[0][0]),
                        s.position_tolerance_mm,
                    )?;
                }
            }
            result.independent_stations += 1;
            result.max_position_gap_mm = result.max_position_gap_mm.max(pg);
            result.max_first_jet_gap = result.max_first_jet_gap.max(fg);
            result.max_second_jet_gap = result.max_second_jet_gap.max(sg);
            result.max_rail_frame_orthogonality_error =
                result.max_rail_frame_orthogonality_error.max(orth);
            result.max_frame_spin_about_rail_tangent =
                result.max_frame_spin_about_rail_tangent.max(spin);
        }
    }
    Ok(result)
}
