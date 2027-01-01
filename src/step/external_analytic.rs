//! Bounded external CAD (OCCT / AP214 / AP242 / AP203) analytic B-rep admission.
//! Supports placed convex planar polyhedra, right circular cylinders, cone
//! frustums, and pointed apex cones with `SURFACE_CURVE`, `SEAM_CURVE`,
//! 2- or 3-component 2D `PCURVE` contexts, `FACE_OUTER_BOUND` / single-loop
//! `FACE_BOUND`, closed `CIRCLE` edges, units, and exact analytic re-export.
//! Existing strict `convex_solid` and `edited_native_shell` routes remain unchanged.

use super::{
    enumeration, invalid, list, name, number, real, reference, Placement, StepError, StepFile,
    Value,
};
use crate::{cross, distance, norm, Error, Point};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::fmt::Write as _;

#[path = "axial_source.rs"]
mod axial_source;

const MAX_GAP_MM: f64 = 1e-6;
const ANGLE_TOL: f64 = 1e-9;
const VERTEX_GUARD: f64 = 1e-8;
const MAX_COORD: f64 = 1e6;

pub(super) const EXTERNAL_ANALYTIC_KNOWN: &[&str] = &["SEAM_CURVE", "AXIS2_PLACEMENT_2D"];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ExternalAnalyticSolidKind {
    ConvexPlanar,
    PlanarCountersunkPrism,
    Cylinder,
    ConeFrustum,
    PointedCone,
    /// Planar prism with bounded blind cylindrical pockets and two-step counterbores.
    PlanarSteppedPocketPrism,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ExternalSolidLocation {
    Inside,
    Boundary,
    Outside,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ExternalAnalyticFaceSupport {
    Plane(Placement),
    Cylinder {
        placement: Placement,
        radius_mm: f64,
    },
    Cone {
        placement: Placement,
        radius_mm: f64,
        semi_angle_rad: f64,
    },
}

#[derive(Clone, Debug, PartialEq)]
pub struct ExternalAnalyticFace {
    pub id: u64,
    pub surface_id: u64,
    pub same_sense: bool,
    pub support: ExternalAnalyticFaceSupport,
    pub area_mm2: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ExternalAnalyticReport {
    pub kind: ExternalAnalyticSolidKind,
    pub solid_id: u64,
    pub shell_id: u64,
    pub length_scale_mm: f64,
    pub vertex_count: usize,
    pub edge_count: usize,
    pub face_count: usize,
    pub euler_characteristic: i64,
    pub volume_mm3: f64,
    pub area_mm2: f64,
    pub centroid_mm: Point,
    pub bounds_mm: [[f64; 2]; 3],
    pub max_boundary_gap_mm: f64,
    pub validated_pcurve_count: usize,
}

#[derive(Clone, Debug)]
pub(super) enum SolidGeometry {
    ConvexPlanar {
        planes: Vec<(Point, Point)>,
        vertices: Vec<Point>,
        face_polygons: Vec<(Placement, bool, Vec<usize>)>,
    },
    Cylinder {
        placement: Placement,
        radius_mm: f64,
        z0_mm: f64,
        z1_mm: f64,
    },
    ConeFrustum {
        placement: Placement,
        radius0_mm: f64,
        semi_angle_rad: f64,
        z0_mm: f64,
        z1_mm: f64,
    },
    PointedCone {
        placement: Placement,
        radius0_mm: f64,
        semi_angle_rad: f64,
        z_apex_mm: f64,
        z_base_mm: f64,
    },
    PlanarCountersunkPrism(Box<PlanarCountersunkPrismData>),
    PlanarSteppedPocketPrism(Box<PlanarSteppedPocketPrismData>),
}

#[derive(Clone, Debug)]
pub(super) struct BlindCylPocket {
    pub(super) cyl_face_id: u64,
    pub(super) floor_face_id: u64,
    pub(super) floor_plane: Placement,
    pub(super) floor_same_sense: bool,
    pub(super) from_top: bool,
    pub(super) center_2d: [f64; 2],
    pub(super) radius_mm: f64,
    pub(super) depth_mm: f64,
    pub(super) bot_circle_edge_id: u64,
    pub(super) top_circle_edge_id: u64,
    pub(super) seam_edge_id: u64,
    pub(super) bot_vertex_id: u64,
    pub(super) top_vertex_id: u64,
    pub(super) bot_vertex_pt: Point,
    pub(super) top_vertex_pt: Point,
    pub(super) seam_azimuth_rad: f64,
}

#[derive(Clone, Debug)]
pub(super) struct CounterboreThroughHole {
    pub(super) bore_cyl_face_id: u64,
    pub(super) pilot_cyl_face_id: u64,
    pub(super) shoulder_face_id: u64,
    pub(super) shoulder_plane: Placement,
    pub(super) shoulder_same_sense: bool,
    pub(super) from_top: bool,
    pub(super) center_2d: [f64; 2],
    pub(super) r_bore_mm: f64,
    pub(super) r_pilot_mm: f64,
    pub(super) bore_depth_mm: f64,
    pub(super) bore_bot_circle_edge_id: u64,
    pub(super) bore_top_circle_edge_id: u64,
    pub(super) bore_seam_edge_id: u64,
    pub(super) bore_bot_vertex_id: u64,
    pub(super) bore_top_vertex_id: u64,
    pub(super) bore_bot_vertex_pt: Point,
    pub(super) bore_top_vertex_pt: Point,
    pub(super) bore_seam_azimuth_rad: f64,
    pub(super) pilot_bot_circle_edge_id: u64,
    pub(super) pilot_top_circle_edge_id: u64,
    pub(super) pilot_seam_edge_id: u64,
    pub(super) pilot_bot_vertex_id: u64,
    pub(super) pilot_top_vertex_id: u64,
    pub(super) pilot_bot_vertex_pt: Point,
    pub(super) pilot_top_vertex_pt: Point,
    pub(super) pilot_seam_azimuth_rad: f64,
}

#[derive(Clone, Debug)]
pub(super) struct PlanarSteppedPocketPrismData {
    pub(super) frame: Placement,
    pub(super) height_mm: f64,
    pub(super) bot_face_id: u64,
    pub(super) bot_plane: Placement,
    pub(super) bot_same_sense: bool,
    pub(super) top_face_id: u64,
    pub(super) top_plane: Placement,
    pub(super) top_same_sense: bool,
    pub(super) vertex_ids: Vec<u64>,
    pub(super) vertices: Vec<Point>,
    pub(super) outer_2d: Vec<[f64; 2]>,
    pub(super) bot_outer_v: Vec<usize>,
    pub(super) bot_outer_e: Vec<u64>,
    pub(super) top_outer_v: Vec<usize>,
    pub(super) top_outer_e: Vec<u64>,
    pub(super) side_walls: Vec<PlanarFaceLoops>,
    pub(super) pockets: Vec<BlindCylPocket>,
    pub(super) counterbores: Vec<CounterboreThroughHole>,
}

#[derive(Clone, Debug)]
pub(super) struct CountersunkThroughHole {
    pub cone_face_id: u64,
    pub cyl_face_id: u64,
    pub from_top: bool,
    pub center_2d: [f64; 2],
    pub r_outer_mm: f64,
    pub r_pilot_mm: f64,
    pub cs_depth_mm: f64,
    pub semi_angle_rad: f64,
    pub bot_circle_edge_id: u64,
    pub trans_circle_edge_id: u64,
    pub top_circle_edge_id: u64,
    pub cone_seam_edge_id: u64,
    pub cyl_seam_edge_id: u64,
    pub bot_vertex_id: u64,
    pub trans_vertex_id: u64,
    pub top_vertex_id: u64,
    pub bot_vertex_pt: Point,
    pub trans_vertex_pt: Point,
    pub top_vertex_pt: Point,
    pub seam_azimuth_rad: f64,
}

#[derive(Clone, Debug)]
pub(super) struct PlanarCountersunkPrismData {
    pub frame: Placement,
    pub height_mm: f64,
    pub bot_face_id: u64,
    pub bot_plane: Placement,
    pub bot_same_sense: bool,
    pub top_face_id: u64,
    pub top_plane: Placement,
    pub top_same_sense: bool,
    pub vertex_ids: Vec<u64>,
    pub vertices: Vec<Point>,
    pub outer_2d: Vec<[f64; 2]>,
    pub bot_outer_v: Vec<usize>,
    pub bot_outer_e: Vec<u64>,
    pub top_outer_v: Vec<usize>,
    pub top_outer_e: Vec<u64>,
    pub side_walls: Vec<PlanarFaceLoops>,
    pub holes: Vec<CountersunkThroughHole>,
}

#[derive(Clone, Debug)]
pub(super) struct PlanarFaceLoops {
    pub face_id: u64,
    pub plane: Placement,
    pub same_sense: bool,
    /// Loop 0 is outer (CCW around outward normal); loops 1.. are holes (CW around outward normal).
    pub vertex_loops: Vec<Vec<usize>>,
    pub edge_loops: Vec<Vec<u64>>,
}

#[derive(Clone, Debug)]
pub struct ExternalAnalyticSolid {
    report: ExternalAnalyticReport,
    faces: Vec<ExternalAnalyticFace>,
    geometry: SolidGeometry,
}

impl ExternalAnalyticSolid {
    pub fn report(&self) -> &ExternalAnalyticReport {
        &self.report
    }

    pub fn faces(&self) -> &[ExternalAnalyticFace] {
        &self.faces
    }

    pub(super) fn geometry(&self) -> &SolidGeometry {
        &self.geometry
    }

    /// Exact analytic point-in-solid classification in native mm.
    pub fn classify(&self, p: Point) -> Result<ExternalSolidLocation, StepError> {
        if !bounded(p) {
            return Err(Error::InvalidInput.into());
        }
        match &self.geometry {
            SolidGeometry::ConvexPlanar { planes, .. } => {
                let mut on_boundary = false;
                for &(origin, normal) in planes {
                    let d = dot(sub(p, origin), normal);
                    if !d.is_finite() {
                        return Err(Error::Singular.into());
                    }
                    if d > MAX_GAP_MM {
                        return Ok(ExternalSolidLocation::Outside);
                    }
                    if d >= -MAX_GAP_MM {
                        on_boundary = true;
                    }
                }
                Ok(if on_boundary {
                    ExternalSolidLocation::Boundary
                } else {
                    ExternalSolidLocation::Inside
                })
            }
            SolidGeometry::Cylinder {
                placement,
                radius_mm,
                z0_mm,
                z1_mm,
            } => {
                let local = to_local(placement, p);
                let r = local[0].hypot(local[1]);
                let d_rad = r - *radius_mm;
                let d_bot = *z0_mm - local[2];
                let d_top = local[2] - *z1_mm;
                let d = d_rad.max(d_bot).max(d_top);
                if d > MAX_GAP_MM {
                    Ok(ExternalSolidLocation::Outside)
                } else if d >= -MAX_GAP_MM {
                    Ok(ExternalSolidLocation::Boundary)
                } else {
                    Ok(ExternalSolidLocation::Inside)
                }
            }
            SolidGeometry::ConeFrustum {
                placement,
                radius0_mm,
                semi_angle_rad,
                z0_mm,
                z1_mm,
            } => {
                let local = to_local(placement, p);
                let r = local[0].hypot(local[1]);
                let r_cone = radius0_mm + local[2] * semi_angle_rad.tan();
                let d_cone = (r - r_cone) * semi_angle_rad.cos();
                let d_bot = *z0_mm - local[2];
                let d_top = local[2] - *z1_mm;
                let d = d_cone.max(d_bot).max(d_top);
                if d > MAX_GAP_MM {
                    Ok(ExternalSolidLocation::Outside)
                } else if d >= -MAX_GAP_MM {
                    Ok(ExternalSolidLocation::Boundary)
                } else {
                    Ok(ExternalSolidLocation::Inside)
                }
            }
            SolidGeometry::PointedCone {
                placement,
                radius0_mm,
                semi_angle_rad,
                z_apex_mm,
                z_base_mm,
            } => {
                let local = to_local(placement, p);
                let r = local[0].hypot(local[1]);
                let r_cone = radius0_mm + local[2] * semi_angle_rad.tan();
                let d_cone = (r - r_cone) * semi_angle_rad.cos();
                let (z_lo, z_hi) = if z_apex_mm < z_base_mm {
                    (*z_apex_mm, *z_base_mm)
                } else {
                    (*z_base_mm, *z_apex_mm)
                };
                let d_lo = z_lo - local[2];
                let d_hi = local[2] - z_hi;
                let d = d_cone.max(d_lo).max(d_hi);
                if d > MAX_GAP_MM {
                    Ok(ExternalSolidLocation::Outside)
                } else if d >= -MAX_GAP_MM {
                    Ok(ExternalSolidLocation::Boundary)
                } else {
                    Ok(ExternalSolidLocation::Inside)
                }
            }
            SolidGeometry::PlanarCountersunkPrism(d) => {
                classify_planar_countersunk_prism(&d.frame, d.height_mm, &d.outer_2d, &d.holes, p)
            }
            SolidGeometry::PlanarSteppedPocketPrism(data) => {
                classify_planar_stepped_pocket_prism(data, p)
            }
        }
    }
}

fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] - b[k])
}

fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn bounded(p: Point) -> bool {
    p.iter().all(|x| x.is_finite() && x.abs() <= MAX_COORD)
}

fn to_local(p: &Placement, q: Point) -> Point {
    let d = sub(q, p.origin);
    [dot(d, p.x), dot(d, p.y), dot(d, p.z)]
}

fn parse_bool(v: &Value, id: u64) -> Result<bool, StepError> {
    match enumeration(v, id)? {
        "T" => Ok(true),
        "F" => Ok(false),
        _ => Err(invalid(id)),
    }
}

#[derive(Clone, Debug)]
enum Curve3d {
    Line {
        origin: Point,
        dir: Point,
    },
    Circle {
        placement: Placement,
        radius_mm: f64,
    },
}

#[derive(Clone, Debug)]
enum Pcurve2dGeom {
    Line {
        origin: [f64; 2],
        dir: [f64; 2],
    },
    Circle {
        origin: [f64; 2],
        radius: f64,
    },
    // Provider-specific periodic three-span quadratic chart. Keep original
    // controls, knots and weights; only the countersunk-cap lane may prove it.
    PeriodicCircleQuadratic {
        knots: [f64; 6],
        poles: [[f64; 2]; 7],
        weights: [f64; 7],
    },
}

#[derive(Clone, Debug)]
struct ParsedPcurve {
    surface_id: u64,
    geom: Pcurve2dGeom,
}

#[derive(Clone, Debug)]
struct ParsedEdge {
    id: u64,
    start_id: u64,
    end_id: u64,
    start_pt: Point,
    end_pt: Point,
    curve: Curve3d,
    same_sense: bool,
    is_seam: bool,
    pcurves: Vec<ParsedPcurve>,
    max_gap: f64,
}

#[derive(Clone, Debug)]
struct OrientedUse {
    edge_id: u64,
    start_id: u64,
    end_id: u64,
    forward: bool,
}

#[derive(Clone, Debug)]
struct ParsedFace {
    id: u64,
    surface_id: u64,
    support: ExternalAnalyticFaceSupport,
    same_sense: bool,
    uses: Vec<OrientedUse>,
    loops: Vec<(bool, Vec<OrientedUse>)>,
}

impl StepFile {
    fn require_radians_ext(&self) -> Result<(), StepError> {
        let mut found = false;
        for e in self.entities.values() {
            if let Some(a) = e.component("GLOBAL_UNIT_ASSIGNED_CONTEXT") {
                let [units] = a else {
                    return Err(invalid(e.id));
                };
                let mut count = 0;
                for u in list(units, e.id)? {
                    let id = reference(u, e.id)?;
                    let unit = self.entity(id)?;
                    if unit.component("PLANE_ANGLE_UNIT").is_none() {
                        continue;
                    }
                    count += 1;
                    if unit.components.len() != 3
                        || unit.component("PLANE_ANGLE_UNIT") != Some(&[][..])
                        || unit.component("NAMED_UNIT") != Some(&[Value::Derived][..])
                        || unit.component("SI_UNIT")
                            != Some(&[Value::Omitted, Value::Enum("RADIAN".into())][..])
                    {
                        return Err(StepError::UnsupportedEntity(id));
                    }
                }
                if count != 1 {
                    return Err(StepError::AmbiguousUnits);
                }
                found = true;
            }
        }
        if !found {
            return Err(StepError::AmbiguousUnits);
        }
        Ok(())
    }

    fn parse_ext_surface(
        &self,
        id: u64,
        scale: f64,
    ) -> Result<ExternalAnalyticFaceSupport, StepError> {
        let e = self.entity(id)?;
        let c = e.components.first().ok_or(invalid(id))?;
        match c.name.as_str() {
            "PLANE" => {
                let a = e.simple("PLANE", 2)?;
                name(&a[0], id)?;
                Ok(ExternalAnalyticFaceSupport::Plane(
                    self.placement_profile(reference(&a[1], id)?, Some(scale))?,
                ))
            }
            "CYLINDRICAL_SURFACE" => {
                let a = e.simple("CYLINDRICAL_SURFACE", 3)?;
                name(&a[0], id)?;
                let placement = self.placement_profile(reference(&a[1], id)?, Some(scale))?;
                let r = number(&a[2], id)? * scale;
                if !r.is_finite() || r <= MAX_GAP_MM {
                    return Err(invalid(id));
                }
                Ok(ExternalAnalyticFaceSupport::Cylinder {
                    placement,
                    radius_mm: r,
                })
            }
            "CONICAL_SURFACE" => {
                self.require_radians_ext()?;
                let a = e.simple("CONICAL_SURFACE", 4)?;
                name(&a[0], id)?;
                let placement = self.placement_profile(reference(&a[1], id)?, Some(scale))?;
                let r = number(&a[2], id)? * scale;
                let alpha = number(&a[3], id)?;
                if !r.is_finite()
                    || r < 0.0
                    || !alpha.is_finite()
                    || alpha <= 0.0
                    || alpha >= FRAC_PI_2
                {
                    return Err(invalid(id));
                }
                Ok(ExternalAnalyticFaceSupport::Cone {
                    placement,
                    radius_mm: r,
                    semi_angle_rad: alpha,
                })
            }
            _ => Err(StepError::UnsupportedEntity(id)),
        }
    }

    fn parse_pair2(&self, id: u64, kind: &str) -> Result<[f64; 2], StepError> {
        let a = self.entity(id)?.simple(kind, 2)?;
        name(&a[0], id)?;
        let [x, y] = list(&a[1], id)? else {
            return Err(invalid(id));
        };
        let p = [number(x, id)?, number(y, id)?];
        if !p.iter().all(|v| v.is_finite()) {
            return Err(invalid(id));
        }
        Ok(p)
    }

    fn parse_2d_context(&self, cid: u64) -> Result<(), StepError> {
        let ctx = self.entity(cid)?;
        let valid_len = match ctx.components.len() {
            2 => true,
            3 => ctx.component("PARAMETRIC_REPRESENTATION_CONTEXT") == Some(&[][..]),
            _ => false,
        };
        if !valid_len
            || ctx.component("GEOMETRIC_REPRESENTATION_CONTEXT") != Some(&[Value::Integer(2)][..])
        {
            return Err(StepError::UnsupportedEntity(cid));
        }
        let rep = ctx
            .component("REPRESENTATION_CONTEXT")
            .ok_or(invalid(cid))?;
        let [a, b] = rep else {
            return Err(invalid(cid));
        };
        name(a, cid)?;
        name(b, cid)?;
        Ok(())
    }

    fn parse_ext_pcurve(&self, pc_id: u64) -> Result<ParsedPcurve, StepError> {
        let pc = self.entity(pc_id)?.simple("PCURVE", 3)?;
        name(&pc[0], pc_id)?;
        let surface_id = reference(&pc[1], pc_id)?;
        let dr_id = reference(&pc[2], pc_id)?;
        let dr = self
            .entity(dr_id)?
            .simple("DEFINITIONAL_REPRESENTATION", 3)?;
        name(&dr[0], dr_id)?;
        let [item_val] = list(&dr[1], dr_id)? else {
            return Err(invalid(dr_id));
        };
        self.parse_2d_context(reference(&dr[2], dr_id)?)?;
        let geom_id = reference(item_val, dr_id)?;
        let geom_ent = self.entity(geom_id)?;
        let geom = if geom_ent.component("LINE").is_some() {
            let l = geom_ent.simple("LINE", 3)?;
            name(&l[0], geom_id)?;
            let origin = self.parse_pair2(reference(&l[1], geom_id)?, "CARTESIAN_POINT")?;
            let vid = reference(&l[2], geom_id)?;
            let v = self.entity(vid)?.simple("VECTOR", 3)?;
            name(&v[0], vid)?;
            let d = self.parse_pair2(reference(&v[1], vid)?, "DIRECTION")?;
            let d_norm = d[0].hypot(d[1]);
            let mag = number(&v[2], vid)?;
            if !d_norm.is_finite() || d_norm <= 0.0 || !mag.is_finite() || mag <= 0.0 {
                return Err(invalid(vid));
            }
            Pcurve2dGeom::Line {
                origin,
                dir: [d[0] / d_norm, d[1] / d_norm],
            }
        } else if geom_ent.component("CIRCLE").is_some() {
            let c = geom_ent.simple("CIRCLE", 3)?;
            name(&c[0], geom_id)?;
            let ax_id = reference(&c[1], geom_id)?;
            let ax = self.entity(ax_id)?.simple("AXIS2_PLACEMENT_2D", 3)?;
            name(&ax[0], ax_id)?;
            let origin = self.parse_pair2(reference(&ax[1], ax_id)?, "CARTESIAN_POINT")?;
            if ax[2] != Value::Omitted {
                let d = self.parse_pair2(reference(&ax[2], ax_id)?, "DIRECTION")?;
                if d[0].hypot(d[1]) <= 0.0 {
                    return Err(invalid(ax_id));
                }
            }
            let radius = number(&c[2], geom_id)?;
            if !radius.is_finite() || radius <= 0.0 {
                return Err(invalid(geom_id));
            }
            Pcurve2dGeom::Circle { origin, radius }
        } else if geom_ent.component("B_SPLINE_CURVE").is_some() {
            let (b, k, w) = super::complex(
                geom_ent,
                "B_SPLINE_CURVE",
                "B_SPLINE_CURVE_WITH_KNOTS",
                "RATIONAL_B_SPLINE_CURVE",
                &["BOUNDED_CURVE", "CURVE", "GEOMETRIC_REPRESENTATION_ITEM"],
                5,
                3,
            )?;
            if b[0] != Value::Integer(2)
                || enumeration(&b[2], geom_id)? != "UNSPECIFIED"
                || enumeration(&b[3], geom_id)? != "T"
                || enumeration(&b[4], geom_id)? != "F"
                || enumeration(&k[2], geom_id)? != "UNSPECIFIED"
                || list(&k[0], geom_id)? != [1, 2, 2, 2, 2, 1].map(Value::Integer)
            {
                return Err(invalid(geom_id));
            }
            let knots: [f64; 6] = list(&k[1], geom_id)?
                .iter()
                .map(|v| number(v, geom_id))
                .collect::<Result<Vec<_>, _>>()?
                .try_into()
                .map_err(|_| invalid(geom_id))?;
            let poles: [[f64; 2]; 7] = list(&b[1], geom_id)?
                .iter()
                .map(|v| self.parse_pair2(reference(v, geom_id)?, "CARTESIAN_POINT"))
                .collect::<Result<Vec<_>, _>>()?
                .try_into()
                .map_err(|_| invalid(geom_id))?;
            let weights: [f64; 7] = list(&w[0], geom_id)?
                .iter()
                .map(|v| number(v, geom_id))
                .collect::<Result<Vec<_>, _>>()?
                .try_into()
                .map_err(|_| invalid(geom_id))?;
            if !knots.iter().all(|v| v.is_finite())
                || !knots
                    .windows(2)
                    .all(|v| v[0] < v[1] && (v[1] - v[0]).is_finite())
                || !weights.iter().all(|v| v.is_finite() && *v > 0.)
                || poles[0] != poles[6]
            {
                return Err(invalid(geom_id));
            }
            Pcurve2dGeom::PeriodicCircleQuadratic {
                knots,
                poles,
                weights,
            }
        } else {
            return Err(StepError::UnsupportedEntity(geom_id));
        };
        Ok(ParsedPcurve { surface_id, geom })
    }

    fn parse_ext_curve3d(&self, cid: u64, scale: f64) -> Result<Curve3d, StepError> {
        let e = self.entity(cid)?;
        if e.component("LINE").is_some() {
            let a = e.simple("LINE", 3)?;
            name(&a[0], cid)?;
            let origin = self.point_scaled(reference(&a[1], cid)?, scale)?;
            let vid = reference(&a[2], cid)?;
            let v = self.entity(vid)?.simple("VECTOR", 3)?;
            name(&v[0], vid)?;
            let dir = self.direction(reference(&v[1], vid)?)?;
            let mag = number(&v[2], vid)? * scale;
            if !mag.is_finite() || mag <= 0.0 {
                return Err(invalid(vid));
            }
            Ok(Curve3d::Line { origin, dir })
        } else if e.component("CIRCLE").is_some() {
            let a = e.simple("CIRCLE", 3)?;
            name(&a[0], cid)?;
            let placement = self.placement_profile(reference(&a[1], cid)?, Some(scale))?;
            let radius_mm = number(&a[2], cid)? * scale;
            if !radius_mm.is_finite() || radius_mm <= MAX_GAP_MM {
                return Err(invalid(cid));
            }
            Ok(Curve3d::Circle {
                placement,
                radius_mm,
            })
        } else {
            Err(StepError::UnsupportedEntity(cid))
        }
    }

    fn parse_ext_edge(&self, eid: u64, scale: f64) -> Result<ParsedEdge, StepError> {
        let a = self.entity(eid)?.simple("EDGE_CURVE", 5)?;
        name(&a[0], eid)?;
        let start_id = reference(&a[1], eid)?;
        let end_id = reference(&a[2], eid)?;
        let start_pt = self.vertex_point_scaled(start_id, scale)?;
        let end_pt = self.vertex_point_scaled(end_id, scale)?;
        if !bounded(start_pt) || !bounded(end_pt) {
            return Err(StepError::Limit);
        }
        let geom_ref = reference(&a[3], eid)?;
        let same_sense = parse_bool(&a[4], eid)?;
        let geom_ent = self.entity(geom_ref)?;
        let (curve_id, pcurves, is_seam) = if geom_ent.component("SURFACE_CURVE").is_some()
            || geom_ent.component("SEAM_CURVE").is_some()
        {
            let is_seam = geom_ent.component("SEAM_CURVE").is_some();
            let sc = geom_ent.simple(
                if is_seam {
                    "SEAM_CURVE"
                } else {
                    "SURFACE_CURVE"
                },
                4,
            )?;
            name(&sc[0], geom_ref)?;
            if !matches!(
                enumeration(&sc[3], geom_ref)?,
                "CURVE_3D" | "PCURVE_S1" | "PCURVE_S2"
            ) {
                return Err(StepError::UnsupportedEntity(geom_ref));
            }
            let c3_id = reference(&sc[1], geom_ref)?;
            let pc_refs = list(&sc[2], geom_ref)?;
            if !(1..=2).contains(&pc_refs.len())
                || (enumeration(&sc[3], geom_ref)? == "PCURVE_S2" && pc_refs.len() != 2)
            {
                return Err(invalid(geom_ref));
            }
            let mut pcs = Vec::with_capacity(pc_refs.len());
            for v in pc_refs {
                pcs.push(self.parse_ext_pcurve(reference(v, geom_ref)?)?);
            }
            if is_seam && (pcs.len() != 2 || pcs[0].surface_id != pcs[1].surface_id) {
                return Err(invalid(geom_ref));
            }
            (c3_id, pcs, is_seam)
        } else {
            (geom_ref, Vec::new(), false)
        };
        let curve = self.parse_ext_curve3d(curve_id, scale)?;
        let max_gap = match &curve {
            Curve3d::Line { origin, dir } => {
                if start_id == end_id {
                    return Err(invalid(eid));
                }
                let t0 = dot(sub(start_pt, *origin), *dir);
                let t1 = dot(sub(end_pt, *origin), *dir);
                let q0 = std::array::from_fn(|k| origin[k] + t0 * dir[k]);
                let q1 = std::array::from_fn(|k| origin[k] + t1 * dir[k]);
                let gap = distance(q0, start_pt).max(distance(q1, end_pt));
                if !gap.is_finite()
                    || gap > MAX_GAP_MM
                    || (t1 - t0).abs() <= VERTEX_GUARD
                    || (t1 > t0) != same_sense
                {
                    return Err(invalid(eid));
                }
                gap
            }
            Curve3d::Circle {
                placement,
                radius_mm,
            } => {
                if start_id != end_id {
                    return Err(StepError::UnsupportedEntity(eid));
                }
                let local = to_local(placement, start_pt);
                let gap = local[2].hypot(local[0].hypot(local[1]) - *radius_mm);
                if !gap.is_finite() || gap > MAX_GAP_MM {
                    return Err(invalid(eid));
                }
                gap
            }
        };
        Ok(ParsedEdge {
            id: eid,
            start_id,
            end_id,
            start_pt,
            end_pt,
            curve,
            same_sense,
            is_seam,
            pcurves,
            max_gap,
        })
    }

    fn vertex_point_scaled(&self, vid: u64, scale: f64) -> Result<Point, StepError> {
        let a = self.entity(vid)?.simple("VERTEX_POINT", 2)?;
        name(&a[0], vid)?;
        self.point_scaled(reference(&a[1], vid)?, scale)
    }

    fn parse_ext_face(
        &self,
        fid: u64,
        scale: f64,
        edges: &mut BTreeMap<u64, ParsedEdge>,
    ) -> Result<ParsedFace, StepError> {
        let a = self.entity(fid)?.simple("ADVANCED_FACE", 4)?;
        name(&a[0], fid)?;
        let bounds = list(&a[1], fid)?;
        if !(1..=17).contains(&bounds.len()) {
            return Err(StepError::UnsupportedEntity(fid));
        }
        let surface_id = reference(&a[2], fid)?;
        let support = self.parse_ext_surface(surface_id, scale)?;
        let same_sense = parse_bool(&a[3], fid)?;
        if bounds.len() > 1 && !matches!(support, ExternalAnalyticFaceSupport::Plane(_)) {
            return Err(StepError::UnsupportedEntity(fid));
        }
        let mut loops = Vec::with_capacity(bounds.len());
        let mut outer_count = 0usize;
        for b_ref in bounds {
            let bid = reference(b_ref, fid)?;
            let bound_ent = self.entity(bid)?;
            let (is_outer, bound) = if bound_ent.component("FACE_OUTER_BOUND").is_some() {
                outer_count += 1;
                (true, bound_ent.simple("FACE_OUTER_BOUND", 3)?)
            } else if bound_ent.component("FACE_BOUND").is_some() {
                (false, bound_ent.simple("FACE_BOUND", 3)?)
            } else {
                return Err(StepError::UnsupportedEntity(bid));
            };
            name(&bound[0], bid)?;
            let loop_id = reference(&bound[1], bid)?;
            let bound_orient = parse_bool(&bound[2], bid)?;
            let el = self.entity(loop_id)?.simple("EDGE_LOOP", 2)?;
            name(&el[0], loop_id)?;
            let oe_refs = list(&el[1], loop_id)?;
            if oe_refs.is_empty() || oe_refs.len() > 64 {
                return Err(invalid(loop_id));
            }
            let mut uses = Vec::with_capacity(oe_refs.len());
            for v in oe_refs {
                let oid = reference(v, loop_id)?;
                let oe = self.entity(oid)?.simple("ORIENTED_EDGE", 5)?;
                name(&oe[0], oid)?;
                if oe[1] != Value::Derived || oe[2] != Value::Derived {
                    return Err(invalid(oid));
                }
                let eid = reference(&oe[3], oid)?;
                let forward = parse_bool(&oe[4], oid)?;
                if let std::collections::btree_map::Entry::Vacant(slot) = edges.entry(eid) {
                    let parsed = self.parse_ext_edge(eid, scale)?;
                    slot.insert(parsed);
                }
                let e = &edges[&eid];
                let (start_id, end_id) = if forward {
                    (e.start_id, e.end_id)
                } else {
                    (e.end_id, e.start_id)
                };
                uses.push(OrientedUse {
                    edge_id: eid,
                    start_id,
                    end_id,
                    forward,
                });
            }
            if !bound_orient {
                uses.reverse();
                for u in &mut uses {
                    std::mem::swap(&mut u.start_id, &mut u.end_id);
                    u.forward = !u.forward;
                }
            }
            // Verify combinatorial cycle closure.
            for (a_use, b_use) in uses.iter().zip(uses.iter().cycle().skip(1)) {
                if a_use.end_id != b_use.start_id {
                    return Err(invalid(loop_id));
                }
            }
            loops.push((is_outer, uses));
        }
        if outer_count > 1 {
            return Err(invalid(fid));
        }
        let uses = loops[0].1.clone();
        Ok(ParsedFace {
            id: fid,
            surface_id,
            support,
            same_sense,
            uses,
            loops,
        })
    }

    /// The external solid may be an isolated geometry record, but any
    /// explicit B-rep representation that names it must supply its own
    /// 3D unit context. Do not borrow an unrelated global unit record.
    fn validate_external_solid_context(&self, solid_id: u64, scale: f64) -> Result<(), StepError> {
        for e in self.entities.values() {
            if e.component("ADVANCED_BREP_SHAPE_REPRESENTATION").is_none() {
                continue;
            }
            let a = e.simple("ADVANCED_BREP_SHAPE_REPRESENTATION", 3)?;
            let items = list(&a[1], e.id)?;
            if !items.contains(&Value::Ref(solid_id)) {
                continue;
            }
            let cid = reference(&a[2], e.id)?;
            let ctx = self.entity(cid)?;
            if ctx.component("GEOMETRIC_REPRESENTATION_CONTEXT") != Some(&[Value::Integer(3)][..]) {
                return Err(invalid(cid));
            }
            let [units] = ctx
                .component("GLOBAL_UNIT_ASSIGNED_CONTEXT")
                .ok_or(invalid(cid))?
            else {
                return Err(invalid(cid));
            };
            let mut local = None;
            for u in list(units, cid)? {
                let uid = reference(u, cid)?;
                if self.entity(uid)?.component("LENGTH_UNIT").is_some() {
                    let unit_scale = self.unit_scale_profile(uid, &mut BTreeSet::new(), true)?;
                    if local.replace(unit_scale).is_some() {
                        return Err(StepError::AmbiguousUnits);
                    }
                }
            }
            if local != Some(scale) {
                return Err(StepError::AmbiguousUnits);
            }
        }
        Ok(())
    }

    /// Admit an independently generated external CAD (OCCT / AP214 / AP242 /
    /// AP203) analytic B-rep solid: placed convex planar polyhedra, right
    /// circular cylinders, cone frustums, pointed apex cones, countersunk prisms,
    /// and bounded planar stepped-pocket prisms.
    pub fn external_analytic_solid(
        &self,
        solid_id: u64,
    ) -> Result<ExternalAnalyticSolid, StepError> {
        self.validate_dependencies(solid_id)?;
        let scale = self.length_scale_mm_profile(true)?;
        self.validate_external_solid_context(solid_id, scale)?;
        let solid = self.entity(solid_id)?.simple("MANIFOLD_SOLID_BREP", 2)?;
        name(&solid[0], solid_id)?;
        let shell_id = reference(&solid[1], solid_id)?;
        let shell = self.entity(shell_id)?.simple("CLOSED_SHELL", 2)?;
        name(&shell[0], shell_id)?;
        let face_refs = list(&shell[1], shell_id)?;
        if !(2..=256).contains(&face_refs.len()) {
            return Err(StepError::Limit);
        }
        let mut seen_faces = BTreeSet::new();
        let mut edges = BTreeMap::new();
        let mut faces = Vec::with_capacity(face_refs.len());
        for r in face_refs {
            let fid = reference(r, shell_id)?;
            if !seen_faces.insert(fid) {
                return Err(invalid(shell_id));
            }
            faces.push(self.parse_ext_face(fid, scale, &mut edges)?);
        }

        let cyl_count = faces
            .iter()
            .filter(|f| matches!(f.support, ExternalAnalyticFaceSupport::Cylinder { .. }))
            .count();
        let cone_count = faces
            .iter()
            .filter(|f| matches!(f.support, ExternalAnalyticFaceSupport::Cone { .. }))
            .count();
        let plane_count = faces
            .iter()
            .filter(|f| matches!(f.support, ExternalAnalyticFaceSupport::Plane(_)))
            .count();

        // The extended parser only admits multiple planar loops and the
        // provider periodic rational 2D profile through the countersunk lane.
        // Preserve the original single-loop contracts for every other kind.
        let countersunk = (1..=16).contains(&cone_count)
            && cyl_count == cone_count
            && plane_count >= 5
            && cyl_count + cone_count + plane_count == faces.len();
        let has_stepped_plane = faces.iter().any(|f| {
            matches!(f.support, ExternalAnalyticFaceSupport::Plane(_))
                && ((f.loops.len() == 1
                    && f.loops[0].1.len() == 1
                    && matches!(
                        edges[&f.loops[0].1[0].edge_id].curve,
                        Curve3d::Circle { .. }
                    ))
                    || (f.loops.len() == 2
                        && f.loops[0].1.len() == 1
                        && f.loops[1].1.len() == 1
                        && matches!(
                            edges[&f.loops[0].1[0].edge_id].curve,
                            Curve3d::Circle { .. }
                        )
                        && matches!(
                            edges[&f.loops[1].1[0].edge_id].curve,
                            Curve3d::Circle { .. }
                        )))
        });
        let stepped = (1..=32).contains(&cyl_count)
            && cone_count == 0
            && plane_count >= 6
            && cyl_count + plane_count == faces.len()
            && has_stepped_plane;
        if !countersunk && !stepped {
            if let Some(face) = faces.iter().find(|f| f.loops.len() != 1) {
                return Err(StepError::UnsupportedEntity(face.id));
            }
        }
        if !countersunk {
            if let Some(edge) = edges.values().find(|e| {
                e.pcurves
                    .iter()
                    .any(|p| matches!(p.geom, Pcurve2dGeom::PeriodicCircleQuadratic { .. }))
            }) {
                return Err(StepError::UnsupportedEntity(edge.id));
            }
        }

        // Every associated pcurve must name an actual incident support;
        // a duplicate support is legal only when the edge is used twice
        // on that support (periodic seam). No ignored pcurve may earn admission.
        for edge in edges.values() {
            let mut uses = BTreeMap::<u64, usize>::new();
            for face in &faces {
                for (_, l_uses) in &face.loops {
                    for u in l_uses {
                        if u.edge_id == edge.id {
                            *uses.entry(face.surface_id).or_default() += 1;
                        }
                    }
                }
            }
            let mut pcs = BTreeMap::<u64, usize>::new();
            for pc in &edge.pcurves {
                let count = pcs.entry(pc.surface_id).or_default();
                *count += 1;
                if *count > *uses.get(&pc.surface_id).unwrap_or(&0) {
                    return Err(invalid(edge.id));
                }
            }
        }
        let mut result = if countersunk {
            admit_planar_countersunk_prism(solid_id, shell_id, scale, &faces, &edges)
        } else if cyl_count == 0 && cone_count == 0 && plane_count == faces.len() {
            admit_convex_planar(solid_id, shell_id, scale, &faces, &edges)
        } else if cyl_count == 1 && cone_count == 0 && plane_count == 2 && faces.len() == 3 {
            admit_cylinder(solid_id, shell_id, scale, &faces, &edges)
        } else if cone_count == 1 && cyl_count == 0 && (plane_count == 1 || plane_count == 2) {
            admit_cone(solid_id, shell_id, scale, &faces, &edges)
        } else if stepped {
            let mut stepped_faces = faces.clone();
            for f in &mut stepped_faces {
                f.uses = f
                    .loops
                    .iter()
                    .find(|(outer, _)| *outer)
                    .map(|(_, u)| u.clone())
                    .unwrap_or_else(|| f.loops[0].1.clone());
            }
            admit_planar_stepped_pocket_prism(
                self,
                solid_id,
                shell_id,
                scale,
                &stepped_faces,
                &edges,
            )
        } else {
            Err(StepError::UnsupportedEntity(solid_id))
        }?;
        if result.report.validated_pcurve_count
            != edges.values().map(|e| e.pcurves.len()).sum::<usize>()
        {
            return Err(invalid(shell_id));
        }
        for e in edges.values() {
            result.report.max_boundary_gap_mm = result.report.max_boundary_gap_mm.max(e.max_gap);
        }
        Ok(result)
    }
}

// Whole-circle tilt bound: align normals up to sign, then the shortest
// rotation between the two circle planes moves every point on a circle
// by at most radius times the distance between the unit normals.
fn aligned_normal_gap(a: Point, b: Point, radius: f64) -> f64 {
    let sign = if dot(a, b) < 0. { -1. } else { 1. };
    radius * distance(a, b.map(|x| sign * x))
}

fn verify_planar_pcurve(
    pc: &ParsedPcurve,
    plane: &Placement,
    edge: &ParsedEdge,
    scale: f64,
) -> Result<f64, StepError> {
    match (&pc.geom, &edge.curve) {
        (Pcurve2dGeom::Line { origin, dir, .. }, Curve3d::Line { .. }) => {
            let o_mm = [origin[0] * scale, origin[1] * scale];
            let mut max_gap = 0.0_f64;
            for pt in [edge.start_pt, edge.end_pt] {
                let l = to_local(plane, pt);
                let du = l[0] - o_mm[0];
                let dv = l[1] - o_mm[1];
                let t = du * dir[0] + dv * dir[1];
                let pu = o_mm[0] + t * dir[0];
                let pv = o_mm[1] + t * dir[1];
                let lifted = plane.transform([pu, pv, 0.0])?;
                let g = distance(lifted, pt);
                if !g.is_finite() || g > MAX_GAP_MM {
                    return Err(invalid(edge.id));
                }
                max_gap = max_gap.max(g);
            }
            Ok(max_gap)
        }
        (
            Pcurve2dGeom::Circle { origin, radius },
            Curve3d::Circle {
                placement,
                radius_mm,
            },
        ) => {
            let center_2d = plane.transform([origin[0] * scale, origin[1] * scale, 0.0])?;
            let g_c = distance(center_2d, placement.origin);
            let g_r = (radius * scale - *radius_mm).abs();
            let g = g_c
                + g_r
                + aligned_normal_gap(plane.z, placement.z, (radius * scale).max(*radius_mm));
            if !g.is_finite() || g > MAX_GAP_MM {
                return Err(invalid(edge.id));
            }
            Ok(g)
        }
        _ => Err(StepError::UnsupportedEntity(edge.id)),
    }
}

// Directed enclosure of arithmetic on the parsed f64 source coefficients.
// A positive-weight rational span has W >= min_i w_i; the Bernstein hull
// bounds the homogeneous radial residual over the complete span.
#[derive(Clone, Copy)]
struct CircleI {
    lo: f64,
    hi: f64,
}
impl CircleI {
    fn p(x: f64) -> Self {
        Self { lo: x, hi: x }
    }
    fn add(self, b: Self) -> Self {
        Self {
            lo: (self.lo + b.lo).next_down(),
            hi: (self.hi + b.hi).next_up(),
        }
    }
    fn sub(self, b: Self) -> Self {
        Self {
            lo: (self.lo - b.hi).next_down(),
            hi: (self.hi - b.lo).next_up(),
        }
    }
    fn mul(self, b: Self) -> Self {
        let z = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        if z.iter().any(|x| !x.is_finite()) {
            return Self {
                lo: f64::NAN,
                hi: f64::NAN,
            };
        }
        Self {
            lo: z.into_iter().fold(f64::INFINITY, f64::min).next_down(),
            hi: z.into_iter().fold(f64::NEG_INFINITY, f64::max).next_up(),
        }
    }
    fn div_pos(self, b: Self) -> Self {
        if !(b.lo.is_finite() && b.hi.is_finite() && b.lo > 0.) {
            return Self {
                lo: f64::NAN,
                hi: f64::NAN,
            };
        }
        let z = [
            self.lo / b.lo,
            self.lo / b.hi,
            self.hi / b.lo,
            self.hi / b.hi,
        ];
        if z.iter().any(|x| !x.is_finite()) {
            return Self {
                lo: f64::NAN,
                hi: f64::NAN,
            };
        }
        Self {
            lo: z.into_iter().fold(f64::INFINITY, f64::min).next_down(),
            hi: z.into_iter().fold(f64::NEG_INFINITY, f64::max).next_up(),
        }
    }
    fn abs(self) -> f64 {
        if self.lo.is_finite() && self.hi.is_finite() {
            self.lo.abs().max(self.hi.abs())
        } else {
            f64::INFINITY
        }
    }
}
// Countersunk-only source support guards. All input records are the actual
// parsed binary64 coefficients; use outward bounds, not nominal angular
// tolerances, to measure world-space discrepancies on finite source trims.
fn source_rel(a: Point, b: Point) -> [CircleI; 3] {
    std::array::from_fn(|k| CircleI::p(a[k]).sub(CircleI::p(b[k])))
}
fn source_dot(a: [CircleI; 3], b: Point) -> CircleI {
    (0..3).fold(CircleI::p(0.), |s, k| s.add(a[k].mul(CircleI::p(b[k]))))
}
fn source_norm_lower(a: Point) -> f64 {
    if !a.iter().all(|x| x.is_finite()) {
        return 0.;
    }
    a.into_iter().map(f64::abs).fold(0., f64::max)
}
fn source_l1(a: [CircleI; 3]) -> f64 {
    a.into_iter().fold(0., |s, x| (s + x.abs()).next_up())
}
fn source_axis_gap(p: Point, origin: Point, axis: Point) -> f64 {
    let d = source_rel(p, origin);
    let v = axis.map(CircleI::p);
    let c = [
        d[1].mul(v[2]).sub(d[2].mul(v[1])),
        d[2].mul(v[0]).sub(d[0].mul(v[2])),
        d[0].mul(v[1]).sub(d[1].mul(v[0])),
    ];
    // ||d × axis|| / ||axis|| <= L1(cross) / max(abs(axis)).
    // This directly includes distance from the origin to the finite ring,
    // even when the supplied infinite support origin is arbitrarily remote.
    (source_l1(c) / source_norm_lower(axis)).next_up()
}
fn source_plane_gap(p: Point, plane: &Placement) -> f64 {
    (source_dot(source_rel(p, plane.origin), plane.z).abs() / source_norm_lower(plane.z)).next_up()
}
fn source_circle_normal_extent(circle: &Placement, radius: f64, normal: Point) -> f64 {
    let basis = source_dot(circle.x.map(CircleI::p), normal).abs()
        + source_dot(circle.y.map(CircleI::p), normal).abs();
    ((basis.next_up() * radius).next_up() / source_norm_lower(normal)).next_up()
}
fn source_circle_plane_gap(circle: &Placement, radius: f64, plane: &Placement) -> f64 {
    (source_plane_gap(circle.origin, plane) + source_circle_normal_extent(circle, radius, plane.z))
        .next_up()
}
fn source_frame_gap(frame: &Placement, edges: &BTreeMap<u64, ParsedEdge>) -> f64 {
    // The canonical frame uses components from both original cap frames.
    // Bound actual f64 reconstruction x -> Q Q^T x across the entire
    // finite trimmed shape, including circular interior points.
    let axes = [frame.x, frame.y, frame.z];
    let mut matrix = 0.0_f64;
    for j in 0..3 {
        let col = (0..3).fold(0.0_f64, |sum, k| {
            let v = axes.iter().fold(CircleI::p(0.), |a, u| {
                a.add(CircleI::p(u[k]).mul(CircleI::p(u[j])))
            });
            (sum + v.sub(CircleI::p(if j == k { 1. } else { 0. })).abs()).next_up()
        });
        matrix = matrix.max(col);
    }
    let mut extent = 0.0_f64;
    for e in edges.values() {
        for p in [e.start_pt, e.end_pt] {
            extent = extent.max(source_l1(source_rel(p, frame.origin)));
        }
        if let Curve3d::Circle {
            placement,
            radius_mm,
        } = e.curve
        {
            let radial_extent =
                source_l1(placement.x.map(CircleI::p)) + source_l1(placement.y.map(CircleI::p));
            let r = (radial_extent.next_up() * radius_mm).next_up();
            extent =
                extent.max((source_l1(source_rel(placement.origin, frame.origin)) + r).next_up());
        }
    }
    (extent * matrix).next_up()
}
fn source_axis_parameter(p: Point, origin: Point, axis: Point) -> CircleI {
    let n2 = axis.iter().fold(CircleI::p(0.), |sum, &v| {
        sum.add(CircleI::p(v).mul(CircleI::p(v)))
    });
    let n = CircleI {
        lo: n2.lo.sqrt().next_down(),
        hi: n2.hi.sqrt().next_up(),
    };
    source_dot(source_rel(p, origin), axis).div_pos(n)
}
// An interval tangent for a positive finite cone semi-angle. On
// (0,π/2) the sine/cosine alternating series terms decrease after
// the leading terms. Bound the tail by the next term, with every
// coefficient rounded outwards. Near a right angle an inconclusive
// denominator explicitly refuses instead of assigning a nominal slope.
fn source_cone_slope(alpha: f64) -> CircleI {
    let x = CircleI::p(alpha);
    let x2 = x.mul(x);
    let series = |sine: bool| {
        let mut term = if sine { x } else { CircleI::p(1.) };
        let mut sum = term;
        for k in 1..=13 {
            let offset = usize::from(sine);
            let d = ((2 * k - 1 + offset) * (2 * k + offset)) as f64;
            term = term.mul(x2).div_pos(CircleI::p(d));
            if k % 2 == 1 {
                sum = sum.sub(term);
            } else {
                sum = sum.add(term);
            }
        }
        let offset = usize::from(sine);
        let next = term
            .mul(x2)
            .div_pos(CircleI::p(((27 + offset) * (28 + offset)) as f64))
            .abs();
        sum.add(CircleI {
            lo: -next,
            hi: next,
        })
    };
    series(true).div_pos(series(false))
}

fn verify_countersunk_cap_pcurve(
    pc: &ParsedPcurve,
    plane: &Placement,
    edge: &ParsedEdge,
    scale: f64,
) -> Result<f64, StepError> {
    let Pcurve2dGeom::PeriodicCircleQuadratic {
        knots,
        poles,
        weights,
    } = &pc.geom
    else {
        return verify_planar_pcurve(pc, plane, edge, scale);
    };
    let Curve3d::Circle {
        placement,
        radius_mm,
    } = edge.curve
    else {
        return Err(invalid(edge.id));
    };
    // For multiplicities [1,2,2,2,2,1], degree two and 7 poles,
    // the active interval is [knots[1],knots[4]], with exact local
    // Bernstein controls [0..2],[2..4],[4..6] on each of the 3 spans.
    if !(knots[1] < knots[2] && knots[2] < knots[3] && knots[3] < knots[4]) {
        return Err(invalid(edge.id));
    }
    let world_relative = |uv: [f64; 2]| -> [CircleI; 3] {
        let u = CircleI::p(uv[0]).mul(CircleI::p(scale));
        let v = CircleI::p(uv[1]).mul(CircleI::p(scale));
        std::array::from_fn(|k| {
            CircleI::p(plane.origin[k])
                .sub(CircleI::p(placement.origin[k]))
                .add(u.mul(CircleI::p(plane.x[k])))
                .add(v.mul(CircleI::p(plane.y[k])))
        })
    };
    let axes = [placement.x, placement.y, placement.z];
    let world = poles.map(world_relative);
    let q = world.map(|p| {
        axes.map(|a| (0..3).fold(CircleI::p(0.), |sum, k| sum.add(p[k].mul(CircleI::p(a[k])))))
    });
    // Stored binary64 basis is not assumed perfectly orthonormal.
    // Bound actual world reconstruction p - Q Q^T p via the positive
    // rational control hull, and Q's maximum column L1 norm.
    let reconstructed = (0..7)
        .map(|i| {
            (0..3).fold(0.0_f64, |sum, k| {
                let back = (0..3).fold(CircleI::p(0.), |acc, a| {
                    acc.add(q[i][a].mul(CircleI::p(axes[a][k])))
                });
                (sum + world[i][k].sub(back).abs()).next_up()
            })
        })
        .fold(0.0_f64, f64::max);
    let basis_l1 = axes
        .iter()
        .map(|a| a.iter().fold(0.0_f64, |sum, x| (sum + x.abs()).next_up()))
        .fold(0.0_f64, f64::max);
    let w_min = weights.iter().copied().fold(f64::INFINITY, f64::min);
    let r = CircleI::p(radius_mm);
    let r2 = r.mul(r);
    let w2lo = (w_min * w_min).next_down();
    let denom = (w2lo * radius_mm).next_down();
    if !denom.is_finite() || denom <= 0. || radius_mm <= MAX_GAP_MM {
        return Err(invalid(edge.id));
    }
    // Exact geometric cover: consecutive span control rays have
    // consistently oriented cross products, no reversal and each end
    // lies <pi from its start. Three such spans returning to the same
    // pole have total winding exactly one (not two).
    let crossq = |a: [CircleI; 3], b: [CircleI; 3]| a[0].mul(b[1]).sub(a[1].mul(b[0]));
    let mut orientation = 0;
    let mut squared_bound = 0.0_f64;
    let mut plane_bound = 0.0_f64;
    let choose2 = [1., 2., 1.];
    for s in 0..3 {
        for (i, j) in [(0, 1), (0, 2), (1, 2)] {
            let c = crossq(q[2 * s + i], q[2 * s + j]);
            let sign = if c.lo > 0. {
                1
            } else if c.hi < 0. {
                -1
            } else {
                return Err(invalid(edge.id));
            };
            if orientation != 0 && orientation != sign {
                return Err(invalid(edge.id));
            }
            orientation = sign;
        }
        let h: [[CircleI; 3]; 3] =
            std::array::from_fn(|i| q[2 * s + i].map(|x| x.mul(CircleI::p(weights[2 * s + i]))));
        for p in h {
            plane_bound = plane_bound.max(p[2].abs());
        }
        // Degree-four Bernstein coefficients of Hx^2+Hy^2-r^2 W^2.
        // Instead of dividing by C(4,k)>=1, retain the numerator's
        // magnitude as a conservative coefficient magnitude.
        for k in 0..5usize {
            let mut coeff = CircleI::p(0.);
            for i in 0..3usize {
                if k < i || k - i > 2 {
                    continue;
                }
                let j = k - i;
                let wij = CircleI::p(weights[2 * s + i]).mul(CircleI::p(weights[2 * s + j]));
                let term = h[i][0]
                    .mul(h[j][0])
                    .add(h[i][1].mul(h[j][1]))
                    .sub(r2.mul(wij));
                coeff = coeff.add(term.mul(CircleI::p(choose2[i] * choose2[j])));
            }
            squared_bound = squared_bound.max(coeff.abs());
        }
    }
    // |rho-r|=|rho²-r²|/(rho+r)<= residual/(W_min² r).
    // Sum radial and plane errors; also bound original seam vertex
    // correspondence with the source chart start.
    let radial = (squared_bound / denom).next_up();
    if radial >= radius_mm {
        return Err(invalid(edge.id));
    }
    let off_plane = (plane_bound / w_min).next_up();
    let seam_gap = (0..3).fold(0.0_f64, |sum, k| {
        let delta = world[0][k]
            .add(CircleI::p(placement.origin[k]))
            .sub(CircleI::p(edge.start_pt[k]))
            .abs();
        (sum + delta).next_up()
    });
    let chart_l1 = ((2.0 * radial).next_up() + off_plane).next_up();
    let g = (reconstructed + (basis_l1 * chart_l1).next_up())
        .next_up()
        .max(seam_gap);
    if !g.is_finite() || g > MAX_GAP_MM {
        return Err(invalid(edge.id));
    }
    Ok(g)
}

fn validate_vertex_links(links: &BTreeMap<u64, Vec<(u64, u64)>>, id: u64) -> Result<(), StepError> {
    for pairs in links.values() {
        let mut graph: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        let mut seen_e = BTreeSet::new();
        for &(a, b) in pairs {
            if a == b || !seen_e.insert((a.min(b), a.max(b))) {
                return Err(invalid(id));
            }
            graph.entry(a).or_default().push(b);
            graph.entry(b).or_default().push(a);
        }
        if graph.len() < 3 || graph.values().any(|v| v.len() != 2) {
            return Err(invalid(id));
        }
        let mut visited = BTreeSet::new();
        let mut work = vec![*graph.first_key_value().ok_or(invalid(id))?.0];
        while let Some(v) = work.pop() {
            if visited.insert(v) {
                work.extend(graph[&v].iter().copied());
            }
        }
        if visited.len() != graph.len() {
            return Err(invalid(id));
        }
    }
    Ok(())
}

fn admit_convex_planar(
    solid_id: u64,
    shell_id: u64,
    scale: f64,
    faces: &[ParsedFace],
    edges: &BTreeMap<u64, ParsedEdge>,
) -> Result<ExternalAnalyticSolid, StepError> {
    if faces.len() < 4 {
        return Err(invalid(shell_id));
    }
    let mut max_gap = 0.0_f64;
    let mut validated_pcurves = 0usize;
    let mut vertices: BTreeMap<u64, Point> = BTreeMap::new();
    let mut links: BTreeMap<u64, Vec<(u64, u64)>> = BTreeMap::new();
    let mut edge_uses: BTreeMap<u64, Vec<(usize, [u64; 2])>> = BTreeMap::new();
    let mut facets = Vec::with_capacity(faces.len());

    for (fi, f) in faces.iter().enumerate() {
        let ExternalAnalyticFaceSupport::Plane(plane) = f.support else {
            return Err(StepError::UnsupportedEntity(f.surface_id));
        };
        if !(3..=32).contains(&f.uses.len()) {
            return Err(StepError::UnsupportedEntity(f.id));
        }
        let mut seen_e = BTreeSet::new();
        let mut seen_v = BTreeSet::new();
        let mut v_ids = Vec::with_capacity(f.uses.len());
        let mut pts = Vec::with_capacity(f.uses.len());
        for u in &f.uses {
            if !seen_e.insert(u.edge_id) || !seen_v.insert(u.start_id) {
                return Err(invalid(f.id));
            }
            let e = &edges[&u.edge_id];
            if !matches!(e.curve, Curve3d::Line { .. }) || e.is_seam {
                return Err(StepError::UnsupportedEntity(e.id));
            }
            for pc in &e.pcurves {
                if pc.surface_id == f.surface_id {
                    let g = verify_planar_pcurve(pc, &plane, e, scale)?;
                    max_gap = max_gap.max(g);
                    validated_pcurves += 1;
                }
            }
            let pt = if u.forward { e.start_pt } else { e.end_pt };
            v_ids.push(u.start_id);
            pts.push(pt);
            vertices.insert(u.start_id, pt);
            let slot = edge_uses.entry(u.edge_id).or_default();
            if slot.len() >= 2 {
                return Err(invalid(shell_id));
            }
            slot.push((fi, [u.start_id, u.end_id]));
        }
        let n = plane.z.map(|c| if f.same_sense { c } else { -c });
        let count = pts.len();
        for i in 0..count {
            let j = (i + 1) % count;
            let d = sub(pts[j], pts[i]);
            let len = norm(d);
            if !len.is_finite() || len <= VERTEX_GUARD {
                return Err(invalid(f.id));
            }
            let p_dist = dot(sub(pts[i], plane.origin), plane.z).abs();
            if !p_dist.is_finite() || p_dist > MAX_GAP_MM {
                return Err(invalid(f.id));
            }
            max_gap = max_gap.max(p_dist);
            for (k, &pk) in pts.iter().enumerate() {
                if k != i && k != j {
                    let side = dot(cross(d, sub(pk, pts[i])), n) / len;
                    if !side.is_finite() || side <= MAX_GAP_MM {
                        return Err(invalid(f.id));
                    }
                }
            }
            links
                .entry(v_ids[i])
                .or_default()
                .push((v_ids[j], v_ids[(i + count - 1) % count]));
        }
        facets.push((f, plane, v_ids, pts, n));
    }

    // Manifold closed opposite-edge incidence & connected face graph.
    let mut adj: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for uses in edge_uses.values() {
        match uses.as_slice() {
            [(fa, [a0, a1]), (fb, [b0, b1])] if fa != fb && a0 == b1 && a1 == b0 => {
                adj.entry(*fa).or_default().push(*fb);
                adj.entry(*fb).or_default().push(*fa);
            }
            _ => return Err(invalid(shell_id)),
        }
    }
    let mut seen_f = BTreeSet::new();
    let mut stack = vec![0usize];
    while let Some(fi) = stack.pop() {
        if seen_f.insert(fi) {
            if let Some(nbrs) = adj.get(&fi) {
                stack.extend(nbrs.iter().copied());
            }
        }
    }
    if seen_f.len() != faces.len() {
        return Err(invalid(shell_id));
    }
    validate_vertex_links(&links, shell_id)?;

    let vertex_count = vertices.len();
    let edge_count = edge_uses.len();
    let face_count = faces.len();
    let euler_characteristic = vertex_count as i64 - edge_count as i64 + face_count as i64;
    if euler_characteristic != 2 || vertex_count < 4 {
        return Err(invalid(shell_id));
    }
    let vert_list: Vec<(u64, Point)> = vertices.iter().map(|(&k, &p)| (k, p)).collect();
    let vert_index: BTreeMap<u64, usize> = vert_list
        .iter()
        .enumerate()
        .map(|(i, &(id, _))| (id, i))
        .collect();
    for (i, &(_, p)) in vert_list.iter().enumerate() {
        if vert_list[..i]
            .iter()
            .any(|&(_, q)| distance(p, q) <= VERTEX_GUARD)
        {
            return Err(invalid(shell_id));
        }
    }
    let mut mean = [0.0; 3];
    let mut bounds_mm = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    for &(_, p) in &vert_list {
        for k in 0..3 {
            mean[k] += p[k] / vertex_count as f64;
            bounds_mm[k][0] = bounds_mm[k][0].min(p[k]);
            bounds_mm[k][1] = bounds_mm[k][1].max(p[k]);
        }
    }

    let mut planes = Vec::with_capacity(face_count);
    let mut face_polygons = Vec::with_capacity(face_count);
    let mut out_faces = Vec::with_capacity(face_count);
    let mut volume = 0.0;
    let mut total_area = 0.0;
    let mut moment = [0.0; 3];

    for (f, plane, v_ids, pts, n) in facets {
        for (&vid, &q) in &vertices {
            if !v_ids.contains(&vid) {
                let d = dot(sub(q, pts[0]), n);
                if !d.is_finite() || d >= -MAX_GAP_MM {
                    return Err(invalid(f.id));
                }
            }
        }
        if dot(sub(mean, pts[0]), n) >= -MAX_GAP_MM {
            return Err(invalid(f.id));
        }
        planes.push((pts[0], n));
        face_polygons.push((
            plane,
            f.same_sense,
            v_ids.iter().map(|id| vert_index[id]).collect(),
        ));

        let a = sub(pts[0], mean);
        let mut face_area = 0.0;
        for pair in pts[1..].windows(2) {
            let b = sub(pair[0], mean);
            let c = sub(pair[1], mean);
            let tri_n = cross(sub(pair[0], pts[0]), sub(pair[1], pts[0]));
            let tri_area = 0.5 * dot(tri_n, n);
            let tet_vol = dot(a, cross(b, c)) / 6.0;
            if !tri_area.is_finite() || tri_area <= 0.0 || !tet_vol.is_finite() || tet_vol <= 0.0 {
                return Err(invalid(f.id));
            }
            face_area += tri_area;
            volume += tet_vol;
            for k in 0..3 {
                moment[k] += tet_vol * (mean[k] + pts[0][k] + pair[0][k] + pair[1][k]) * 0.25;
            }
        }
        total_area += face_area;
        out_faces.push(ExternalAnalyticFace {
            id: f.id,
            surface_id: f.surface_id,
            same_sense: f.same_sense,
            support: f.support,
            area_mm2: face_area,
        });
    }
    let centroid_mm = std::array::from_fn(|k| moment[k] / volume);
    Ok(ExternalAnalyticSolid {
        report: ExternalAnalyticReport {
            kind: ExternalAnalyticSolidKind::ConvexPlanar,
            solid_id,
            shell_id,
            length_scale_mm: scale,
            vertex_count,
            edge_count,
            face_count,
            euler_characteristic,
            volume_mm3: volume,
            area_mm2: total_area,
            centroid_mm,
            bounds_mm,
            max_boundary_gap_mm: max_gap,
            validated_pcurve_count: validated_pcurves,
        },
        faces: out_faces,
        geometry: SolidGeometry::ConvexPlanar {
            planes,
            vertices: vert_list.into_iter().map(|(_, p)| p).collect(),
            face_polygons,
        },
    })
}

fn check_angle_mod_tau(a: f64, b: f64) -> f64 {
    let mut d = (a - b).rem_euclid(TAU);
    if d > PI {
        d = TAU - d;
    }
    d
}

struct CapCircleInfo {
    z: f64,
    radius_mm: f64,
    edge_id: u64,
    ccw_around_plus_z: bool,
    start_pt: Point,
    max_gap: f64,
    pc_count: usize,
}

fn circle_cap_info(
    cap: &ParsedFace,
    axis_frame: &Placement,
    expected_radius_fn: impl Fn(f64) -> f64,
    edges: &BTreeMap<u64, ParsedEdge>,
    scale: f64,
) -> Result<CapCircleInfo, StepError> {
    let ExternalAnalyticFaceSupport::Plane(plane) = cap.support else {
        return Err(invalid(cap.id));
    };
    if cap.uses.len() != 1 {
        return Err(StepError::UnsupportedEntity(cap.id));
    }
    let u = &cap.uses[0];
    let e = &edges[&u.edge_id];
    let Curve3d::Circle {
        placement: c_place,
        radius_mm,
    } = e.curve
    else {
        return Err(StepError::UnsupportedEntity(e.id));
    };
    // Cap plane perpendicular to axis_frame.z.
    if dot(plane.z, axis_frame.z).abs() < 1.0 - ANGLE_TOL
        || dot(c_place.z, axis_frame.z).abs() < 1.0 - ANGLE_TOL
    {
        return Err(invalid(cap.id));
    }
    let c_local = to_local(axis_frame, c_place.origin);
    let r_off = c_local[0].hypot(c_local[1]);
    let z = c_local[2];
    let expected_r = expected_radius_fn(z);
    let plane_z_gap = dot(sub(c_place.origin, plane.origin), plane.z).abs();
    let r_gap = (radius_mm - expected_r).abs();
    // Circle centre, radius and both plane orientations must be within
    // the existing physical tolerance over the entire circumference.
    let mut max_gap = r_off
        + plane_z_gap
        + r_gap
        + aligned_normal_gap(c_place.z, axis_frame.z, radius_mm)
        + aligned_normal_gap(c_place.z, plane.z, radius_mm);
    if !max_gap.is_finite() || max_gap > MAX_GAP_MM || expected_r <= MAX_GAP_MM {
        return Err(invalid(cap.id));
    }
    // Validate planar pcurve on cap if present.
    let mut pc_count = 0usize;
    for pc in &e.pcurves {
        if pc.surface_id == cap.surface_id {
            max_gap = max_gap.max(verify_planar_pcurve(pc, &plane, e, scale)?);
            pc_count += 1;
        }
    }
    // Effective traversal direction around +axis_frame.z.
    let c_sign = if dot(c_place.z, axis_frame.z) > 0.0 {
        1.0
    } else {
        -1.0
    };
    let ccw_around_plus_z = (u.forward == e.same_sense) == (c_sign > 0.0);
    Ok(CapCircleInfo {
        z,
        radius_mm,
        edge_id: e.id,
        ccw_around_plus_z,
        start_pt: e.start_pt,
        max_gap,
        pc_count,
    })
}

fn axial_bounds(placement: &Placement, z0: f64, r0: f64, z1: f64, r1: f64) -> [[f64; 2]; 3] {
    let mut bounds = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    for (z, r) in [(z0, r0), (z1, r1)] {
        let center = [
            placement.origin[0] + z * placement.z[0],
            placement.origin[1] + z * placement.z[1],
            placement.origin[2] + z * placement.z[2],
        ];
        for k in 0..3 {
            let extent = r * (1.0 - placement.z[k] * placement.z[k]).max(0.0).sqrt();
            bounds[k][0] = bounds[k][0].min(center[k] - extent);
            bounds[k][1] = bounds[k][1].max(center[k] + extent);
        }
    }
    bounds
}

/// Whole horizontal UV ring over one complete period. In the admitted
/// OCCT external cone chart, v is axial distance, not slant distance.
/// A small angular slope in the pcurve cannot silently create a helix.
fn cap_periodic_pcurves(
    edge: &ParsedEdge,
    surface_id: u64,
    z: f64,
    scale: f64,
    slope: f64,
) -> Result<(usize, f64), StepError> {
    let mut n = 0;
    let mut gap = 0.0_f64;
    for pc in &edge.pcurves {
        if pc.surface_id != surface_id {
            continue;
        }
        let Pcurve2dGeom::Line { origin, dir } = pc.geom else {
            return Err(StepError::UnsupportedEntity(edge.id));
        };
        if dir[1].abs() > ANGLE_TOL || dir[0] == 0. {
            return Err(invalid(edge.id));
        }
        let g = ((origin[1] * scale - z).abs() + TAU * (dir[1] / dir[0]).abs() * scale)
            * 1.0_f64.hypot(slope);
        if !g.is_finite() || g > MAX_GAP_MM {
            return Err(invalid(edge.id));
        }
        gap = gap.max(g);
        n += 1;
    }
    Ok((n, gap))
}

/// Whole axial seam using the original line on each periodic chart. Its
/// angular error is bounded over both ends plus total linear drift;
/// multiply by the largest physical radius, including a pointed apex.
fn periodic_seam_pcurves(
    edge: &ParsedEdge,
    surface_id: u64,
    theta: f64,
    z0: f64,
    z1: f64,
    scale: f64,
    radius: f64,
) -> Result<(usize, f64), StepError> {
    let mut u_values = Vec::new();
    let mut gap = 0.0_f64;
    for pc in &edge.pcurves {
        if pc.surface_id != surface_id {
            continue;
        }
        let Pcurve2dGeom::Line { origin, dir } = pc.geom else {
            return Err(StepError::UnsupportedEntity(edge.id));
        };
        if dir[0].abs() > ANGLE_TOL || dir[1] == 0. {
            return Err(invalid(edge.id));
        }
        let u0 = origin[0] + (z0 / scale - origin[1]) * dir[0] / dir[1];
        let u1 = origin[0] + (z1 / scale - origin[1]) * dir[0] / dir[1];
        if !u0.is_finite() || !u1.is_finite() {
            return Err(invalid(edge.id));
        }
        let angle = check_angle_mod_tau(u0, theta);
        let drift = ((z1 - z0) / scale * dir[0] / dir[1]).abs();
        let g = radius * (angle + drift);
        if !g.is_finite() || angle > ANGLE_TOL || g > MAX_GAP_MM {
            return Err(invalid(edge.id));
        }
        gap = gap.max(g);
        u_values.push([u0, u1]);
    }
    if edge.is_seam {
        if u_values.len() != 2 {
            return Err(invalid(edge.id));
        }
        for k in 0..2 {
            let d = ((u_values[1][k] - u_values[0][k]).abs() - TAU).abs();
            if d > 1e-6 || radius * d > MAX_GAP_MM {
                return Err(invalid(edge.id));
            }
        }
    }
    Ok((u_values.len(), gap))
}

fn admit_cylinder(
    solid_id: u64,
    shell_id: u64,
    scale: f64,
    faces: &[ParsedFace],
    edges: &BTreeMap<u64, ParsedEdge>,
) -> Result<ExternalAnalyticSolid, StepError> {
    let cyl_face = faces
        .iter()
        .find(|f| matches!(f.support, ExternalAnalyticFaceSupport::Cylinder { .. }))
        .ok_or(invalid(shell_id))?;
    let ExternalAnalyticFaceSupport::Cylinder {
        placement,
        radius_mm,
    } = cyl_face.support
    else {
        return Err(invalid(cyl_face.id));
    };
    if !cyl_face.same_sense {
        return Err(invalid(cyl_face.id));
    }
    let caps: Vec<&ParsedFace> = faces
        .iter()
        .filter(|f| matches!(f.support, ExternalAnalyticFaceSupport::Plane(_)))
        .collect();
    if caps.len() != 2 {
        return Err(invalid(shell_id));
    }

    let c0 = circle_cap_info(caps[0], &placement, |_| radius_mm, edges, scale)?;
    let c1 = circle_cap_info(caps[1], &placement, |_| radius_mm, edges, scale)?;
    let ((bot_face, bot), (top_face, top)) = if c0.z < c1.z {
        ((caps[0], c0), (caps[1], c1))
    } else {
        ((caps[1], c1), (caps[0], c0))
    };
    let CapCircleInfo {
        z: z0,
        edge_id: e_bot_id,
        ccw_around_plus_z: bot_ccw,
        start_pt: p_bot,
        max_gap: g_bot,
        pc_count: pc_bot,
        ..
    } = bot;
    let CapCircleInfo {
        z: z1,
        edge_id: e_top_id,
        ccw_around_plus_z: top_ccw,
        start_pt: p_top,
        max_gap: g_top,
        pc_count: pc_top,
        ..
    } = top;
    let height = z1 - z0;
    if !height.is_finite() || height <= MAX_GAP_MM || e_bot_id == e_top_id {
        return Err(invalid(shell_id));
    }

    // Verify outward normals on caps and right-hand loop traversal.
    let cap_normal = |f: &ParsedFace| -> Result<Point, StepError> {
        let ExternalAnalyticFaceSupport::Plane(p) = f.support else {
            return Err(invalid(f.id));
        };
        Ok(p.z.map(|c| if f.same_sense { c } else { -c }))
    };
    if dot(cap_normal(bot_face)?, placement.z) > -1.0 + ANGLE_TOL
        || dot(cap_normal(top_face)?, placement.z) < 1.0 - ANGLE_TOL
        || bot_ccw
        || !top_ccw
    {
        return Err(invalid(shell_id));
    }

    // Lateral face must have 4 edges: e_bot, e_seam, e_top, e_seam (seam opposite).
    if cyl_face.uses.len() != 4 {
        return Err(StepError::UnsupportedEntity(cyl_face.id));
    }
    let mut seam_ids = Vec::new();
    let mut bot_use = None;
    let mut top_use = None;
    for u in &cyl_face.uses {
        if u.edge_id == e_bot_id {
            bot_use = Some(u.forward);
        } else if u.edge_id == e_top_id {
            top_use = Some(u.forward);
        } else {
            seam_ids.push((u.edge_id, u.forward));
        }
    }
    if seam_ids.len() != 2
        || seam_ids[0].0 != seam_ids[1].0
        || seam_ids[0].1 == seam_ids[1].1
        || bot_use != Some(!bot_face.uses[0].forward)
        || top_use != Some(!top_face.uses[0].forward)
    {
        return Err(invalid(cyl_face.id));
    }

    let seam_edge = &edges[&seam_ids[0].0];
    if !matches!(seam_edge.curve, Curve3d::Line { .. }) {
        return Err(StepError::UnsupportedEntity(seam_edge.id));
    }
    let lb = to_local(&placement, p_bot);
    let lt = to_local(&placement, p_top);
    let theta_b = lb[1].atan2(lb[0]);
    let theta_t = lt[1].atan2(lt[0]);
    if check_angle_mod_tau(theta_b, theta_t) > ANGLE_TOL {
        return Err(invalid(seam_edge.id));
    }
    let mut max_gap = g_bot.max(g_top);
    let mut validated_pcurves = pc_bot + pc_top;

    for (ce_id, z) in [(e_bot_id, z0), (e_top_id, z1)] {
        let (n, g) = cap_periodic_pcurves(&edges[&ce_id], cyl_face.surface_id, z, scale, 0.)?;
        validated_pcurves += n;
        max_gap = max_gap.max(g);
    }
    let (n, g) = periodic_seam_pcurves(
        seam_edge,
        cyl_face.surface_id,
        theta_b,
        z0,
        z1,
        scale,
        radius_mm,
    )?;
    validated_pcurves += n;
    max_gap = max_gap.max(g);

    let volume_mm3 = PI * radius_mm * radius_mm * height;
    let cap_area = PI * radius_mm * radius_mm;
    let lat_area = TAU * radius_mm * height;
    let area_mm2 = 2.0 * cap_area + lat_area;
    let centroid_mm = placement.transform([0.0, 0.0, 0.5 * (z0 + z1)])?;
    let bounds_mm = axial_bounds(&placement, z0, radius_mm, z1, radius_mm);

    let out_faces = faces
        .iter()
        .map(|f| ExternalAnalyticFace {
            id: f.id,
            surface_id: f.surface_id,
            same_sense: f.same_sense,
            support: f.support,
            area_mm2: if f.id == cyl_face.id {
                lat_area
            } else {
                cap_area
            },
        })
        .collect();

    Ok(ExternalAnalyticSolid {
        report: ExternalAnalyticReport {
            kind: ExternalAnalyticSolidKind::Cylinder,
            solid_id,
            shell_id,
            length_scale_mm: scale,
            vertex_count: 2,
            edge_count: 3,
            face_count: 3,
            euler_characteristic: 2,
            volume_mm3,
            area_mm2,
            centroid_mm,
            bounds_mm,
            max_boundary_gap_mm: max_gap,
            validated_pcurve_count: validated_pcurves,
        },
        faces: out_faces,
        geometry: SolidGeometry::Cylinder {
            placement,
            radius_mm,
            z0_mm: z0,
            z1_mm: z1,
        },
    })
}

fn admit_cone(
    solid_id: u64,
    shell_id: u64,
    scale: f64,
    faces: &[ParsedFace],
    edges: &BTreeMap<u64, ParsedEdge>,
) -> Result<ExternalAnalyticSolid, StepError> {
    let cone_face = faces
        .iter()
        .find(|f| matches!(f.support, ExternalAnalyticFaceSupport::Cone { .. }))
        .ok_or(invalid(shell_id))?;
    let ExternalAnalyticFaceSupport::Cone {
        placement,
        radius_mm: r0,
        semi_angle_rad: alpha,
    } = cone_face.support
    else {
        return Err(invalid(cone_face.id));
    };
    if !cone_face.same_sense {
        return Err(invalid(cone_face.id));
    }
    let slope = alpha.tan();
    let r_at = |z: f64| r0 + z * slope;
    let caps: Vec<&ParsedFace> = faces
        .iter()
        .filter(|f| matches!(f.support, ExternalAnalyticFaceSupport::Plane(_)))
        .collect();

    let cap_normal = |f: &ParsedFace| -> Result<Point, StepError> {
        let ExternalAnalyticFaceSupport::Plane(p) = f.support else {
            return Err(invalid(f.id));
        };
        Ok(p.z.map(|c| if f.same_sense { c } else { -c }))
    };

    if caps.len() == 2 {
        // Frustum
        let c0 = circle_cap_info(caps[0], &placement, r_at, edges, scale)?;
        let c1 = circle_cap_info(caps[1], &placement, r_at, edges, scale)?;
        let ((bot_face, bot), (top_face, top)) = if c0.z < c1.z {
            ((caps[0], c0), (caps[1], c1))
        } else {
            ((caps[1], c1), (caps[0], c0))
        };
        let CapCircleInfo {
            z: z0,
            radius_mm: r1,
            edge_id: e_bot_id,
            ccw_around_plus_z: bot_ccw,
            start_pt: p_bot,
            max_gap: g_bot,
            pc_count: pc_bot,
        } = bot;
        let CapCircleInfo {
            z: z1,
            radius_mm: r2,
            edge_id: e_top_id,
            ccw_around_plus_z: top_ccw,
            start_pt: p_top,
            max_gap: g_top,
            pc_count: pc_top,
        } = top;
        let height = z1 - z0;
        if !height.is_finite() || height <= MAX_GAP_MM || e_bot_id == e_top_id {
            return Err(invalid(shell_id));
        }
        if dot(cap_normal(bot_face)?, placement.z) > -1.0 + ANGLE_TOL
            || dot(cap_normal(top_face)?, placement.z) < 1.0 - ANGLE_TOL
            || bot_ccw
            || !top_ccw
        {
            return Err(invalid(shell_id));
        }
        if cone_face.uses.len() != 4 {
            return Err(StepError::UnsupportedEntity(cone_face.id));
        }
        let mut seam_ids = Vec::new();
        let mut bot_use = None;
        let mut top_use = None;
        for u in &cone_face.uses {
            if u.edge_id == e_bot_id {
                bot_use = Some(u.forward);
            } else if u.edge_id == e_top_id {
                top_use = Some(u.forward);
            } else {
                seam_ids.push((u.edge_id, u.forward));
            }
        }
        if seam_ids.len() != 2
            || seam_ids[0].0 != seam_ids[1].0
            || seam_ids[0].1 == seam_ids[1].1
            || bot_use != Some(!bot_face.uses[0].forward)
            || top_use != Some(!top_face.uses[0].forward)
        {
            return Err(invalid(cone_face.id));
        }
        let seam_edge = &edges[&seam_ids[0].0];
        if !matches!(seam_edge.curve, Curve3d::Line { .. }) {
            return Err(StepError::UnsupportedEntity(seam_edge.id));
        }
        let lb = to_local(&placement, p_bot);
        let lt = to_local(&placement, p_top);
        let theta_b = lb[1].atan2(lb[0]);
        let theta_t = lt[1].atan2(lt[0]);
        if check_angle_mod_tau(theta_b, theta_t) > ANGLE_TOL {
            return Err(invalid(seam_edge.id));
        }
        let mut validated_pcurves = pc_bot + pc_top;
        let mut max_gap = g_bot.max(g_top);
        for (ce_id, z) in [(e_bot_id, z0), (e_top_id, z1)] {
            let (n, g) =
                cap_periodic_pcurves(&edges[&ce_id], cone_face.surface_id, z, scale, slope)?;
            validated_pcurves += n;
            max_gap = max_gap.max(g);
        }
        let (n, g) = periodic_seam_pcurves(
            seam_edge,
            cone_face.surface_id,
            theta_b,
            z0,
            z1,
            scale,
            r1.max(r2),
        )?;
        validated_pcurves += n;
        max_gap = max_gap.max(g);

        let slant = height.hypot(r2 - r1);
        let denom = r1 * r1 + r1 * r2 + r2 * r2;
        let volume_mm3 = (PI * height / 3.0) * denom;
        let a_bot = PI * r1 * r1;
        let a_top = PI * r2 * r2;
        let a_lat = PI * (r1 + r2) * slant;
        let cz = z0 + height * (r1 * r1 + 2.0 * r1 * r2 + 3.0 * r2 * r2) / (4.0 * denom);
        let centroid_mm = placement.transform([0.0, 0.0, cz])?;
        let bounds_mm = axial_bounds(&placement, z0, r1, z1, r2);
        let out_faces = faces
            .iter()
            .map(|f| ExternalAnalyticFace {
                id: f.id,
                surface_id: f.surface_id,
                same_sense: f.same_sense,
                support: f.support,
                area_mm2: if f.id == cone_face.id {
                    a_lat
                } else if f.id == bot_face.id {
                    a_bot
                } else {
                    a_top
                },
            })
            .collect();
        Ok(ExternalAnalyticSolid {
            report: ExternalAnalyticReport {
                kind: ExternalAnalyticSolidKind::ConeFrustum,
                solid_id,
                shell_id,
                length_scale_mm: scale,
                vertex_count: 2,
                edge_count: 3,
                face_count: 3,
                euler_characteristic: 2,
                volume_mm3,
                area_mm2: a_bot + a_top + a_lat,
                centroid_mm,
                bounds_mm,
                max_boundary_gap_mm: max_gap,
                validated_pcurve_count: validated_pcurves,
            },
            faces: out_faces,
            geometry: SolidGeometry::ConeFrustum {
                placement,
                radius0_mm: r0,
                semi_angle_rad: alpha,
                z0_mm: z0,
                z1_mm: z1,
            },
        })
    } else {
        // Pointed apex cone (2 faces: 1 cone + 1 base cap)
        let base_face = caps[0];
        let CapCircleInfo {
            z: z_base,
            radius_mm: r_base,
            edge_id: e_base_id,
            ccw_around_plus_z: base_ccw,
            start_pt: p_base,
            max_gap: g_base,
            pc_count: pc_base,
        } = circle_cap_info(base_face, &placement, r_at, edges, scale)?;
        let z_apex = -r0 / slope;
        let height = (z_base - z_apex).abs();
        if !height.is_finite() || height <= MAX_GAP_MM {
            return Err(invalid(shell_id));
        }
        let expected_sign = (z_base - z_apex).signum();
        if dot(cap_normal(base_face)?, placement.z) * expected_sign < 1.0 - ANGLE_TOL
            || (expected_sign > 0.0) != base_ccw
        {
            return Err(invalid(shell_id));
        }
        if cone_face.uses.len() != 3 {
            return Err(StepError::UnsupportedEntity(cone_face.id));
        }
        let mut seam_ids = Vec::new();
        let mut base_use = None;
        for u in &cone_face.uses {
            if u.edge_id == e_base_id {
                base_use = Some(u.forward);
            } else {
                seam_ids.push((u.edge_id, u.forward));
            }
        }
        if seam_ids.len() != 2
            || seam_ids[0].0 != seam_ids[1].0
            || seam_ids[0].1 == seam_ids[1].1
            || base_use != Some(!base_face.uses[0].forward)
        {
            return Err(invalid(cone_face.id));
        }
        let seam_edge = &edges[&seam_ids[0].0];
        if !matches!(seam_edge.curve, Curve3d::Line { .. }) {
            return Err(StepError::UnsupportedEntity(seam_edge.id));
        }
        let apex_expected = placement.transform([0.0, 0.0, z_apex])?;
        let d_start_apex = distance(seam_edge.start_pt, apex_expected);
        let d_end_apex = distance(seam_edge.end_pt, apex_expected);
        let d_start_base = distance(seam_edge.start_pt, p_base);
        let d_end_base = distance(seam_edge.end_pt, p_base);
        let apex_gap = if d_start_apex <= MAX_GAP_MM && d_end_base <= MAX_GAP_MM {
            d_start_apex.max(d_end_base)
        } else if d_end_apex <= MAX_GAP_MM && d_start_base <= MAX_GAP_MM {
            d_end_apex.max(d_start_base)
        } else {
            return Err(invalid(seam_edge.id));
        };

        let base_local = to_local(&placement, p_base);
        let theta = base_local[1].atan2(base_local[0]);
        let (nc, gc) = cap_periodic_pcurves(
            &edges[&e_base_id],
            cone_face.surface_id,
            z_base,
            scale,
            slope,
        )?;
        let (ns, gs) = periodic_seam_pcurves(
            seam_edge,
            cone_face.surface_id,
            theta,
            z_apex,
            z_base,
            scale,
            r_base,
        )?;
        let validated_pcurves = pc_base + nc + ns;
        let max_gap = g_base.max(apex_gap).max(gc).max(gs);
        let slant = height.hypot(r_base);
        let volume_mm3 = (PI / 3.0) * r_base * r_base * height;
        let a_base = PI * r_base * r_base;
        let a_lat = PI * r_base * slant;
        let cz = z_base + 0.25 * (z_apex - z_base);
        let centroid_mm = placement.transform([0.0, 0.0, cz])?;
        let bounds_mm = axial_bounds(&placement, z_apex, 0.0, z_base, r_base);
        let out_faces = faces
            .iter()
            .map(|f| ExternalAnalyticFace {
                id: f.id,
                surface_id: f.surface_id,
                same_sense: f.same_sense,
                support: f.support,
                area_mm2: if f.id == cone_face.id { a_lat } else { a_base },
            })
            .collect();
        Ok(ExternalAnalyticSolid {
            report: ExternalAnalyticReport {
                kind: ExternalAnalyticSolidKind::PointedCone,
                solid_id,
                shell_id,
                length_scale_mm: scale,
                vertex_count: 2,
                edge_count: 2,
                face_count: 2,
                euler_characteristic: 2,
                volume_mm3,
                area_mm2: a_base + a_lat,
                centroid_mm,
                bounds_mm,
                max_boundary_gap_mm: max_gap,
                validated_pcurve_count: validated_pcurves,
            },
            faces: out_faces,
            geometry: SolidGeometry::PointedCone {
                placement,
                radius0_mm: r0,
                semi_angle_rad: alpha,
                z_apex_mm: z_apex,
                z_base_mm: z_base,
            },
        })
    }
}

fn pt_seg_dist_2d(p: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    let ab = [b[0] - a[0], b[1] - a[1]];
    let len2 = ab[0] * ab[0] + ab[1] * ab[1];
    if len2 <= 0.0 {
        return (p[0] - a[0]).hypot(p[1] - a[1]);
    }
    let t = (((p[0] - a[0]) * ab[0] + (p[1] - a[1]) * ab[1]) / len2).clamp(0.0, 1.0);
    let q = [a[0] + t * ab[0], a[1] + t * ab[1]];
    (p[0] - q[0]).hypot(p[1] - q[1])
}

fn orient_2d(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

fn seg_dist_2d(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> f64 {
    let o1 = orient_2d(a, b, c);
    let o2 = orient_2d(a, b, d);
    let o3 = orient_2d(c, d, a);
    let o4 = orient_2d(c, d, b);
    if ((o1 > 0.0 && o2 < 0.0) || (o1 < 0.0 && o2 > 0.0))
        && ((o3 > 0.0 && o4 < 0.0) || (o3 < 0.0 && o4 > 0.0))
    {
        return 0.0;
    }
    pt_seg_dist_2d(a, c, d)
        .min(pt_seg_dist_2d(b, c, d))
        .min(pt_seg_dist_2d(c, a, b))
        .min(pt_seg_dist_2d(d, a, b))
}

fn ring_area_2d(pts: &[[f64; 2]]) -> f64 {
    let n = pts.len();
    let mut sum = 0.0;
    for i in 0..n {
        let a = pts[i];
        let b = pts[(i + 1) % n];
        sum += a[0] * b[1] - b[0] * a[1];
    }
    0.5 * sum
}

fn point_in_ring_strict_2d(p: [f64; 2], pts: &[[f64; 2]]) -> bool {
    let n = pts.len();
    let mut inside = false;
    for i in 0..n {
        let a = pts[i];
        let b = pts[(i + 1) % n];
        if (a[1] > p[1]) != (b[1] > p[1]) {
            let x_cross = a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
            if p[0] < x_cross {
                inside = !inside;
            }
        }
    }
    inside
}

fn point_on_ring_boundary_2d(p: [f64; 2], pts: &[[f64; 2]], tol: f64) -> bool {
    let n = pts.len();
    for i in 0..n {
        if pt_seg_dist_2d(p, pts[i], pts[(i + 1) % n]) <= tol {
            return true;
        }
    }
    false
}

fn validate_simple_ring_2d(pts: &[[f64; 2]]) -> bool {
    let n = pts.len();
    if n < 3 {
        return false;
    }
    for i in 0..n {
        let a = pts[i];
        let b = pts[(i + 1) % n];
        let len = (b[0] - a[0]).hypot(b[1] - a[1]);
        if !len.is_finite() || len <= VERTEX_GUARD {
            return false;
        }
        // Reject 180-degree collinear foldbacks on adjacent edges.
        let prev = pts[(i + n - 1) % n];
        let d_prev = [a[0] - prev[0], a[1] - prev[1]];
        let d_next = [b[0] - a[0], b[1] - a[1]];
        let lp = d_prev[0].hypot(d_prev[1]);
        let ln = len;
        let cos_a = (d_prev[0] * d_next[0] + d_prev[1] * d_next[1]) / (lp * ln);
        if !cos_a.is_finite() || cos_a <= -1.0 + ANGLE_TOL {
            return false;
        }
        for j in (i + 2)..n {
            if i == 0 && j == n - 1 {
                continue;
            }
            if seg_dist_2d(a, b, pts[j], pts[(j + 1) % n]) <= MAX_GAP_MM {
                return false;
            }
        }
    }
    true
}

fn green_moments_2d(pts: &[[f64; 2]]) -> [f64; 6] {
    let n = pts.len();
    let (mut m1, mut mu, mut mv, mut muu, mut muv, mut mvv) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    for i in 0..n {
        let [u0, v0] = pts[i];
        let [u1, v1] = pts[(i + 1) % n];
        let c = u0 * v1 - u1 * v0;
        m1 += 0.5 * c;
        mu += (u0 + u1) * c / 6.0;
        mv += (v0 + v1) * c / 6.0;
        muu += (u0 * u0 + u0 * u1 + u1 * u1) * c / 12.0;
        muv += (u0 * v1 + 2.0 * u0 * v0 + 2.0 * u1 * v1 + u1 * v0) * c / 24.0;
        mvv += (v0 * v0 + v0 * v1 + v1 * v1) * c / 12.0;
    }
    [m1, mu, mv, muu, muv, mvv]
}

fn classify_planar_countersunk_prism(
    frame: &Placement,
    height_mm: f64,
    outer_2d: &[[f64; 2]],
    holes: &[CountersunkThroughHole],
    p: Point,
) -> Result<ExternalSolidLocation, StepError> {
    let l = to_local(frame, p);
    if !l.iter().all(|x| x.is_finite()) {
        return Err(Error::Singular.into());
    }
    if l[2] < -MAX_GAP_MM || l[2] > height_mm + MAX_GAP_MM {
        return Ok(ExternalSolidLocation::Outside);
    }
    let q = [l[0], l[1]];
    let on_outer_edge = point_on_ring_boundary_2d(q, outer_2d, MAX_GAP_MM);
    let in_outer = on_outer_edge || point_in_ring_strict_2d(q, outer_2d);
    if !in_outer {
        return Ok(ExternalSolidLocation::Outside);
    }
    let mut on_cavity = false;
    for h in holes {
        let r = (q[0] - h.center_2d[0]).hypot(q[1] - h.center_2d[1]);
        if r < h.r_pilot_mm - MAX_GAP_MM {
            return Ok(ExternalSolidLocation::Outside);
        }
        let z_step = if h.from_top {
            height_mm - h.cs_depth_mm
        } else {
            h.cs_depth_mm
        };
        let tan_a = h.semi_angle_rad.tan();
        let cos_a = h.semi_angle_rad.cos();
        if h.from_top {
            if l[2] >= z_step - MAX_GAP_MM {
                let r_cone = h.r_pilot_mm + (l[2] - z_step).max(0.0) * tan_a;
                let d_cone = (r - r_cone) * cos_a;
                if l[2] > z_step + MAX_GAP_MM && d_cone < -MAX_GAP_MM {
                    return Ok(ExternalSolidLocation::Outside);
                }
                if d_cone.abs() <= MAX_GAP_MM {
                    on_cavity = true;
                }
            }
            if (r - h.r_pilot_mm).abs() <= MAX_GAP_MM && l[2] <= z_step + MAX_GAP_MM {
                on_cavity = true;
            }
        } else {
            if l[2] <= z_step + MAX_GAP_MM {
                let r_cone = h.r_pilot_mm + (z_step - l[2]).max(0.0) * tan_a;
                let d_cone = (r - r_cone) * cos_a;
                if l[2] < z_step - MAX_GAP_MM && d_cone < -MAX_GAP_MM {
                    return Ok(ExternalSolidLocation::Outside);
                }
                if d_cone.abs() <= MAX_GAP_MM {
                    on_cavity = true;
                }
            }
            if (r - h.r_pilot_mm).abs() <= MAX_GAP_MM && l[2] >= z_step - MAX_GAP_MM {
                on_cavity = true;
            }
        }
    }
    let on_cap = l[2].abs() <= MAX_GAP_MM || (l[2] - height_mm).abs() <= MAX_GAP_MM;
    if on_cap || on_outer_edge || on_cavity {
        Ok(ExternalSolidLocation::Boundary)
    } else {
        Ok(ExternalSolidLocation::Inside)
    }
}

fn admit_planar_countersunk_prism(
    solid_id: u64,
    shell_id: u64,
    scale: f64,
    faces: &[ParsedFace],
    edges: &BTreeMap<u64, ParsedEdge>,
) -> Result<ExternalAnalyticSolid, StepError> {
    let cyl_faces: Vec<&ParsedFace> = faces
        .iter()
        .filter(|f| matches!(f.support, ExternalAnalyticFaceSupport::Cylinder { .. }))
        .collect();
    let cone_faces: Vec<&ParsedFace> = faces
        .iter()
        .filter(|f| matches!(f.support, ExternalAnalyticFaceSupport::Cone { .. }))
        .collect();
    let plane_faces: Vec<&ParsedFace> = faces
        .iter()
        .filter(|f| matches!(f.support, ExternalAnalyticFaceSupport::Plane(_)))
        .collect();
    let h_count = cone_faces.len();
    if h_count == 0 || h_count > 16 || cyl_faces.len() != h_count || plane_faces.len() < 5 {
        return Err(StepError::UnsupportedEntity(solid_id));
    }

    // All cylindrical and conical walls must be internal (same_sense == false) and parallel to one axis.
    let ExternalAnalyticFaceSupport::Cylinder {
        placement: ref_cyl_pl,
        ..
    } = cyl_faces[0].support
    else {
        return Err(invalid(cyl_faces[0].id));
    };
    let axis_ref = ref_cyl_pl.z;
    for &cf in &cyl_faces {
        let ExternalAnalyticFaceSupport::Cylinder { placement, .. } = cf.support else {
            return Err(invalid(cf.id));
        };
        if cf.same_sense || dot(placement.z, axis_ref).abs() < 1.0 - ANGLE_TOL {
            return Err(invalid(cf.id));
        }
    }
    for &kf in &cone_faces {
        let ExternalAnalyticFaceSupport::Cone {
            placement,
            semi_angle_rad,
            ..
        } = kf.support
        else {
            return Err(invalid(kf.id));
        };
        if kf.same_sense
            || dot(placement.z, axis_ref).abs() < 1.0 - ANGLE_TOL
            || !semi_angle_rad.is_finite()
            || semi_angle_rad <= ANGLE_TOL
            || semi_angle_rad >= FRAC_PI_2 - ANGLE_TOL
        {
            return Err(invalid(kf.id));
        }
    }

    let plane_info = |f: &ParsedFace| -> Result<(Placement, Point), StepError> {
        let ExternalAnalyticFaceSupport::Plane(p) = f.support else {
            return Err(invalid(f.id));
        };
        let n = p.z.map(|c| if f.same_sense { c } else { -c });
        Ok((p, n))
    };

    let mut cap_faces = Vec::new();
    let mut wall_faces = Vec::new();
    for &pf in &plane_faces {
        let (_, n) = plane_info(pf)?;
        let ad = dot(n, axis_ref).abs();
        if ad >= 1.0 - ANGLE_TOL && pf.loops.len() == 1 + h_count {
            cap_faces.push(pf);
        } else if ad <= ANGLE_TOL && pf.loops.len() == 1 {
            wall_faces.push(pf);
        } else {
            return Err(invalid(pf.id));
        }
    }
    if cap_faces.len() != 2 || wall_faces.len() < 3 {
        return Err(invalid(shell_id));
    }

    let (pa, na) = plane_info(cap_faces[0])?;
    let (pb, nb) = plane_info(cap_faces[1])?;
    if dot(na, nb) > -1.0 + ANGLE_TOL {
        return Err(invalid(shell_id));
    }
    let sep = dot(sub(pa.origin, pb.origin), na);
    let ((bot_face, bot_plane, _bot_n), (top_face, top_plane, top_n), height_mm) =
        if sep > MAX_GAP_MM {
            ((cap_faces[1], pb, nb), (cap_faces[0], pa, na), sep)
        } else if -sep > MAX_GAP_MM {
            ((cap_faces[0], pa, na), (cap_faces[1], pb, nb), -sep)
        } else {
            return Err(invalid(shell_id));
        };

    // Canonical right-handed prism frame: origin on bottom cap, z = outward normal of top cap.
    let frame = Placement {
        origin: bot_plane.origin,
        x: bot_plane.x,
        y: cross(top_n, bot_plane.x),
        z: top_n,
    };

    let frame_gap = source_frame_gap(&frame, edges);
    if !frame_gap.is_finite() || frame_gap > MAX_GAP_MM {
        return Err(invalid(shell_id));
    }
    let mut max_gap = 0.0_f64;
    let mut validated_pcurves = 0usize;
    let mut vertices: BTreeMap<u64, Point> = BTreeMap::new();
    let mut outer_edge_uses: BTreeMap<u64, Vec<(usize, [u64; 2])>> = BTreeMap::new();
    let mut outer_links: BTreeMap<u64, Vec<(u64, u64)>> = BTreeMap::new();

    #[derive(Clone, Copy)]
    struct CapHoleInfo {
        forward: bool,
        radius_mm: f64,
    }
    struct CapParsed {
        outer_v_ids: Vec<u64>,
        outer_e_ids: Vec<u64>,
        outer_2d_ccw_plus_z: Vec<[f64; 2]>,
        outer_area: f64,
        hole_edges: BTreeMap<u64, CapHoleInfo>,
    }

    let mut parse_cap = |cap: &ParsedFace,
                         cap_plane: &Placement,
                         cap_idx: usize,
                         expected_z: f64,
                         is_top: bool|
     -> Result<CapParsed, StepError> {
        let mut outer_loop: Option<&Vec<OrientedUse>> = None;
        let mut hole_edges = BTreeMap::new();
        let mut seen_e = BTreeSet::new();
        let mut seen_v = BTreeSet::new();

        for (is_outer_tag, l_uses) in &cap.loops {
            if l_uses.len() == 1 && !*is_outer_tag {
                let u = &l_uses[0];
                if !seen_e.insert(u.edge_id) {
                    return Err(invalid(cap.id));
                }
                let e = &edges[&u.edge_id];
                let Curve3d::Circle {
                    placement: cp,
                    radius_mm,
                } = e.curve
                else {
                    return Err(StepError::UnsupportedEntity(e.id));
                };
                if e.start_id != e.end_id || e.is_seam {
                    return Err(invalid(e.id));
                }
                let axis_dot = dot(cp.z, frame.z);
                if axis_dot.abs() < 1.0 - ANGLE_TOL {
                    return Err(invalid(e.id));
                }
                let cl = to_local(&frame, cp.origin);
                let vl = to_local(&frame, e.start_pt);
                let z_err = (cl[2] - expected_z).abs();
                let v_err = (vl[2] - expected_z).abs();
                let tilt_err = aligned_normal_gap(cp.z, frame.z, radius_mm)
                    + aligned_normal_gap(cp.z, cap_plane.z, radius_mm);
                let physical_plane = source_circle_plane_gap(&cp, radius_mm, cap_plane);
                let cap_gap = (((z_err + v_err).next_up() + tilt_err).next_up() + physical_plane)
                    .next_up()
                    + e.max_gap;
                let cap_gap = cap_gap.next_up();
                if !cap_gap.is_finite() || cap_gap > MAX_GAP_MM {
                    return Err(invalid(e.id));
                }
                let mut chart_gap = 0.0_f64;
                for pc in &e.pcurves {
                    if pc.surface_id == cap.surface_id {
                        let g = verify_countersunk_cap_pcurve(pc, cap_plane, e, scale)?;
                        chart_gap = chart_gap.max(g);
                        validated_pcurves += 1;
                    }
                }
                let combined = (cap_gap + chart_gap).next_up();
                if combined > MAX_GAP_MM {
                    return Err(invalid(e.id));
                }
                max_gap = max_gap.max(combined);
                let eff_sign = axis_dot.signum()
                    * if e.same_sense { 1.0 } else { -1.0 }
                    * if u.forward { 1.0 } else { -1.0 };
                let ccw_plus_z = eff_sign > 0.0;
                if is_top && ccw_plus_z || !is_top && !ccw_plus_z {
                    return Err(invalid(cap.id));
                }
                hole_edges.insert(
                    u.edge_id,
                    CapHoleInfo {
                        forward: u.forward,
                        radius_mm,
                    },
                );
            } else if l_uses.len() >= 3 {
                if outer_loop.is_some() {
                    return Err(invalid(cap.id));
                }
                outer_loop = Some(l_uses);
            } else {
                return Err(invalid(cap.id));
            }
        }
        let Some(o_uses) = outer_loop else {
            return Err(invalid(cap.id));
        };
        if hole_edges.len() != h_count {
            return Err(invalid(cap.id));
        }

        let mut outer_v_ids = Vec::with_capacity(o_uses.len());
        let mut outer_e_ids = Vec::with_capacity(o_uses.len());
        let mut pts_frame = Vec::with_capacity(o_uses.len());
        for u in o_uses {
            if !seen_e.insert(u.edge_id) || !seen_v.insert(u.start_id) {
                return Err(invalid(cap.id));
            }
            let e = &edges[&u.edge_id];
            if !matches!(e.curve, Curve3d::Line { .. }) || e.is_seam {
                return Err(StepError::UnsupportedEntity(e.id));
            }
            let mut chart_gap = 0.0_f64;
            for pc in &e.pcurves {
                if pc.surface_id == cap.surface_id {
                    let g = verify_planar_pcurve(pc, cap_plane, e, scale)?;
                    chart_gap = chart_gap.max(g);
                    validated_pcurves += 1;
                }
            }
            let pt = if u.forward { e.start_pt } else { e.end_pt };
            let lf = to_local(&frame, pt);
            let z_err = (lf[2] - expected_z).abs();
            let source_plane = source_plane_gap(pt, cap_plane);
            let g =
                (((z_err + source_plane).next_up() + e.max_gap).next_up() + chart_gap).next_up();
            if !g.is_finite() || g > MAX_GAP_MM {
                return Err(invalid(cap.id));
            }
            max_gap = max_gap.max(g);
            vertices.insert(u.start_id, pt);
            outer_v_ids.push(u.start_id);
            outer_e_ids.push(u.edge_id);
            pts_frame.push([lf[0], lf[1]]);

            let slot = outer_edge_uses.entry(u.edge_id).or_default();
            if slot.len() >= 2 {
                return Err(invalid(shell_id));
            }
            slot.push((cap_idx, [u.start_id, u.end_id]));
        }
        if !validate_simple_ring_2d(&pts_frame) {
            return Err(invalid(cap.id));
        }
        let signed = ring_area_2d(&pts_frame);
        if is_top && signed <= MAX_GAP_MM * MAX_GAP_MM
            || !is_top && signed >= -MAX_GAP_MM * MAX_GAP_MM
        {
            return Err(invalid(cap.id));
        }
        let count = outer_v_ids.len();
        for i in 0..count {
            outer_links.entry(outer_v_ids[i]).or_default().push((
                outer_v_ids[(i + 1) % count],
                outer_v_ids[(i + count - 1) % count],
            ));
        }
        let mut ccw_pts = pts_frame;
        if !is_top {
            ccw_pts.reverse();
        }
        Ok(CapParsed {
            outer_v_ids,
            outer_e_ids,
            outer_2d_ccw_plus_z: ccw_pts,
            outer_area: signed.abs(),
            hole_edges,
        })
    };

    let bot_parsed = parse_cap(bot_face, &bot_plane, 0, 0.0, false)?;
    let top_parsed = parse_cap(top_face, &top_plane, 1, height_mm, true)?;
    if bot_parsed.outer_v_ids.len() != top_parsed.outer_v_ids.len()
        || bot_parsed.outer_v_ids.len() != wall_faces.len()
    {
        return Err(invalid(shell_id));
    }
    if (bot_parsed.outer_area - top_parsed.outer_area).abs() > 1e-4 * bot_parsed.outer_area.max(1.0)
    {
        return Err(invalid(shell_id));
    }
    let outer_2d = top_parsed.outer_2d_ccw_plus_z.clone();

    // Validate all M planar side walls (4-edge straight quads perpendicular to frame.z).
    struct CheckedWall<'a> {
        f: &'a ParsedFace,
        plane: Placement,
        v_ids: Vec<u64>,
        e_ids: Vec<u64>,
        area_mm2: f64,
    }
    let mut checked_walls = Vec::with_capacity(wall_faces.len());
    for (wi, &wf) in wall_faces.iter().enumerate() {
        let ExternalAnalyticFaceSupport::Plane(wplane) = wf.support else {
            return Err(invalid(wf.id));
        };
        let wn = wplane.z.map(|c| if wf.same_sense { c } else { -c });
        if dot(wn, frame.z).abs() > ANGLE_TOL || wf.uses.len() != 4 {
            return Err(invalid(wf.id));
        }
        let u_ax = wplane.x;
        let v_ax = cross(wn, u_ax);
        let mut seen_e = BTreeSet::new();
        let mut seen_v = BTreeSet::new();
        let mut v_ids = Vec::with_capacity(4);
        let mut e_ids = Vec::with_capacity(4);
        let mut pts_2d = Vec::with_capacity(4);
        let mut vertical_count = 0;
        let mut bottom_count = 0;
        let mut top_count = 0;
        let cap_side = |id| match (
            bot_parsed.outer_v_ids.contains(&id),
            top_parsed.outer_v_ids.contains(&id),
        ) {
            (true, false) => Ok(false),
            (false, true) => Ok(true),
            _ => Err(invalid(wf.id)),
        };
        for u in &wf.uses {
            if !seen_e.insert(u.edge_id) || !seen_v.insert(u.start_id) {
                return Err(invalid(wf.id));
            }
            let e = &edges[&u.edge_id];
            if !matches!(e.curve, Curve3d::Line { .. }) || e.is_seam {
                return Err(StepError::UnsupportedEntity(e.id));
            }
            let mut chart_gap = 0.0_f64;
            for pc in &e.pcurves {
                if pc.surface_id == wf.surface_id {
                    let g = verify_planar_pcurve(pc, &wplane, e, scale)?;
                    chart_gap = chart_gap.max(g);
                    validated_pcurves += 1;
                }
            }
            let pt = if u.forward { e.start_pt } else { e.end_pt };
            let pd = ((source_plane_gap(pt, &wplane) + e.max_gap).next_up() + chart_gap).next_up();
            if !pd.is_finite() || pd > MAX_GAP_MM {
                return Err(invalid(wf.id));
            }
            max_gap = max_gap.max(pd);
            match (cap_side(u.start_id)?, cap_side(u.end_id)?) {
                (false, false) => bottom_count += 1,
                (true, true) => top_count += 1,
                _ => {
                    vertical_count += 1;
                    let g = (source_axis_gap(e.end_pt, e.start_pt, frame.z) + e.max_gap).next_up();
                    let combined = (pd + g).next_up();
                    if !combined.is_finite() || combined > MAX_GAP_MM {
                        return Err(invalid(e.id));
                    }
                    max_gap = max_gap.max(combined);
                }
            }
            vertices.insert(u.start_id, pt);
            v_ids.push(u.start_id);
            e_ids.push(u.edge_id);
            let rel = sub(pt, wplane.origin);
            pts_2d.push([dot(rel, u_ax), dot(rel, v_ax)]);

            let slot = outer_edge_uses.entry(u.edge_id).or_default();
            if slot.len() >= 2 {
                return Err(invalid(shell_id));
            }
            slot.push((2 + wi, [u.start_id, u.end_id]));
        }
        if (vertical_count, bottom_count, top_count) != (2, 1, 1)
            || !validate_simple_ring_2d(&pts_2d)
        {
            return Err(invalid(wf.id));
        }
        let area = ring_area_2d(&pts_2d);
        if !area.is_finite() || area <= MAX_GAP_MM * MAX_GAP_MM {
            return Err(invalid(wf.id));
        }
        for i in 0..4 {
            outer_links
                .entry(v_ids[i])
                .or_default()
                .push((v_ids[(i + 1) % 4], v_ids[(i + 3) % 4]));
        }
        checked_walls.push(CheckedWall {
            f: wf,
            plane: wplane,
            v_ids,
            e_ids,
            area_mm2: area,
        });
    }

    // Verify closed oriented manifold incidence on the outer prism shell.
    let mut adj: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for uses in outer_edge_uses.values() {
        match uses.as_slice() {
            [(fa, [a0, a1]), (fb, [b0, b1])] if fa != fb && a0 == b1 && a1 == b0 => {
                adj.entry(*fa).or_default().push(*fb);
                adj.entry(*fb).or_default().push(*fa);
            }
            _ => return Err(invalid(shell_id)),
        }
    }
    let mut seen_f = BTreeSet::new();
    let mut stack = vec![0usize];
    while let Some(fi) = stack.pop() {
        if seen_f.insert(fi) {
            if let Some(nbrs) = adj.get(&fi) {
                stack.extend(nbrs.iter().copied());
            }
        }
    }
    if seen_f.len() != 2 + wall_faces.len() {
        return Err(invalid(shell_id));
    }
    validate_vertex_links(&outer_links, shell_id)?;

    // Validate every pilot cylindrical face.
    struct CheckedCyl {
        face_id: u64,
        center_2d: [f64; 2],
        radius_mm: f64,
        z_lo: f64,
        z_hi: f64,
        bot_edge_id: u64,
        bot_use_fwd: bool,
        top_edge_id: u64,
        top_use_fwd: bool,
        seam_edge_id: u64,
        bot_vertex_id: u64,
        top_vertex_id: u64,
        seam_azimuth_rad: f64,
        lat_area: f64,
    }
    let mut checked_cyls = Vec::with_capacity(h_count);
    for &cf in &cyl_faces {
        let ExternalAnalyticFaceSupport::Cylinder {
            placement: cyl_pl,
            radius_mm: cyl_r,
        } = cf.support
        else {
            return Err(invalid(cf.id));
        };
        if cf.uses.len() != 4 {
            return Err(StepError::UnsupportedEntity(cf.id));
        }
        let mut circle_uses = Vec::new();
        let mut seam_uses = Vec::new();
        for u in &cf.uses {
            let e = &edges[&u.edge_id];
            match e.curve {
                Curve3d::Circle { .. } if !e.is_seam && e.start_id == e.end_id => {
                    circle_uses.push(u);
                }
                Curve3d::Line { .. } if e.is_seam => {
                    seam_uses.push((u.edge_id, u.forward));
                }
                _ => return Err(invalid(cf.id)),
            }
        }
        if circle_uses.len() != 2
            || circle_uses[0].edge_id == circle_uses[1].edge_id
            || seam_uses.len() != 2
            || seam_uses[0].0 != seam_uses[1].0
            || seam_uses[0].1 == seam_uses[1].1
        {
            return Err(invalid(cf.id));
        }
        let cyl_c_local = to_local(&frame, cyl_pl.origin);
        let cyl_center_2d = [cyl_c_local[0], cyl_c_local[1]];

        let mut c_ends = Vec::with_capacity(2);
        let mut band_end_gap = 0.0_f64;
        for u in circle_uses {
            let e = &edges[&u.edge_id];
            let Curve3d::Circle {
                placement: cp,
                radius_mm,
            } = e.curve
            else {
                return Err(invalid(e.id));
            };
            if dot(cp.z, frame.z).abs() < 1.0 - ANGLE_TOL {
                return Err(invalid(e.id));
            }
            let cl = to_local(&frame, cp.origin);
            let c_err = (cl[0] - cyl_center_2d[0]).hypot(cl[1] - cyl_center_2d[1]);
            let r_err = (radius_mm - cyl_r).abs();
            let c_tilt = aligned_normal_gap(cp.z, frame.z, radius_mm)
                + aligned_normal_gap(cp.z, cyl_pl.z, radius_mm);
            let actual_axis_gap = source_axis_gap(cp.origin, cyl_pl.origin, cyl_pl.z);
            let end_gap = ((((c_err + r_err).next_up() + c_tilt).next_up() + actual_axis_gap)
                .next_up()
                + e.max_gap)
                .next_up();
            if !end_gap.is_finite() || end_gap > MAX_GAP_MM {
                return Err(invalid(cf.id));
            }
            band_end_gap = band_end_gap.max(end_gap);
            c_ends.push((cl[2], u.edge_id, u.forward, e.start_id, e.start_pt));
        }
        if c_ends[0].0 > c_ends[1].0 {
            c_ends.swap(0, 1);
        }
        let (z_lo, eb_id, eb_fwd, vb_id, b_pt) = c_ends[0];
        let (z_hi, et_id, et_fwd, vt_id, t_pt) = c_ends[1];
        if z_hi - z_lo <= MAX_GAP_MM || z_lo < -MAX_GAP_MM || z_hi > height_mm + MAX_GAP_MM {
            return Err(invalid(cf.id));
        }
        let cyl_axis_tilt = aligned_normal_gap(cyl_pl.z, frame.z, (z_hi - z_lo).max(cyl_r));
        if !cyl_axis_tilt.is_finite() || cyl_axis_tilt > MAX_GAP_MM {
            return Err(invalid(cf.id));
        }

        let seam_edge = &edges[&seam_uses[0].0];
        let seam_connects = (seam_edge.start_id == vb_id && seam_edge.end_id == vt_id)
            || (seam_edge.start_id == vt_id && seam_edge.end_id == vb_id);
        if !seam_connects {
            return Err(invalid(seam_edge.id));
        }
        let lb_cyl = to_local(&cyl_pl, b_pt);
        let lt_cyl = to_local(&cyl_pl, t_pt);
        let th_b_cyl = lb_cyl[1].atan2(lb_cyl[0]);
        let th_t_cyl = lt_cyl[1].atan2(lt_cyl[0]);
        let az_d = check_angle_mod_tau(th_b_cyl, th_t_cyl);
        let az_gap = cyl_r * az_d;
        if az_d > ANGLE_TOL || !az_gap.is_finite() || az_gap > MAX_GAP_MM {
            return Err(invalid(seam_edge.id));
        }
        let mut band_chart_gap = 0.0_f64;
        for (ce_id, z_cyl_expected) in [(eb_id, lb_cyl[2]), (et_id, lt_cyl[2])] {
            let (n, g) =
                cap_periodic_pcurves(&edges[&ce_id], cf.surface_id, z_cyl_expected, scale, 0.0)?;
            validated_pcurves += n;
            band_chart_gap = band_chart_gap.max(g);
        }
        let (ns, gs) = periodic_seam_pcurves(
            seam_edge,
            cf.surface_id,
            th_b_cyl,
            lb_cyl[2],
            lt_cyl[2],
            scale,
            cyl_r,
        )?;
        validated_pcurves += ns;
        let whole_band_gap = [
            band_end_gap,
            cyl_axis_tilt,
            az_gap,
            seam_edge.max_gap,
            band_chart_gap.max(gs),
        ]
        .into_iter()
        .fold(0.0_f64, |sum, v| (sum + v).next_up());
        if !whole_band_gap.is_finite() || whole_band_gap > MAX_GAP_MM {
            return Err(invalid(cf.id));
        }
        max_gap = max_gap.max(whole_band_gap);
        let lb_frame = to_local(&frame, b_pt);
        let seam_az_frame = (lb_frame[1] - cyl_center_2d[1]).atan2(lb_frame[0] - cyl_center_2d[0]);
        checked_cyls.push(CheckedCyl {
            face_id: cf.id,
            center_2d: cyl_center_2d,
            radius_mm: cyl_r,
            z_lo,
            z_hi,
            bot_edge_id: eb_id,
            bot_use_fwd: eb_fwd,
            top_edge_id: et_id,
            top_use_fwd: et_fwd,
            seam_edge_id: seam_edge.id,
            bot_vertex_id: vb_id,
            top_vertex_id: vt_id,
            seam_azimuth_rad: seam_az_frame,
            lat_area: TAU * cyl_r * (z_hi - z_lo),
        });
    }

    // Validate every conical countersink frustum face (strictly nondegenerate, no apex).
    struct CheckedCone {
        face_id: u64,
        center_2d: [f64; 2],
        axis_dot_frame_z: f64,
        semi_angle_rad: f64,
        z_lo: f64,
        z_hi: f64,
        r_lo: f64,
        r_hi: f64,
        bot_edge_id: u64,
        bot_use_fwd: bool,
        top_edge_id: u64,
        top_use_fwd: bool,
        seam_edge_id: u64,
        bot_vertex_id: u64,
        top_vertex_id: u64,
        seam_azimuth_rad: f64,
        lat_area: f64,
    }
    let mut checked_cones = Vec::with_capacity(h_count);
    for &kf in &cone_faces {
        let ExternalAnalyticFaceSupport::Cone {
            placement: cone_pl,
            radius_mm: r0,
            semi_angle_rad: alpha,
        } = kf.support
        else {
            return Err(invalid(kf.id));
        };
        if kf.uses.len() != 4 {
            return Err(StepError::UnsupportedEntity(kf.id));
        }
        let mut circle_uses = Vec::new();
        let mut seam_uses = Vec::new();
        for u in &kf.uses {
            let e = &edges[&u.edge_id];
            match e.curve {
                Curve3d::Circle { .. } if !e.is_seam && e.start_id == e.end_id => {
                    circle_uses.push(u);
                }
                Curve3d::Line { .. } if e.is_seam => {
                    seam_uses.push((u.edge_id, u.forward));
                }
                _ => return Err(invalid(kf.id)),
            }
        }
        if circle_uses.len() != 2
            || circle_uses[0].edge_id == circle_uses[1].edge_id
            || seam_uses.len() != 2
            || seam_uses[0].0 != seam_uses[1].0
            || seam_uses[0].1 == seam_uses[1].1
        {
            return Err(invalid(kf.id));
        }
        let cone_c_local = to_local(&frame, cone_pl.origin);
        let cone_center_2d = [cone_c_local[0], cone_c_local[1]];
        let slope = alpha.tan();
        let slope_interval = source_cone_slope(alpha);
        if !slope_interval.lo.is_finite()
            || !slope_interval.hi.is_finite()
            || slope_interval.lo <= 0.
        {
            return Err(invalid(kf.id));
        }
        let cos_a = alpha.cos();

        let mut c_ends = Vec::with_capacity(2);
        let mut band_end_gap = 0.0_f64;
        for u in circle_uses {
            let e = &edges[&u.edge_id];
            let Curve3d::Circle {
                placement: cp,
                radius_mm,
            } = e.curve
            else {
                return Err(invalid(e.id));
            };
            if dot(cp.z, frame.z).abs() < 1.0 - ANGLE_TOL || radius_mm <= MAX_GAP_MM {
                return Err(invalid(e.id));
            }
            let cl_frame = to_local(&frame, cp.origin);
            let cl_cone = to_local(&cone_pl, cp.origin);
            let c_err = (cl_frame[0] - cone_center_2d[0]).hypot(cl_frame[1] - cone_center_2d[1]);
            let expected_r = r0 + cl_cone[2] * slope;
            let expected_interval = CircleI::p(r0).add(
                source_axis_parameter(cp.origin, cone_pl.origin, cone_pl.z).mul(slope_interval),
            );
            let r_err = (radius_mm - expected_r)
                .abs()
                .max(expected_interval.sub(CircleI::p(radius_mm)).abs());
            let c_tilt = aligned_normal_gap(cp.z, frame.z, radius_mm)
                + aligned_normal_gap(cp.z, cone_pl.z, radius_mm);
            let actual_axis_gap = source_axis_gap(cp.origin, cone_pl.origin, cone_pl.z);
            let slope_extent = (source_circle_normal_extent(&cp, radius_mm, cone_pl.z)
                * slope_interval.abs())
            .next_up();
            let end_gap = (((((c_err + r_err).next_up() + c_tilt).next_up() + actual_axis_gap)
                .next_up()
                + slope_extent)
                .next_up()
                + e.max_gap)
                .next_up();
            if !end_gap.is_finite()
                || expected_r <= MAX_GAP_MM
                || expected_interval.lo <= MAX_GAP_MM
                || end_gap > MAX_GAP_MM
            {
                return Err(invalid(kf.id));
            }
            band_end_gap = band_end_gap.max(end_gap);
            c_ends.push((
                cl_frame[2],
                radius_mm,
                u.edge_id,
                u.forward,
                e.start_id,
                e.start_pt,
            ));
        }
        if c_ends[0].0 > c_ends[1].0 {
            c_ends.swap(0, 1);
        }
        let (z_lo, r_lo, eb_id, eb_fwd, vb_id, b_pt) = c_ends[0];
        let (z_hi, r_hi, et_id, et_fwd, vt_id, t_pt) = c_ends[1];
        if z_hi - z_lo <= MAX_GAP_MM || z_lo < -MAX_GAP_MM || z_hi > height_mm + MAX_GAP_MM {
            return Err(invalid(kf.id));
        }
        let max_cone_r = r_lo.max(r_hi);
        let cone_axis_tilt = aligned_normal_gap(cone_pl.z, frame.z, (z_hi - z_lo).max(max_cone_r));
        if !cone_axis_tilt.is_finite() || cone_axis_tilt > MAX_GAP_MM {
            return Err(invalid(kf.id));
        }

        let seam_edge = &edges[&seam_uses[0].0];
        let seam_connects = (seam_edge.start_id == vb_id && seam_edge.end_id == vt_id)
            || (seam_edge.start_id == vt_id && seam_edge.end_id == vb_id);
        if !seam_connects {
            return Err(invalid(seam_edge.id));
        }
        let lb_cone = to_local(&cone_pl, b_pt);
        let lt_cone = to_local(&cone_pl, t_pt);
        let th_b_cone = lb_cone[1].atan2(lb_cone[0]);
        let th_t_cone = lt_cone[1].atan2(lt_cone[0]);
        let az_d = check_angle_mod_tau(th_b_cone, th_t_cone);
        let az_gap = max_cone_r * az_d;
        if az_d > ANGLE_TOL || !az_gap.is_finite() || az_gap > MAX_GAP_MM {
            return Err(invalid(seam_edge.id));
        }

        // Both conical circle rings MUST agree on ONE consistent v-convention:
        // either BOTH axial (OCCT: v = z_cone, scale_factor = hypot(1, slope))
        // or BOTH slant (ISO 10303-42: v = z_cone / cos(alpha), scale_factor = 1).
        let check_cone_rings = |use_slant: bool| -> Result<(usize, f64), StepError> {
            let mut count = 0usize;
            let mut gap = 0.0_f64;
            for (ce_id, z_cone_expected) in [(eb_id, lb_cone[2]), (et_id, lt_cone[2])] {
                let (v_exp, sl) = if use_slant {
                    (z_cone_expected / cos_a, 0.0)
                } else {
                    (z_cone_expected, slope)
                };
                let (n, g) = cap_periodic_pcurves(&edges[&ce_id], kf.surface_id, v_exp, scale, sl)?;
                count += n;
                gap = gap.max(g);
            }
            Ok((count, gap))
        };
        let (ring_pc_count, ring_pc_gap, use_slant) = match check_cone_rings(false) {
            Ok((n, g)) => (n, g, false),
            Err(_) => {
                let (n, g) = check_cone_rings(true)?;
                (n, g, true)
            }
        };
        validated_pcurves += ring_pc_count;

        let (v_seam_0, v_seam_1) = if use_slant {
            (lb_cone[2] / cos_a, lt_cone[2] / cos_a)
        } else {
            (lb_cone[2], lt_cone[2])
        };
        let (ns, gs) = periodic_seam_pcurves(
            seam_edge,
            kf.surface_id,
            th_b_cone,
            v_seam_0,
            v_seam_1,
            scale,
            max_cone_r,
        )?;
        validated_pcurves += ns;
        let whole_band_gap = [
            band_end_gap,
            cone_axis_tilt,
            az_gap,
            seam_edge.max_gap,
            ring_pc_gap.max(gs),
        ]
        .into_iter()
        .fold(0.0_f64, |sum, v| (sum + v).next_up());
        if !whole_band_gap.is_finite() || whole_band_gap > MAX_GAP_MM {
            return Err(invalid(kf.id));
        }
        max_gap = max_gap.max(whole_band_gap);
        let lb_frame = to_local(&frame, b_pt);
        let seam_az_frame =
            (lb_frame[1] - cone_center_2d[1]).atan2(lb_frame[0] - cone_center_2d[0]);
        let slant = (z_hi - z_lo).hypot(r_hi - r_lo);
        checked_cones.push(CheckedCone {
            face_id: kf.id,
            center_2d: cone_center_2d,
            axis_dot_frame_z: dot(cone_pl.z, frame.z),
            semi_angle_rad: alpha,
            z_lo,
            z_hi,
            r_lo,
            r_hi,
            bot_edge_id: eb_id,
            bot_use_fwd: eb_fwd,
            top_edge_id: et_id,
            top_use_fwd: et_fwd,
            seam_edge_id: seam_edge.id,
            bot_vertex_id: vb_id,
            top_vertex_id: vt_id,
            seam_azimuth_rad: seam_az_frame,
            lat_area: PI * (r_lo + r_hi) * slant,
        });
    }

    // Match every conical countersink 1-to-1 with its coaxial cylindrical pilot bore and cap holes.
    let mut used_cyl = vec![false; checked_cyls.len()];
    let mut matched_bot_cap = BTreeSet::new();
    let mut matched_top_cap = BTreeSet::new();
    let mut face_areas: BTreeMap<u64, f64> = BTreeMap::new();
    let mut holes = Vec::with_capacity(h_count);
    let mut pair_shift_bound = 0.0_f64;

    for kc in &checked_cones {
        let from_top = if kc.r_hi > kc.r_lo + MAX_GAP_MM {
            if kc.axis_dot_frame_z < 1.0 - ANGLE_TOL {
                return Err(invalid(kc.face_id));
            }
            true
        } else if kc.r_lo > kc.r_hi + MAX_GAP_MM {
            if kc.axis_dot_frame_z > -1.0 + ANGLE_TOL {
                return Err(invalid(kc.face_id));
            }
            false
        } else {
            return Err(invalid(kc.face_id));
        };

        let (ci, r_outer, r_pilot, cs_depth, bot_ce, trans_ce, top_ce, bot_v, trans_v, top_v) =
            if from_top {
                let Some(top_h) = top_parsed.hole_edges.get(&kc.top_edge_id) else {
                    return Err(invalid(kc.face_id));
                };
                if !matched_top_cap.insert(kc.top_edge_id)
                    || (kc.z_hi - height_mm).abs() > MAX_GAP_MM
                    || kc.z_lo <= MAX_GAP_MM
                    || kc.top_use_fwd != !top_h.forward
                    || (top_h.radius_mm - kc.r_hi).abs() > MAX_GAP_MM
                {
                    return Err(invalid(kc.face_id));
                }
                let mut found = None;
                for (i, c) in checked_cyls.iter().enumerate() {
                    if !used_cyl[i] && c.top_edge_id == kc.bot_edge_id {
                        if found.is_some() {
                            return Err(invalid(kc.face_id));
                        }
                        found = Some(i);
                    }
                }
                let Some(i) = found else {
                    return Err(invalid(kc.face_id));
                };
                let c = &checked_cyls[i];
                let Some(bot_h) = bot_parsed.hole_edges.get(&c.bot_edge_id) else {
                    return Err(invalid(c.face_id));
                };
                if !matched_bot_cap.insert(c.bot_edge_id)
                    || c.z_lo.abs() > MAX_GAP_MM
                    || (c.z_hi - kc.z_lo).abs() > MAX_GAP_MM
                    || kc.bot_use_fwd != !c.top_use_fwd
                    || c.bot_use_fwd != !bot_h.forward
                    || (c.radius_mm - kc.r_lo).abs() > MAX_GAP_MM
                {
                    return Err(invalid(kc.face_id));
                }
                (
                    i,
                    kc.r_hi,
                    kc.r_lo,
                    height_mm - kc.z_lo,
                    c.bot_edge_id,
                    kc.bot_edge_id,
                    kc.top_edge_id,
                    c.bot_vertex_id,
                    kc.bot_vertex_id,
                    kc.top_vertex_id,
                )
            } else {
                let Some(bot_h) = bot_parsed.hole_edges.get(&kc.bot_edge_id) else {
                    return Err(invalid(kc.face_id));
                };
                if !matched_bot_cap.insert(kc.bot_edge_id)
                    || kc.z_lo.abs() > MAX_GAP_MM
                    || kc.z_hi >= height_mm - MAX_GAP_MM
                    || kc.bot_use_fwd != !bot_h.forward
                    || (bot_h.radius_mm - kc.r_lo).abs() > MAX_GAP_MM
                {
                    return Err(invalid(kc.face_id));
                }
                let mut found = None;
                for (i, c) in checked_cyls.iter().enumerate() {
                    if !used_cyl[i] && c.bot_edge_id == kc.top_edge_id {
                        if found.is_some() {
                            return Err(invalid(kc.face_id));
                        }
                        found = Some(i);
                    }
                }
                let Some(i) = found else {
                    return Err(invalid(kc.face_id));
                };
                let c = &checked_cyls[i];
                let Some(top_h) = top_parsed.hole_edges.get(&c.top_edge_id) else {
                    return Err(invalid(c.face_id));
                };
                if !matched_top_cap.insert(c.top_edge_id)
                    || (c.z_hi - height_mm).abs() > MAX_GAP_MM
                    || (c.z_lo - kc.z_hi).abs() > MAX_GAP_MM
                    || kc.top_use_fwd != !c.bot_use_fwd
                    || c.top_use_fwd != !top_h.forward
                    || (c.radius_mm - kc.r_hi).abs() > MAX_GAP_MM
                {
                    return Err(invalid(kc.face_id));
                }
                (
                    i,
                    kc.r_lo,
                    kc.r_hi,
                    kc.z_hi,
                    kc.bot_edge_id,
                    kc.top_edge_id,
                    c.top_edge_id,
                    kc.bot_vertex_id,
                    kc.top_vertex_id,
                    c.top_vertex_id,
                )
            };

        used_cyl[ci] = true;
        let c = &checked_cyls[ci];
        let coaxial_err =
            (kc.center_2d[0] - c.center_2d[0]).hypot(kc.center_2d[1] - c.center_2d[1]);
        let pair_az_d = check_angle_mod_tau(kc.seam_azimuth_rad, c.seam_azimuth_rad);
        let pair_az_gap = r_outer * pair_az_d;
        if !coaxial_err.is_finite()
            || coaxial_err > MAX_GAP_MM
            || pair_az_d > ANGLE_TOL
            || !pair_az_gap.is_finite()
            || pair_az_gap > MAX_GAP_MM
        {
            return Err(invalid(kc.face_id));
        }
        // The editable canonical band chooses the cone's center and
        // seam meridian, its actual pilot radius and a common transition
        // height. Bound the sum of all source-to-canonical pairing shifts
        // (not just their maximum); each finite band is affine between
        // its endpoint circles in the admitted rotational chart.
        let absdiff = |x, y| CircleI::p(x).sub(CircleI::p(y)).abs();
        let center_l1 = (absdiff(kc.center_2d[0], c.center_2d[0])
            + absdiff(kc.center_2d[1], c.center_2d[1]))
        .next_up();
        let axial = if from_top {
            [
                absdiff(kc.z_hi, height_mm),
                absdiff(c.z_lo, 0.),
                absdiff(c.z_hi, kc.z_lo),
            ]
        } else {
            [
                absdiff(kc.z_lo, 0.),
                absdiff(c.z_hi, height_mm),
                absdiff(c.z_lo, kc.z_hi),
            ]
        };
        let shift = [
            center_l1,
            pair_az_gap.next_up(),
            absdiff(c.radius_mm, r_pilot),
            axial[0],
            axial[1],
            axial[2],
        ]
        .into_iter()
        .fold(0.0_f64, |sum, v| (sum + v).next_up());
        if !shift.is_finite() || shift > MAX_GAP_MM {
            return Err(invalid(kc.face_id));
        }
        pair_shift_bound = pair_shift_bound.max(shift);
        max_gap = max_gap.max(coaxial_err).max(pair_az_gap);
        face_areas.insert(kc.face_id, kc.lat_area);
        face_areas.insert(c.face_id, c.lat_area);
        holes.push(CountersunkThroughHole {
            cone_face_id: kc.face_id,
            cyl_face_id: c.face_id,
            from_top,
            center_2d: kc.center_2d,
            r_outer_mm: r_outer,
            r_pilot_mm: r_pilot,
            cs_depth_mm: cs_depth,
            semi_angle_rad: kc.semi_angle_rad,
            bot_circle_edge_id: bot_ce,
            trans_circle_edge_id: trans_ce,
            top_circle_edge_id: top_ce,
            cone_seam_edge_id: kc.seam_edge_id,
            cyl_seam_edge_id: c.seam_edge_id,
            bot_vertex_id: bot_v,
            trans_vertex_id: trans_v,
            top_vertex_id: top_v,
            bot_vertex_pt: edges[&bot_ce].start_pt,
            trans_vertex_pt: edges[&trans_ce].start_pt,
            top_vertex_pt: edges[&top_ce].start_pt,
            seam_azimuth_rad: kc.seam_azimuth_rad,
        });
    }

    if used_cyl.iter().any(|&u| !u)
        || matched_bot_cap.len() != h_count
        || matched_top_cap.len() != h_count
    {
        return Err(invalid(shell_id));
    }

    // Strict 2D containment inside outer_2d & strict pairwise disjointness across all countersinks.
    for h in &holes {
        if !point_in_ring_strict_2d(h.center_2d, &outer_2d) {
            return Err(invalid(h.cone_face_id));
        }
        for i in 0..outer_2d.len() {
            let d = pt_seg_dist_2d(h.center_2d, outer_2d[i], outer_2d[(i + 1) % outer_2d.len()]);
            if !d.is_finite() || d <= h.r_outer_mm + MAX_GAP_MM {
                return Err(invalid(h.cone_face_id));
            }
        }
    }
    for i in 0..holes.len() {
        for j in (i + 1)..holes.len() {
            let d = (holes[i].center_2d[0] - holes[j].center_2d[0])
                .hypot(holes[i].center_2d[1] - holes[j].center_2d[1]);
            if !d.is_finite() || d <= holes[i].r_outer_mm + holes[j].r_outer_mm + MAX_GAP_MM {
                return Err(invalid(shell_id));
            }
        }
    }

    // Exact volume, surface area, and asymmetric 3D centroid.
    let [m1, mu, mv, _, _, _] = green_moments_2d(&outer_2d);
    let mut vol = m1 * height_mm;
    let mut mx = mu * height_mm;
    let mut my = mv * height_mm;
    let mut mz = vol * 0.5 * height_mm;
    let mut bot_cap_removed = 0.0_f64;
    let mut top_cap_removed = 0.0_f64;
    let mut total_internal_area = 0.0_f64;

    for h in &holes {
        let r1 = h.r_pilot_mm;
        let r2 = h.r_outer_mm;
        let d_cs = h.cs_depth_mm;
        let d_p = height_mm - d_cs;
        let denom = r1 * r1 + r1 * r2 + r2 * r2;
        let v_cs = (PI * d_cs / 3.0) * denom;
        let v_p = PI * r1 * r1 * d_p;
        let h_c = d_cs * (r1 * r1 + 2.0 * r1 * r2 + 3.0 * r2 * r2) / (4.0 * denom);
        let (z_cs, z_p) = if h.from_top {
            top_cap_removed += PI * r2 * r2;
            bot_cap_removed += PI * r1 * r1;
            let z_step = height_mm - d_cs;
            (z_step + h_c, 0.5 * d_p)
        } else {
            bot_cap_removed += PI * r2 * r2;
            top_cap_removed += PI * r1 * r1;
            let z_step = d_cs;
            (z_step - h_c, z_step + 0.5 * d_p)
        };
        vol -= v_cs + v_p;
        mx -= (v_cs + v_p) * h.center_2d[0];
        my -= (v_cs + v_p) * h.center_2d[1];
        mz -= v_cs * z_cs + v_p * z_p;
        total_internal_area += PI * (r1 + r2) * d_cs.hypot(r2 - r1) + TAU * r1 * d_p;
    }

    let bot_cap_area = bot_parsed.outer_area - bot_cap_removed;
    let top_cap_area = top_parsed.outer_area - top_cap_removed;
    if !vol.is_finite()
        || vol <= MAX_GAP_MM * MAX_GAP_MM * MAX_GAP_MM
        || bot_cap_area <= MAX_GAP_MM * MAX_GAP_MM
        || top_cap_area <= MAX_GAP_MM * MAX_GAP_MM
    {
        return Err(invalid(shell_id));
    }
    let wall_area_sum: f64 = checked_walls.iter().map(|w| w.area_mm2).sum();
    let area_mm2 = bot_cap_area + top_cap_area + wall_area_sum + total_internal_area;
    let centroid_mm = frame.transform([mx / vol, my / vol, mz / vol])?;

    let vert_list: Vec<(u64, Point)> = vertices.iter().map(|(&k, &p)| (k, p)).collect();
    let vert_index: BTreeMap<u64, usize> = vert_list
        .iter()
        .enumerate()
        .map(|(i, &(id, _))| (id, i))
        .collect();
    let mut bounds_mm = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    for &(_, p) in &vert_list {
        for k in 0..3 {
            bounds_mm[k][0] = bounds_mm[k][0].min(p[k]);
            bounds_mm[k][1] = bounds_mm[k][1].max(p[k]);
        }
    }

    let out_faces: Vec<ExternalAnalyticFace> = faces
        .iter()
        .map(|f| {
            let area = if f.id == bot_face.id {
                bot_cap_area
            } else if f.id == top_face.id {
                top_cap_area
            } else if let Some(&a) = face_areas.get(&f.id) {
                a
            } else {
                checked_walls
                    .iter()
                    .find(|w| w.f.id == f.id)
                    .map_or(0.0, |w| w.area_mm2)
            };
            ExternalAnalyticFace {
                id: f.id,
                surface_id: f.surface_id,
                same_sense: f.same_sense,
                support: f.support,
                area_mm2: area,
            }
        })
        .collect();

    let side_walls = checked_walls
        .iter()
        .map(|w| PlanarFaceLoops {
            face_id: w.f.id,
            plane: w.plane,
            same_sense: w.f.same_sense,
            vertex_loops: vec![w.v_ids.iter().map(|id| vert_index[id]).collect()],
            edge_loops: vec![w.e_ids.clone()],
        })
        .collect();

    let vertex_count = vertices.len() + 3 * h_count;
    let edge_count = outer_edge_uses.len() + 5 * h_count;
    let face_count = faces.len();
    let euler_characteristic = 2 - 2 * h_count as i64;

    max_gap = ((max_gap + frame_gap).next_up() + pair_shift_bound).next_up();
    if !max_gap.is_finite() || max_gap > MAX_GAP_MM {
        return Err(invalid(shell_id));
    }
    Ok(ExternalAnalyticSolid {
        report: ExternalAnalyticReport {
            kind: ExternalAnalyticSolidKind::PlanarCountersunkPrism,
            solid_id,
            shell_id,
            length_scale_mm: scale,
            vertex_count,
            edge_count,
            face_count,
            euler_characteristic,
            volume_mm3: vol,
            area_mm2,
            centroid_mm,
            bounds_mm,
            max_boundary_gap_mm: max_gap,
            validated_pcurve_count: validated_pcurves,
        },
        faces: out_faces,
        geometry: SolidGeometry::PlanarCountersunkPrism(Box::new(PlanarCountersunkPrismData {
            frame,
            height_mm,
            bot_face_id: bot_face.id,
            bot_plane,
            bot_same_sense: bot_face.same_sense,
            top_face_id: top_face.id,
            top_plane,
            top_same_sense: top_face.same_sense,
            vertex_ids: vert_list.iter().map(|&(id, _)| id).collect(),
            vertices: vert_list.iter().map(|&(_, p)| p).collect(),
            outer_2d,
            bot_outer_v: bot_parsed
                .outer_v_ids
                .iter()
                .map(|id| vert_index[id])
                .collect(),
            bot_outer_e: bot_parsed.outer_e_ids,
            top_outer_v: top_parsed
                .outer_v_ids
                .iter()
                .map(|id| vert_index[id])
                .collect(),
            top_outer_e: top_parsed.outer_e_ids,
            side_walls,
            holes,
        })),
    })
}

fn classify_planar_stepped_pocket_prism(
    data: &PlanarSteppedPocketPrismData,
    p: Point,
) -> Result<ExternalSolidLocation, StepError> {
    let local = to_local(&data.frame, p);
    let q2 = [local[0], local[1]];
    let z = local[2];
    if z < -MAX_GAP_MM || z > data.height_mm + MAX_GAP_MM {
        return Ok(ExternalSolidLocation::Outside);
    }
    let on_outer = stepped_point_on_ring_boundary_2d(q2, &data.outer_2d, MAX_GAP_MM);
    let in_outer = on_outer || stepped_point_in_ring_strict_2d(q2, &data.outer_2d);
    if !in_outer {
        return Ok(ExternalSolidLocation::Outside);
    }
    let mut on_boundary =
        on_outer || z.abs() <= MAX_GAP_MM || (z - data.height_mm).abs() <= MAX_GAP_MM;

    for pk in &data.pockets {
        let r = (q2[0] - pk.center_2d[0]).hypot(q2[1] - pk.center_2d[1]);
        let (z_lo, z_hi) = if pk.from_top {
            (data.height_mm - pk.depth_mm, data.height_mm)
        } else {
            (0.0, pk.depth_mm)
        };
        let in_z_strict = if pk.from_top {
            z > z_lo + MAX_GAP_MM
        } else {
            z < z_hi - MAX_GAP_MM
        };
        if r < pk.radius_mm - MAX_GAP_MM && in_z_strict {
            return Ok(ExternalSolidLocation::Outside);
        }
        let in_z_band = z >= z_lo - MAX_GAP_MM && z <= z_hi + MAX_GAP_MM;
        let on_wall = (r - pk.radius_mm).abs() <= MAX_GAP_MM && in_z_band;
        let z_floor = if pk.from_top { z_lo } else { z_hi };
        let on_floor = r <= pk.radius_mm + MAX_GAP_MM && (z - z_floor).abs() <= MAX_GAP_MM;
        if on_wall || on_floor {
            on_boundary = true;
        }
    }

    for cb in &data.counterbores {
        let r = (q2[0] - cb.center_2d[0]).hypot(q2[1] - cb.center_2d[1]);
        if r < cb.r_pilot_mm - MAX_GAP_MM {
            return Ok(ExternalSolidLocation::Outside);
        }
        let z_step = if cb.from_top {
            data.height_mm - cb.bore_depth_mm
        } else {
            cb.bore_depth_mm
        };
        let in_bore_z_strict = if cb.from_top {
            z > z_step + MAX_GAP_MM
        } else {
            z < z_step - MAX_GAP_MM
        };
        if r < cb.r_bore_mm - MAX_GAP_MM && in_bore_z_strict {
            return Ok(ExternalSolidLocation::Outside);
        }
        let (zb0, zb1, zp0, zp1) = if cb.from_top {
            (z_step, data.height_mm, 0.0, z_step)
        } else {
            (0.0, z_step, z_step, data.height_mm)
        };
        let on_bore_wall = (r - cb.r_bore_mm).abs() <= MAX_GAP_MM
            && z >= zb0 - MAX_GAP_MM
            && z <= zb1 + MAX_GAP_MM;
        let on_pilot_wall = (r - cb.r_pilot_mm).abs() <= MAX_GAP_MM
            && z >= zp0 - MAX_GAP_MM
            && z <= zp1 + MAX_GAP_MM;
        let on_shoulder = r >= cb.r_pilot_mm - MAX_GAP_MM
            && r <= cb.r_bore_mm + MAX_GAP_MM
            && (z - z_step).abs() <= MAX_GAP_MM;
        if on_bore_wall || on_pilot_wall || on_shoulder {
            on_boundary = true;
        }
    }

    Ok(if on_boundary {
        ExternalSolidLocation::Boundary
    } else {
        ExternalSolidLocation::Inside
    })
}

fn stepped_ring_area_2d(pts: &[[f64; 2]]) -> f64 {
    let mut s = 0.0_f64;
    for i in 0..pts.len() {
        let a = pts[i];
        let b = pts[(i + 1) % pts.len()];
        s += a[0] * b[1] - a[1] * b[0];
    }
    0.5 * s
}

fn stepped_pt_seg_dist_2d(p: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    let dx = b[0] - a[0];
    let dy = b[1] - a[1];
    let l2 = dx * dx + dy * dy;
    if l2 <= 1e-24 {
        return (p[0] - a[0]).hypot(p[1] - a[1]);
    }
    let t = (((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2).clamp(0.0, 1.0);
    let qx = a[0] + t * dx;
    let qy = a[1] + t * dy;
    (p[0] - qx).hypot(p[1] - qy)
}

fn stepped_point_on_ring_boundary_2d(p: [f64; 2], ring: &[[f64; 2]], tol: f64) -> bool {
    for i in 0..ring.len() {
        if stepped_pt_seg_dist_2d(p, ring[i], ring[(i + 1) % ring.len()]) <= tol {
            return true;
        }
    }
    false
}

fn stepped_point_in_ring_strict_2d(p: [f64; 2], ring: &[[f64; 2]]) -> bool {
    let mut inside = false;
    let n = ring.len();
    for i in 0..n {
        let a = ring[i];
        let b = ring[(i + 1) % n];
        if (a[1] > p[1]) != (b[1] > p[1]) {
            let x_int = a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
            if p[0] < x_int {
                inside = !inside;
            }
        }
    }
    inside
}

fn segments_intersect_or_touch_2d(
    a: [f64; 2],
    b: [f64; 2],
    c: [f64; 2],
    d: [f64; 2],
    tol: f64,
) -> bool {
    let cross2 = |p: [f64; 2], q: [f64; 2], r: [f64; 2]| -> f64 {
        (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
    };
    if stepped_pt_seg_dist_2d(a, c, d) <= tol
        || stepped_pt_seg_dist_2d(b, c, d) <= tol
        || stepped_pt_seg_dist_2d(c, a, b) <= tol
        || stepped_pt_seg_dist_2d(d, a, b) <= tol
    {
        return true;
    }
    let o1 = cross2(a, b, c);
    let o2 = cross2(a, b, d);
    let o3 = cross2(c, d, a);
    let o4 = cross2(c, d, b);
    (o1 * o2 < 0.0) && (o3 * o4 < 0.0)
}

fn seg_seg_dist_2d(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> f64 {
    if segments_intersect_or_touch_2d(a, b, c, d, 0.0) {
        return 0.0;
    }
    stepped_pt_seg_dist_2d(a, c, d)
        .min(stepped_pt_seg_dist_2d(b, c, d))
        .min(stepped_pt_seg_dist_2d(c, a, b))
        .min(stepped_pt_seg_dist_2d(d, a, b))
}

fn stepped_validate_simple_ring_2d(ring: &[[f64; 2]]) -> bool {
    let n = ring.len();
    if n < 3 {
        return false;
    }
    for i in 0..n {
        let a = ring[i];
        let b = ring[(i + 1) % n];
        if (b[0] - a[0]).hypot(b[1] - a[1]) <= VERTEX_GUARD {
            return false;
        }
    }
    for i in 0..n {
        let a = ring[i];
        let b = ring[(i + 1) % n];
        for j in (i + 1)..n {
            if j == i || j == (i + 1) % n || i == (j + 1) % n {
                continue;
            }
            let c = ring[j];
            let d = ring[(j + 1) % n];
            if segments_intersect_or_touch_2d(a, b, c, d, MAX_GAP_MM) {
                return false;
            }
        }
    }
    true
}

fn stepped_green_moments_2d(ring_ccw: &[[f64; 2]]) -> [f64; 6] {
    let mut a2 = 0.0_f64;
    let mut cx6 = 0.0_f64;
    let mut cy6 = 0.0_f64;
    let mut ixx = 0.0_f64;
    let mut iyy = 0.0_f64;
    let mut ixy = 0.0_f64;
    let n = ring_ccw.len();
    for i in 0..n {
        let [x0, y0] = ring_ccw[i];
        let [x1, y1] = ring_ccw[(i + 1) % n];
        let c = x0 * y1 - x1 * y0;
        a2 += c;
        cx6 += (x0 + x1) * c;
        cy6 += (y0 + y1) * c;
        ixx += (x0 * x0 + x0 * x1 + x1 * x1) * c;
        iyy += (y0 * y0 + y0 * y1 + y1 * y1) * c;
        ixy += (x0 * y1 + 2.0 * x0 * y0 + 2.0 * x1 * y1 + x1 * y0) * c;
    }
    [
        0.5 * a2,
        cx6 / 6.0,
        cy6 / 6.0,
        ixx / 12.0,
        iyy / 12.0,
        ixy / 24.0,
    ]
}

fn admit_planar_stepped_pocket_prism(
    file: &StepFile,
    solid_id: u64,
    shell_id: u64,
    scale: f64,
    faces: &[ParsedFace],
    edges: &BTreeMap<u64, ParsedEdge>,
) -> Result<ExternalAnalyticSolid, StepError> {
    let cyl_faces: Vec<&ParsedFace> = faces
        .iter()
        .filter(|f| matches!(f.support, ExternalAnalyticFaceSupport::Cylinder { .. }))
        .collect();
    let plane_faces: Vec<&ParsedFace> = faces
        .iter()
        .filter(|f| matches!(f.support, ExternalAnalyticFaceSupport::Plane(_)))
        .collect();
    if cyl_faces.is_empty() || cyl_faces.len() > 32 || plane_faces.len() < 6 {
        return Err(StepError::UnsupportedEntity(solid_id));
    }

    // All cylindrical walls must be internal (same_sense == false) and parallel to one axis.
    let ExternalAnalyticFaceSupport::Cylinder {
        placement: ref_cyl_pl,
        ..
    } = cyl_faces[0].support
    else {
        return Err(invalid(cyl_faces[0].id));
    };
    let axis_ref = ref_cyl_pl.z;
    for &cf in &cyl_faces {
        let ExternalAnalyticFaceSupport::Cylinder {
            placement,
            radius_mm,
        } = cf.support
        else {
            return Err(invalid(cf.id));
        };
        if cf.same_sense
            || radius_mm <= MAX_GAP_MM
            || dot(placement.z, axis_ref).abs() < 1.0 - ANGLE_TOL
        {
            return Err(invalid(cf.id));
        }
    }

    let plane_info = |f: &ParsedFace| -> Result<(Placement, Point), StepError> {
        let ExternalAnalyticFaceSupport::Plane(p) = f.support else {
            return Err(invalid(f.id));
        };
        let n = p.z.map(|c| if f.same_sense { c } else { -c });
        Ok((p, n))
    };

    let is_single_circle_loop = |l_uses: &[OrientedUse]| -> bool {
        l_uses.len() == 1 && matches!(edges[&l_uses[0].edge_id].curve, Curve3d::Circle { .. })
    };

    let mut cap_faces = Vec::new();
    let mut wall_faces = Vec::new();
    let mut disk_faces = Vec::new();
    let mut shoulder_faces = Vec::new();
    for &pf in &plane_faces {
        if pf.loops.len() == 1 && is_single_circle_loop(&pf.loops[0].1) {
            disk_faces.push(pf);
        } else if pf.loops.len() == 2
            && is_single_circle_loop(&pf.loops[0].1)
            && is_single_circle_loop(&pf.loops[1].1)
        {
            shoulder_faces.push(pf);
        } else {
            let (_, n) = plane_info(pf)?;
            let ad = dot(n, axis_ref).abs();
            if ad >= 1.0 - ANGLE_TOL {
                cap_faces.push(pf);
            } else if ad <= ANGLE_TOL && pf.loops.len() == 1 {
                wall_faces.push(pf);
            } else {
                return Err(invalid(pf.id));
            }
        }
    }
    if cap_faces.len() != 2
        || wall_faces.len() < 3
        || (disk_faces.is_empty() && shoulder_faces.is_empty())
        || disk_faces.len() + shoulder_faces.len() > 16
    {
        return Err(invalid(shell_id));
    }

    let (pa, na) = plane_info(cap_faces[0])?;
    let (pb, nb) = plane_info(cap_faces[1])?;
    if dot(na, nb) > -1.0 + ANGLE_TOL {
        return Err(invalid(shell_id));
    }
    let sep = dot(sub(pa.origin, pb.origin), na);
    let ((bot_face, bot_plane, bot_n), (top_face, top_plane, top_n), height_mm) =
        if sep > MAX_GAP_MM {
            ((cap_faces[1], pb, nb), (cap_faces[0], pa, na), sep)
        } else if -sep > MAX_GAP_MM {
            ((cap_faces[0], pa, na), (cap_faces[1], pb, nb), -sep)
        } else {
            return Err(invalid(shell_id));
        };

    // Canonical right-handed prism frame: origin on bottom cap, z = outward normal of top cap.
    let frame = Placement {
        origin: bot_plane.origin,
        x: bot_plane.x,
        y: cross(top_n, bot_plane.x),
        z: top_n,
    };

    let mut max_gap = 0.0_f64;
    let mut validated_pcurves = 0usize;
    let mut vertices: BTreeMap<u64, Point> = BTreeMap::new();
    let mut outer_edge_uses: BTreeMap<u64, Vec<(usize, [u64; 2])>> = BTreeMap::new();
    let mut outer_links: BTreeMap<u64, Vec<(u64, u64)>> = BTreeMap::new();

    #[derive(Clone, Copy)]
    struct CircleUseInfo {
        edge_id: u64,
        forward: bool,
        ccw_plus_z: bool,
        center_2d: [f64; 2],
        z_frame: f64,
        radius_mm: f64,
    }

    let parse_circle_use = |face: &ParsedFace,
                            face_plane: &Placement,
                            u: &OrientedUse,
                            expected_z: Option<f64>,
                            max_gap: &mut f64,
                            validated_pcurves: &mut usize|
     -> Result<CircleUseInfo, StepError> {
        let e = &edges[&u.edge_id];
        let Curve3d::Circle {
            placement: cp,
            radius_mm,
        } = e.curve
        else {
            return Err(StepError::UnsupportedEntity(e.id));
        };
        if e.start_id != e.end_id || e.is_seam || radius_mm <= MAX_GAP_MM {
            return Err(invalid(e.id));
        }
        let axis_dot = dot(cp.z, frame.z);
        if axis_dot.abs() < 1.0 - ANGLE_TOL {
            return Err(invalid(e.id));
        }
        // Whole-circle tilt & plane agreement over full circle circumference.
        let cl = to_local(&frame, cp.origin);
        let vl = to_local(&frame, e.start_pt);
        let zv_err = (vl[2] - cl[2]).abs();
        let plane_z_err = dot(sub(cp.origin, face_plane.origin), face_plane.z).abs();
        let v_plane_err = dot(sub(e.start_pt, face_plane.origin), face_plane.z).abs();
        let tilt_frame = aligned_normal_gap(cp.z, frame.z, radius_mm);
        let tilt_plane = aligned_normal_gap(cp.z, face_plane.z, radius_mm);
        let mut circle_gap = plane_z_err + tilt_frame + tilt_plane;
        if let Some(ez) = expected_z {
            let z_err = (cl[2] - ez).abs();
            let v_err = (vl[2] - ez).abs();
            circle_gap += z_err;
            if !v_err.is_finite() || v_err > MAX_GAP_MM {
                return Err(invalid(e.id));
            }
            *max_gap = (*max_gap).max(v_err);
        }
        if !circle_gap.is_finite()
            || !zv_err.is_finite()
            || !v_plane_err.is_finite()
            || circle_gap > MAX_GAP_MM
            || zv_err > MAX_GAP_MM
            || v_plane_err > MAX_GAP_MM
        {
            return Err(invalid(e.id));
        }
        *max_gap = (*max_gap).max(circle_gap).max(zv_err).max(v_plane_err);
        for pc in &e.pcurves {
            if pc.surface_id == face.surface_id {
                let g = verify_planar_pcurve(pc, face_plane, e, scale)?;
                *max_gap = (*max_gap).max(g);
                *validated_pcurves += 1;
            }
        }
        let eff_sign = axis_dot.signum()
            * if e.same_sense { 1.0 } else { -1.0 }
            * if u.forward { 1.0 } else { -1.0 };
        Ok(CircleUseInfo {
            edge_id: u.edge_id,
            forward: u.forward,
            ccw_plus_z: eff_sign > 0.0,
            center_2d: [cl[0], cl[1]],
            z_frame: cl[2],
            radius_mm,
        })
    };

    struct CapParsed {
        outer_v_ids: Vec<u64>,
        outer_e_ids: Vec<u64>,
        outer_2d_ccw_plus_z: Vec<[f64; 2]>,
        outer_area: f64,
        hole_edges: BTreeMap<u64, CircleUseInfo>,
    }

    let mut parse_cap = |cap: &ParsedFace,
                         cap_plane: &Placement,
                         cap_idx: usize,
                         expected_z: f64,
                         is_top: bool|
     -> Result<CapParsed, StepError> {
        let mut outer_loop: Option<&Vec<OrientedUse>> = None;
        let mut hole_edges = BTreeMap::new();
        let mut seen_e = BTreeSet::new();
        let mut seen_v = BTreeSet::new();

        for (is_outer_tag, l_uses) in &cap.loops {
            if l_uses.len() == 1 && !*is_outer_tag {
                let u = &l_uses[0];
                if !seen_e.insert(u.edge_id) {
                    return Err(invalid(cap.id));
                }
                let info = parse_circle_use(
                    cap,
                    cap_plane,
                    u,
                    Some(expected_z),
                    &mut max_gap,
                    &mut validated_pcurves,
                )?;
                if is_top && info.ccw_plus_z || !is_top && !info.ccw_plus_z {
                    return Err(invalid(cap.id));
                }
                hole_edges.insert(u.edge_id, info);
            } else if l_uses.len() >= 3 {
                if outer_loop.is_some() {
                    return Err(invalid(cap.id));
                }
                outer_loop = Some(l_uses);
            } else {
                return Err(invalid(cap.id));
            }
        }
        let Some(o_uses) = outer_loop else {
            return Err(invalid(cap.id));
        };

        let mut outer_v_ids = Vec::with_capacity(o_uses.len());
        let mut outer_e_ids = Vec::with_capacity(o_uses.len());
        let mut pts_frame = Vec::with_capacity(o_uses.len());
        for u in o_uses {
            if !seen_e.insert(u.edge_id) || !seen_v.insert(u.start_id) {
                return Err(invalid(cap.id));
            }
            let e = &edges[&u.edge_id];
            if !matches!(e.curve, Curve3d::Line { .. }) || e.is_seam {
                return Err(StepError::UnsupportedEntity(e.id));
            }
            for pc in &e.pcurves {
                if pc.surface_id == cap.surface_id {
                    let g = verify_planar_pcurve(pc, cap_plane, e, scale)?;
                    max_gap = max_gap.max(g);
                    validated_pcurves += 1;
                }
            }
            let pt = if u.forward { e.start_pt } else { e.end_pt };
            let lf = to_local(&frame, pt);
            let z_err = (lf[2] - expected_z).abs();
            let p_err = dot(sub(pt, cap_plane.origin), cap_plane.z).abs();
            if !z_err.is_finite() || !p_err.is_finite() || z_err > MAX_GAP_MM || p_err > MAX_GAP_MM
            {
                return Err(invalid(cap.id));
            }
            max_gap = max_gap.max(z_err).max(p_err);
            vertices.insert(u.start_id, pt);
            outer_v_ids.push(u.start_id);
            outer_e_ids.push(u.edge_id);
            pts_frame.push([lf[0], lf[1]]);

            let slot = outer_edge_uses.entry(u.edge_id).or_default();
            if slot.len() >= 2 {
                return Err(invalid(shell_id));
            }
            slot.push((cap_idx, [u.start_id, u.end_id]));
        }
        if !stepped_validate_simple_ring_2d(&pts_frame) {
            return Err(invalid(cap.id));
        }
        let signed = stepped_ring_area_2d(&pts_frame);
        if is_top && signed <= MAX_GAP_MM * MAX_GAP_MM
            || !is_top && signed >= -MAX_GAP_MM * MAX_GAP_MM
        {
            return Err(invalid(cap.id));
        }
        let count = outer_v_ids.len();
        for i in 0..count {
            outer_links.entry(outer_v_ids[i]).or_default().push((
                outer_v_ids[(i + 1) % count],
                outer_v_ids[(i + count - 1) % count],
            ));
        }
        let mut ccw_pts = pts_frame;
        if !is_top {
            ccw_pts.reverse();
        }
        Ok(CapParsed {
            outer_v_ids,
            outer_e_ids,
            outer_2d_ccw_plus_z: ccw_pts,
            outer_area: signed.abs(),
            hole_edges,
        })
    };

    let bot_parsed = parse_cap(bot_face, &bot_plane, 0, 0.0, false)?;
    let top_parsed = parse_cap(top_face, &top_plane, 1, height_mm, true)?;
    if bot_parsed.outer_v_ids.len() != top_parsed.outer_v_ids.len() {
        return Err(invalid(shell_id));
    }
    let outer_2d = top_parsed.outer_2d_ccw_plus_z.clone();
    let plate_span = outer_2d
        .iter()
        .map(|p| p[0].hypot(p[1]))
        .fold(height_mm, f64::max);
    let cap_tilt_gap = aligned_normal_gap(bot_n, top_n, plate_span);
    if !cap_tilt_gap.is_finite() || cap_tilt_gap > MAX_GAP_MM {
        return Err(invalid(shell_id));
    }
    max_gap = max_gap.max(cap_tilt_gap);

    // Validate straight planar outer side walls.
    struct CheckedWall {
        face_id: u64,
        plane: Placement,
        same_sense: bool,
        v_ids: Vec<u64>,
        e_ids: Vec<u64>,
        area_mm2: f64,
    }
    let mut checked_walls = Vec::with_capacity(wall_faces.len());
    for (wi, wf) in wall_faces.iter().enumerate() {
        let (w_plane, wn) = plane_info(wf)?;
        if dot(wn, frame.z).abs() > ANGLE_TOL || wf.uses.len() < 3 {
            return Err(invalid(wf.id));
        }
        let mut seen_e = BTreeSet::new();
        let mut seen_v = BTreeSet::new();
        let mut v_ids = Vec::with_capacity(wf.uses.len());
        let mut e_ids = Vec::with_capacity(wf.uses.len());
        let mut pts_2d = Vec::with_capacity(wf.uses.len());
        let mut wall_span = height_mm;
        for u in &wf.uses {
            if !seen_e.insert(u.edge_id) || !seen_v.insert(u.start_id) {
                return Err(invalid(wf.id));
            }
            let e = &edges[&u.edge_id];
            if !matches!(e.curve, Curve3d::Line { .. }) || e.is_seam {
                return Err(StepError::UnsupportedEntity(e.id));
            }
            for pc in &e.pcurves {
                if pc.surface_id == wf.surface_id {
                    let g = verify_planar_pcurve(pc, &w_plane, e, scale)?;
                    max_gap = max_gap.max(g);
                    validated_pcurves += 1;
                }
            }
            let pt = if u.forward { e.start_pt } else { e.end_pt };
            let wl = to_local(&w_plane, pt);
            let p_err = wl[2].abs();
            if !p_err.is_finite() || p_err > MAX_GAP_MM {
                return Err(invalid(wf.id));
            }
            max_gap = max_gap.max(p_err);
            wall_span = wall_span.max(wl[0].hypot(wl[1]));
            let lf = to_local(&frame, pt);
            if lf[2] < -MAX_GAP_MM || lf[2] > height_mm + MAX_GAP_MM {
                return Err(invalid(wf.id));
            }
            vertices.insert(u.start_id, pt);
            v_ids.push(u.start_id);
            e_ids.push(u.edge_id);
            pts_2d.push([wl[0], wl[1]]);

            let slot = outer_edge_uses.entry(u.edge_id).or_default();
            if slot.len() >= 2 {
                return Err(invalid(shell_id));
            }
            slot.push((2 + wi, [u.start_id, u.end_id]));
        }
        let wall_perp_gap = dot(wn, frame.z).abs() * wall_span;
        if !wall_perp_gap.is_finite() || wall_perp_gap > MAX_GAP_MM {
            return Err(invalid(wf.id));
        }
        max_gap = max_gap.max(wall_perp_gap);
        if !stepped_validate_simple_ring_2d(&pts_2d) {
            return Err(invalid(wf.id));
        }
        let signed = stepped_ring_area_2d(&pts_2d);
        let oriented_area = if wf.same_sense { signed } else { -signed };
        if oriented_area <= MAX_GAP_MM * MAX_GAP_MM {
            return Err(invalid(wf.id));
        }
        let count = v_ids.len();
        for i in 0..count {
            outer_links
                .entry(v_ids[i])
                .or_default()
                .push((v_ids[(i + 1) % count], v_ids[(i + count - 1) % count]));
        }
        checked_walls.push(CheckedWall {
            face_id: wf.id,
            plane: w_plane,
            same_sense: wf.same_sense,
            v_ids,
            e_ids,
            area_mm2: oriented_area,
        });
    }

    for uses in outer_edge_uses.values() {
        if uses.len() != 2 || uses[0].1[0] != uses[1].1[1] || uses[0].1[1] != uses[1].1[0] {
            return Err(invalid(shell_id));
        }
    }
    validate_vertex_links(&outer_links, shell_id)?;

    // Bijective cyclic & vertical-edge outer correspondence between bottom and top caps.
    let n_outer = outer_2d.len();
    let mut bot_v_ccw = bot_parsed.outer_v_ids.clone();
    bot_v_ccw.reverse();
    let top_v_ccw = &top_parsed.outer_v_ids;
    let bot_2d_ccw = &bot_parsed.outer_2d_ccw_plus_z;
    let vertical_edge_pairs: BTreeSet<(u64, u64)> = outer_edge_uses
        .values()
        .map(|uses| {
            let [a, b] = uses[0].1;
            (a.min(b), a.max(b))
        })
        .collect();
    let mut matched_shift = None;
    for shift in 0..n_outer {
        let mut ok = true;
        let mut shift_gap = 0.0_f64;
        for i in 0..n_outer {
            let j = (i + shift) % n_outer;
            let b_pt = bot_2d_ccw[i];
            let t_pt = outer_2d[j];
            let d = (b_pt[0] - t_pt[0]).hypot(b_pt[1] - t_pt[1]);
            let vb = bot_v_ccw[i];
            let vt = top_v_ccw[j];
            if !d.is_finite()
                || d > MAX_GAP_MM
                || !vertical_edge_pairs.contains(&(vb.min(vt), vb.max(vt)))
            {
                ok = false;
                break;
            }
            shift_gap = shift_gap.max(d);
        }
        if ok && matched_shift.replace((shift, shift_gap)).is_some() {
            return Err(invalid(shell_id));
        }
    }
    let Some((outer_shift, outer_vert_gap)) = matched_shift else {
        return Err(invalid(shell_id));
    };
    max_gap = max_gap.max(outer_vert_gap);

    // Validate every cylindrical wall face with full physical lever-arm proofs,
    // directed combined original-to-canonical bounds, order-invariant circle-to-circle
    // bounds, and complete C48 periodic PCURVE validation.
    let any_pcurves = edges.values().any(|e| !e.pcurves.is_empty());
    struct CheckedCyl {
        face_id: u64,
        cyl_pl: Placement,
        center_2d: [f64; 2],
        radius_mm: f64,
        z_lo: f64,
        z_hi: f64,
        cyl_tilt_gap: f64,
        bot_edge_id: u64,
        bot_use_fwd: bool,
        bot_circle_pl: Placement,
        bot_circle_r: f64,
        top_edge_id: u64,
        top_use_fwd: bool,
        top_circle_pl: Placement,
        top_circle_r: f64,
        seam_edge_id: u64,
        bot_vertex_id: u64,
        top_vertex_id: u64,
        bot_vertex_pt: Point,
        top_vertex_pt: Point,
        seam_azimuth_rad: f64,
        lat_area: f64,
    }
    let mut checked_cyls = Vec::with_capacity(cyl_faces.len());
    for &cf in &cyl_faces {
        let ExternalAnalyticFaceSupport::Cylinder {
            placement: cyl_pl,
            radius_mm: cyl_r,
        } = cf.support
        else {
            return Err(invalid(cf.id));
        };
        if cf.same_sense || cf.uses.len() != 4 {
            return Err(invalid(cf.id));
        }
        let mut circle_uses = Vec::new();
        let mut seam_uses = Vec::new();
        for u in &cf.uses {
            match edges[&u.edge_id].curve {
                Curve3d::Circle { .. } => circle_uses.push((u.edge_id, u.forward)),
                Curve3d::Line { .. } => seam_uses.push((u.edge_id, u.forward)),
            }
        }
        if circle_uses.len() != 2
            || circle_uses[0].0 == circle_uses[1].0
            || seam_uses.len() != 2
            || seam_uses[0].0 != seam_uses[1].0
            || seam_uses[0].1 == seam_uses[1].1
        {
            return Err(invalid(cf.id));
        }
        let get_c = |eid: u64| -> Result<(Placement, f64, Point, u64, [f64; 3]), StepError> {
            let e = &edges[&eid];
            let Curve3d::Circle {
                placement,
                radius_mm,
            } = e.curve
            else {
                return Err(invalid(eid));
            };
            if e.start_id != e.end_id || e.is_seam || radius_mm <= MAX_GAP_MM {
                return Err(invalid(eid));
            }
            let lf = to_local(&frame, placement.origin);
            Ok((placement, radius_mm, e.start_pt, e.start_id, lf))
        };
        let c0 = get_c(circle_uses[0].0)?;
        let c1 = get_c(circle_uses[1].0)?;
        let (
            (eb_id, eb_fwd, (cp_b, r_b, b_pt, vb_id, lf_b)),
            (et_id, et_fwd, (cp_t, r_t, t_pt, vt_id, lf_t)),
        ) = if c0.4[2] < c1.4[2] {
            (
                (circle_uses[0].0, circle_uses[0].1, c0),
                (circle_uses[1].0, circle_uses[1].1, c1),
            )
        } else {
            (
                (circle_uses[1].0, circle_uses[1].1, c1),
                (circle_uses[0].0, circle_uses[0].1, c0),
            )
        };
        let z_lo = lf_b[2];
        let z_hi = lf_t[2];
        if z_hi - z_lo <= MAX_GAP_MM || z_lo < -MAX_GAP_MM || z_hi > height_mm + MAX_GAP_MM {
            return Err(invalid(cf.id));
        }

        // Physical lever-arm axis/tilt proofs + directed original-to-canonical
        // + order-invariant circle-to-circle bounds.
        let cb_cyl = to_local(&cyl_pl, cp_b.origin);
        let ct_cyl = to_local(&cyl_pl, cp_t.origin);
        let axis_dist_b = cb_cyl[0].hypot(cb_cyl[1]);
        let axis_dist_t = ct_cyl[0].hypot(ct_cyl[1]);
        let coaxial_err = (lf_b[0] - lf_t[0]).hypot(lf_b[1] - lf_t[1]);
        let r_err_b = (r_b - cyl_r).abs();
        let r_err_t = (r_t - cyl_r).abs();
        let cb_cyl_tilt = aligned_normal_gap(cp_b.z, cyl_pl.z, r_b);
        let ct_cyl_tilt = aligned_normal_gap(cp_t.z, cyl_pl.z, r_t);
        let lever = (z_hi - z_lo)
            .max(cyl_r)
            .max(cb_cyl[2].abs())
            .max(ct_cyl[2].abs());
        let cyl_tilt_gap = aligned_normal_gap(cyl_pl.z, frame.z, lever);
        let gap_b = axis_dist_b + r_err_b + cb_cyl_tilt;
        let gap_t = axis_dist_t + r_err_t + ct_cyl_tilt;

        let cyl_center_2d = [lf_b[0], lf_b[1]];
        let can_lo_origin = frame.transform([cyl_center_2d[0], cyl_center_2d[1], z_lo])?;
        let can_hi_origin = frame.transform([cyl_center_2d[0], cyl_center_2d[1], z_hi])?;
        let canon_lo_gap = distance(cp_b.origin, can_lo_origin)
            + r_err_b
            + aligned_normal_gap(cp_b.z, frame.z, r_b.max(cyl_r));
        let canon_hi_gap = distance(cp_t.origin, can_hi_origin)
            + r_err_t
            + aligned_normal_gap(cp_t.z, frame.z, r_t.max(cyl_r));
        let can_b_in_cyl = to_local(&cyl_pl, can_lo_origin);
        let can_t_in_cyl = to_local(&cyl_pl, can_hi_origin);
        let canon_cyl_gap = can_b_in_cyl[0]
            .hypot(can_b_in_cyl[1])
            .max(can_t_in_cyl[0].hypot(can_t_in_cyl[1]))
            + cyl_tilt_gap;
        let cap_to_cap_gap =
            coaxial_err + (r_b - r_t).abs() + aligned_normal_gap(cp_b.z, cp_t.z, r_b.max(r_t));

        if !gap_b.is_finite()
            || !gap_t.is_finite()
            || !cyl_tilt_gap.is_finite()
            || !coaxial_err.is_finite()
            || !canon_lo_gap.is_finite()
            || !canon_hi_gap.is_finite()
            || !canon_cyl_gap.is_finite()
            || !cap_to_cap_gap.is_finite()
            || gap_b > MAX_GAP_MM
            || gap_t > MAX_GAP_MM
            || cyl_tilt_gap > MAX_GAP_MM
            || coaxial_err > MAX_GAP_MM
            || canon_lo_gap > MAX_GAP_MM
            || canon_hi_gap > MAX_GAP_MM
            || canon_cyl_gap > MAX_GAP_MM
            || cap_to_cap_gap > MAX_GAP_MM
        {
            return Err(invalid(cf.id));
        }
        max_gap = max_gap
            .max(gap_b)
            .max(gap_t)
            .max(cyl_tilt_gap)
            .max(coaxial_err)
            .max(canon_lo_gap)
            .max(canon_hi_gap)
            .max(canon_cyl_gap)
            .max(cap_to_cap_gap);

        let seam_edge = &edges[&seam_uses[0].0];
        if !matches!(seam_edge.curve, Curve3d::Line { .. }) {
            return Err(StepError::UnsupportedEntity(seam_edge.id));
        }
        if !((seam_edge.start_id == vb_id && seam_edge.end_id == vt_id)
            || (seam_edge.start_id == vt_id && seam_edge.end_id == vb_id))
        {
            return Err(invalid(seam_edge.id));
        }
        if any_pcurves && !seam_edge.is_seam {
            return Err(invalid(seam_edge.id));
        }
        let lb_cyl = to_local(&cyl_pl, b_pt);
        let lt_cyl = to_local(&cyl_pl, t_pt);
        let th_b_cyl = lb_cyl[1].atan2(lb_cyl[0]);
        let th_t_cyl = lt_cyl[1].atan2(lt_cyl[0]);
        let seam_ang = check_angle_mod_tau(th_b_cyl, th_t_cyl);
        if !seam_ang.is_finite() || seam_ang > ANGLE_TOL || cyl_r * seam_ang > MAX_GAP_MM {
            return Err(invalid(seam_edge.id));
        }
        max_gap = max_gap.max(cyl_r * seam_ang);

        for (ce_id, z_cyl_expected) in [(eb_id, lb_cyl[2]), (et_id, lt_cyl[2])] {
            let (n, g) =
                cap_periodic_pcurves(&edges[&ce_id], cf.surface_id, z_cyl_expected, scale, 0.0)?;
            if any_pcurves && n != 1 {
                return Err(invalid(ce_id));
            }
            validated_pcurves += n;
            max_gap = max_gap.max(g);
        }
        let (n_seam, g_seam) = periodic_seam_pcurves(
            seam_edge,
            cf.surface_id,
            th_b_cyl,
            lb_cyl[2],
            lt_cyl[2],
            scale,
            cyl_r,
        )?;
        if any_pcurves && n_seam != 2 {
            return Err(invalid(seam_edge.id));
        }
        validated_pcurves += n_seam;
        max_gap = max_gap.max(g_seam);

        let lb_frame = to_local(&frame, b_pt);
        let seam_az_frame = (lb_frame[1] - cyl_center_2d[1]).atan2(lb_frame[0] - cyl_center_2d[0]);
        let (s_az, c_az) = seam_az_frame.sin_cos();
        let rec_lo = frame.transform([
            cyl_center_2d[0] + cyl_r * c_az,
            cyl_center_2d[1] + cyl_r * s_az,
            z_lo,
        ])?;
        let rec_hi = frame.transform([
            cyl_center_2d[0] + cyl_r * c_az,
            cyl_center_2d[1] + cyl_r * s_az,
            z_hi,
        ])?;
        let canon_seam_gap = distance(rec_lo, b_pt).max(distance(rec_hi, t_pt));
        if !canon_seam_gap.is_finite() || canon_seam_gap > MAX_GAP_MM {
            return Err(invalid(seam_edge.id));
        }
        max_gap = max_gap.max(canon_seam_gap);

        checked_cyls.push(CheckedCyl {
            face_id: cf.id,
            cyl_pl,
            center_2d: cyl_center_2d,
            radius_mm: cyl_r,
            z_lo,
            z_hi,
            cyl_tilt_gap,
            bot_edge_id: eb_id,
            bot_use_fwd: eb_fwd,
            bot_circle_pl: cp_b,
            bot_circle_r: r_b,
            top_edge_id: et_id,
            top_use_fwd: et_fwd,
            top_circle_pl: cp_t,
            top_circle_r: r_t,
            seam_edge_id: seam_edge.id,
            bot_vertex_id: vb_id,
            top_vertex_id: vt_id,
            bot_vertex_pt: b_pt,
            top_vertex_pt: t_pt,
            seam_azimuth_rad: seam_az_frame,
            lat_area: TAU * cyl_r * (z_hi - z_lo),
        });
    }

    let mut used_cyl = vec![false; checked_cyls.len()];
    let mut matched_bot_cap = BTreeSet::new();
    let mut matched_top_cap = BTreeSet::new();
    let mut face_areas: BTreeMap<u64, f64> = BTreeMap::new();

    // Match every blind cylindrical pocket floor disk face.
    let mut pockets = Vec::with_capacity(disk_faces.len());
    for &df in &disk_faces {
        let (fl_plane, fl_n) = plane_info(df)?;
        let nd = dot(fl_n, frame.z);
        let from_top = if nd >= 1.0 - ANGLE_TOL {
            true
        } else if nd <= -1.0 + ANGLE_TOL {
            false
        } else {
            return Err(invalid(df.id));
        };
        let fl_info = parse_circle_use(
            df,
            &fl_plane,
            &df.loops[0].1[0],
            None,
            &mut max_gap,
            &mut validated_pcurves,
        )?;
        let disk_tilt = aligned_normal_gap(fl_plane.z, frame.z, fl_info.radius_mm);
        if !disk_tilt.is_finite() || disk_tilt > MAX_GAP_MM || from_top != fl_info.ccw_plus_z {
            return Err(invalid(df.id));
        }
        max_gap = max_gap.max(disk_tilt);
        let z_fl = fl_info.z_frame;
        if z_fl <= MAX_GAP_MM || z_fl >= height_mm - MAX_GAP_MM {
            return Err(invalid(df.id));
        }
        let ci = if from_top {
            let mut found = None;
            for (i, c) in checked_cyls.iter().enumerate() {
                if !used_cyl[i] && c.bot_edge_id == fl_info.edge_id {
                    if found.is_some() {
                        return Err(invalid(df.id));
                    }
                    found = Some(i);
                }
            }
            let Some(i) = found else {
                return Err(invalid(df.id));
            };
            let c = &checked_cyls[i];
            let Some(top_h) = top_parsed.hole_edges.get(&c.top_edge_id) else {
                return Err(invalid(c.face_id));
            };
            if !matched_top_cap.insert(c.top_edge_id)
                || (c.z_lo - z_fl).abs() > MAX_GAP_MM
                || (c.z_hi - height_mm).abs() > MAX_GAP_MM
                || c.bot_use_fwd != !fl_info.forward
                || c.top_use_fwd != !top_h.forward
            {
                return Err(invalid(c.face_id));
            }
            i
        } else {
            let mut found = None;
            for (i, c) in checked_cyls.iter().enumerate() {
                if !used_cyl[i] && c.top_edge_id == fl_info.edge_id {
                    if found.is_some() {
                        return Err(invalid(df.id));
                    }
                    found = Some(i);
                }
            }
            let Some(i) = found else {
                return Err(invalid(df.id));
            };
            let c = &checked_cyls[i];
            let Some(bot_h) = bot_parsed.hole_edges.get(&c.bot_edge_id) else {
                return Err(invalid(c.face_id));
            };
            if !matched_bot_cap.insert(c.bot_edge_id)
                || (c.z_hi - z_fl).abs() > MAX_GAP_MM
                || c.z_lo.abs() > MAX_GAP_MM
                || c.top_use_fwd != !fl_info.forward
                || c.bot_use_fwd != !bot_h.forward
            {
                return Err(invalid(c.face_id));
            }
            i
        };
        used_cyl[ci] = true;
        let c = &checked_cyls[ci];
        let depth_mm = if from_top { height_mm - z_fl } else { z_fl };
        face_areas.insert(c.face_id, c.lat_area);
        face_areas.insert(df.id, PI * c.radius_mm * c.radius_mm);
        pockets.push(BlindCylPocket {
            cyl_face_id: c.face_id,
            floor_face_id: df.id,
            floor_plane: fl_plane,
            floor_same_sense: df.same_sense,
            from_top,
            center_2d: c.center_2d,
            radius_mm: c.radius_mm,
            depth_mm,
            bot_circle_edge_id: c.bot_edge_id,
            top_circle_edge_id: c.top_edge_id,
            seam_edge_id: c.seam_edge_id,
            bot_vertex_id: c.bot_vertex_id,
            top_vertex_id: c.top_vertex_id,
            bot_vertex_pt: c.bot_vertex_pt,
            top_vertex_pt: c.top_vertex_pt,
            seam_azimuth_rad: c.seam_azimuth_rad,
        });
    }

    // Match every counterbore annular shoulder face + coaxial bore/pilot cylinders.
    let mut counterbores = Vec::with_capacity(shoulder_faces.len());
    for &sf in &shoulder_faces {
        let (sh_plane, sh_n) = plane_info(sf)?;
        let nd = dot(sh_n, frame.z);
        let from_top = if nd >= 1.0 - ANGLE_TOL {
            true
        } else if nd <= -1.0 + ANGLE_TOL {
            false
        } else {
            return Err(invalid(sf.id));
        };
        let c0 = parse_circle_use(
            sf,
            &sh_plane,
            &sf.loops[0].1[0],
            None,
            &mut max_gap,
            &mut validated_pcurves,
        )?;
        let c1 = parse_circle_use(
            sf,
            &sh_plane,
            &sf.loops[1].1[0],
            Some(c0.z_frame),
            &mut max_gap,
            &mut validated_pcurves,
        )?;
        if c0.edge_id == c1.edge_id {
            return Err(invalid(sf.id));
        }
        let sh_c_err = (c0.center_2d[0] - c1.center_2d[0]).hypot(c0.center_2d[1] - c1.center_2d[1]);
        let (sh_outer, sh_inner) = if c0.radius_mm > c1.radius_mm + MAX_GAP_MM {
            (c0, c1)
        } else if c1.radius_mm > c0.radius_mm + MAX_GAP_MM {
            (c1, c0)
        } else {
            return Err(invalid(sf.id));
        };
        let sh_tilt = aligned_normal_gap(sh_plane.z, frame.z, sh_outer.radius_mm);
        if !sh_c_err.is_finite()
            || !sh_tilt.is_finite()
            || sh_c_err > MAX_GAP_MM
            || sh_tilt > MAX_GAP_MM
        {
            return Err(invalid(sf.id));
        }
        max_gap = max_gap.max(sh_c_err).max(sh_tilt);
        // Outer circle is CCW around outward normal; inner circle is CW around outward normal.
        if from_top != sh_outer.ccw_plus_z || from_top == sh_inner.ccw_plus_z {
            return Err(invalid(sf.id));
        }
        let z_step = sh_outer.z_frame;
        if z_step <= MAX_GAP_MM || z_step >= height_mm - MAX_GAP_MM {
            return Err(invalid(sf.id));
        }

        let (bore_idx, pilot_idx) = if from_top {
            let mut b_found = None;
            let mut p_found = None;
            for (i, c) in checked_cyls.iter().enumerate() {
                if used_cyl[i] {
                    continue;
                }
                if c.bot_edge_id == sh_outer.edge_id {
                    if b_found.is_some() {
                        return Err(invalid(sf.id));
                    }
                    b_found = Some(i);
                } else if c.top_edge_id == sh_inner.edge_id {
                    if p_found.is_some() {
                        return Err(invalid(sf.id));
                    }
                    p_found = Some(i);
                }
            }
            let (Some(bi), Some(pi)) = (b_found, p_found) else {
                return Err(invalid(sf.id));
            };
            if bi == pi {
                return Err(invalid(sf.id));
            }
            let bc = &checked_cyls[bi];
            let pc = &checked_cyls[pi];
            let Some(top_h) = top_parsed.hole_edges.get(&bc.top_edge_id) else {
                return Err(invalid(bc.face_id));
            };
            let Some(bot_h) = bot_parsed.hole_edges.get(&pc.bot_edge_id) else {
                return Err(invalid(pc.face_id));
            };
            if !matched_top_cap.insert(bc.top_edge_id)
                || !matched_bot_cap.insert(pc.bot_edge_id)
                || (bc.z_lo - z_step).abs() > MAX_GAP_MM
                || (bc.z_hi - height_mm).abs() > MAX_GAP_MM
                || pc.z_lo.abs() > MAX_GAP_MM
                || (pc.z_hi - z_step).abs() > MAX_GAP_MM
                || bc.bot_use_fwd != !sh_outer.forward
                || bc.top_use_fwd != !top_h.forward
                || pc.top_use_fwd != !sh_inner.forward
                || pc.bot_use_fwd != !bot_h.forward
            {
                return Err(invalid(sf.id));
            }
            (bi, pi)
        } else {
            let mut b_found = None;
            let mut p_found = None;
            for (i, c) in checked_cyls.iter().enumerate() {
                if used_cyl[i] {
                    continue;
                }
                if c.top_edge_id == sh_outer.edge_id {
                    if b_found.is_some() {
                        return Err(invalid(sf.id));
                    }
                    b_found = Some(i);
                } else if c.bot_edge_id == sh_inner.edge_id {
                    if p_found.is_some() {
                        return Err(invalid(sf.id));
                    }
                    p_found = Some(i);
                }
            }
            let (Some(bi), Some(pi)) = (b_found, p_found) else {
                return Err(invalid(sf.id));
            };
            if bi == pi {
                return Err(invalid(sf.id));
            }
            let bc = &checked_cyls[bi];
            let pc = &checked_cyls[pi];
            let Some(bot_h) = bot_parsed.hole_edges.get(&bc.bot_edge_id) else {
                return Err(invalid(bc.face_id));
            };
            let Some(top_h) = top_parsed.hole_edges.get(&pc.top_edge_id) else {
                return Err(invalid(pc.face_id));
            };
            if !matched_bot_cap.insert(bc.bot_edge_id)
                || !matched_top_cap.insert(pc.top_edge_id)
                || bc.z_lo.abs() > MAX_GAP_MM
                || (bc.z_hi - z_step).abs() > MAX_GAP_MM
                || (pc.z_lo - z_step).abs() > MAX_GAP_MM
                || (pc.z_hi - height_mm).abs() > MAX_GAP_MM
                || bc.top_use_fwd != !sh_outer.forward
                || bc.bot_use_fwd != !bot_h.forward
                || pc.bot_use_fwd != !sh_inner.forward
                || pc.top_use_fwd != !top_h.forward
            {
                return Err(invalid(sf.id));
            }
            (bi, pi)
        };

        let bc = &checked_cyls[bore_idx];
        let pc = &checked_cyls[pilot_idx];
        if bc.radius_mm <= pc.radius_mm + MAX_GAP_MM {
            return Err(invalid(sf.id));
        }

        // Directed combined original-to-canonical whole-domain bounds across
        // BOTH bore and pilot stages against the single canonical center bc.center_2d.
        let cb_center = bc.center_2d;
        let stage_coax = (cb_center[0] - pc.center_2d[0]).hypot(cb_center[1] - pc.center_2d[1]);
        let can_p_lo = frame.transform([cb_center[0], cb_center[1], pc.z_lo])?;
        let can_p_hi = frame.transform([cb_center[0], cb_center[1], pc.z_hi])?;
        let pilot_canon_lo_gap = distance(pc.bot_circle_pl.origin, can_p_lo)
            + (pc.bot_circle_r - pc.radius_mm).abs()
            + aligned_normal_gap(
                pc.bot_circle_pl.z,
                frame.z,
                pc.bot_circle_r.max(pc.radius_mm),
            );
        let pilot_canon_hi_gap = distance(pc.top_circle_pl.origin, can_p_hi)
            + (pc.top_circle_r - pc.radius_mm).abs()
            + aligned_normal_gap(
                pc.top_circle_pl.z,
                frame.z,
                pc.top_circle_r.max(pc.radius_mm),
            );
        let cp_lo_in_cyl = to_local(&pc.cyl_pl, can_p_lo);
        let cp_hi_in_cyl = to_local(&pc.cyl_pl, can_p_hi);
        let pilot_canon_cyl_gap = cp_lo_in_cyl[0]
            .hypot(cp_lo_in_cyl[1])
            .max(cp_hi_in_cyl[0].hypot(cp_hi_in_cyl[1]))
            + pc.cyl_tilt_gap;
        let (ps_az, pc_az) = pc.seam_azimuth_rad.sin_cos();
        let rec_p_lo = frame.transform([
            cb_center[0] + pc.radius_mm * pc_az,
            cb_center[1] + pc.radius_mm * ps_az,
            pc.z_lo,
        ])?;
        let rec_p_hi = frame.transform([
            cb_center[0] + pc.radius_mm * pc_az,
            cb_center[1] + pc.radius_mm * ps_az,
            pc.z_hi,
        ])?;
        let pilot_canon_seam_gap =
            distance(rec_p_lo, pc.bot_vertex_pt).max(distance(rec_p_hi, pc.top_vertex_pt));

        if !stage_coax.is_finite()
            || !pilot_canon_lo_gap.is_finite()
            || !pilot_canon_hi_gap.is_finite()
            || !pilot_canon_cyl_gap.is_finite()
            || !pilot_canon_seam_gap.is_finite()
            || stage_coax > MAX_GAP_MM
            || pilot_canon_lo_gap > MAX_GAP_MM
            || pilot_canon_hi_gap > MAX_GAP_MM
            || pilot_canon_cyl_gap > MAX_GAP_MM
            || pilot_canon_seam_gap > MAX_GAP_MM
        {
            return Err(invalid(sf.id));
        }
        max_gap = max_gap
            .max(stage_coax)
            .max(pilot_canon_lo_gap)
            .max(pilot_canon_hi_gap)
            .max(pilot_canon_cyl_gap)
            .max(pilot_canon_seam_gap);

        used_cyl[bore_idx] = true;
        used_cyl[pilot_idx] = true;
        let bore_depth_mm = if from_top { height_mm - z_step } else { z_step };
        let sh_area = PI * (bc.radius_mm * bc.radius_mm - pc.radius_mm * pc.radius_mm);
        face_areas.insert(bc.face_id, bc.lat_area);
        face_areas.insert(pc.face_id, pc.lat_area);
        face_areas.insert(sf.id, sh_area);

        counterbores.push(CounterboreThroughHole {
            bore_cyl_face_id: bc.face_id,
            pilot_cyl_face_id: pc.face_id,
            shoulder_face_id: sf.id,
            shoulder_plane: sh_plane,
            shoulder_same_sense: sf.same_sense,
            from_top,
            center_2d: cb_center,
            r_bore_mm: bc.radius_mm,
            r_pilot_mm: pc.radius_mm,
            bore_depth_mm,
            bore_bot_circle_edge_id: bc.bot_edge_id,
            bore_top_circle_edge_id: bc.top_edge_id,
            bore_seam_edge_id: bc.seam_edge_id,
            bore_bot_vertex_id: bc.bot_vertex_id,
            bore_top_vertex_id: bc.top_vertex_id,
            bore_bot_vertex_pt: bc.bot_vertex_pt,
            bore_top_vertex_pt: bc.top_vertex_pt,
            bore_seam_azimuth_rad: bc.seam_azimuth_rad,
            pilot_bot_circle_edge_id: pc.bot_edge_id,
            pilot_top_circle_edge_id: pc.top_edge_id,
            pilot_seam_edge_id: pc.seam_edge_id,
            pilot_bot_vertex_id: pc.bot_vertex_id,
            pilot_top_vertex_id: pc.top_vertex_id,
            pilot_bot_vertex_pt: pc.bot_vertex_pt,
            pilot_top_vertex_pt: pc.top_vertex_pt,
            pilot_seam_azimuth_rad: pc.seam_azimuth_rad,
        });
    }

    // Every cylindrical wall and every cap circular hole loop must be consumed.
    if used_cyl.iter().any(|&u| !u)
        || matched_bot_cap.len() != bot_parsed.hole_edges.len()
        || matched_top_cap.len() != top_parsed.hole_edges.len()
    {
        return Err(invalid(shell_id));
    }

    // Reject omitted or mixed PCURVEs: when any edge supplies PCURVEs, every edge
    // in the solid must supply both incident face PCURVEs (2 per edge).
    if any_pcurves
        && (validated_pcurves != 2 * edges.len() || edges.values().any(|e| e.pcurves.len() != 2))
    {
        return Err(invalid(shell_id));
    }

    // Strict 2D containment inside outer_2d & pairwise disjointness across all
    // pockets and counterbores for BOTH the canonical replacement AND the actual
    // original source circular rings and finite-height cylinders.
    let mut cavity_disks: Vec<([f64; 2], f64, u64)> =
        Vec::with_capacity(pockets.len() + counterbores.len());
    for pk in &pockets {
        cavity_disks.push((pk.center_2d, pk.radius_mm, pk.cyl_face_id));
    }
    for cb in &counterbores {
        cavity_disks.push((cb.center_2d, cb.r_bore_mm, cb.bore_cyl_face_id));
    }

    let check_circle_inside_ring =
        |c: [f64; 2], r: f64, ring: &[[f64; 2]], fid: u64| -> Result<(), StepError> {
            if !stepped_point_in_ring_strict_2d(c, ring) {
                return Err(invalid(fid));
            }
            for i in 0..ring.len() {
                let d = stepped_pt_seg_dist_2d(c, ring[i], ring[(i + 1) % ring.len()]);
                if !d.is_finite() || d <= r + MAX_GAP_MM {
                    return Err(invalid(fid));
                }
            }
            Ok(())
        };

    struct OrigSectionSpan {
        face_id: u64,
        lo_c: [f64; 2],
        lo_r: f64,
        hi_c: [f64; 2],
        hi_r: f64,
        cyl_lo_2d: [f64; 2],
        cyl_hi_2d: [f64; 2],
        cyl_r_eff: f64,
    }
    let build_orig_span = |cc: &CheckedCyl| -> Result<OrigSectionSpan, StepError> {
        let lo_l = to_local(&frame, cc.bot_circle_pl.origin);
        let hi_l = to_local(&frame, cc.top_circle_pl.origin);
        let cyl_o_l = to_local(&frame, cc.cyl_pl.origin);
        let cyl_a_l = [
            dot(cc.cyl_pl.z, frame.x),
            dot(cc.cyl_pl.z, frame.y),
            dot(cc.cyl_pl.z, frame.z),
        ];
        if !cyl_a_l[2].is_finite() || cyl_a_l[2].abs() < 1.0 - ANGLE_TOL {
            return Err(invalid(cc.face_id));
        }
        let t_lo = (cc.z_lo - cyl_o_l[2]) / cyl_a_l[2];
        let t_hi = (cc.z_hi - cyl_o_l[2]) / cyl_a_l[2];
        let cyl_lo_2d = [
            cyl_o_l[0] + t_lo * cyl_a_l[0],
            cyl_o_l[1] + t_lo * cyl_a_l[1],
        ];
        let cyl_hi_2d = [
            cyl_o_l[0] + t_hi * cyl_a_l[0],
            cyl_o_l[1] + t_hi * cyl_a_l[1],
        ];
        let cyl_r_eff = cc.radius_mm / cyl_a_l[2].abs();
        if !cyl_r_eff.is_finite() {
            return Err(invalid(cc.face_id));
        }
        Ok(OrigSectionSpan {
            face_id: cc.face_id,
            lo_c: [lo_l[0], lo_l[1]],
            lo_r: cc.bot_circle_r,
            hi_c: [hi_l[0], hi_l[1]],
            hi_r: cc.top_circle_r,
            cyl_lo_2d,
            cyl_hi_2d,
            cyl_r_eff,
        })
    };

    let cyl_by_face: BTreeMap<u64, &CheckedCyl> =
        checked_cyls.iter().map(|cc| (cc.face_id, cc)).collect();
    let mut cavity_orig_sections: Vec<Vec<OrigSectionSpan>> =
        Vec::with_capacity(pockets.len() + counterbores.len());
    for pk in &pockets {
        cavity_orig_sections.push(vec![build_orig_span(cyl_by_face[&pk.cyl_face_id])?]);
    }
    for cb in &counterbores {
        cavity_orig_sections.push(vec![
            build_orig_span(cyl_by_face[&cb.bore_cyl_face_id])?,
            build_orig_span(cyl_by_face[&cb.pilot_cyl_face_id])?,
        ]);
    }

    for (&(c, r, fid), sections) in cavity_disks.iter().zip(&cavity_orig_sections) {
        check_circle_inside_ring(c, r, &outer_2d, fid)?;
        for s in sections {
            check_circle_inside_ring(s.lo_c, s.lo_r, bot_2d_ccw, s.face_id)?;
            check_circle_inside_ring(s.hi_c, s.hi_r, &outer_2d, s.face_id)?;
            check_circle_inside_ring(s.cyl_lo_2d, s.cyl_r_eff, bot_2d_ccw, s.face_id)?;
            check_circle_inside_ring(s.cyl_hi_2d, s.cyl_r_eff, &outer_2d, s.face_id)?;
            for i in 0..n_outer {
                let i_next = (i + 1) % n_outer;
                let j = (i + outer_shift) % n_outer;
                let j_next = (i + 1 + outer_shift) % n_outer;
                let b0 = bot_2d_ccw[i];
                let b1 = bot_2d_ccw[i_next];
                let t0 = outer_2d[j];
                let t1 = outer_2d[j_next];
                let wall_drift = (b0[0] - t0[0])
                    .hypot(b0[1] - t0[1])
                    .max((b1[0] - t1[0]).hypot(b1[1] - t1[1]));
                let d_wall = seg_seg_dist_2d(s.cyl_lo_2d, s.cyl_hi_2d, b0, b1) - wall_drift;
                if !d_wall.is_finite() || d_wall <= s.cyl_r_eff + MAX_GAP_MM {
                    return Err(invalid(s.face_id));
                }
            }
        }
    }
    // Conservative 3D axial Z-extent certificate for blind pockets (canonical floor,
    // original floor circle tilt, original floor support PLANE over full disk radius,
    // original cylinder span, and seam vertex). Used ONLY to certify opposite-face
    // blind pockets that are strictly separated in Z (> MAX_GAP_MM).
    struct BlindPocketZBounds {
        from_top: bool,
        z_can_floor: f64,
        orig_z_min: f64,
        orig_z_max: f64,
        directed_source: Option<(f64, f64)>,
    }
    let source_frame = axial_source::frame(file, bot_face, top_face).ok();
    let mut pocket_z_bounds = Vec::with_capacity(pockets.len());
    for (pi, pk) in pockets.iter().enumerate() {
        let cc = cyl_by_face[&pk.cyl_face_id];
        let s = &cavity_orig_sections[pi][0];
        let z_can_floor = if pk.from_top {
            height_mm - pk.depth_mm
        } else {
            pk.depth_mm
        };
        let (cp_fl, r_fl, v_fl) = if pk.from_top {
            (cc.bot_circle_pl, cc.bot_circle_r, cc.bot_vertex_pt)
        } else {
            (cc.top_circle_pl, cc.top_circle_r, cc.top_vertex_pt)
        };
        let c_fl_l = to_local(&frame, cp_fl.origin);
        let c_tilt_dz = r_fl * norm(cross(cp_fl.z, frame.z));
        let v_fl_z = to_local(&frame, v_fl)[2];
        let fl_pl = &pk.floor_plane;
        let nz = dot(fl_pl.z, frame.z);
        if !nz.is_finite() || nz.abs() < 1.0 - ANGLE_TOL {
            return Err(invalid(pk.floor_face_id));
        }
        let p_dist = dot(sub(cp_fl.origin, fl_pl.origin), fl_pl.z);
        let z_plane_c = c_fl_l[2] - p_dist / nz;
        let r_disk = r_fl.max(s.cyl_r_eff);
        let p_tilt_dz = r_disk * norm(cross(fl_pl.z, frame.z)) / nz.abs();
        let orig_z_min = z_can_floor
            .min(cc.z_lo)
            .min(c_fl_l[2] - c_tilt_dz)
            .min(z_plane_c - p_tilt_dz)
            .min(v_fl_z);
        let orig_z_max = z_can_floor
            .max(cc.z_hi)
            .max(c_fl_l[2] + c_tilt_dz)
            .max(z_plane_c + p_tilt_dz)
            .max(v_fl_z);
        if !orig_z_min.is_finite() || !orig_z_max.is_finite() {
            return Err(invalid(pk.floor_face_id));
        }
        let directed_source = source_frame.and_then(|source_frame| {
            let cy = faces.iter().find(|f| f.id == pk.cyl_face_id)?.surface_id;
            let fl = faces.iter().find(|f| f.id == pk.floor_face_id)?.surface_id;
            let (cap, floor_edge, cap_edge, floor_vertex, cap_vertex) = if pk.from_top {
                (
                    top_face.surface_id,
                    cc.bot_edge_id,
                    cc.top_edge_id,
                    cc.bot_vertex_id,
                    cc.top_vertex_id,
                )
            } else {
                (
                    bot_face.surface_id,
                    cc.top_edge_id,
                    cc.bot_edge_id,
                    cc.top_vertex_id,
                    cc.bot_vertex_id,
                )
            };
            axial_source::bounds(
                file,
                source_frame,
                cy,
                fl,
                cap,
                floor_edge,
                cap_edge,
                floor_vertex,
                cap_vertex,
                z_can_floor,
            )
        });
        pocket_z_bounds.push(BlindPocketZBounds {
            from_top: pk.from_top,
            z_can_floor,
            orig_z_min,
            orig_z_max,
            directed_source,
        });
    }

    let opposite_pockets_3d_axially_disjoint = |i: usize, j: usize| -> bool {
        if i >= pocket_z_bounds.len() || j >= pocket_z_bounds.len() {
            return false;
        }
        let bi = &pocket_z_bounds[i];
        let bj = &pocket_z_bounds[j];
        if bi.from_top == bj.from_top {
            return false;
        }
        let (top_b, bot_b) = if bi.from_top { (bi, bj) } else { (bj, bi) };
        let can_sep = top_b.z_can_floor - bot_b.z_can_floor;
        let orig_sep = top_b.orig_z_min - bot_b.orig_z_max;
        // Preserve the original admitted physical profile and require the
        // new lower bound over exact decimal conversion plus directed source
        // geometry. If unresolved, only the independent original XY guard
        // may establish separation.
        let directed = match (top_b.directed_source, bot_b.directed_source) {
            (Some((top_lo, _)), Some((_, bot_hi))) => {
                axial_source::strictly_separated(top_lo, bot_hi, MAX_GAP_MM)
            }
            _ => false,
        };
        can_sep.is_finite()
            && orig_sep.is_finite()
            && can_sep > MAX_GAP_MM
            && orig_sep > MAX_GAP_MM
            && axial_source::strictly_separated(top_b.z_can_floor, bot_b.z_can_floor, MAX_GAP_MM)
            && directed
    };

    for i in 0..cavity_disks.len() {
        for j in (i + 1)..cavity_disks.len() {
            if opposite_pockets_3d_axially_disjoint(i, j) {
                continue;
            }
            let d = (cavity_disks[i].0[0] - cavity_disks[j].0[0])
                .hypot(cavity_disks[i].0[1] - cavity_disks[j].0[1]);
            if !d.is_finite() || d <= cavity_disks[i].1 + cavity_disks[j].1 + MAX_GAP_MM {
                return Err(invalid(shell_id));
            }
            for si in &cavity_orig_sections[i] {
                for sj in &cavity_orig_sections[j] {
                    for (ci, ri) in [(si.lo_c, si.lo_r), (si.hi_c, si.hi_r)] {
                        for (cj, rj) in [(sj.lo_c, sj.lo_r), (sj.hi_c, sj.hi_r)] {
                            let dc = (ci[0] - cj[0]).hypot(ci[1] - cj[1]);
                            if !dc.is_finite() || dc <= ri + rj + MAX_GAP_MM {
                                return Err(invalid(shell_id));
                            }
                        }
                    }
                    let d_cyl =
                        seg_seg_dist_2d(si.cyl_lo_2d, si.cyl_hi_2d, sj.cyl_lo_2d, sj.cyl_hi_2d);
                    if !d_cyl.is_finite() || d_cyl <= si.cyl_r_eff + sj.cyl_r_eff + MAX_GAP_MM {
                        return Err(invalid(shell_id));
                    }
                }
            }
        }
    }

    // Exact analytic volume, surface area, and 3D centroid via Green's theorem.
    let [m1, mu, mv, _, _, _] = stepped_green_moments_2d(&outer_2d);
    let mut vol = m1 * height_mm;
    let mut mx = mu * height_mm;
    let mut my = mv * height_mm;
    let mut mz = m1 * height_mm * (0.5 * height_mm);
    let mut bot_cap_cut = 0.0_f64;
    let mut top_cap_cut = 0.0_f64;
    let mut internal_area = 0.0_f64;

    for pk in &pockets {
        let a_pk = PI * pk.radius_mm * pk.radius_mm;
        let v_pk = a_pk * pk.depth_mm;
        let z_mid = if pk.from_top {
            height_mm - 0.5 * pk.depth_mm
        } else {
            0.5 * pk.depth_mm
        };
        vol -= v_pk;
        mx -= v_pk * pk.center_2d[0];
        my -= v_pk * pk.center_2d[1];
        mz -= v_pk * z_mid;
        if pk.from_top {
            top_cap_cut += a_pk;
        } else {
            bot_cap_cut += a_pk;
        }
        internal_area += a_pk + TAU * pk.radius_mm * pk.depth_mm;
    }

    for cb in &counterbores {
        let a_b = PI * cb.r_bore_mm * cb.r_bore_mm;
        let a_p = PI * cb.r_pilot_mm * cb.r_pilot_mm;
        let pilot_depth = height_mm - cb.bore_depth_mm;
        let v_b = a_b * cb.bore_depth_mm;
        let v_p = a_p * pilot_depth;
        let (zb_mid, zp_mid) = if cb.from_top {
            (height_mm - 0.5 * cb.bore_depth_mm, 0.5 * pilot_depth)
        } else {
            (0.5 * cb.bore_depth_mm, height_mm - 0.5 * pilot_depth)
        };
        vol -= v_b + v_p;
        mx -= (v_b + v_p) * cb.center_2d[0];
        my -= (v_b + v_p) * cb.center_2d[1];
        mz -= v_b * zb_mid + v_p * zp_mid;
        if cb.from_top {
            top_cap_cut += a_b;
            bot_cap_cut += a_p;
        } else {
            bot_cap_cut += a_b;
            top_cap_cut += a_p;
        }
        internal_area +=
            (a_b - a_p) + TAU * cb.r_bore_mm * cb.bore_depth_mm + TAU * cb.r_pilot_mm * pilot_depth;
    }

    let bot_cap_area = bot_parsed.outer_area - bot_cap_cut;
    let top_cap_area = top_parsed.outer_area - top_cap_cut;
    if !vol.is_finite()
        || vol <= MAX_GAP_MM * MAX_GAP_MM * MAX_GAP_MM
        || bot_cap_area <= MAX_GAP_MM * MAX_GAP_MM
        || top_cap_area <= MAX_GAP_MM * MAX_GAP_MM
    {
        return Err(invalid(shell_id));
    }
    face_areas.insert(bot_face.id, bot_cap_area);
    face_areas.insert(top_face.id, top_cap_area);
    let wall_area_sum: f64 = checked_walls.iter().map(|w| w.area_mm2).sum();
    let area_mm2 = bot_cap_area + top_cap_area + wall_area_sum + internal_area;
    let centroid_mm = frame.transform([mx / vol, my / vol, mz / vol])?;

    let vert_list: Vec<(u64, Point)> = vertices.iter().map(|(&k, &p)| (k, p)).collect();
    let vert_index: BTreeMap<u64, usize> = vert_list
        .iter()
        .enumerate()
        .map(|(i, &(id, _))| (id, i))
        .collect();
    let mut bounds_mm = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    for &(_, p) in &vert_list {
        for k in 0..3 {
            bounds_mm[k][0] = bounds_mm[k][0].min(p[k]);
            bounds_mm[k][1] = bounds_mm[k][1].max(p[k]);
        }
    }

    let out_faces: Vec<ExternalAnalyticFace> = faces
        .iter()
        .map(|f| {
            let area = face_areas.get(&f.id).copied().unwrap_or_else(|| {
                checked_walls
                    .iter()
                    .find(|w| w.face_id == f.id)
                    .map(|w| w.area_mm2)
                    .unwrap_or(0.0)
            });
            ExternalAnalyticFace {
                id: f.id,
                surface_id: f.surface_id,
                same_sense: f.same_sense,
                support: f.support,
                area_mm2: area,
            }
        })
        .collect();

    let side_walls: Vec<PlanarFaceLoops> = checked_walls
        .into_iter()
        .map(|w| PlanarFaceLoops {
            face_id: w.face_id,
            plane: w.plane,
            same_sense: w.same_sense,
            vertex_loops: vec![w.v_ids.iter().map(|id| vert_index[id]).collect()],
            edge_loops: vec![w.e_ids],
        })
        .collect();

    // Count unique vertices across outer shell + all cylindrical seam vertices.
    let mut all_vids: BTreeSet<u64> = vert_list.iter().map(|&(id, _)| id).collect();
    for pk in &pockets {
        all_vids.insert(pk.bot_vertex_id);
        all_vids.insert(pk.top_vertex_id);
    }
    for cb in &counterbores {
        all_vids.insert(cb.bore_bot_vertex_id);
        all_vids.insert(cb.bore_top_vertex_id);
        all_vids.insert(cb.pilot_bot_vertex_id);
        all_vids.insert(cb.pilot_top_vertex_id);
    }
    let vertex_count = all_vids.len();
    let edge_count = edges.len();
    let face_count = faces.len();
    // Blind pockets add 0 handles; each through counterbore adds 1 handle.
    let euler_characteristic = 2 - 2 * (counterbores.len() as i64);

    Ok(ExternalAnalyticSolid {
        report: ExternalAnalyticReport {
            kind: ExternalAnalyticSolidKind::PlanarSteppedPocketPrism,
            solid_id,
            shell_id,
            length_scale_mm: scale,
            vertex_count,
            edge_count,
            face_count,
            euler_characteristic,
            volume_mm3: vol,
            area_mm2,
            centroid_mm,
            bounds_mm,
            max_boundary_gap_mm: max_gap,
            validated_pcurve_count: validated_pcurves,
        },
        faces: out_faces,
        geometry: SolidGeometry::PlanarSteppedPocketPrism(Box::new(PlanarSteppedPocketPrismData {
            frame,
            height_mm,
            bot_face_id: bot_face.id,
            bot_plane,
            bot_same_sense: bot_face.same_sense,
            top_face_id: top_face.id,
            top_plane,
            top_same_sense: top_face.same_sense,
            vertex_ids: vert_list.iter().map(|&(id, _)| id).collect(),
            vertices: vert_list.iter().map(|&(_, p)| p).collect(),
            outer_2d,
            bot_outer_v: bot_parsed
                .outer_v_ids
                .iter()
                .map(|id| vert_index[id])
                .collect(),
            bot_outer_e: bot_parsed.outer_e_ids,
            top_outer_v: top_parsed
                .outer_v_ids
                .iter()
                .map(|id| vert_index[id])
                .collect(),
            top_outer_e: top_parsed.outer_e_ids,
            side_walls,
            pockets,
            counterbores,
        })),
    })
}

struct StepOut {
    text: String,
    next: u64,
}

impl StepOut {
    fn new(title: &str) -> Self {
        let header = format!(
            "ISO-10303-21;\nHEADER;\n\
             FILE_DESCRIPTION(('Witness X external analytic solid: {title}'),'2;1');\n\
             FILE_NAME('external-analytic.stp','1970-01-01T00:00:00',(''),(''),'Witness X','Witness X','');\n\
             FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\n\
             ENDSEC;\nDATA;\n\
             #1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n\
             #2=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n\
             #3=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());\n\
             #4=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3)) REPRESENTATION_CONTEXT('',''));\n"
        );
        Self {
            text: header,
            next: 4,
        }
    }

    fn add(&mut self, body: String) -> u64 {
        self.next += 1;
        let id = self.next;
        let _ = writeln!(self.text, "#{id}={body};");
        id
    }

    fn pt3(&mut self, p: Point) -> u64 {
        self.add(format!(
            "CARTESIAN_POINT('',({},{},{}))",
            real(p[0]),
            real(p[1]),
            real(p[2])
        ))
    }

    fn dir3(&mut self, d: Point) -> u64 {
        let n = norm(d);
        self.add(format!(
            "DIRECTION('',({},{},{}))",
            real(d[0] / n),
            real(d[1] / n),
            real(d[2] / n)
        ))
    }

    fn axis2(&mut self, p: &Placement) -> u64 {
        let o = self.pt3(p.origin);
        let z = self.dir3(p.z);
        let x = self.dir3(p.x);
        self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }

    fn line3(&mut self, a: Point, b: Point) -> u64 {
        let o = self.pt3(a);
        let d = self.dir3(sub(b, a));
        let v = self.add(format!("VECTOR('',#{d},1.)"));
        self.add(format!("LINE('',#{o},#{v})"))
    }

    fn finish(mut self, solid_id: u64) -> String {
        let rep = self.add(format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid_id}),#4)"
        ));
        let ac = self.add("APPLICATION_CONTEXT('managed model based 3d engineering')".into());
        let pc = self.add(format!("PRODUCT_CONTEXT('',#{ac},'mechanical')"));
        let pr = self.add(format!(
            "PRODUCT('WX-ANALYTIC','Witness X external analytic solid','',(#{pc}))"
        ));
        let pf = self.add(format!("PRODUCT_DEFINITION_FORMATION('1','',#{pr})"));
        let dc = self.add(format!(
            "PRODUCT_DEFINITION_CONTEXT('part definition',#{ac},'design')"
        ));
        let pd = self.add(format!("PRODUCT_DEFINITION('design','',#{pf},#{dc})"));
        let pds = self.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));
        self.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep})"));
        self.text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
        self.text
    }
}

/// Deterministic AP242 mm/radian STEP export for an admitted
/// `ExternalAnalyticSolid`, preserving exact analytic supports and verifying
/// immediate native round-trip before returning.
pub fn export_external_analytic_solid(solid: &ExternalAnalyticSolid) -> Result<String, StepError> {
    let text = match &solid.geometry {
        SolidGeometry::ConvexPlanar {
            vertices,
            face_polygons,
            ..
        } => {
            let mut w = StepOut::new("convex-planar");
            let vp: Vec<u64> = vertices
                .iter()
                .map(|&p| {
                    let pid = w.pt3(p);
                    w.add(format!("VERTEX_POINT('',#{pid})"))
                })
                .collect();
            let mut edge_ids: BTreeMap<(usize, usize), u64> = BTreeMap::new();
            for (_, _, poly) in face_polygons {
                for i in 0..poly.len() {
                    let a = poly[i];
                    let b = poly[(i + 1) % poly.len()];
                    let key = (a.min(b), a.max(b));
                    if let std::collections::btree_map::Entry::Vacant(e) = edge_ids.entry(key) {
                        let l = w.line3(vertices[key.0], vertices[key.1]);
                        let ec = w.add(format!(
                            "EDGE_CURVE('',#{},#{},#{l},.T.)",
                            vp[key.0], vp[key.1]
                        ));
                        e.insert(ec);
                    }
                }
            }
            let mut f_ids = Vec::with_capacity(face_polygons.len());
            for (plane, same_sense, poly) in face_polygons {
                let ax = w.axis2(plane);
                let pl = w.add(format!("PLANE('',#{ax})"));
                let mut oes = Vec::with_capacity(poly.len());
                for i in 0..poly.len() {
                    let a = poly[i];
                    let b = poly[(i + 1) % poly.len()];
                    let key = (a.min(b), a.max(b));
                    let ec = edge_ids[&key];
                    let ori = if (a, b) == key { ".T." } else { ".F." };
                    oes.push(w.add(format!("ORIENTED_EDGE('',*,*,#{ec},{ori})")));
                }
                let refs = oes
                    .iter()
                    .map(|id| format!("#{id}"))
                    .collect::<Vec<_>>()
                    .join(",");
                let el = w.add(format!("EDGE_LOOP('',({refs}))"));
                let fb = w.add(format!("FACE_OUTER_BOUND('',#{el},.T.)"));
                let ss = if *same_sense { ".T." } else { ".F." };
                f_ids.push(w.add(format!("ADVANCED_FACE('',(#{fb}),#{pl},{ss})")));
            }
            let f_refs = f_ids
                .iter()
                .map(|id| format!("#{id}"))
                .collect::<Vec<_>>()
                .join(",");
            let sh = w.add(format!("CLOSED_SHELL('',({f_refs}))"));
            let sid = w.add(format!("MANIFOLD_SOLID_BREP('ConvexPlanar',#{sh})"));
            w.finish(sid)
        }
        SolidGeometry::Cylinder {
            placement,
            radius_mm,
            z0_mm,
            z1_mm,
        } => {
            let mut w = StepOut::new("cylinder");
            let p_bot = placement.transform([*radius_mm, 0.0, *z0_mm])?;
            let p_top = placement.transform([*radius_mm, 0.0, *z1_mm])?;
            let vb_p = w.pt3(p_bot);
            let vt_p = w.pt3(p_top);
            let vb = w.add(format!("VERTEX_POINT('',#{vb_p})"));
            let vt = w.add(format!("VERTEX_POINT('',#{vt_p})"));

            let cyl_ax = w.axis2(placement);
            let cyl_s = w.add(format!(
                "CYLINDRICAL_SURFACE('',#{cyl_ax},{})",
                real(*radius_mm)
            ));
            let bot_pl_frame = Placement {
                origin: placement.transform([0.0, 0.0, *z0_mm])?,
                ..*placement
            };
            let top_pl_frame = Placement {
                origin: placement.transform([0.0, 0.0, *z1_mm])?,
                ..*placement
            };
            let bot_ax = w.axis2(&bot_pl_frame);
            let top_ax = w.axis2(&top_pl_frame);
            let bot_s = w.add(format!("PLANE('',#{bot_ax})"));
            let top_s = w.add(format!("PLANE('',#{top_ax})"));

            let c_bot = w.add(format!("CIRCLE('',#{bot_ax},{})", real(*radius_mm)));
            let c_top = w.add(format!("CIRCLE('',#{top_ax},{})", real(*radius_mm)));
            let l_seam = w.line3(p_bot, p_top);
            let e_bot = w.add(format!("EDGE_CURVE('',#{vb},#{vb},#{c_bot},.T.)"));
            let e_top = w.add(format!("EDGE_CURVE('',#{vt},#{vt},#{c_top},.T.)"));
            let e_seam = w.add(format!("EDGE_CURVE('',#{vb},#{vt},#{l_seam},.T.)"));

            let o1 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_bot},.T.)"));
            let o2 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_seam},.T.)"));
            let o3 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_top},.F.)"));
            let o4 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_seam},.F.)"));
            let el_cyl = w.add(format!("EDGE_LOOP('',(#{o1},#{o2},#{o3},#{o4}))"));
            let fb_cyl = w.add(format!("FACE_OUTER_BOUND('',#{el_cyl},.T.)"));
            let f_cyl = w.add(format!("ADVANCED_FACE('',(#{fb_cyl}),#{cyl_s},.T.)"));

            let ob = w.add(format!("ORIENTED_EDGE('',*,*,#{e_bot},.F.)"));
            let el_b = w.add(format!("EDGE_LOOP('',(#{ob}))"));
            let fb_b = w.add(format!("FACE_OUTER_BOUND('',#{el_b},.T.)"));
            let f_b = w.add(format!("ADVANCED_FACE('',(#{fb_b}),#{bot_s},.F.)"));

            let ot = w.add(format!("ORIENTED_EDGE('',*,*,#{e_top},.T.)"));
            let el_t = w.add(format!("EDGE_LOOP('',(#{ot}))"));
            let fb_t = w.add(format!("FACE_OUTER_BOUND('',#{el_t},.T.)"));
            let f_t = w.add(format!("ADVANCED_FACE('',(#{fb_t}),#{top_s},.T.)"));

            let sh = w.add(format!("CLOSED_SHELL('',(#{f_cyl},#{f_b},#{f_t}))"));
            let sid = w.add(format!("MANIFOLD_SOLID_BREP('Cylinder',#{sh})"));
            w.finish(sid)
        }
        SolidGeometry::ConeFrustum {
            placement,
            radius0_mm,
            semi_angle_rad,
            z0_mm,
            z1_mm,
        } => {
            let mut w = StepOut::new("cone-frustum");
            let r1 = radius0_mm + z0_mm * semi_angle_rad.tan();
            let r2 = radius0_mm + z1_mm * semi_angle_rad.tan();
            let p_bot = placement.transform([r1, 0.0, *z0_mm])?;
            let p_top = placement.transform([r2, 0.0, *z1_mm])?;
            let vb_p = w.pt3(p_bot);
            let vt_p = w.pt3(p_top);
            let vb = w.add(format!("VERTEX_POINT('',#{vb_p})"));
            let vt = w.add(format!("VERTEX_POINT('',#{vt_p})"));

            let cone_ax = w.axis2(placement);
            let cone_s = w.add(format!(
                "CONICAL_SURFACE('',#{cone_ax},{},{})",
                real(*radius0_mm),
                real(*semi_angle_rad)
            ));
            let bot_ax = w.axis2(&Placement {
                origin: placement.transform([0.0, 0.0, *z0_mm])?,
                ..*placement
            });
            let top_ax = w.axis2(&Placement {
                origin: placement.transform([0.0, 0.0, *z1_mm])?,
                ..*placement
            });
            let bot_s = w.add(format!("PLANE('',#{bot_ax})"));
            let top_s = w.add(format!("PLANE('',#{top_ax})"));

            let c_bot = w.add(format!("CIRCLE('',#{bot_ax},{})", real(r1)));
            let c_top = w.add(format!("CIRCLE('',#{top_ax},{})", real(r2)));
            let l_seam = w.line3(p_bot, p_top);
            let e_bot = w.add(format!("EDGE_CURVE('',#{vb},#{vb},#{c_bot},.T.)"));
            let e_top = w.add(format!("EDGE_CURVE('',#{vt},#{vt},#{c_top},.T.)"));
            let e_seam = w.add(format!("EDGE_CURVE('',#{vb},#{vt},#{l_seam},.T.)"));

            let o1 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_bot},.T.)"));
            let o2 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_seam},.T.)"));
            let o3 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_top},.F.)"));
            let o4 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_seam},.F.)"));
            let el_cone = w.add(format!("EDGE_LOOP('',(#{o1},#{o2},#{o3},#{o4}))"));
            let fb_cone = w.add(format!("FACE_OUTER_BOUND('',#{el_cone},.T.)"));
            let f_cone = w.add(format!("ADVANCED_FACE('',(#{fb_cone}),#{cone_s},.T.)"));

            let ob = w.add(format!("ORIENTED_EDGE('',*,*,#{e_bot},.F.)"));
            let el_b = w.add(format!("EDGE_LOOP('',(#{ob}))"));
            let fb_b = w.add(format!("FACE_OUTER_BOUND('',#{el_b},.T.)"));
            let f_b = w.add(format!("ADVANCED_FACE('',(#{fb_b}),#{bot_s},.F.)"));

            let ot = w.add(format!("ORIENTED_EDGE('',*,*,#{e_top},.T.)"));
            let el_t = w.add(format!("EDGE_LOOP('',(#{ot}))"));
            let fb_t = w.add(format!("FACE_OUTER_BOUND('',#{el_t},.T.)"));
            let f_t = w.add(format!("ADVANCED_FACE('',(#{fb_t}),#{top_s},.T.)"));

            let sh = w.add(format!("CLOSED_SHELL('',(#{f_cone},#{f_b},#{f_t}))"));
            let sid = w.add(format!("MANIFOLD_SOLID_BREP('ConeFrustum',#{sh})"));
            w.finish(sid)
        }
        SolidGeometry::PointedCone {
            placement,
            radius0_mm,
            semi_angle_rad,
            z_apex_mm,
            z_base_mm,
        } => {
            let mut w = StepOut::new("pointed-cone");
            let r_base = radius0_mm + z_base_mm * semi_angle_rad.tan();
            let p_apex = placement.transform([0.0, 0.0, *z_apex_mm])?;
            let p_base = placement.transform([r_base, 0.0, *z_base_mm])?;
            let va_p = w.pt3(p_apex);
            let vb_p = w.pt3(p_base);
            let va = w.add(format!("VERTEX_POINT('',#{va_p})"));
            let vb = w.add(format!("VERTEX_POINT('',#{vb_p})"));

            let cone_ax = w.axis2(placement);
            let cone_s = w.add(format!(
                "CONICAL_SURFACE('',#{cone_ax},{},{})",
                real(*radius0_mm),
                real(*semi_angle_rad)
            ));
            let base_ax = w.axis2(&Placement {
                origin: placement.transform([0.0, 0.0, *z_base_mm])?,
                ..*placement
            });
            let base_s = w.add(format!("PLANE('',#{base_ax})"));

            let c_base = w.add(format!("CIRCLE('',#{base_ax},{})", real(r_base)));
            let l_seam = w.line3(p_apex, p_base);
            let e_base = w.add(format!("EDGE_CURVE('',#{vb},#{vb},#{c_base},.T.)"));
            let e_seam = w.add(format!("EDGE_CURVE('',#{va},#{vb},#{l_seam},.T.)"));

            let base_plus = *z_base_mm > *z_apex_mm;
            let (base_ori, cone_base_ori, base_ss) = if base_plus {
                (".T.", ".F.", ".T.")
            } else {
                (".F.", ".T.", ".F.")
            };
            let o1 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_seam},.T.)"));
            let o2 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_base},{cone_base_ori})"));
            let o3 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_seam},.F.)"));
            let el_cone = w.add(format!("EDGE_LOOP('',(#{o1},#{o2},#{o3}))"));
            let fb_cone = w.add(format!("FACE_OUTER_BOUND('',#{el_cone},.T.)"));
            let f_cone = w.add(format!("ADVANCED_FACE('',(#{fb_cone}),#{cone_s},.T.)"));

            let ob = w.add(format!("ORIENTED_EDGE('',*,*,#{e_base},{base_ori})"));
            let el_b = w.add(format!("EDGE_LOOP('',(#{ob}))"));
            let fb_b = w.add(format!("FACE_OUTER_BOUND('',#{el_b},.T.)"));
            let f_b = w.add(format!("ADVANCED_FACE('',(#{fb_b}),#{base_s},{base_ss})"));

            let sh = w.add(format!("CLOSED_SHELL('',(#{f_cone},#{f_b}))"));
            let sid = w.add(format!("MANIFOLD_SOLID_BREP('PointedCone',#{sh})"));
            w.finish(sid)
        }
        SolidGeometry::PlanarCountersunkPrism(data) => {
            let PlanarCountersunkPrismData {
                frame,
                height_mm,
                bot_plane,
                bot_same_sense,
                top_plane,
                top_same_sense,
                vertices,
                bot_outer_v,
                top_outer_v,
                side_walls,
                holes,
                ..
            } = &**data;
            let mut w = StepOut::new("planar-countersunk-prism");
            let ctx2 = w.add(
                "(GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() REPRESENTATION_CONTEXT('2D SPACE',''))"
                    .to_string(),
            );
            let vp: Vec<u64> = vertices
                .iter()
                .map(|&p| {
                    let pid = w.pt3(p);
                    w.add(format!("VERTEX_POINT('',#{pid})"))
                })
                .collect();
            let mut edge_ids: BTreeMap<(usize, usize), u64> = BTreeMap::new();
            let mut face_ids = Vec::with_capacity(2 + side_walls.len() + 2 * holes.len());
            let mut bot_hole_e = Vec::with_capacity(holes.len());
            let mut top_hole_e = Vec::with_capacity(holes.len());

            for h in holes {
                let z_step = if h.from_top {
                    *height_mm - h.cs_depth_mm
                } else {
                    h.cs_depth_mm
                };
                let [cx, cy] = h.center_2d;
                let (sth, cth) = h.seam_azimuth_rad.sin_cos();
                let e_r: Point = std::array::from_fn(|k| cth * frame.x[k] + sth * frame.y[k]);

                let cone_origin = frame.transform([cx, cy, z_step])?;
                let cone_pl = if h.from_top {
                    Placement {
                        origin: cone_origin,
                        ..*frame
                    }
                } else {
                    Placement {
                        origin: cone_origin,
                        x: frame.x,
                        y: [-frame.y[0], -frame.y[1], -frame.y[2]],
                        z: [-frame.z[0], -frame.z[1], -frame.z[2]],
                    }
                };
                let cone_ax = w.axis2(&cone_pl);
                let cone_s = w.add(format!(
                    "CONICAL_SURFACE('',#{cone_ax},{},{})",
                    real(h.r_pilot_mm),
                    real(h.semi_angle_rad)
                ));

                let (z_p0, z_p1) = if h.from_top {
                    (0.0, z_step)
                } else {
                    (z_step, *height_mm)
                };
                let cyl_pl = Placement {
                    origin: frame.transform([cx, cy, z_p0])?,
                    ..*frame
                };
                let cyl_ax = w.axis2(&cyl_pl);
                let cyl_s = w.add(format!(
                    "CYLINDRICAL_SURFACE('',#{cyl_ax},{})",
                    real(h.r_pilot_mm)
                ));

                let add_pc = |w: &mut StepOut, surf_id: u64, u0: f64, v0: f64, du: f64, dv: f64| {
                    let p2 = w.add(format!("CARTESIAN_POINT('',({},{}))", real(u0), real(v0)));
                    let d2 = w.add(format!("DIRECTION('',({},{}))", real(du), real(dv)));
                    let vec2 = w.add(format!("VECTOR('',#{d2},1.)"));
                    let l2 = w.add(format!("LINE('',#{p2},#{vec2})"));
                    let dr = w.add(format!("DEFINITIONAL_REPRESENTATION('',(#{l2}),#{ctx2})"));
                    w.add(format!("PCURVE('',#{surf_id},#{dr})"))
                };

                let (r_bot, r_top) = if h.from_top {
                    (h.r_pilot_mm, h.r_outer_mm)
                } else {
                    (h.r_outer_mm, h.r_pilot_mm)
                };
                let p_bot = frame.transform([cx + r_bot * cth, cy + r_bot * sth, 0.0])?;
                let p_trans =
                    frame.transform([cx + h.r_pilot_mm * cth, cy + h.r_pilot_mm * sth, z_step])?;
                let p_top = frame.transform([cx + r_top * cth, cy + r_top * sth, *height_mm])?;

                let vb = {
                    let pid = w.pt3(p_bot);
                    w.add(format!("VERTEX_POINT('',#{pid})"))
                };
                let vm = {
                    let pid = w.pt3(p_trans);
                    w.add(format!("VERTEX_POINT('',#{pid})"))
                };
                let vt = {
                    let pid = w.pt3(p_top);
                    w.add(format!("VERTEX_POINT('',#{pid})"))
                };

                let mk_circle = |w: &mut StepOut, z: f64, r: f64| -> Result<u64, StepError> {
                    let pl = Placement {
                        origin: frame.transform([cx, cy, z])?,
                        x: e_r,
                        y: cross(frame.z, e_r),
                        z: frame.z,
                    };
                    let ax = w.axis2(&pl);
                    Ok(w.add(format!("CIRCLE('',#{ax},{})", real(r))))
                };
                let c_bot = mk_circle(&mut w, 0.0, r_bot)?;
                let c_trans = mk_circle(&mut w, z_step, h.r_pilot_mm)?;
                let c_top = mk_circle(&mut w, *height_mm, r_top)?;

                let cone_u = if h.from_top {
                    h.seam_azimuth_rad
                } else {
                    -h.seam_azimuth_rad
                };
                let cone_v_entry = h.cs_depth_mm;
                let pc_cone_entry = add_pc(&mut w, cone_s, cone_u, cone_v_entry, 1.0, 0.0);
                let pc_cone_trans = add_pc(&mut w, cone_s, cone_u, 0.0, 1.0, 0.0);
                let pc_cone_s0 = add_pc(&mut w, cone_s, cone_u, 0.0, 0.0, 1.0);
                let pc_cone_s1 = add_pc(&mut w, cone_s, cone_u + TAU, 0.0, 0.0, 1.0);

                let dz_p = z_p1 - z_p0;
                let (v_cyl_trans, v_cyl_exit) = if h.from_top { (dz_p, 0.0) } else { (0.0, dz_p) };
                let pc_cyl_trans = add_pc(&mut w, cyl_s, h.seam_azimuth_rad, v_cyl_trans, 1.0, 0.0);
                let pc_cyl_exit = add_pc(&mut w, cyl_s, h.seam_azimuth_rad, v_cyl_exit, 1.0, 0.0);
                let pc_cyl_s0 = add_pc(&mut w, cyl_s, h.seam_azimuth_rad, 0.0, 0.0, 1.0);
                let pc_cyl_s1 = add_pc(&mut w, cyl_s, h.seam_azimuth_rad + TAU, 0.0, 0.0, 1.0);

                let (pc_bot, pc_top) = if h.from_top {
                    (pc_cyl_exit, pc_cone_entry)
                } else {
                    (pc_cone_entry, pc_cyl_exit)
                };
                let sc_bot = w.add(format!("SURFACE_CURVE('',#{c_bot},(#{pc_bot}),.CURVE_3D.)"));
                let eb = w.add(format!("EDGE_CURVE('',#{vb},#{vb},#{sc_bot},.T.)"));
                let sc_trans = w.add(format!(
                    "SURFACE_CURVE('',#{c_trans},(#{pc_cone_trans},#{pc_cyl_trans}),.CURVE_3D.)"
                ));
                let em = w.add(format!("EDGE_CURVE('',#{vm},#{vm},#{sc_trans},.T.)"));
                let sc_top = w.add(format!("SURFACE_CURVE('',#{c_top},(#{pc_top}),.CURVE_3D.)"));
                let et = w.add(format!("EDGE_CURVE('',#{vt},#{vt},#{sc_top},.T.)"));

                let (vc0, vc1, pc0, pc1, vp0, vp1, pp0, pp1, ec_b, ec_t, ep_b, ep_t) = if h.from_top
                {
                    (
                        vm, vt, p_trans, p_top, vb, vm, p_bot, p_trans, em, et, eb, em,
                    )
                } else {
                    (
                        vb, vm, p_bot, p_trans, vm, vt, p_trans, p_top, eb, em, em, et,
                    )
                };
                let lc = w.line3(pc0, pc1);
                let sc_cs = w.add(format!(
                    "SEAM_CURVE('',#{lc},(#{pc_cone_s0},#{pc_cone_s1}),.CURVE_3D.)"
                ));
                let e_cs = w.add(format!("EDGE_CURVE('',#{vc0},#{vc1},#{sc_cs},.T.)"));

                let lp = w.line3(pp0, pp1);
                let sc_ps = w.add(format!(
                    "SEAM_CURVE('',#{lp},(#{pc_cyl_s0},#{pc_cyl_s1}),.CURVE_3D.)"
                ));
                let e_ps = w.add(format!("EDGE_CURVE('',#{vp0},#{vp1},#{sc_ps},.T.)"));

                let co1 = w.add(format!("ORIENTED_EDGE('',*,*,#{ec_b},.F.)"));
                let co2 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_cs},.T.)"));
                let co3 = w.add(format!("ORIENTED_EDGE('',*,*,#{ec_t},.T.)"));
                let co4 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_cs},.F.)"));
                let cel = w.add(format!("EDGE_LOOP('',(#{co1},#{co2},#{co3},#{co4}))"));
                let cfb = w.add(format!("FACE_OUTER_BOUND('',#{cel},.T.)"));
                face_ids.push(w.add(format!("ADVANCED_FACE('',(#{cfb}),#{cone_s},.F.)")));

                let po1 = w.add(format!("ORIENTED_EDGE('',*,*,#{ep_b},.F.)"));
                let po2 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_ps},.T.)"));
                let po3 = w.add(format!("ORIENTED_EDGE('',*,*,#{ep_t},.T.)"));
                let po4 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_ps},.F.)"));
                let pel = w.add(format!("EDGE_LOOP('',(#{po1},#{po2},#{po3},#{po4}))"));
                let pfb = w.add(format!("FACE_OUTER_BOUND('',#{pel},.T.)"));
                face_ids.push(w.add(format!("ADVANCED_FACE('',(#{pfb}),#{cyl_s},.F.)")));

                bot_hole_e.push(eb);
                top_hole_e.push(et);
            }

            let mut emit_line_loop = |w: &mut StepOut, vloop: &[usize]| -> u64 {
                let mut oes = Vec::with_capacity(vloop.len());
                for i in 0..vloop.len() {
                    let a = vloop[i];
                    let b = vloop[(i + 1) % vloop.len()];
                    let key = (a.min(b), a.max(b));
                    let eid = if let Some(&id) = edge_ids.get(&key) {
                        id
                    } else {
                        let ln = w.line3(vertices[key.0], vertices[key.1]);
                        let id = w.add(format!(
                            "EDGE_CURVE('',#{},#{},#{ln},.T.)",
                            vp[key.0], vp[key.1]
                        ));
                        edge_ids.insert(key, id);
                        id
                    };
                    let fwd = if a < b { ".T." } else { ".F." };
                    oes.push(w.add(format!("ORIENTED_EDGE('',*,*,#{eid},{fwd})")));
                }
                let s = oes
                    .iter()
                    .map(|id| format!("#{id}"))
                    .collect::<Vec<_>>()
                    .join(",");
                w.add(format!("EDGE_LOOP('',({s}))"))
            };

            // Bottom cap
            {
                let ax = w.axis2(bot_plane);
                let pl = w.add(format!("PLANE('',#{ax})"));
                let oel = emit_line_loop(&mut w, bot_outer_v);
                let mut bounds = vec![w.add(format!("FACE_OUTER_BOUND('',#{oel},.T.)"))];
                for &eb in &bot_hole_e {
                    let oe = w.add(format!("ORIENTED_EDGE('',*,*,#{eb},.T.)"));
                    let hel = w.add(format!("EDGE_LOOP('',(#{oe}))"));
                    bounds.push(w.add(format!("FACE_BOUND('',#{hel},.T.)")));
                }
                let blist = bounds
                    .iter()
                    .map(|id| format!("#{id}"))
                    .collect::<Vec<_>>()
                    .join(",");
                let ss = if *bot_same_sense { ".T." } else { ".F." };
                face_ids.push(w.add(format!("ADVANCED_FACE('',({blist}),#{pl},{ss})")));
            }
            // Top cap
            {
                let ax = w.axis2(top_plane);
                let pl = w.add(format!("PLANE('',#{ax})"));
                let oel = emit_line_loop(&mut w, top_outer_v);
                let mut bounds = vec![w.add(format!("FACE_OUTER_BOUND('',#{oel},.T.)"))];
                for &et in &top_hole_e {
                    let oe = w.add(format!("ORIENTED_EDGE('',*,*,#{et},.F.)"));
                    let hel = w.add(format!("EDGE_LOOP('',(#{oe}))"));
                    bounds.push(w.add(format!("FACE_BOUND('',#{hel},.T.)")));
                }
                let blist = bounds
                    .iter()
                    .map(|id| format!("#{id}"))
                    .collect::<Vec<_>>()
                    .join(",");
                let ss = if *top_same_sense { ".T." } else { ".F." };
                face_ids.push(w.add(format!("ADVANCED_FACE('',({blist}),#{pl},{ss})")));
            }
            // Side walls
            for sw in side_walls {
                let ax = w.axis2(&sw.plane);
                let pl = w.add(format!("PLANE('',#{ax})"));
                let oel = emit_line_loop(&mut w, &sw.vertex_loops[0]);
                let fb = w.add(format!("FACE_OUTER_BOUND('',#{oel},.T.)"));
                let ss = if sw.same_sense { ".T." } else { ".F." };
                face_ids.push(w.add(format!("ADVANCED_FACE('',(#{fb}),#{pl},{ss})")));
            }

            let flist = face_ids
                .iter()
                .map(|id| format!("#{id}"))
                .collect::<Vec<_>>()
                .join(",");
            let sh = w.add(format!("CLOSED_SHELL('',({flist}))"));
            let sid = w.add(format!(
                "MANIFOLD_SOLID_BREP('PlanarCountersunkPrism',#{sh})"
            ));
            w.finish(sid)
        }
        SolidGeometry::PlanarSteppedPocketPrism(data) => {
            let PlanarSteppedPocketPrismData {
                frame,
                height_mm,
                bot_plane,
                bot_same_sense,
                top_plane,
                top_same_sense,
                vertices,
                bot_outer_v,
                top_outer_v,
                side_walls,
                pockets,
                counterbores,
                ..
            } = data.as_ref();
            let mut w = StepOut::new("planar-stepped-pocket-prism");
            let vp: Vec<u64> = vertices
                .iter()
                .map(|&p| {
                    let pid = w.pt3(p);
                    w.add(format!("VERTEX_POINT('',#{pid})"))
                })
                .collect();
            let mut edge_ids: BTreeMap<(usize, usize), u64> = BTreeMap::new();
            let mut face_ids: Vec<u64> = Vec::new();
            let mut bot_hole_e: Vec<u64> = Vec::new();
            let mut top_hole_e: Vec<u64> = Vec::new();

            let emit_cyl_wall = |w: &mut StepOut,
                                 c2: [f64; 2],
                                 r: f64,
                                 z_lo: f64,
                                 z_hi: f64,
                                 az: f64|
             -> Result<(u64, u64, u64), StepError> {
                let c_lo = frame.transform([c2[0], c2[1], z_lo])?;
                let c_hi = frame.transform([c2[0], c2[1], z_hi])?;
                let (s_az, c_az) = az.sin_cos();
                let x_dir = [
                    c_az * frame.x[0] + s_az * frame.y[0],
                    c_az * frame.x[1] + s_az * frame.y[1],
                    c_az * frame.x[2] + s_az * frame.y[2],
                ];
                let y_dir = cross(frame.z, x_dir);
                let cyl_frame = Placement {
                    origin: c_lo,
                    x: x_dir,
                    y: y_dir,
                    z: frame.z,
                };
                let hi_frame = Placement {
                    origin: c_hi,
                    x: x_dir,
                    y: y_dir,
                    z: frame.z,
                };
                let p_lo = cyl_frame.transform([r, 0.0, 0.0])?;
                let p_hi = hi_frame.transform([r, 0.0, 0.0])?;
                let vlp = w.pt3(p_lo);
                let vhp = w.pt3(p_hi);
                let vl = w.add(format!("VERTEX_POINT('',#{vlp})"));
                let vh = w.add(format!("VERTEX_POINT('',#{vhp})"));

                let cyl_ax = w.axis2(&cyl_frame);
                let hi_ax = w.axis2(&hi_frame);
                let cyl_s = w.add(format!("CYLINDRICAL_SURFACE('',#{cyl_ax},{})", real(r)));
                let c_b = w.add(format!("CIRCLE('',#{cyl_ax},{})", real(r)));
                let c_t = w.add(format!("CIRCLE('',#{hi_ax},{})", real(r)));
                let l_seam = w.line3(p_lo, p_hi);
                let eb = w.add(format!("EDGE_CURVE('',#{vl},#{vl},#{c_b},.T.)"));
                let et = w.add(format!("EDGE_CURVE('',#{vh},#{vh},#{c_t},.T.)"));
                let es = w.add(format!("EDGE_CURVE('',#{vl},#{vh},#{l_seam},.T.)"));

                let o1 = w.add(format!("ORIENTED_EDGE('',*,*,#{eb},.F.)"));
                let o2 = w.add(format!("ORIENTED_EDGE('',*,*,#{es},.T.)"));
                let o3 = w.add(format!("ORIENTED_EDGE('',*,*,#{et},.T.)"));
                let o4 = w.add(format!("ORIENTED_EDGE('',*,*,#{es},.F.)"));
                let el = w.add(format!("EDGE_LOOP('',(#{o1},#{o2},#{o3},#{o4}))"));
                let fb = w.add(format!("FACE_OUTER_BOUND('',#{el},.T.)"));
                let fid = w.add(format!("ADVANCED_FACE('',(#{fb}),#{cyl_s},.F.)"));
                Ok((fid, eb, et))
            };

            for pk in pockets {
                let (z_lo, z_hi) = if pk.from_top {
                    (*height_mm - pk.depth_mm, *height_mm)
                } else {
                    (0.0, pk.depth_mm)
                };
                let (cfid, eb, et) = emit_cyl_wall(
                    &mut w,
                    pk.center_2d,
                    pk.radius_mm,
                    z_lo,
                    z_hi,
                    pk.seam_azimuth_rad,
                )?;
                face_ids.push(cfid);
                let ax = w.axis2(&pk.floor_plane);
                let pl = w.add(format!("PLANE('',#{ax})"));
                let (fl_e, fl_ori) = if pk.from_top {
                    top_hole_e.push(et);
                    (eb, ".T.")
                } else {
                    bot_hole_e.push(eb);
                    (et, ".F.")
                };
                let oe = w.add(format!("ORIENTED_EDGE('',*,*,#{fl_e},{fl_ori})"));
                let el = w.add(format!("EDGE_LOOP('',(#{oe}))"));
                let fb = w.add(format!("FACE_OUTER_BOUND('',#{el},.T.)"));
                let ss = if pk.floor_same_sense { ".T." } else { ".F." };
                face_ids.push(w.add(format!("ADVANCED_FACE('',(#{fb}),#{pl},{ss})")));
            }

            for cb in counterbores {
                let z_step = if cb.from_top {
                    *height_mm - cb.bore_depth_mm
                } else {
                    cb.bore_depth_mm
                };
                let (zb0, zb1, zp0, zp1) = if cb.from_top {
                    (z_step, *height_mm, 0.0, z_step)
                } else {
                    (0.0, z_step, z_step, *height_mm)
                };
                let (bfid, ebb, ebt) = emit_cyl_wall(
                    &mut w,
                    cb.center_2d,
                    cb.r_bore_mm,
                    zb0,
                    zb1,
                    cb.bore_seam_azimuth_rad,
                )?;
                let (pfid, epb, ept) = emit_cyl_wall(
                    &mut w,
                    cb.center_2d,
                    cb.r_pilot_mm,
                    zp0,
                    zp1,
                    cb.pilot_seam_azimuth_rad,
                )?;
                face_ids.push(bfid);
                face_ids.push(pfid);
                let ax = w.axis2(&cb.shoulder_plane);
                let pl = w.add(format!("PLANE('',#{ax})"));
                let (sh_outer_e, sh_outer_ori, sh_inner_e, sh_inner_ori) = if cb.from_top {
                    top_hole_e.push(ebt);
                    bot_hole_e.push(epb);
                    (ebb, ".T.", ept, ".F.")
                } else {
                    bot_hole_e.push(ebb);
                    top_hole_e.push(ept);
                    (ebt, ".F.", epb, ".T.")
                };
                let oe_o = w.add(format!(
                    "ORIENTED_EDGE('',*,*,#{sh_outer_e},{sh_outer_ori})"
                ));
                let el_o = w.add(format!("EDGE_LOOP('',(#{oe_o}))"));
                let fb_o = w.add(format!("FACE_OUTER_BOUND('',#{el_o},.T.)"));
                let oe_i = w.add(format!(
                    "ORIENTED_EDGE('',*,*,#{sh_inner_e},{sh_inner_ori})"
                ));
                let el_i = w.add(format!("EDGE_LOOP('',(#{oe_i}))"));
                let fb_i = w.add(format!("FACE_BOUND('',#{el_i},.T.)"));
                let ss = if cb.shoulder_same_sense { ".T." } else { ".F." };
                face_ids.push(w.add(format!("ADVANCED_FACE('',(#{fb_o},#{fb_i}),#{pl},{ss})")));
            }

            let mut emit_line_loop = |w: &mut StepOut, vloop: &[usize]| -> u64 {
                let mut oes = Vec::with_capacity(vloop.len());
                for i in 0..vloop.len() {
                    let a = vloop[i];
                    let b = vloop[(i + 1) % vloop.len()];
                    let key = (a.min(b), a.max(b));
                    let eid = if let Some(&id) = edge_ids.get(&key) {
                        id
                    } else {
                        let ln = w.line3(vertices[key.0], vertices[key.1]);
                        let id = w.add(format!(
                            "EDGE_CURVE('',#{},#{},#{ln},.T.)",
                            vp[key.0], vp[key.1]
                        ));
                        edge_ids.insert(key, id);
                        id
                    };
                    let fwd = if a < b { ".T." } else { ".F." };
                    oes.push(w.add(format!("ORIENTED_EDGE('',*,*,#{eid},{fwd})")));
                }
                let s = oes
                    .iter()
                    .map(|id| format!("#{id}"))
                    .collect::<Vec<_>>()
                    .join(",");
                w.add(format!("EDGE_LOOP('',({s}))"))
            };

            // Bottom cap
            {
                let ax = w.axis2(bot_plane);
                let pl = w.add(format!("PLANE('',#{ax})"));
                let oel = emit_line_loop(&mut w, bot_outer_v);
                let mut bounds = vec![w.add(format!("FACE_OUTER_BOUND('',#{oel},.T.)"))];
                for &eb in &bot_hole_e {
                    let oe = w.add(format!("ORIENTED_EDGE('',*,*,#{eb},.T.)"));
                    let hel = w.add(format!("EDGE_LOOP('',(#{oe}))"));
                    bounds.push(w.add(format!("FACE_BOUND('',#{hel},.T.)")));
                }
                let blist = bounds
                    .iter()
                    .map(|id| format!("#{id}"))
                    .collect::<Vec<_>>()
                    .join(",");
                let ss = if *bot_same_sense { ".T." } else { ".F." };
                face_ids.push(w.add(format!("ADVANCED_FACE('',({blist}),#{pl},{ss})")));
            }
            // Top cap
            {
                let ax = w.axis2(top_plane);
                let pl = w.add(format!("PLANE('',#{ax})"));
                let oel = emit_line_loop(&mut w, top_outer_v);
                let mut bounds = vec![w.add(format!("FACE_OUTER_BOUND('',#{oel},.T.)"))];
                for &et in &top_hole_e {
                    let oe = w.add(format!("ORIENTED_EDGE('',*,*,#{et},.F.)"));
                    let hel = w.add(format!("EDGE_LOOP('',(#{oe}))"));
                    bounds.push(w.add(format!("FACE_BOUND('',#{hel},.T.)")));
                }
                let blist = bounds
                    .iter()
                    .map(|id| format!("#{id}"))
                    .collect::<Vec<_>>()
                    .join(",");
                let ss = if *top_same_sense { ".T." } else { ".F." };
                face_ids.push(w.add(format!("ADVANCED_FACE('',({blist}),#{pl},{ss})")));
            }
            // Side walls
            for sw in side_walls {
                let ax = w.axis2(&sw.plane);
                let pl = w.add(format!("PLANE('',#{ax})"));
                let oel = emit_line_loop(&mut w, &sw.vertex_loops[0]);
                let fb = w.add(format!("FACE_OUTER_BOUND('',#{oel},.T.)"));
                let ss = if sw.same_sense { ".T." } else { ".F." };
                face_ids.push(w.add(format!("ADVANCED_FACE('',(#{fb}),#{pl},{ss})")));
            }

            let flist = face_ids
                .iter()
                .map(|id| format!("#{id}"))
                .collect::<Vec<_>>()
                .join(",");
            let sh = w.add(format!("CLOSED_SHELL('',({flist}))"));
            let sid = w.add(format!(
                "MANIFOLD_SOLID_BREP('PlanarSteppedPocketPrism',#{sh})"
            ));
            w.finish(sid)
        }
    };

    // Immediate self-verification round-trip before returning.
    let parsed = StepFile::parse(&text)?;
    let sid = *parsed
        .solid_ids()
        .first()
        .ok_or(Error::ConstraintViolation)?;
    let reread = parsed.external_analytic_solid(sid)?;
    let r0 = solid.report();
    let r1 = reread.report();
    if r0.kind != r1.kind
        || (r0.volume_mm3 - r1.volume_mm3).abs() > 1e-6 * r0.volume_mm3.max(1.0)
        || (r0.area_mm2 - r1.area_mm2).abs() > 1e-6 * r0.area_mm2.max(1.0)
        || distance(r0.centroid_mm, r1.centroid_mm) > MAX_GAP_MM
    {
        return Err(Error::ConstraintViolation.into());
    }
    Ok(text)
}
