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

const MAX_GAP_MM: f64 = 1e-6;
const ANGLE_TOL: f64 = 1e-9;
const VERTEX_GUARD: f64 = 1e-8;
const MAX_COORD: f64 = 1e6;

pub(super) const EXTERNAL_ANALYTIC_KNOWN: &[&str] =
    &["SEAM_CURVE", "AXIS2_PLACEMENT_2D", "DEGENERATE_PCURVE"];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ExternalAnalyticSolidKind {
    ConvexPlanar,
    GeneralPlanar,
    PlanarCylHoledPrism,
    PlanarSteppedPocketPrism,
    PlanarCountersunkPrism,
    Cylinder,
    ConeFrustum,
    PointedCone,
    RingTorus,
    Sphere,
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
    Torus {
        placement: Placement,
        major_radius_mm: f64,
        minor_radius_mm: f64,
    },
    Sphere {
        placement: Placement,
        radius_mm: f64,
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
        vertex_ids: Vec<u64>,
        vertices: Vec<Point>,
        face_ids: Vec<u64>,
        face_edge_ids: Vec<Vec<u64>>,
        face_polygons: Vec<(Placement, bool, Vec<usize>)>,
    },
    Cylinder {
        placement: Placement,
        radius_mm: f64,
        z0_mm: f64,
        z1_mm: f64,
        cyl_face_id: u64,
        bot_face_id: u64,
        top_face_id: u64,
        bot_circle_edge_id: u64,
        top_circle_edge_id: u64,
        seam_edge_id: u64,
        bot_vertex_id: u64,
        top_vertex_id: u64,
        seam_azimuth_rad: f64,
    },
    ConeFrustum {
        placement: Placement,
        radius0_mm: f64,
        semi_angle_rad: f64,
        z0_mm: f64,
        z1_mm: f64,
        cone_face_id: u64,
        bot_face_id: u64,
        top_face_id: u64,
        bot_circle_edge_id: u64,
        top_circle_edge_id: u64,
        seam_edge_id: u64,
        bot_vertex_id: u64,
        top_vertex_id: u64,
        seam_azimuth_rad: f64,
    },
    PointedCone {
        placement: Placement,
        radius0_mm: f64,
        semi_angle_rad: f64,
        z_apex_mm: f64,
        z_base_mm: f64,
    },
    RingTorus {
        placement: Placement,
        major_radius_mm: f64,
        minor_radius_mm: f64,
        torus_face_id: u64,
        major_seam_edge_id: u64,
        minor_seam_edge_id: u64,
        vertex_id: u64,
        u_seam_rad: f64,
        v_seam_rad: f64,
    },
    Sphere {
        placement: Placement,
        radius_mm: f64,
        sphere_face_id: u64,
        meridian_seam_edge_id: u64,
        south_pole_vertex_id: u64,
        north_pole_vertex_id: u64,
        u_seam_rad: f64,
    },
    GeneralPlanar {
        vertex_ids: Vec<u64>,
        vertices: Vec<Point>,
        faces: Vec<PlanarFaceLoops>,
    },
    PlanarCylHoledPrism(Box<PlanarCylHoledPrismData>),
    PlanarSteppedPocketPrism(Box<PlanarSteppedPocketPrismData>),
    PlanarCountersunkPrism(Box<PlanarCountersunkPrismData>),
}

#[derive(Clone, Debug)]
pub(super) struct PlanarCylHoledPrismData {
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
    pub holes: Vec<CylThroughHole>,
}

#[derive(Clone, Debug)]
pub(super) struct CylThroughHole {
    pub cyl_face_id: u64,
    pub center_2d: [f64; 2],
    pub radius_mm: f64,
    pub bot_circle_edge_id: u64,
    pub top_circle_edge_id: u64,
    pub seam_edge_id: u64,
    pub bot_vertex_id: u64,
    pub top_vertex_id: u64,
    pub seam_azimuth_rad: f64,
}

#[derive(Clone, Debug)]
pub(super) struct BlindCylPocket {
    pub cyl_face_id: u64,
    pub floor_face_id: u64,
    pub floor_plane: Placement,
    pub floor_same_sense: bool,
    pub from_top: bool,
    pub center_2d: [f64; 2],
    pub radius_mm: f64,
    pub depth_mm: f64,
    pub bot_circle_edge_id: u64,
    pub top_circle_edge_id: u64,
    pub seam_edge_id: u64,
    pub bot_vertex_id: u64,
    pub top_vertex_id: u64,
    pub seam_azimuth_rad: f64,
}

#[derive(Clone, Debug)]
pub(super) struct CounterboreThroughHole {
    pub bore_cyl_face_id: u64,
    pub pilot_cyl_face_id: u64,
    pub shoulder_face_id: u64,
    pub shoulder_plane: Placement,
    pub shoulder_same_sense: bool,
    pub from_top: bool,
    pub center_2d: [f64; 2],
    pub r_bore_mm: f64,
    pub r_pilot_mm: f64,
    pub bore_depth_mm: f64,
    pub bore_bot_circle_edge_id: u64,
    pub bore_top_circle_edge_id: u64,
    pub bore_seam_edge_id: u64,
    pub bore_bot_vertex_id: u64,
    pub bore_top_vertex_id: u64,
    pub bore_seam_azimuth_rad: f64,
    pub pilot_bot_circle_edge_id: u64,
    pub pilot_top_circle_edge_id: u64,
    pub pilot_seam_edge_id: u64,
    pub pilot_bot_vertex_id: u64,
    pub pilot_top_vertex_id: u64,
    pub pilot_seam_azimuth_rad: f64,
}

#[derive(Clone, Debug)]
pub(super) struct PlanarSteppedPocketPrismData {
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
    pub pockets: Vec<BlindCylPocket>,
    pub counterbores: Vec<CounterboreThroughHole>,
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
                ..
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
                ..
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
            SolidGeometry::RingTorus {
                placement,
                major_radius_mm,
                minor_radius_mm,
                ..
            } => {
                let local = to_local(placement, p);
                let rho = local[0].hypot(local[1]);
                let d = (rho - *major_radius_mm).hypot(local[2]) - *minor_radius_mm;
                if !d.is_finite() {
                    return Err(Error::Singular.into());
                }
                if d > MAX_GAP_MM {
                    Ok(ExternalSolidLocation::Outside)
                } else if d >= -MAX_GAP_MM {
                    Ok(ExternalSolidLocation::Boundary)
                } else {
                    Ok(ExternalSolidLocation::Inside)
                }
            }
            SolidGeometry::Sphere {
                placement,
                radius_mm,
                ..
            } => {
                let d = distance(p, placement.origin) - *radius_mm;
                if !d.is_finite() {
                    return Err(Error::Singular.into());
                }
                if d > MAX_GAP_MM {
                    Ok(ExternalSolidLocation::Outside)
                } else if d >= -MAX_GAP_MM {
                    Ok(ExternalSolidLocation::Boundary)
                } else {
                    Ok(ExternalSolidLocation::Inside)
                }
            }
            SolidGeometry::GeneralPlanar {
                vertices, faces, ..
            } => classify_general_planar(vertices, faces, p),
            SolidGeometry::PlanarCylHoledPrism(d) => {
                classify_planar_cyl_holed_prism(&d.frame, d.height_mm, &d.outer_2d, &d.holes, p)
            }
            SolidGeometry::PlanarSteppedPocketPrism(d) => classify_planar_stepped_pocket_prism(
                &d.frame,
                d.height_mm,
                &d.outer_2d,
                &d.pockets,
                &d.counterbores,
                p,
            ),
            SolidGeometry::PlanarCountersunkPrism(d) => {
                classify_planar_countersunk_prism(&d.frame, d.height_mm, &d.outer_2d, &d.holes, p)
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
    DegeneratePole,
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
            "TOROIDAL_SURFACE" => {
                let a = e.simple("TOROIDAL_SURFACE", 4)?;
                name(&a[0], id)?;
                let placement = self.placement_profile(reference(&a[1], id)?, Some(scale))?;
                let major = number(&a[2], id)? * scale;
                let minor = number(&a[3], id)? * scale;
                if !major.is_finite()
                    || !minor.is_finite()
                    || minor <= MAX_GAP_MM
                    || major <= minor + MAX_GAP_MM
                {
                    return Err(invalid(id));
                }
                Ok(ExternalAnalyticFaceSupport::Torus {
                    placement,
                    major_radius_mm: major,
                    minor_radius_mm: minor,
                })
            }
            "SPHERICAL_SURFACE" => {
                let a = e.simple("SPHERICAL_SURFACE", 3)?;
                name(&a[0], id)?;
                let placement = self.placement_profile(reference(&a[1], id)?, Some(scale))?;
                let radius = number(&a[2], id)? * scale;
                if !radius.is_finite() || radius <= MAX_GAP_MM {
                    return Err(invalid(id));
                }
                Ok(ExternalAnalyticFaceSupport::Sphere {
                    placement,
                    radius_mm: radius,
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
        if geom_ent.component("DEGENERATE_PCURVE").is_some() {
            let dp = geom_ent.simple("DEGENERATE_PCURVE", 3)?;
            name(&dp[0], geom_ref)?;
            let surface_id = reference(&dp[1], geom_ref)?;
            let dr_id = reference(&dp[2], geom_ref)?;
            let dr = self
                .entity(dr_id)?
                .simple("DEFINITIONAL_REPRESENTATION", 3)?;
            name(&dr[0], dr_id)?;
            let [item_val] = list(&dr[1], dr_id)? else {
                return Err(invalid(dr_id));
            };
            self.parse_2d_context(reference(&dr[2], dr_id)?)?;
            let l_id = reference(item_val, dr_id)?;
            let l = self.entity(l_id)?.simple("LINE", 3)?;
            name(&l[0], l_id)?;
            let origin = self.parse_pair2(reference(&l[1], l_id)?, "CARTESIAN_POINT")?;
            let vid = reference(&l[2], l_id)?;
            let v = self.entity(vid)?.simple("VECTOR", 3)?;
            name(&v[0], vid)?;
            let d = self.parse_pair2(reference(&v[1], vid)?, "DIRECTION")?;
            let d_norm = d[0].hypot(d[1]);
            let mag = number(&v[2], vid)?;
            if !d_norm.is_finite() || d_norm <= 0.0 || !mag.is_finite() || mag <= 0.0 {
                return Err(invalid(vid));
            }
            if start_id != end_id {
                return Err(invalid(eid));
            }
            return Ok(ParsedEdge {
                id: eid,
                start_id,
                end_id,
                start_pt,
                end_pt,
                curve: Curve3d::DegeneratePole,
                same_sense,
                is_seam: false,
                pcurves: vec![ParsedPcurve {
                    surface_id,
                    geom: Pcurve2dGeom::Line {
                        origin,
                        dir: [d[0] / d_norm, d[1] / d_norm],
                    },
                }],
                max_gap: 0.0,
            });
        }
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
                if !is_seam && start_id != end_id {
                    return Err(StepError::UnsupportedEntity(eid));
                }
                let mut gap = 0.0_f64;
                for pt in [start_pt, end_pt] {
                    let local = to_local(placement, pt);
                    let g = local[2].hypot(local[0].hypot(local[1]) - *radius_mm);
                    if !g.is_finite() || g > MAX_GAP_MM {
                        return Err(invalid(eid));
                    }
                    gap = gap.max(g);
                }
                gap
            }
            Curve3d::DegeneratePole => {
                return Err(invalid(eid));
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
    /// circular cylinders, cone frustums, and pointed apex cones.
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
        if !(1..=256).contains(&face_refs.len()) {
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
        let torus_count = faces
            .iter()
            .filter(|f| matches!(f.support, ExternalAnalyticFaceSupport::Torus { .. }))
            .count();
        let sphere_count = faces
            .iter()
            .filter(|f| matches!(f.support, ExternalAnalyticFaceSupport::Sphere { .. }))
            .count();
        let plane_count = faces
            .iter()
            .filter(|f| matches!(f.support, ExternalAnalyticFaceSupport::Plane(_)))
            .count();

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
        let mut result = if cyl_count == 0
            && cone_count == 0
            && torus_count == 0
            && sphere_count == 0
            && plane_count == faces.len()
        {
            if faces.iter().all(|f| f.loops.len() == 1) {
                if let Ok(convex) = admit_convex_planar(solid_id, shell_id, scale, &faces, &edges) {
                    Ok(convex)
                } else {
                    admit_general_planar(solid_id, shell_id, scale, &faces, &edges)
                }
            } else {
                admit_general_planar(solid_id, shell_id, scale, &faces, &edges)
            }
        } else if cyl_count == 1
            && cone_count == 0
            && torus_count == 0
            && sphere_count == 0
            && plane_count == 2
            && faces.len() == 3
        {
            admit_cylinder(solid_id, shell_id, scale, &faces, &edges)
        } else if (1..=32).contains(&cyl_count)
            && cone_count == 0
            && torus_count == 0
            && sphere_count == 0
            && plane_count >= 5
            && cyl_count + plane_count == faces.len()
        {
            if cyl_count <= 16 {
                if let Ok(holed) =
                    admit_planar_cyl_holed_prism(solid_id, shell_id, scale, &faces, &edges)
                {
                    Ok(holed)
                } else {
                    admit_planar_stepped_pocket_prism(solid_id, shell_id, scale, &faces, &edges)
                }
            } else {
                admit_planar_stepped_pocket_prism(solid_id, shell_id, scale, &faces, &edges)
            }
        } else if (1..=16).contains(&cone_count)
            && cyl_count == cone_count
            && torus_count == 0
            && sphere_count == 0
            && plane_count >= 5
            && cyl_count + cone_count + plane_count == faces.len()
        {
            admit_planar_countersunk_prism(solid_id, shell_id, scale, &faces, &edges)
        } else if cone_count == 1
            && cyl_count == 0
            && torus_count == 0
            && sphere_count == 0
            && (plane_count == 1 || plane_count == 2)
        {
            admit_cone(solid_id, shell_id, scale, &faces, &edges)
        } else if torus_count == 1
            && cyl_count == 0
            && cone_count == 0
            && sphere_count == 0
            && plane_count == 0
            && faces.len() == 1
        {
            admit_ring_torus(solid_id, shell_id, scale, &faces[0], &edges)
        } else if sphere_count == 1
            && cyl_count == 0
            && cone_count == 0
            && torus_count == 0
            && plane_count == 0
            && faces.len() == 1
        {
            admit_sphere(solid_id, shell_id, scale, &faces[0], &edges)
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
    fn abs(self) -> f64 {
        if self.lo.is_finite() && self.hi.is_finite() {
            self.lo.abs().max(self.hi.abs())
        } else {
            f64::INFINITY
        }
    }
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
        let mut e_ids = Vec::with_capacity(f.uses.len());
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
            e_ids.push(u.edge_id);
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
        facets.push((f, plane, v_ids, e_ids, pts, n));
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
    let mut face_ids = Vec::with_capacity(face_count);
    let mut face_edge_ids = Vec::with_capacity(face_count);
    let mut face_polygons = Vec::with_capacity(face_count);
    let mut out_faces = Vec::with_capacity(face_count);
    let mut volume = 0.0;
    let mut total_area = 0.0;
    let mut moment = [0.0; 3];

    for (f, plane, v_ids, e_ids, pts, n) in facets {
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
        face_ids.push(f.id);
        face_edge_ids.push(e_ids);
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
            vertex_ids: vert_list.iter().map(|&(id, _)| id).collect(),
            vertices: vert_list.into_iter().map(|(_, p)| p).collect(),
            face_ids,
            face_edge_ids,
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
            cyl_face_id: cyl_face.id,
            bot_face_id: bot_face.id,
            top_face_id: top_face.id,
            bot_circle_edge_id: e_bot_id,
            top_circle_edge_id: e_top_id,
            seam_edge_id: seam_edge.id,
            bot_vertex_id: edges[&e_bot_id].start_id,
            top_vertex_id: edges[&e_top_id].start_id,
            seam_azimuth_rad: theta_b,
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
                cone_face_id: cone_face.id,
                bot_face_id: bot_face.id,
                top_face_id: top_face.id,
                bot_circle_edge_id: e_bot_id,
                top_circle_edge_id: e_top_id,
                seam_edge_id: seam_edge.id,
                bot_vertex_id: edges[&e_bot_id].start_id,
                top_vertex_id: edges[&e_top_id].start_id,
                seam_azimuth_rad: theta_b,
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

fn admit_ring_torus(
    solid_id: u64,
    shell_id: u64,
    scale: f64,
    torus_face: &ParsedFace,
    edges: &BTreeMap<u64, ParsedEdge>,
) -> Result<ExternalAnalyticSolid, StepError> {
    let ExternalAnalyticFaceSupport::Torus {
        placement,
        major_radius_mm: major,
        minor_radius_mm: minor,
    } = torus_face.support
    else {
        return Err(invalid(torus_face.id));
    };
    if !torus_face.same_sense {
        return Err(invalid(torus_face.id));
    }
    if torus_face.uses.len() != 4 {
        return Err(StepError::UnsupportedEntity(torus_face.id));
    }

    // Closed periodic torus loop must alternate two distinct seam edges with opposite orientations.
    let u = &torus_face.uses;
    if u[0].edge_id != u[2].edge_id
        || u[1].edge_id != u[3].edge_id
        || u[0].edge_id == u[1].edge_id
        || u[0].forward == u[2].forward
        || u[1].forward == u[3].forward
    {
        return Err(invalid(torus_face.id));
    }
    let ea = &edges[&u[0].edge_id];
    let eb = &edges[&u[1].edge_id];
    if !ea.is_seam || !eb.is_seam {
        return Err(invalid(torus_face.id));
    }
    if ea.start_id != ea.end_id || eb.start_id != eb.end_id || ea.start_id != eb.start_id {
        return Err(invalid(torus_face.id));
    }
    let v_id = ea.start_id;
    let v_pt = ea.start_pt;
    let lv = to_local(&placement, v_pt);
    let rho_v = lv[0].hypot(lv[1]);
    if !rho_v.is_finite() || rho_v <= MAX_GAP_MM {
        return Err(invalid(v_id));
    }
    let mut max_gap = ((rho_v - major).hypot(lv[2]) - minor).abs();
    if !max_gap.is_finite() || max_gap > MAX_GAP_MM {
        return Err(invalid(v_id));
    }

    let u0_ang = lv[1].atan2(lv[0]);
    let v0_ang = lv[2].atan2(rho_v - major);
    let (su0, cu0) = u0_ang.sin_cos();
    let (sv0, cv0) = v0_ang.sin_cos();
    let e_r: Point = std::array::from_fn(|k| cu0 * placement.x[k] + su0 * placement.y[k]);
    let expected_min_axis = cross(e_r, placement.z);
    let expected_maj_center = placement.transform([0.0, 0.0, minor * sv0])?;
    let expected_maj_radius = major + minor * cv0;
    let expected_min_center = placement.transform([major * cu0, major * su0, 0.0])?;

    let classify_circle = |e: &ParsedEdge| -> Result<(bool, Placement, f64), StepError> {
        let Curve3d::Circle {
            placement: cp,
            radius_mm,
        } = e.curve
        else {
            return Err(StepError::UnsupportedEntity(e.id));
        };
        // Check v_pt lies on this 3D circle.
        let cl = to_local(&cp, v_pt);
        let c_gap = cl[2].abs().max((cl[0].hypot(cl[1]) - radius_mm).abs());
        if !c_gap.is_finite() || c_gap > MAX_GAP_MM {
            return Err(invalid(e.id));
        }
        let is_maj_axis = dot(cp.z, placement.z).abs() >= 1.0 - ANGLE_TOL;
        let is_min_axis = dot(cp.z, expected_min_axis).abs() >= 1.0 - ANGLE_TOL;
        if is_maj_axis && !is_min_axis {
            let g_c = distance(cp.origin, expected_maj_center);
            let g_r = (radius_mm - expected_maj_radius).abs();
            let g = c_gap.max(g_c).max(g_r);
            if !g.is_finite() || g > MAX_GAP_MM {
                return Err(invalid(e.id));
            }
            Ok((true, cp, g))
        } else if is_min_axis && !is_maj_axis {
            let g_c = distance(cp.origin, expected_min_center);
            let g_r = (radius_mm - minor).abs();
            let g = c_gap.max(g_c).max(g_r);
            if !g.is_finite() || g > MAX_GAP_MM {
                return Err(invalid(e.id));
            }
            Ok((false, cp, g))
        } else {
            Err(invalid(e.id))
        }
    };

    let (a_is_maj, a_cp, a_gap) = classify_circle(ea)?;
    let (b_is_maj, b_cp, b_gap) = classify_circle(eb)?;
    if a_is_maj == b_is_maj {
        return Err(invalid(torus_face.id));
    }
    max_gap = max_gap.max(a_gap).max(b_gap);

    let (maj_edge, maj_cp, min_edge, min_cp, maj_idx) = if a_is_maj {
        (ea, a_cp, eb, b_cp, 0usize)
    } else {
        (eb, b_cp, ea, a_cp, 1usize)
    };

    // Mandatory 2D PCURVE validation on both seam edges (2 periodic UV lines each).
    let mut maj_v_vals = Vec::new();
    for pc in &maj_edge.pcurves {
        if pc.surface_id == torus_face.surface_id {
            let Pcurve2dGeom::Line { origin, dir } = pc.geom else {
                return Err(StepError::UnsupportedEntity(maj_edge.id));
            };
            if dir[1].abs() > ANGLE_TOL || check_angle_mod_tau(origin[1], v0_ang) > ANGLE_TOL {
                return Err(invalid(maj_edge.id));
            }
            maj_v_vals.push(origin[1]);
        }
    }
    if maj_v_vals.len() != 2 || ((maj_v_vals[1] - maj_v_vals[0]).abs() - TAU).abs() > 1e-6 {
        return Err(invalid(maj_edge.id));
    }

    let mut min_u_vals = Vec::new();
    for pc in &min_edge.pcurves {
        if pc.surface_id == torus_face.surface_id {
            let Pcurve2dGeom::Line { origin, dir } = pc.geom else {
                return Err(StepError::UnsupportedEntity(min_edge.id));
            };
            if dir[0].abs() > ANGLE_TOL || check_angle_mod_tau(origin[0], u0_ang) > ANGLE_TOL {
                return Err(invalid(min_edge.id));
            }
            min_u_vals.push(origin[0]);
        }
    }
    if min_u_vals.len() != 2 || ((min_u_vals[1] - min_u_vals[0]).abs() - TAU).abs() > 1e-6 {
        return Err(invalid(min_edge.id));
    }

    // Verify positive outward CCW UV winding: (+u -> +v) or (-u -> -v).
    let next_idx = (maj_idx + 1) % 4;
    let s_maj_curve =
        dot(maj_cp.z, placement.z).signum() * if maj_edge.same_sense { 1.0 } else { -1.0 };
    let s_min_curve =
        dot(min_cp.z, expected_min_axis).signum() * if min_edge.same_sense { 1.0 } else { -1.0 };
    let su = s_maj_curve * if u[maj_idx].forward { 1.0 } else { -1.0 };
    let sv = s_min_curve * if u[next_idx].forward { 1.0 } else { -1.0 };
    if su * sv <= 0.0 {
        return Err(invalid(torus_face.id));
    }

    let volume_mm3 = 2.0 * PI * PI * major * minor * minor;
    let area_mm2 = 4.0 * PI * PI * major * minor;
    let centroid_mm = placement.origin;
    let mut bounds_mm = [[0.0; 2]; 3];
    for k in 0..3 {
        let ext = major * (1.0 - placement.z[k] * placement.z[k]).max(0.0).sqrt() + minor;
        bounds_mm[k] = [placement.origin[k] - ext, placement.origin[k] + ext];
    }

    Ok(ExternalAnalyticSolid {
        report: ExternalAnalyticReport {
            kind: ExternalAnalyticSolidKind::RingTorus,
            solid_id,
            shell_id,
            length_scale_mm: scale,
            vertex_count: 1,
            edge_count: 2,
            face_count: 1,
            euler_characteristic: 0,
            volume_mm3,
            area_mm2,
            centroid_mm,
            bounds_mm,
            max_boundary_gap_mm: max_gap,
            validated_pcurve_count: 4,
        },
        faces: vec![ExternalAnalyticFace {
            id: torus_face.id,
            surface_id: torus_face.surface_id,
            same_sense: torus_face.same_sense,
            support: torus_face.support,
            area_mm2,
        }],
        geometry: SolidGeometry::RingTorus {
            placement,
            major_radius_mm: major,
            minor_radius_mm: minor,
            torus_face_id: torus_face.id,
            major_seam_edge_id: maj_edge.id,
            minor_seam_edge_id: min_edge.id,
            vertex_id: v_id,
            u_seam_rad: u0_ang,
            v_seam_rad: v0_ang,
        },
    })
}

fn admit_sphere(
    solid_id: u64,
    shell_id: u64,
    scale: f64,
    sphere_face: &ParsedFace,
    edges: &BTreeMap<u64, ParsedEdge>,
) -> Result<ExternalAnalyticSolid, StepError> {
    let ExternalAnalyticFaceSupport::Sphere {
        placement,
        radius_mm: radius,
    } = sphere_face.support
    else {
        return Err(invalid(sphere_face.id));
    };
    if !sphere_face.same_sense {
        return Err(invalid(sphere_face.id));
    }
    let uses = &sphere_face.uses;
    if uses.len() != 2 && uses.len() != 4 {
        return Err(StepError::UnsupportedEntity(sphere_face.id));
    }

    // Partition uses into meridian SEAM_CURVE uses (must be exactly 2, same edge, opposite forward)
    // and optional degenerate pole uses (either 0 or 2 distinct DEGENERATE_PCURVE edges).
    let mut seam_uses = Vec::new();
    let mut degen_uses = Vec::new();
    for u in uses {
        let e = &edges[&u.edge_id];
        match &e.curve {
            Curve3d::Circle { .. } if e.is_seam => seam_uses.push(u),
            Curve3d::DegeneratePole => degen_uses.push(u),
            _ => return Err(invalid(e.id)),
        }
    }
    if seam_uses.len() != 2
        || seam_uses[0].edge_id != seam_uses[1].edge_id
        || seam_uses[0].forward == seam_uses[1].forward
    {
        return Err(invalid(sphere_face.id));
    }
    if !(degen_uses.is_empty()
        || (degen_uses.len() == 2 && degen_uses[0].edge_id != degen_uses[1].edge_id))
    {
        return Err(invalid(sphere_face.id));
    }

    let seam_edge = &edges[&seam_uses[0].edge_id];
    if seam_edge.start_id == seam_edge.end_id {
        return Err(invalid(seam_edge.id));
    }
    let Curve3d::Circle {
        placement: mer_cp,
        radius_mm: mer_r,
    } = seam_edge.curve
    else {
        return Err(invalid(seam_edge.id));
    };

    // Validate meridian circle center, radius, and pole positions (+R*z and -R*z).
    let expected_south = placement.transform([0.0, 0.0, -radius])?;
    let expected_north = placement.transform([0.0, 0.0, radius])?;
    let (south_id, north_id, pole_gap) = if distance(seam_edge.start_pt, expected_south)
        <= MAX_GAP_MM
        && distance(seam_edge.end_pt, expected_north) <= MAX_GAP_MM
    {
        (
            seam_edge.start_id,
            seam_edge.end_id,
            distance(seam_edge.start_pt, expected_south)
                .max(distance(seam_edge.end_pt, expected_north)),
        )
    } else if distance(seam_edge.start_pt, expected_north) <= MAX_GAP_MM
        && distance(seam_edge.end_pt, expected_south) <= MAX_GAP_MM
    {
        (
            seam_edge.end_id,
            seam_edge.start_id,
            distance(seam_edge.start_pt, expected_north)
                .max(distance(seam_edge.end_pt, expected_south)),
        )
    } else {
        return Err(invalid(seam_edge.id));
    };

    let c_gap = distance(mer_cp.origin, placement.origin);
    let r_gap = (mer_r - radius).abs();
    if !c_gap.is_finite()
        || !r_gap.is_finite()
        || c_gap > MAX_GAP_MM
        || r_gap > MAX_GAP_MM
        || dot(mer_cp.z, placement.z).abs() > ANGLE_TOL
    {
        return Err(invalid(seam_edge.id));
    }
    let mut max_gap = pole_gap.max(c_gap).max(r_gap);

    // Derive exact meridian half-plane azimuth u0 from the 3D circle tangent at start_pt.
    let r_start = sub(seam_edge.start_pt, placement.origin);
    let r_start_n = norm(r_start);
    let r_start_u: Point = std::array::from_fn(|k| r_start[k] / r_start_n);
    let s_curve = if seam_edge.same_sense { 1.0 } else { -1.0 };
    let t_raw = cross(mer_cp.z, r_start_u);
    let t_start: Point = std::array::from_fn(|k| s_curve * t_raw[k]);
    if dot(t_start, placement.z).abs() > ANGLE_TOL {
        return Err(invalid(seam_edge.id));
    }
    let u0_ang = dot(t_start, placement.y).atan2(dot(t_start, placement.x));

    // Mandatory 2 vertical PCURVE lines on meridian seam edge separated by 2*pi.
    let mut seam_u_vals = Vec::new();
    for pc in &seam_edge.pcurves {
        if pc.surface_id == sphere_face.surface_id {
            let Pcurve2dGeom::Line { origin, dir } = pc.geom else {
                return Err(StepError::UnsupportedEntity(seam_edge.id));
            };
            if dir[0].abs() > ANGLE_TOL || check_angle_mod_tau(origin[0], u0_ang) > ANGLE_TOL {
                return Err(invalid(seam_edge.id));
            }
            seam_u_vals.push(origin[0]);
        }
    }
    if seam_u_vals.len() != 2 || ((seam_u_vals[1] - seam_u_vals[0]).abs() - TAU).abs() > 1e-6 {
        return Err(invalid(seam_edge.id));
    }

    // Validate optional degenerate pole edges (must be 1 South at v = -pi/2 and 1 North at v = +pi/2).
    let mut validated_pcurves = 2usize;
    if !degen_uses.is_empty() {
        let mut saw_south = false;
        let mut saw_north = false;
        for u in &degen_uses {
            let e = &edges[&u.edge_id];
            if e.start_id != e.end_id || e.pcurves.len() != 1 {
                return Err(invalid(e.id));
            }
            let pc = &e.pcurves[0];
            if pc.surface_id != sphere_face.surface_id {
                return Err(invalid(e.id));
            }
            let Pcurve2dGeom::Line { origin, dir } = pc.geom else {
                return Err(StepError::UnsupportedEntity(e.id));
            };
            if dir[1].abs() > ANGLE_TOL {
                return Err(invalid(e.id));
            }
            if e.start_id == south_id {
                if (origin[1] + FRAC_PI_2).abs() > ANGLE_TOL {
                    return Err(invalid(e.id));
                }
                saw_south = true;
            } else if e.start_id == north_id {
                if (origin[1] - FRAC_PI_2).abs() > ANGLE_TOL {
                    return Err(invalid(e.id));
                }
                saw_north = true;
            } else {
                return Err(invalid(e.id));
            }
            validated_pcurves += 1;
        }
        if !saw_south || !saw_north {
            return Err(invalid(sphere_face.id));
        }
    }

    let volume_mm3 = (4.0 / 3.0) * PI * radius * radius * radius;
    let area_mm2 = 4.0 * PI * radius * radius;
    let centroid_mm = placement.origin;
    let bounds_mm =
        std::array::from_fn(|k| [placement.origin[k] - radius, placement.origin[k] + radius]);
    max_gap = max_gap.max(0.0);

    Ok(ExternalAnalyticSolid {
        report: ExternalAnalyticReport {
            kind: ExternalAnalyticSolidKind::Sphere,
            solid_id,
            shell_id,
            length_scale_mm: scale,
            vertex_count: 2,
            edge_count: 1 + degen_uses.len(),
            face_count: 1,
            euler_characteristic: 2,
            volume_mm3,
            area_mm2,
            centroid_mm,
            bounds_mm,
            max_boundary_gap_mm: max_gap,
            validated_pcurve_count: validated_pcurves,
        },
        faces: vec![ExternalAnalyticFace {
            id: sphere_face.id,
            surface_id: sphere_face.surface_id,
            same_sense: sphere_face.same_sense,
            support: sphere_face.support,
            area_mm2,
        }],
        geometry: SolidGeometry::Sphere {
            placement,
            radius_mm: radius,
            sphere_face_id: sphere_face.id,
            meridian_seam_edge_id: seam_edge.id,
            south_pole_vertex_id: south_id,
            north_pole_vertex_id: north_id,
            u_seam_rad: u0_ang,
        },
    })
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

fn classify_general_planar(
    vertices: &[Point],
    faces: &[PlanarFaceLoops],
    p: Point,
) -> Result<ExternalSolidLocation, StepError> {
    // 1. Check boundary membership on every holed planar face.
    for f in faces {
        let n = f.plane.z.map(|c| if f.same_sense { c } else { -c });
        let d = dot(sub(p, f.plane.origin), n).abs();
        if !d.is_finite() {
            return Err(Error::Singular.into());
        }
        if d <= MAX_GAP_MM {
            let u_ax = f.plane.x;
            let v_ax = cross(n, u_ax);
            let q = [
                dot(sub(p, f.plane.origin), u_ax),
                dot(sub(p, f.plane.origin), v_ax),
            ];
            let rings: Vec<Vec<[f64; 2]>> = f
                .vertex_loops
                .iter()
                .map(|lp| {
                    lp.iter()
                        .map(|&vi| {
                            let rel = sub(vertices[vi], f.plane.origin);
                            [dot(rel, u_ax), dot(rel, v_ax)]
                        })
                        .collect()
                })
                .collect();
            let on_any = rings
                .iter()
                .any(|r| point_on_ring_boundary_2d(q, r, MAX_GAP_MM));
            if on_any {
                return Ok(ExternalSolidLocation::Boundary);
            }
            if point_in_ring_strict_2d(q, &rings[0])
                && !rings[1..].iter().any(|h| point_in_ring_strict_2d(q, h))
            {
                return Ok(ExternalSolidLocation::Boundary);
            }
        }
    }

    // 2. Ray-casting parity with deterministic non-axis-aligned fallback rays.
    let rays: [Point; 3] = [
        [0.731234567, 0.519876543, 0.441234567],
        [-0.413928172, 0.812345671, 0.410987654],
        [0.291827364, -0.382716253, 0.876543219],
    ];
    'ray_loop: for r_raw in rays {
        let r_len = norm(r_raw);
        let r_dir: Point = std::array::from_fn(|k| r_raw[k] / r_len);
        let mut hits = 0usize;
        for f in faces {
            let n = f.plane.z.map(|c| if f.same_sense { c } else { -c });
            let denom = dot(r_dir, n);
            if denom.abs() <= 1e-9 {
                continue;
            }
            let t = dot(sub(f.plane.origin, p), n) / denom;
            if t <= 0.0 {
                continue;
            }
            let hit: Point = std::array::from_fn(|k| p[k] + t * r_dir[k]);
            let u_ax = f.plane.x;
            let v_ax = cross(n, u_ax);
            let q = [
                dot(sub(hit, f.plane.origin), u_ax),
                dot(sub(hit, f.plane.origin), v_ax),
            ];
            let rings: Vec<Vec<[f64; 2]>> = f
                .vertex_loops
                .iter()
                .map(|lp| {
                    lp.iter()
                        .map(|&vi| {
                            let rel = sub(vertices[vi], f.plane.origin);
                            [dot(rel, u_ax), dot(rel, v_ax)]
                        })
                        .collect()
                })
                .collect();
            if rings.iter().any(|r| point_on_ring_boundary_2d(q, r, 1e-7)) {
                continue 'ray_loop;
            }
            if point_in_ring_strict_2d(q, &rings[0])
                && !rings[1..].iter().any(|h| point_in_ring_strict_2d(q, h))
            {
                hits += 1;
            }
        }
        return Ok(if hits % 2 == 1 {
            ExternalSolidLocation::Inside
        } else {
            ExternalSolidLocation::Outside
        });
    }
    Err(Error::Singular.into())
}

fn admit_general_planar(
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

    struct CheckedFace<'a> {
        f: &'a ParsedFace,
        plane: Placement,
        n: Point,
        u_ax: Point,
        v_ax: Point,
        /// Ordered loops: index 0 = outer (CCW), indices 1.. = holes (CW).
        v_id_loops: Vec<Vec<u64>>,
        e_id_loops: Vec<Vec<u64>>,
        rings_2d: Vec<Vec<[f64; 2]>>,
        area_mm2: f64,
    }
    let mut checked = Vec::with_capacity(faces.len());

    for (fi, f) in faces.iter().enumerate() {
        let ExternalAnalyticFaceSupport::Plane(plane) = f.support else {
            return Err(StepError::UnsupportedEntity(f.surface_id));
        };
        let n = plane.z.map(|c| if f.same_sense { c } else { -c });
        let u_ax = plane.x;
        let v_ax = cross(n, u_ax);

        let mut seen_face_e = BTreeSet::new();
        let mut seen_face_v = BTreeSet::new();
        let mut parsed_loops = Vec::with_capacity(f.loops.len());

        for (is_outer_tag, loop_uses) in &f.loops {
            if !(3..=64).contains(&loop_uses.len()) {
                return Err(StepError::UnsupportedEntity(f.id));
            }
            let mut v_ids = Vec::with_capacity(loop_uses.len());
            let mut e_ids = Vec::with_capacity(loop_uses.len());
            let mut pts_2d = Vec::with_capacity(loop_uses.len());
            for u in loop_uses {
                if !seen_face_e.insert(u.edge_id) || !seen_face_v.insert(u.start_id) {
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
                let p_dist = dot(sub(pt, plane.origin), plane.z).abs();
                if !p_dist.is_finite() || p_dist > MAX_GAP_MM {
                    return Err(invalid(f.id));
                }
                max_gap = max_gap.max(p_dist);
                v_ids.push(u.start_id);
                e_ids.push(u.edge_id);
                vertices.insert(u.start_id, pt);
                let rel = sub(pt, plane.origin);
                pts_2d.push([dot(rel, u_ax), dot(rel, v_ax)]);

                let slot = edge_uses.entry(u.edge_id).or_default();
                if slot.len() >= 2 {
                    return Err(invalid(shell_id));
                }
                slot.push((fi, [u.start_id, u.end_id]));
            }
            if !validate_simple_ring_2d(&pts_2d) {
                return Err(invalid(f.id));
            }
            let area = ring_area_2d(&pts_2d);
            if !area.is_finite() || area.abs() <= MAX_GAP_MM * MAX_GAP_MM {
                return Err(invalid(f.id));
            }
            let count = v_ids.len();
            for i in 0..count {
                links
                    .entry(v_ids[i])
                    .or_default()
                    .push((v_ids[(i + 1) % count], v_ids[(i + count - 1) % count]));
            }
            parsed_loops.push((*is_outer_tag, area, v_ids, e_ids, pts_2d));
        }

        // Identify the unique CCW outer loop and require all remaining loops to be CW holes.
        let tagged_outer = parsed_loops.iter().position(|l| l.0);
        let outer_idx = if let Some(idx) = tagged_outer {
            if parsed_loops[idx].1 <= MAX_GAP_MM * MAX_GAP_MM {
                return Err(invalid(f.id));
            }
            idx
        } else {
            let pos: Vec<usize> = parsed_loops
                .iter()
                .enumerate()
                .filter_map(|(i, l)| (l.1 > MAX_GAP_MM * MAX_GAP_MM).then_some(i))
                .collect();
            if pos.len() != 1 {
                return Err(invalid(f.id));
            }
            pos[0]
        };

        let mut v_id_loops = Vec::with_capacity(parsed_loops.len());
        let mut e_id_loops = Vec::with_capacity(parsed_loops.len());
        let mut rings_2d = Vec::with_capacity(parsed_loops.len());
        let mut face_area = parsed_loops[outer_idx].1;
        v_id_loops.push(parsed_loops[outer_idx].2.clone());
        e_id_loops.push(parsed_loops[outer_idx].3.clone());
        rings_2d.push(parsed_loops[outer_idx].4.clone());

        for (li, l) in parsed_loops.iter().enumerate() {
            if li == outer_idx {
                continue;
            }
            if l.1 >= -MAX_GAP_MM * MAX_GAP_MM {
                return Err(invalid(f.id));
            }
            face_area += l.1;
            v_id_loops.push(l.2.clone());
            e_id_loops.push(l.3.clone());
            rings_2d.push(l.4.clone());
        }
        if !face_area.is_finite() || face_area <= MAX_GAP_MM * MAX_GAP_MM {
            return Err(invalid(f.id));
        }

        // Strict pairwise separation & containment: holes strictly inside outer, disjoint from each other.
        for i in 0..rings_2d.len() {
            for j in (i + 1)..rings_2d.len() {
                for a in 0..rings_2d[i].len() {
                    let pa = rings_2d[i][a];
                    let pb = rings_2d[i][(a + 1) % rings_2d[i].len()];
                    for b in 0..rings_2d[j].len() {
                        let pc = rings_2d[j][b];
                        let pd = rings_2d[j][(b + 1) % rings_2d[j].len()];
                        if seg_dist_2d(pa, pb, pc, pd) <= MAX_GAP_MM {
                            return Err(invalid(f.id));
                        }
                    }
                }
            }
        }
        for h in 1..rings_2d.len() {
            for &pt in &rings_2d[h] {
                if !point_in_ring_strict_2d(pt, &rings_2d[0]) {
                    return Err(invalid(f.id));
                }
            }
            for h2 in 1..rings_2d.len() {
                if h != h2 && point_in_ring_strict_2d(rings_2d[h][0], &rings_2d[h2]) {
                    return Err(invalid(f.id));
                }
            }
        }

        checked.push(CheckedFace {
            f,
            plane,
            n,
            u_ax,
            v_ax,
            v_id_loops,
            e_id_loops,
            rings_2d,
            area_mm2: face_area,
        });
    }

    // Closed oriented 2-manifold opposite-edge incidence & connected face graph.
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
    let total_holes: usize = checked.iter().map(|cf| cf.v_id_loops.len() - 1).sum();
    let euler_characteristic =
        vertex_count as i64 - edge_count as i64 + face_count as i64 - total_holes as i64;
    if euler_characteristic > 2 || (2 - euler_characteristic) % 2 != 0 || vertex_count < 4 {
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

    let mut bounds_mm = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    for &(_, p) in &vert_list {
        for k in 0..3 {
            bounds_mm[k][0] = bounds_mm[k][0].min(p[k]);
            bounds_mm[k][1] = bounds_mm[k][1].max(p[k]);
        }
    }

    // Exact volume, surface area, and centroid via Divergence & Green's theorems.
    let mut volume_mm3 = 0.0_f64;
    let mut area_mm2 = 0.0_f64;
    let mut centroid_num = [0.0_f64; 3];
    let mut out_faces = Vec::with_capacity(checked.len());
    let mut geom_faces = Vec::with_capacity(checked.len());

    for cf in &checked {
        area_mm2 += cf.area_mm2;
        volume_mm3 += dot(cf.plane.origin, cf.n) * cf.area_mm2 / 3.0;
        let mut mom = [0.0_f64; 6];
        for ring in &cf.rings_2d {
            let rm = green_moments_2d(ring);
            for i in 0..6 {
                mom[i] += rm[i];
            }
        }
        let [m1, mu, mv, muu, muv, mvv] = mom;
        for k in 0..3 {
            let o = cf.plane.origin[k];
            let ux = cf.u_ax[k];
            let vx = cf.v_ax[k];
            let int_x2 = o * o * m1
                + 2.0 * o * ux * mu
                + 2.0 * o * vx * mv
                + ux * ux * muu
                + 2.0 * ux * vx * muv
                + vx * vx * mvv;
            centroid_num[k] += 0.5 * cf.n[k] * int_x2;
        }
        out_faces.push(ExternalAnalyticFace {
            id: cf.f.id,
            surface_id: cf.f.surface_id,
            same_sense: cf.f.same_sense,
            support: cf.f.support,
            area_mm2: cf.area_mm2,
        });
        let vertex_loops = cf
            .v_id_loops
            .iter()
            .map(|lp| lp.iter().map(|id| vert_index[id]).collect())
            .collect();
        geom_faces.push(PlanarFaceLoops {
            face_id: cf.f.id,
            plane: cf.plane,
            same_sense: cf.f.same_sense,
            vertex_loops,
            edge_loops: cf.e_id_loops.clone(),
        });
    }

    if !volume_mm3.is_finite() || volume_mm3 <= MAX_GAP_MM.powi(3) {
        return Err(invalid(shell_id));
    }
    let centroid_mm: Point = std::array::from_fn(|k| centroid_num[k] / volume_mm3);

    Ok(ExternalAnalyticSolid {
        report: ExternalAnalyticReport {
            kind: ExternalAnalyticSolidKind::GeneralPlanar,
            solid_id,
            shell_id,
            length_scale_mm: scale,
            vertex_count,
            edge_count,
            face_count,
            euler_characteristic,
            volume_mm3,
            area_mm2,
            centroid_mm,
            bounds_mm,
            max_boundary_gap_mm: max_gap,
            validated_pcurve_count: validated_pcurves,
        },
        faces: out_faces,
        geometry: SolidGeometry::GeneralPlanar {
            vertex_ids: vert_list.iter().map(|&(id, _)| id).collect(),
            vertices: vert_list.iter().map(|&(_, p)| p).collect(),
            faces: geom_faces,
        },
    })
}

fn classify_planar_cyl_holed_prism(
    frame: &Placement,
    height_mm: f64,
    outer_2d: &[[f64; 2]],
    holes: &[CylThroughHole],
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
    let mut on_hole_wall = false;
    for h in holes {
        let d = (q[0] - h.center_2d[0]).hypot(q[1] - h.center_2d[1]) - h.radius_mm;
        if d < -MAX_GAP_MM {
            return Ok(ExternalSolidLocation::Outside);
        }
        if d <= MAX_GAP_MM {
            on_hole_wall = true;
        }
    }
    let on_cap = l[2].abs() <= MAX_GAP_MM || (l[2] - height_mm).abs() <= MAX_GAP_MM;
    if on_cap || on_outer_edge || on_hole_wall {
        Ok(ExternalSolidLocation::Boundary)
    } else {
        Ok(ExternalSolidLocation::Inside)
    }
}

fn admit_planar_cyl_holed_prism(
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
    let h_count = cyl_faces.len();
    if h_count == 0 || h_count > 16 || plane_faces.len() < 5 {
        return Err(StepError::UnsupportedEntity(solid_id));
    }

    // Identify the exact 2 holed end caps (1 outer straight loop + H circular hole loops)
    // and M >= 3 single-loop straight planar side walls.
    let mut cap_faces = Vec::new();
    let mut wall_faces = Vec::new();
    for &pf in &plane_faces {
        if pf.loops.len() == 1 + h_count {
            cap_faces.push(pf);
        } else if pf.loops.len() == 1 {
            wall_faces.push(pf);
        } else {
            return Err(StepError::UnsupportedEntity(pf.id));
        }
    }
    if cap_faces.len() != 2 || wall_faces.len() < 3 {
        return Err(invalid(shell_id));
    }

    let plane_info = |f: &ParsedFace| -> Result<(Placement, Point), StepError> {
        let ExternalAnalyticFaceSupport::Plane(p) = f.support else {
            return Err(invalid(f.id));
        };
        let n = p.z.map(|c| if f.same_sense { c } else { -c });
        Ok((p, n))
    };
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

    let mut max_gap = 0.0_f64;
    let mut validated_pcurves = 0usize;
    let mut vertices: BTreeMap<u64, Point> = BTreeMap::new();
    let mut outer_edge_uses: BTreeMap<u64, Vec<(usize, [u64; 2])>> = BTreeMap::new();
    let mut outer_links: BTreeMap<u64, Vec<(u64, u64)>> = BTreeMap::new();

    // Helper to split a cap face into its unique straight outer loop and H 1-edge circle hole uses.
    struct CapParsed {
        outer_v_ids: Vec<u64>,
        outer_e_ids: Vec<u64>,
        outer_2d_ccw_plus_z: Vec<[f64; 2]>,
        outer_area: f64,
        /// Map from circle edge_id -> (forward_use_on_cap, ccw_around_plus_z, center_2d, radius_mm, start_pt)
        hole_edges: BTreeMap<u64, (bool, bool, [f64; 2], f64, Point)>,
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
                let z_err = (cl[2] - expected_z).abs();
                let v_err = (to_local(&frame, e.start_pt)[2] - expected_z).abs();
                if !z_err.is_finite()
                    || !v_err.is_finite()
                    || z_err > MAX_GAP_MM
                    || v_err > MAX_GAP_MM
                {
                    return Err(invalid(e.id));
                }
                max_gap = max_gap.max(z_err).max(v_err);
                for pc in &e.pcurves {
                    if pc.surface_id == cap.surface_id {
                        let g = verify_planar_pcurve(pc, cap_plane, e, scale)?;
                        max_gap = max_gap.max(g);
                        validated_pcurves += 1;
                    }
                }
                let eff_sign = axis_dot.signum()
                    * if e.same_sense { 1.0 } else { -1.0 }
                    * if u.forward { 1.0 } else { -1.0 };
                let ccw_plus_z = eff_sign > 0.0;
                // Top cap (+Z outward): hole must be CW around +Z (!ccw_plus_z).
                // Bottom cap (-Z outward): hole must be CCW around +Z (ccw_plus_z).
                if is_top && ccw_plus_z || !is_top && !ccw_plus_z {
                    return Err(invalid(cap.id));
                }
                hole_edges.insert(
                    u.edge_id,
                    (u.forward, ccw_plus_z, [cl[0], cl[1]], radius_mm, e.start_pt),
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
            if !z_err.is_finite() || z_err > MAX_GAP_MM {
                return Err(invalid(cap.id));
            }
            max_gap = max_gap.max(z_err);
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
        // Top cap (+Z outward): outer loop must be CCW around +Z (signed > 0).
        // Bottom cap (-Z outward): outer loop must be CW around +Z (signed < 0).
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

    // Validate all M planar side walls (perpendicular to frame.z, 4-edge straight quads).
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
                    let g = verify_planar_pcurve(pc, &wplane, e, scale)?;
                    max_gap = max_gap.max(g);
                    validated_pcurves += 1;
                }
            }
            let pt = if u.forward { e.start_pt } else { e.end_pt };
            let pd = dot(sub(pt, wplane.origin), wplane.z).abs();
            if !pd.is_finite() || pd > MAX_GAP_MM {
                return Err(invalid(wf.id));
            }
            max_gap = max_gap.max(pd);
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
        if !validate_simple_ring_2d(&pts_2d) {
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

    // Verify closed oriented manifold incidence on the entire outer prism shell.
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

    // Validate every cylindrical through-hole face and match 1-to-1 to bot_cap & top_cap holes.
    let mut matched_bot = BTreeSet::new();
    let mut matched_top = BTreeSet::new();
    let mut holes = Vec::with_capacity(h_count);
    let mut cyl_out_areas = BTreeMap::new();
    let mut total_hole_cap_area = 0.0_f64;
    let mut total_hole_lat_area = 0.0_f64;

    for &cf in &cyl_faces {
        let ExternalAnalyticFaceSupport::Cylinder {
            placement: cyl_pl,
            radius_mm: cyl_r,
        } = cf.support
        else {
            return Err(invalid(cf.id));
        };
        // Internal hole cylinder wall MUST have same_sense == false (inward normal -r).
        if cf.same_sense {
            return Err(invalid(cf.id));
        }
        // Cylinder axis MUST be parallel to prism axis frame.z (no oblique holes).
        let axis_dot = dot(cyl_pl.z, frame.z);
        if axis_dot.abs() < 1.0 - ANGLE_TOL {
            return Err(invalid(cf.id));
        }
        if cf.uses.len() != 4 {
            return Err(StepError::UnsupportedEntity(cf.id));
        }
        let mut bot_e_id = None;
        let mut top_e_id = None;
        let mut bot_use_fwd = None;
        let mut top_use_fwd = None;
        let mut seam_uses = Vec::new();
        for u in &cf.uses {
            if bot_parsed.hole_edges.contains_key(&u.edge_id) {
                bot_e_id = Some(u.edge_id);
                bot_use_fwd = Some(u.forward);
            } else if top_parsed.hole_edges.contains_key(&u.edge_id) {
                top_e_id = Some(u.edge_id);
                top_use_fwd = Some(u.forward);
            } else {
                seam_uses.push((u.edge_id, u.forward));
            }
        }
        let (Some(eb_id), Some(et_id)) = (bot_e_id, top_e_id) else {
            return Err(invalid(cf.id));
        };
        if !matched_bot.insert(eb_id) || !matched_top.insert(et_id) {
            return Err(invalid(cf.id));
        }
        let (b_cap_fwd, _, b_c2d, b_r, b_pt) = bot_parsed.hole_edges[&eb_id];
        let (t_cap_fwd, _, t_c2d, t_r, t_pt) = top_parsed.hole_edges[&et_id];
        if bot_use_fwd != Some(!b_cap_fwd)
            || top_use_fwd != Some(!t_cap_fwd)
            || seam_uses.len() != 2
            || seam_uses[0].0 != seam_uses[1].0
            || seam_uses[0].1 == seam_uses[1].1
        {
            return Err(invalid(cf.id));
        }
        // Check concentricity and exact radius match with CYLINDRICAL_SURFACE.
        let cyl_c_local = to_local(&frame, cyl_pl.origin);
        let c_err_b = (b_c2d[0] - cyl_c_local[0]).hypot(b_c2d[1] - cyl_c_local[1]);
        let c_err_t = (t_c2d[0] - cyl_c_local[0]).hypot(t_c2d[1] - cyl_c_local[1]);
        let r_err_b = (b_r - cyl_r).abs();
        let r_err_t = (t_r - cyl_r).abs();
        if c_err_b > MAX_GAP_MM
            || c_err_t > MAX_GAP_MM
            || r_err_b > MAX_GAP_MM
            || r_err_t > MAX_GAP_MM
        {
            return Err(invalid(cf.id));
        }
        max_gap = max_gap.max(c_err_b).max(c_err_t).max(r_err_b).max(r_err_t);

        // Mandatory SEAM_CURVE LINE connecting bot vertex to top vertex with 2 periodic PCURVEs.
        let seam_edge = &edges[&seam_uses[0].0];
        if !seam_edge.is_seam || !matches!(seam_edge.curve, Curve3d::Line { .. }) {
            return Err(invalid(seam_edge.id));
        }
        let lb_cyl = to_local(&cyl_pl, b_pt);
        let lt_cyl = to_local(&cyl_pl, t_pt);
        let th_b_cyl = lb_cyl[1].atan2(lb_cyl[0]);
        let th_t_cyl = lt_cyl[1].atan2(lt_cyl[0]);
        if check_angle_mod_tau(th_b_cyl, th_t_cyl) > ANGLE_TOL {
            return Err(invalid(seam_edge.id));
        }
        // Validate cylinder PCURVEs on circle edges and seam edge.
        for (ce_id, z_cyl_expected) in [(eb_id, lb_cyl[2]), (et_id, lt_cyl[2])] {
            for pc in &edges[&ce_id].pcurves {
                if pc.surface_id == cf.surface_id {
                    let Pcurve2dGeom::Line { origin, dir } = pc.geom else {
                        return Err(StepError::UnsupportedEntity(ce_id));
                    };
                    if dir[1].abs() > ANGLE_TOL
                        || (origin[1] * scale - z_cyl_expected).abs() > MAX_GAP_MM
                    {
                        return Err(invalid(ce_id));
                    }
                    max_gap = max_gap.max((origin[1] * scale - z_cyl_expected).abs());
                    validated_pcurves += 1;
                }
            }
        }
        let mut seam_u_vals = Vec::new();
        for pc in &seam_edge.pcurves {
            if pc.surface_id == cf.surface_id {
                let Pcurve2dGeom::Line { origin, dir } = pc.geom else {
                    return Err(StepError::UnsupportedEntity(seam_edge.id));
                };
                if dir[0].abs() > ANGLE_TOL || check_angle_mod_tau(origin[0], th_b_cyl) > ANGLE_TOL
                {
                    return Err(invalid(seam_edge.id));
                }
                seam_u_vals.push(origin[0]);
                validated_pcurves += 1;
            }
        }
        if seam_u_vals.len() != 2 || ((seam_u_vals[1] - seam_u_vals[0]).abs() - TAU).abs() > 1e-6 {
            return Err(invalid(seam_edge.id));
        }

        // Compute seam azimuth in canonical prism frame (around hole center_2d).
        let lb_frame = to_local(&frame, b_pt);
        let seam_az_frame = (lb_frame[1] - b_c2d[1]).atan2(lb_frame[0] - b_c2d[0]);
        let lat_area = TAU * cyl_r * height_mm;
        cyl_out_areas.insert(cf.id, lat_area);
        total_hole_cap_area += PI * cyl_r * cyl_r;
        total_hole_lat_area += lat_area;

        holes.push(CylThroughHole {
            cyl_face_id: cf.id,
            center_2d: b_c2d,
            radius_mm: cyl_r,
            bot_circle_edge_id: eb_id,
            top_circle_edge_id: et_id,
            seam_edge_id: seam_edge.id,
            bot_vertex_id: edges[&eb_id].start_id,
            top_vertex_id: edges[&et_id].start_id,
            seam_azimuth_rad: seam_az_frame,
        });
    }

    // Strict 2D containment (inside outer polygon, strictly non-tangent) & pairwise disjointness.
    for h in &holes {
        if !point_in_ring_strict_2d(h.center_2d, &outer_2d) {
            return Err(invalid(h.cyl_face_id));
        }
        for i in 0..outer_2d.len() {
            let d = pt_seg_dist_2d(h.center_2d, outer_2d[i], outer_2d[(i + 1) % outer_2d.len()]);
            if !d.is_finite() || d <= h.radius_mm + MAX_GAP_MM {
                return Err(invalid(h.cyl_face_id));
            }
        }
    }
    for i in 0..holes.len() {
        for j in (i + 1)..holes.len() {
            let d = (holes[i].center_2d[0] - holes[j].center_2d[0])
                .hypot(holes[i].center_2d[1] - holes[j].center_2d[1]);
            if !d.is_finite() || d <= holes[i].radius_mm + holes[j].radius_mm + MAX_GAP_MM {
                return Err(invalid(shell_id));
            }
        }
    }

    let cap_net_area = top_parsed.outer_area - total_hole_cap_area;
    if !cap_net_area.is_finite() || cap_net_area <= MAX_GAP_MM * MAX_GAP_MM {
        return Err(invalid(shell_id));
    }
    let volume_mm3 = cap_net_area * height_mm;
    let wall_area_sum: f64 = checked_walls.iter().map(|w| w.area_mm2).sum();
    let area_mm2 = 2.0 * cap_net_area + wall_area_sum + total_hole_lat_area;

    // Exact 2D centroid of (outer_2d minus circular holes) via Green's theorem.
    let [m1, mu, mv, _, _, _] = green_moments_2d(&outer_2d);
    let mut cx_num = mu;
    let mut cy_num = mv;
    for h in &holes {
        let ha = PI * h.radius_mm * h.radius_mm;
        cx_num -= ha * h.center_2d[0];
        cy_num -= ha * h.center_2d[1];
    }
    let denom_a = m1 - total_hole_cap_area;
    let centroid_mm = frame.transform([cx_num / denom_a, cy_num / denom_a, 0.5 * height_mm])?;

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
            let area = if f.id == bot_face.id || f.id == top_face.id {
                cap_net_area
            } else if let Some(&ca) = cyl_out_areas.get(&f.id) {
                ca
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

    let vertex_count = vertices.len() + 2 * h_count;
    let edge_count = outer_edge_uses.len() + 3 * h_count;
    let face_count = faces.len();
    let euler_characteristic = 2 - 2 * h_count as i64;

    Ok(ExternalAnalyticSolid {
        report: ExternalAnalyticReport {
            kind: ExternalAnalyticSolidKind::PlanarCylHoledPrism,
            solid_id,
            shell_id,
            length_scale_mm: scale,
            vertex_count,
            edge_count,
            face_count,
            euler_characteristic,
            volume_mm3,
            area_mm2,
            centroid_mm,
            bounds_mm,
            max_boundary_gap_mm: max_gap,
            validated_pcurve_count: validated_pcurves,
        },
        faces: out_faces,
        geometry: SolidGeometry::PlanarCylHoledPrism(Box::new(PlanarCylHoledPrismData {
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
    frame: &Placement,
    height_mm: f64,
    outer_2d: &[[f64; 2]],
    pockets: &[BlindCylPocket],
    counterbores: &[CounterboreThroughHole],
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
    for pk in pockets {
        let r = (q[0] - pk.center_2d[0]).hypot(q[1] - pk.center_2d[1]);
        let (z_lo, z_hi, z_floor) = if pk.from_top {
            (height_mm - pk.depth_mm, height_mm, height_mm - pk.depth_mm)
        } else {
            (0.0, pk.depth_mm, pk.depth_mm)
        };
        let in_void = if pk.from_top {
            r < pk.radius_mm - MAX_GAP_MM && l[2] > z_floor + MAX_GAP_MM
        } else {
            r < pk.radius_mm - MAX_GAP_MM && l[2] < z_floor - MAX_GAP_MM
        };
        if in_void {
            return Ok(ExternalSolidLocation::Outside);
        }
        if (r - pk.radius_mm).abs() <= MAX_GAP_MM
            && l[2] >= z_lo - MAX_GAP_MM
            && l[2] <= z_hi + MAX_GAP_MM
        {
            on_cavity = true;
        }
        if r <= pk.radius_mm + MAX_GAP_MM && (l[2] - z_floor).abs() <= MAX_GAP_MM {
            on_cavity = true;
        }
    }
    for cb in counterbores {
        let r = (q[0] - cb.center_2d[0]).hypot(q[1] - cb.center_2d[1]);
        if r < cb.r_pilot_mm - MAX_GAP_MM {
            return Ok(ExternalSolidLocation::Outside);
        }
        let z_step = if cb.from_top {
            height_mm - cb.bore_depth_mm
        } else {
            cb.bore_depth_mm
        };
        let in_bore_void = if cb.from_top {
            r < cb.r_bore_mm - MAX_GAP_MM && l[2] > z_step + MAX_GAP_MM
        } else {
            r < cb.r_bore_mm - MAX_GAP_MM && l[2] < z_step - MAX_GAP_MM
        };
        if in_bore_void {
            return Ok(ExternalSolidLocation::Outside);
        }
        let (zb0, zb1, zp0, zp1) = if cb.from_top {
            (z_step, height_mm, 0.0, z_step)
        } else {
            (0.0, z_step, z_step, height_mm)
        };
        if (r - cb.r_bore_mm).abs() <= MAX_GAP_MM
            && l[2] >= zb0 - MAX_GAP_MM
            && l[2] <= zb1 + MAX_GAP_MM
        {
            on_cavity = true;
        }
        if (r - cb.r_pilot_mm).abs() <= MAX_GAP_MM
            && l[2] >= zp0 - MAX_GAP_MM
            && l[2] <= zp1 + MAX_GAP_MM
        {
            on_cavity = true;
        }
        if r >= cb.r_pilot_mm - MAX_GAP_MM
            && r <= cb.r_bore_mm + MAX_GAP_MM
            && (l[2] - z_step).abs() <= MAX_GAP_MM
        {
            on_cavity = true;
        }
    }
    let on_cap = l[2].abs() <= MAX_GAP_MM || (l[2] - height_mm).abs() <= MAX_GAP_MM;
    if on_cap || on_outer_edge || on_cavity {
        Ok(ExternalSolidLocation::Boundary)
    } else {
        Ok(ExternalSolidLocation::Inside)
    }
}

fn admit_planar_stepped_pocket_prism(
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
        let ExternalAnalyticFaceSupport::Cylinder { placement, .. } = cf.support else {
            return Err(invalid(cf.id));
        };
        if cf.same_sense || dot(placement.z, axis_ref).abs() < 1.0 - ANGLE_TOL {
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
    {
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
        if e.start_id != e.end_id || e.is_seam {
            return Err(invalid(e.id));
        }
        let axis_dot = dot(cp.z, frame.z);
        if axis_dot.abs() < 1.0 - ANGLE_TOL {
            return Err(invalid(e.id));
        }
        let cl = to_local(&frame, cp.origin);
        let vl = to_local(&frame, e.start_pt);
        let zv_err = (vl[2] - cl[2]).abs();
        if !zv_err.is_finite() || zv_err > MAX_GAP_MM {
            return Err(invalid(e.id));
        }
        *max_gap = (*max_gap).max(zv_err);
        if let Some(ez) = expected_z {
            let z_err = (cl[2] - ez).abs();
            let v_err = (vl[2] - ez).abs();
            if !z_err.is_finite() || !v_err.is_finite() || z_err > MAX_GAP_MM || v_err > MAX_GAP_MM
            {
                return Err(invalid(e.id));
            }
            *max_gap = (*max_gap).max(z_err).max(v_err);
        }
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
            if !z_err.is_finite() || z_err > MAX_GAP_MM {
                return Err(invalid(cap.id));
            }
            max_gap = max_gap.max(z_err);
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
                    let g = verify_planar_pcurve(pc, &wplane, e, scale)?;
                    max_gap = max_gap.max(g);
                    validated_pcurves += 1;
                }
            }
            let pt = if u.forward { e.start_pt } else { e.end_pt };
            let pd = dot(sub(pt, wplane.origin), wplane.z).abs();
            if !pd.is_finite() || pd > MAX_GAP_MM {
                return Err(invalid(wf.id));
            }
            max_gap = max_gap.max(pd);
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
        if !validate_simple_ring_2d(&pts_2d) {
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

    // Validate every internal cylindrical face (SEAM_CURVE + 2 periodic PCURVEs + 2 circle edges).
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
    let mut checked_cyls = Vec::with_capacity(cyl_faces.len());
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
            if !c_err.is_finite() || !r_err.is_finite() || c_err > MAX_GAP_MM || r_err > MAX_GAP_MM
            {
                return Err(invalid(cf.id));
            }
            max_gap = max_gap.max(c_err).max(r_err);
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
        if check_angle_mod_tau(th_b_cyl, th_t_cyl) > ANGLE_TOL {
            return Err(invalid(seam_edge.id));
        }
        for (ce_id, z_cyl_expected) in [(eb_id, lb_cyl[2]), (et_id, lt_cyl[2])] {
            for pc in &edges[&ce_id].pcurves {
                if pc.surface_id == cf.surface_id {
                    let Pcurve2dGeom::Line { origin, dir } = pc.geom else {
                        return Err(StepError::UnsupportedEntity(ce_id));
                    };
                    if dir[1].abs() > ANGLE_TOL
                        || (origin[1] * scale - z_cyl_expected).abs() > MAX_GAP_MM
                    {
                        return Err(invalid(ce_id));
                    }
                    max_gap = max_gap.max((origin[1] * scale - z_cyl_expected).abs());
                    validated_pcurves += 1;
                }
            }
        }
        let mut seam_u_vals = Vec::new();
        for pc in &seam_edge.pcurves {
            if pc.surface_id == cf.surface_id {
                let Pcurve2dGeom::Line { origin, dir } = pc.geom else {
                    return Err(StepError::UnsupportedEntity(seam_edge.id));
                };
                if dir[0].abs() > ANGLE_TOL || check_angle_mod_tau(origin[0], th_b_cyl) > ANGLE_TOL
                {
                    return Err(invalid(seam_edge.id));
                }
                seam_u_vals.push(origin[0]);
                validated_pcurves += 1;
            }
        }
        if seam_u_vals.len() != 2 || ((seam_u_vals[1] - seam_u_vals[0]).abs() - TAU).abs() > 1e-6 {
            return Err(invalid(seam_edge.id));
        }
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
        // Floor outward normal +Z => circle must be CCW around +Z; -Z => CW around +Z.
        if from_top != fl_info.ccw_plus_z {
            return Err(invalid(df.id));
        }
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
            seam_azimuth_rad: c.seam_azimuth_rad,
        });
    }

    // Match every counterbore annular shoulder face + bore/pilot coaxial cylinders.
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
        if !sh_c_err.is_finite() || sh_c_err > MAX_GAP_MM {
            return Err(invalid(sf.id));
        }
        max_gap = max_gap.max(sh_c_err);
        let (outer_c, outer_tag, inner_c, inner_tag) = if c0.radius_mm > c1.radius_mm + MAX_GAP_MM {
            (c0, sf.loops[0].0, c1, sf.loops[1].0)
        } else if c1.radius_mm > c0.radius_mm + MAX_GAP_MM {
            (c1, sf.loops[1].0, c0, sf.loops[0].0)
        } else {
            return Err(invalid(sf.id));
        };
        if inner_tag && !outer_tag {
            return Err(invalid(sf.id));
        }
        // Shoulder outward normal +Z => outer CCW (+Z), inner CW (+Z).
        // Shoulder outward normal -Z => outer CW (+Z), inner CCW (+Z).
        if from_top != outer_c.ccw_plus_z || from_top == inner_c.ccw_plus_z {
            return Err(invalid(sf.id));
        }
        let z_sh = outer_c.z_frame;
        if z_sh <= MAX_GAP_MM || z_sh >= height_mm - MAX_GAP_MM {
            return Err(invalid(sf.id));
        }

        let (bi, pi) = if from_top {
            let mut b_idx = None;
            let mut p_idx = None;
            for (i, c) in checked_cyls.iter().enumerate() {
                if !used_cyl[i] && c.bot_edge_id == outer_c.edge_id {
                    if b_idx.is_some() {
                        return Err(invalid(sf.id));
                    }
                    b_idx = Some(i);
                }
                if !used_cyl[i] && c.top_edge_id == inner_c.edge_id {
                    if p_idx.is_some() {
                        return Err(invalid(sf.id));
                    }
                    p_idx = Some(i);
                }
            }
            let (Some(bi), Some(pi)) = (b_idx, p_idx) else {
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
                || (bc.z_lo - z_sh).abs() > MAX_GAP_MM
                || (bc.z_hi - height_mm).abs() > MAX_GAP_MM
                || pc.z_lo.abs() > MAX_GAP_MM
                || (pc.z_hi - z_sh).abs() > MAX_GAP_MM
                || bc.bot_use_fwd != !outer_c.forward
                || bc.top_use_fwd != !top_h.forward
                || pc.top_use_fwd != !inner_c.forward
                || pc.bot_use_fwd != !bot_h.forward
            {
                return Err(invalid(sf.id));
            }
            (bi, pi)
        } else {
            let mut b_idx = None;
            let mut p_idx = None;
            for (i, c) in checked_cyls.iter().enumerate() {
                if !used_cyl[i] && c.top_edge_id == outer_c.edge_id {
                    if b_idx.is_some() {
                        return Err(invalid(sf.id));
                    }
                    b_idx = Some(i);
                }
                if !used_cyl[i] && c.bot_edge_id == inner_c.edge_id {
                    if p_idx.is_some() {
                        return Err(invalid(sf.id));
                    }
                    p_idx = Some(i);
                }
            }
            let (Some(bi), Some(pi)) = (b_idx, p_idx) else {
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
                || (bc.z_hi - z_sh).abs() > MAX_GAP_MM
                || (pc.z_lo - z_sh).abs() > MAX_GAP_MM
                || (pc.z_hi - height_mm).abs() > MAX_GAP_MM
                || bc.top_use_fwd != !outer_c.forward
                || bc.bot_use_fwd != !bot_h.forward
                || pc.bot_use_fwd != !inner_c.forward
                || pc.top_use_fwd != !top_h.forward
            {
                return Err(invalid(sf.id));
            }
            (bi, pi)
        };
        used_cyl[bi] = true;
        used_cyl[pi] = true;
        let bc = &checked_cyls[bi];
        let pc = &checked_cyls[pi];
        let coaxial_err =
            (bc.center_2d[0] - pc.center_2d[0]).hypot(bc.center_2d[1] - pc.center_2d[1]);
        if !coaxial_err.is_finite()
            || coaxial_err > MAX_GAP_MM
            || bc.radius_mm <= pc.radius_mm + MAX_GAP_MM
        {
            return Err(invalid(sf.id));
        }
        max_gap = max_gap.max(coaxial_err);
        let bore_depth_mm = if from_top { height_mm - z_sh } else { z_sh };
        face_areas.insert(bc.face_id, bc.lat_area);
        face_areas.insert(pc.face_id, pc.lat_area);
        face_areas.insert(
            sf.id,
            PI * (bc.radius_mm * bc.radius_mm - pc.radius_mm * pc.radius_mm),
        );
        counterbores.push(CounterboreThroughHole {
            bore_cyl_face_id: bc.face_id,
            pilot_cyl_face_id: pc.face_id,
            shoulder_face_id: sf.id,
            shoulder_plane: sh_plane,
            shoulder_same_sense: sf.same_sense,
            from_top,
            center_2d: bc.center_2d,
            r_bore_mm: bc.radius_mm,
            r_pilot_mm: pc.radius_mm,
            bore_depth_mm,
            bore_bot_circle_edge_id: bc.bot_edge_id,
            bore_top_circle_edge_id: bc.top_edge_id,
            bore_seam_edge_id: bc.seam_edge_id,
            bore_bot_vertex_id: bc.bot_vertex_id,
            bore_top_vertex_id: bc.top_vertex_id,
            bore_seam_azimuth_rad: bc.seam_azimuth_rad,
            pilot_bot_circle_edge_id: pc.bot_edge_id,
            pilot_top_circle_edge_id: pc.top_edge_id,
            pilot_seam_edge_id: pc.seam_edge_id,
            pilot_bot_vertex_id: pc.bot_vertex_id,
            pilot_top_vertex_id: pc.top_vertex_id,
            pilot_seam_azimuth_rad: pc.seam_azimuth_rad,
        });
    }

    // Every cylinder face and every cap hole edge must be matched 1-to-1 with zero leftovers.
    if used_cyl.iter().any(|&u| !u)
        || matched_bot_cap.len() != bot_parsed.hole_edges.len()
        || matched_top_cap.len() != top_parsed.hole_edges.len()
        || (pockets.is_empty() && counterbores.is_empty())
    {
        return Err(invalid(shell_id));
    }
    if pockets.len() + counterbores.len() > 16 {
        return Err(StepError::Limit);
    }

    // Strict 2D containment inside outer_2d & strict pairwise disjointness across all cavities.
    let mut envelopes: Vec<([f64; 2], f64, u64)> =
        Vec::with_capacity(pockets.len() + counterbores.len());
    for pk in &pockets {
        envelopes.push((pk.center_2d, pk.radius_mm, pk.cyl_face_id));
    }
    for cb in &counterbores {
        envelopes.push((cb.center_2d, cb.r_bore_mm, cb.bore_cyl_face_id));
    }
    for &(c, r, fid) in &envelopes {
        if !point_in_ring_strict_2d(c, &outer_2d) {
            return Err(invalid(fid));
        }
        for i in 0..outer_2d.len() {
            let d = pt_seg_dist_2d(c, outer_2d[i], outer_2d[(i + 1) % outer_2d.len()]);
            if !d.is_finite() || d <= r + MAX_GAP_MM {
                return Err(invalid(fid));
            }
        }
    }
    for i in 0..envelopes.len() {
        for j in (i + 1)..envelopes.len() {
            let d = (envelopes[i].0[0] - envelopes[j].0[0])
                .hypot(envelopes[i].0[1] - envelopes[j].0[1]);
            if !d.is_finite() || d <= envelopes[i].1 + envelopes[j].1 + MAX_GAP_MM {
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

    for pk in &pockets {
        let a_disk = PI * pk.radius_mm * pk.radius_mm;
        let vp = a_disk * pk.depth_mm;
        let zc = if pk.from_top {
            top_cap_removed += a_disk;
            height_mm - 0.5 * pk.depth_mm
        } else {
            bot_cap_removed += a_disk;
            0.5 * pk.depth_mm
        };
        vol -= vp;
        mx -= vp * pk.center_2d[0];
        my -= vp * pk.center_2d[1];
        mz -= vp * zc;
        total_internal_area += a_disk + TAU * pk.radius_mm * pk.depth_mm;
    }
    for cb in &counterbores {
        let a_b = PI * cb.r_bore_mm * cb.r_bore_mm;
        let a_p = PI * cb.r_pilot_mm * cb.r_pilot_mm;
        let d_b = cb.bore_depth_mm;
        let d_p = height_mm - d_b;
        let vb = a_b * d_b;
        let vp = a_p * d_p;
        let (zb, zp) = if cb.from_top {
            top_cap_removed += a_b;
            bot_cap_removed += a_p;
            (height_mm - 0.5 * d_b, 0.5 * d_p)
        } else {
            bot_cap_removed += a_b;
            top_cap_removed += a_p;
            (0.5 * d_b, height_mm - 0.5 * d_p)
        };
        vol -= vb + vp;
        mx -= (vb + vp) * cb.center_2d[0];
        my -= (vb + vp) * cb.center_2d[1];
        mz -= vb * zb + vp * zp;
        total_internal_area += (a_b - a_p) + TAU * cb.r_bore_mm * d_b + TAU * cb.r_pilot_mm * d_p;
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

    let vertex_count = vertices.len() + 2 * cyl_faces.len();
    let edge_count = outer_edge_uses.len() + 3 * cyl_faces.len();
    let face_count = faces.len();
    let euler_characteristic = 2 - 2 * counterbores.len() as i64;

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
                let cap_gap = z_err + v_err + tilt_err;
                if !cap_gap.is_finite() || cap_gap > MAX_GAP_MM {
                    return Err(invalid(e.id));
                }
                max_gap = max_gap.max(cap_gap);
                for pc in &e.pcurves {
                    if pc.surface_id == cap.surface_id {
                        let g = verify_countersunk_cap_pcurve(pc, cap_plane, e, scale)?;
                        max_gap = max_gap.max(g);
                        validated_pcurves += 1;
                    }
                }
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
            if !z_err.is_finite() || z_err > MAX_GAP_MM {
                return Err(invalid(cap.id));
            }
            max_gap = max_gap.max(z_err);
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
                    let g = verify_planar_pcurve(pc, &wplane, e, scale)?;
                    max_gap = max_gap.max(g);
                    validated_pcurves += 1;
                }
            }
            let pt = if u.forward { e.start_pt } else { e.end_pt };
            let pd = dot(sub(pt, wplane.origin), wplane.z).abs();
            if !pd.is_finite() || pd > MAX_GAP_MM {
                return Err(invalid(wf.id));
            }
            max_gap = max_gap.max(pd);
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
        if !validate_simple_ring_2d(&pts_2d) {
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
            let end_gap = c_err + r_err + c_tilt;
            if !end_gap.is_finite() || end_gap > MAX_GAP_MM {
                return Err(invalid(cf.id));
            }
            max_gap = max_gap.max(end_gap);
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
        max_gap = max_gap.max(cyl_axis_tilt);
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
        max_gap = max_gap.max(az_gap);
        for (ce_id, z_cyl_expected) in [(eb_id, lb_cyl[2]), (et_id, lt_cyl[2])] {
            let (n, g) =
                cap_periodic_pcurves(&edges[&ce_id], cf.surface_id, z_cyl_expected, scale, 0.0)?;
            validated_pcurves += n;
            max_gap = max_gap.max(g);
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
        max_gap = max_gap.max(gs);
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
        let cos_a = alpha.cos();

        let mut c_ends = Vec::with_capacity(2);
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
            let r_err = (radius_mm - expected_r).abs();
            let c_tilt = aligned_normal_gap(cp.z, frame.z, radius_mm)
                + aligned_normal_gap(cp.z, cone_pl.z, radius_mm);
            let end_gap = c_err + r_err + c_tilt;
            if !end_gap.is_finite() || expected_r <= MAX_GAP_MM || end_gap > MAX_GAP_MM {
                return Err(invalid(kf.id));
            }
            max_gap = max_gap.max(end_gap);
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
        max_gap = max_gap.max(cone_axis_tilt);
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
        max_gap = max_gap.max(az_gap);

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
        max_gap = max_gap.max(ring_pc_gap);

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
        max_gap = max_gap.max(gs);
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
            ..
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
            ..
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
        SolidGeometry::RingTorus {
            placement,
            major_radius_mm,
            minor_radius_mm,
            u_seam_rad,
            v_seam_rad,
            ..
        } => {
            let mut w = StepOut::new("ring-torus");
            let ctx2 = w.add(
                "(GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() REPRESENTATION_CONTEXT('2D SPACE',''))"
                    .to_string(),
            );
            let (su, cu) = u_seam_rad.sin_cos();
            let (sv, cv) = v_seam_rad.sin_cos();
            let r_maj_circle = *major_radius_mm + *minor_radius_mm * cv;
            let v_pt = placement.transform([
                r_maj_circle * cu,
                r_maj_circle * su,
                *minor_radius_mm * sv,
            ])?;
            let vp = w.pt3(v_pt);
            let vx = w.add(format!("VERTEX_POINT('',#{vp})"));

            let tor_ax = w.axis2(placement);
            let tor_s = w.add(format!(
                "TOROIDAL_SURFACE('',#{tor_ax},{},{})",
                real(*major_radius_mm),
                real(*minor_radius_mm)
            ));

            let e_r: Point = std::array::from_fn(|k| cu * placement.x[k] + su * placement.y[k]);
            let maj_pl = Placement {
                origin: placement.transform([0.0, 0.0, *minor_radius_mm * sv])?,
                x: e_r,
                y: cross(placement.z, e_r),
                z: placement.z,
            };
            let maj_ax = w.axis2(&maj_pl);
            let c_maj = w.add(format!("CIRCLE('',#{maj_ax},{})", real(r_maj_circle)));

            let min_z = cross(e_r, placement.z);
            let min_x: Point = std::array::from_fn(|k| cv * e_r[k] + sv * placement.z[k]);
            let min_pl = Placement {
                origin: placement.transform([*major_radius_mm * cu, *major_radius_mm * su, 0.0])?,
                x: min_x,
                y: cross(min_z, min_x),
                z: min_z,
            };
            let min_ax = w.axis2(&min_pl);
            let c_min = w.add(format!("CIRCLE('',#{min_ax},{})", real(*minor_radius_mm)));

            let mut add_pcurve = |u0: f64, v0: f64, du: f64, dv: f64| -> u64 {
                let p2 = w.add(format!("CARTESIAN_POINT('',({},{}))", real(u0), real(v0)));
                let d2 = w.add(format!("DIRECTION('',({},{}))", real(du), real(dv)));
                let vec2 = w.add(format!("VECTOR('',#{d2},1.)"));
                let l2 = w.add(format!("LINE('',#{p2},#{vec2})"));
                let dr = w.add(format!("DEFINITIONAL_REPRESENTATION('',(#{l2}),#{ctx2})"));
                w.add(format!("PCURVE('',#{tor_s},#{dr})"))
            };

            let pc_maj0 = add_pcurve(*u_seam_rad, *v_seam_rad, 1.0, 0.0);
            let pc_maj1 = add_pcurve(*u_seam_rad, *v_seam_rad + TAU, 1.0, 0.0);
            let pc_min0 = add_pcurve(*u_seam_rad, *v_seam_rad, 0.0, 1.0);
            let pc_min1 = add_pcurve(*u_seam_rad + TAU, *v_seam_rad, 0.0, 1.0);

            let sc_maj = w.add(format!(
                "SEAM_CURVE('',#{c_maj},(#{pc_maj0},#{pc_maj1}),.CURVE_3D.)"
            ));
            let e_maj = w.add(format!("EDGE_CURVE('',#{vx},#{vx},#{sc_maj},.T.)"));

            let sc_min = w.add(format!(
                "SEAM_CURVE('',#{c_min},(#{pc_min0},#{pc_min1}),.CURVE_3D.)"
            ));
            let e_min = w.add(format!("EDGE_CURVE('',#{vx},#{vx},#{sc_min},.T.)"));

            let o1 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_maj},.T.)"));
            let o2 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_min},.T.)"));
            let o3 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_maj},.F.)"));
            let o4 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_min},.F.)"));
            let el = w.add(format!("EDGE_LOOP('',(#{o1},#{o2},#{o3},#{o4}))"));
            let fb = w.add(format!("FACE_OUTER_BOUND('',#{el},.T.)"));
            let face = w.add(format!("ADVANCED_FACE('',(#{fb}),#{tor_s},.T.)"));
            let sh = w.add(format!("CLOSED_SHELL('',(#{face}))"));
            let sid = w.add(format!("MANIFOLD_SOLID_BREP('RingTorus',#{sh})"));
            w.finish(sid)
        }
        SolidGeometry::Sphere {
            placement,
            radius_mm,
            u_seam_rad,
            ..
        } => {
            let mut w = StepOut::new("sphere");
            let ctx2 = w.add(
                "(GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() REPRESENTATION_CONTEXT('2D SPACE',''))"
                    .to_string(),
            );
            let p_south = placement.transform([0.0, 0.0, -*radius_mm])?;
            let p_north = placement.transform([0.0, 0.0, *radius_mm])?;
            let ps_id = w.pt3(p_south);
            let pn_id = w.pt3(p_north);
            let vs = w.add(format!("VERTEX_POINT('',#{ps_id})"));
            let vn = w.add(format!("VERTEX_POINT('',#{pn_id})"));

            let sph_ax = w.axis2(placement);
            let sph_s = w.add(format!(
                "SPHERICAL_SURFACE('',#{sph_ax},{})",
                real(*radius_mm)
            ));

            let (su, cu) = u_seam_rad.sin_cos();
            let e_r: Point = std::array::from_fn(|k| cu * placement.x[k] + su * placement.y[k]);
            let mer_z = cross(e_r, placement.z);
            let mer_pl = Placement {
                origin: placement.origin,
                x: e_r,
                y: cross(mer_z, e_r),
                z: mer_z,
            };
            let mer_ax = w.axis2(&mer_pl);
            let c_mer = w.add(format!("CIRCLE('',#{mer_ax},{})", real(*radius_mm)));

            let mut add_pc = |kind: &str, u0: f64, v0: f64, du: f64, dv: f64| -> u64 {
                let p2 = w.add(format!("CARTESIAN_POINT('',({},{}))", real(u0), real(v0)));
                let d2 = w.add(format!("DIRECTION('',({},{}))", real(du), real(dv)));
                let vec2 = w.add(format!("VECTOR('',#{d2},1.)"));
                let l2 = w.add(format!("LINE('',#{p2},#{vec2})"));
                let dr = w.add(format!("DEFINITIONAL_REPRESENTATION('',(#{l2}),#{ctx2})"));
                w.add(format!("{kind}('',#{sph_s},#{dr})"))
            };

            let pc_mer0 = add_pc("PCURVE", *u_seam_rad, -FRAC_PI_2, 0.0, 1.0);
            let pc_mer1 = add_pc("PCURVE", *u_seam_rad + TAU, -FRAC_PI_2, 0.0, 1.0);
            let dpc_s = add_pc("DEGENERATE_PCURVE", *u_seam_rad, -FRAC_PI_2, 1.0, 0.0);
            let dpc_n = add_pc("DEGENERATE_PCURVE", *u_seam_rad, FRAC_PI_2, 1.0, 0.0);

            let sc_mer = w.add(format!(
                "SEAM_CURVE('',#{c_mer},(#{pc_mer0},#{pc_mer1}),.CURVE_3D.)"
            ));
            let e_mer = w.add(format!("EDGE_CURVE('',#{vs},#{vn},#{sc_mer},.T.)"));
            let e_south = w.add(format!("EDGE_CURVE('',#{vs},#{vs},#{dpc_s},.T.)"));
            let e_north = w.add(format!("EDGE_CURVE('',#{vn},#{vn},#{dpc_n},.T.)"));

            let o1 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_south},.T.)"));
            let o2 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_mer},.T.)"));
            let o3 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_north},.F.)"));
            let o4 = w.add(format!("ORIENTED_EDGE('',*,*,#{e_mer},.F.)"));
            let el = w.add(format!("EDGE_LOOP('',(#{o1},#{o2},#{o3},#{o4}))"));
            let fb = w.add(format!("FACE_OUTER_BOUND('',#{el},.T.)"));
            let face = w.add(format!("ADVANCED_FACE('',(#{fb}),#{sph_s},.T.)"));
            let sh = w.add(format!("CLOSED_SHELL('',(#{face}))"));
            let sid = w.add(format!("MANIFOLD_SOLID_BREP('Sphere',#{sh})"));
            w.finish(sid)
        }
        SolidGeometry::GeneralPlanar {
            vertices, faces, ..
        } => {
            let mut w = StepOut::new("general-planar");
            let vp: Vec<u64> = vertices
                .iter()
                .map(|&p| {
                    let pid = w.pt3(p);
                    w.add(format!("VERTEX_POINT('',#{pid})"))
                })
                .collect();
            let mut edge_ids: BTreeMap<(usize, usize), u64> = BTreeMap::new();
            let mut face_ids = Vec::with_capacity(faces.len());
            for f in faces {
                let ax = w.axis2(&f.plane);
                let pl = w.add(format!("PLANE('',#{ax})"));
                let mut bound_ids = Vec::with_capacity(f.vertex_loops.len());
                for (li, vloop) in f.vertex_loops.iter().enumerate() {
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
                    let oe_list = oes
                        .iter()
                        .map(|id| format!("#{id}"))
                        .collect::<Vec<_>>()
                        .join(",");
                    let el = w.add(format!("EDGE_LOOP('',({oe_list}))"));
                    let b_kind = if li == 0 {
                        "FACE_OUTER_BOUND"
                    } else {
                        "FACE_BOUND"
                    };
                    bound_ids.push(w.add(format!("{b_kind}('',#{el},.T.)")));
                }
                let blist = bound_ids
                    .iter()
                    .map(|id| format!("#{id}"))
                    .collect::<Vec<_>>()
                    .join(",");
                let ss = if f.same_sense { ".T." } else { ".F." };
                face_ids.push(w.add(format!("ADVANCED_FACE('',({blist}),#{pl},{ss})")));
            }
            let flist = face_ids
                .iter()
                .map(|id| format!("#{id}"))
                .collect::<Vec<_>>()
                .join(",");
            let sh = w.add(format!("CLOSED_SHELL('',({flist}))"));
            let sid = w.add(format!("MANIFOLD_SOLID_BREP('GeneralPlanar',#{sh})"));
            w.finish(sid)
        }
        SolidGeometry::PlanarCylHoledPrism(data) => {
            let PlanarCylHoledPrismData {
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
            let mut w = StepOut::new("planar-cyl-holed-prism");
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
            let mut face_ids = Vec::with_capacity(2 + side_walls.len() + holes.len());
            let mut bot_hole_e = Vec::with_capacity(holes.len());
            let mut top_hole_e = Vec::with_capacity(holes.len());

            for h in holes {
                let c_bot = frame.transform([h.center_2d[0], h.center_2d[1], 0.0])?;
                let c_top = frame.transform([h.center_2d[0], h.center_2d[1], *height_mm])?;
                let cyl_pl = Placement {
                    origin: c_bot,
                    ..*frame
                };
                let cyl_ax = w.axis2(&cyl_pl);
                let cyl_s = w.add(format!(
                    "CYLINDRICAL_SURFACE('',#{cyl_ax},{})",
                    real(h.radius_mm)
                ));
                let (sth, cth) = h.seam_azimuth_rad.sin_cos();
                let e_r: Point = std::array::from_fn(|k| cth * frame.x[k] + sth * frame.y[k]);
                let p_bot = frame.transform([
                    h.center_2d[0] + h.radius_mm * cth,
                    h.center_2d[1] + h.radius_mm * sth,
                    0.0,
                ])?;
                let p_top = frame.transform([
                    h.center_2d[0] + h.radius_mm * cth,
                    h.center_2d[1] + h.radius_mm * sth,
                    *height_mm,
                ])?;
                let pbid = w.pt3(p_bot);
                let vb = w.add(format!("VERTEX_POINT('',#{pbid})"));
                let ptid = w.pt3(p_top);
                let vt = w.add(format!("VERTEX_POINT('',#{ptid})"));

                let cb_pl = Placement {
                    origin: c_bot,
                    x: e_r,
                    y: cross(frame.z, e_r),
                    z: frame.z,
                };
                let ct_pl = Placement {
                    origin: c_top,
                    x: e_r,
                    y: cross(frame.z, e_r),
                    z: frame.z,
                };
                let cb_ax = w.axis2(&cb_pl);
                let ct_ax = w.axis2(&ct_pl);
                let c_b = w.add(format!("CIRCLE('',#{cb_ax},{})", real(h.radius_mm)));
                let c_t = w.add(format!("CIRCLE('',#{ct_ax},{})", real(h.radius_mm)));

                let mut add_pc = |u0: f64, v0: f64, du: f64, dv: f64| -> u64 {
                    let p2 = w.add(format!("CARTESIAN_POINT('',({},{}))", real(u0), real(v0)));
                    let d2 = w.add(format!("DIRECTION('',({},{}))", real(du), real(dv)));
                    let vec2 = w.add(format!("VECTOR('',#{d2},1.)"));
                    let l2 = w.add(format!("LINE('',#{p2},#{vec2})"));
                    let dr = w.add(format!("DEFINITIONAL_REPRESENTATION('',(#{l2}),#{ctx2})"));
                    w.add(format!("PCURVE('',#{cyl_s},#{dr})"))
                };
                let pc_b = add_pc(h.seam_azimuth_rad, 0.0, 1.0, 0.0);
                let pc_t = add_pc(h.seam_azimuth_rad, *height_mm, 1.0, 0.0);
                let pc_s0 = add_pc(h.seam_azimuth_rad, 0.0, 0.0, 1.0);
                let pc_s1 = add_pc(h.seam_azimuth_rad + TAU, 0.0, 0.0, 1.0);

                let sc_b = w.add(format!("SURFACE_CURVE('',#{c_b},(#{pc_b}),.CURVE_3D.)"));
                let eb = w.add(format!("EDGE_CURVE('',#{vb},#{vb},#{sc_b},.T.)"));
                let sc_t = w.add(format!("SURFACE_CURVE('',#{c_t},(#{pc_t}),.CURVE_3D.)"));
                let et = w.add(format!("EDGE_CURVE('',#{vt},#{vt},#{sc_t},.T.)"));
                let l_seam = w.line3(p_bot, p_top);
                let sc_s = w.add(format!(
                    "SEAM_CURVE('',#{l_seam},(#{pc_s0},#{pc_s1}),.CURVE_3D.)"
                ));
                let es = w.add(format!("EDGE_CURVE('',#{vb},#{vt},#{sc_s},.T.)"));

                let o1 = w.add(format!("ORIENTED_EDGE('',*,*,#{eb},.F.)"));
                let o2 = w.add(format!("ORIENTED_EDGE('',*,*,#{es},.T.)"));
                let o3 = w.add(format!("ORIENTED_EDGE('',*,*,#{et},.T.)"));
                let o4 = w.add(format!("ORIENTED_EDGE('',*,*,#{es},.F.)"));
                let el = w.add(format!("EDGE_LOOP('',(#{o1},#{o2},#{o3},#{o4}))"));
                let fb = w.add(format!("FACE_OUTER_BOUND('',#{el},.T.)"));
                face_ids.push(w.add(format!("ADVANCED_FACE('',(#{fb}),#{cyl_s},.F.)")));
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
            let sid = w.add(format!("MANIFOLD_SOLID_BREP('PlanarCylHoledPrism',#{sh})"));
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
            } = &**data;
            let mut w = StepOut::new("planar-stepped-pocket-prism");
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
            let mut face_ids = Vec::with_capacity(
                2 + side_walls.len() + 2 * pockets.len() + 3 * counterbores.len(),
            );
            let mut bot_hole_e = Vec::new();
            let mut top_hole_e = Vec::new();

            let emit_internal_cyl = |w: &mut StepOut,
                                     c2d: [f64; 2],
                                     r: f64,
                                     z_lo: f64,
                                     z_hi: f64,
                                     az: f64|
             -> Result<(u64, u64, u64), StepError> {
                let c_lo = frame.transform([c2d[0], c2d[1], z_lo])?;
                let c_hi = frame.transform([c2d[0], c2d[1], z_hi])?;
                let cyl_pl = Placement {
                    origin: c_lo,
                    ..*frame
                };
                let cyl_ax = w.axis2(&cyl_pl);
                let cyl_s = w.add(format!("CYLINDRICAL_SURFACE('',#{cyl_ax},{})", real(r)));
                let (sth, cth) = az.sin_cos();
                let e_r: Point = std::array::from_fn(|k| cth * frame.x[k] + sth * frame.y[k]);
                let p_lo = frame.transform([c2d[0] + r * cth, c2d[1] + r * sth, z_lo])?;
                let p_hi = frame.transform([c2d[0] + r * cth, c2d[1] + r * sth, z_hi])?;
                let plid = w.pt3(p_lo);
                let vb = w.add(format!("VERTEX_POINT('',#{plid})"));
                let phid = w.pt3(p_hi);
                let vt = w.add(format!("VERTEX_POINT('',#{phid})"));

                let cb_pl = Placement {
                    origin: c_lo,
                    x: e_r,
                    y: cross(frame.z, e_r),
                    z: frame.z,
                };
                let ct_pl = Placement {
                    origin: c_hi,
                    x: e_r,
                    y: cross(frame.z, e_r),
                    z: frame.z,
                };
                let cb_ax = w.axis2(&cb_pl);
                let ct_ax = w.axis2(&ct_pl);
                let c_b = w.add(format!("CIRCLE('',#{cb_ax},{})", real(r)));
                let c_t = w.add(format!("CIRCLE('',#{ct_ax},{})", real(r)));

                let mut add_pc = |u0: f64, v0: f64, du: f64, dv: f64| -> u64 {
                    let p2 = w.add(format!("CARTESIAN_POINT('',({},{}))", real(u0), real(v0)));
                    let d2 = w.add(format!("DIRECTION('',({},{}))", real(du), real(dv)));
                    let vec2 = w.add(format!("VECTOR('',#{d2},1.)"));
                    let l2 = w.add(format!("LINE('',#{p2},#{vec2})"));
                    let dr = w.add(format!("DEFINITIONAL_REPRESENTATION('',(#{l2}),#{ctx2})"));
                    w.add(format!("PCURVE('',#{cyl_s},#{dr})"))
                };
                let dz = z_hi - z_lo;
                let pc_b = add_pc(az, 0.0, 1.0, 0.0);
                let pc_t = add_pc(az, dz, 1.0, 0.0);
                let pc_s0 = add_pc(az, 0.0, 0.0, 1.0);
                let pc_s1 = add_pc(az + TAU, 0.0, 0.0, 1.0);

                let sc_b = w.add(format!("SURFACE_CURVE('',#{c_b},(#{pc_b}),.CURVE_3D.)"));
                let eb = w.add(format!("EDGE_CURVE('',#{vb},#{vb},#{sc_b},.T.)"));
                let sc_t = w.add(format!("SURFACE_CURVE('',#{c_t},(#{pc_t}),.CURVE_3D.)"));
                let et = w.add(format!("EDGE_CURVE('',#{vt},#{vt},#{sc_t},.T.)"));
                let l_seam = w.line3(p_lo, p_hi);
                let sc_s = w.add(format!(
                    "SEAM_CURVE('',#{l_seam},(#{pc_s0},#{pc_s1}),.CURVE_3D.)"
                ));
                let es = w.add(format!("EDGE_CURVE('',#{vb},#{vt},#{sc_s},.T.)"));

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
                let (cfid, eb, et) = emit_internal_cyl(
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
                let (bfid, ebb, ebt) = emit_internal_cyl(
                    &mut w,
                    cb.center_2d,
                    cb.r_bore_mm,
                    zb0,
                    zb1,
                    cb.bore_seam_azimuth_rad,
                )?;
                let (pfid, epb, ept) = emit_internal_cyl(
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
