//! Exact bounded orthogonal, centered, equal-radius cylinder-side intersections.
//! The two nonparallel original cylinders have two planar rational intersection
//! loops joined at two tangent nodes, not two disconnected transverse curves.
use super::*;
use crate::{
    intersection::{validate_paired_pcurves, PcurveError, PcurveEvidence},
    nurbs::IsoCurve,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OrthogonalCylinderEvidenceKind {
    PairedOriginal,
    ZSourceReference,
    XSourceReference,
}

#[derive(Clone, Debug, PartialEq)]
pub enum OrthogonalCylinderIntersectionError {
    Geometry(CylinderBooleanError),
    UnsupportedCenter,
    RadiusMismatch,
    AxialExtentClipsCurve,
    Pcurve {
        plane_sign: i8,
        quarter: usize,
        comparison: OrthogonalCylinderEvidenceKind,
        source: PcurveError,
    },
    Topology,
}
type XR<T> = Result<T, OrthogonalCylinderIntersectionError>;

fn geometry(e: Error) -> OrthogonalCylinderIntersectionError {
    OrthogonalCylinderIntersectionError::Geometry(CylinderBooleanError::Geometry(e))
}

/// Actual world-X native rational closed shell obtained from a caller's
/// certified original local-Z cylinder by a proper rigid +90 degree
/// world-Y placement. Its original UV maps, knots, weights, face/arc
/// IDs and orientation are retained verbatim.
#[derive(Clone, Debug, PartialEq)]
pub struct WorldXNativeCylinder {
    source: EmbeddedNativeCylinder,
    shell: NativeTrimShell,
}

impl WorldXNativeCylinder {
    pub fn source(&self) -> &EmbeddedNativeCylinder {
        &self.source
    }
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.source.volume_bounds_mm3()
    }
}

pub fn place_native_cylinder_world_x(
    source: &EmbeddedNativeCylinder,
    tolerance_mm: f64,
) -> XR<WorldXNativeCylinder> {
    validate(source.spec(), tolerance_mm).map_err(OrthogonalCylinderIntersectionError::Geometry)?;
    let mut faces = Vec::with_capacity(6);
    for face in source.shell().faces() {
        let s = face.region.surface();
        let loops = face.region.loops();
        let [outer] = loops else {
            return Err(OrthogonalCylinderIntersectionError::Topology);
        };
        let placed = Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            s.poles().iter().map(|p| [p[2], p[1], -p[0]]).collect(),
            s.weights().to_vec(),
        )
        .map_err(geometry)?;
        faces.push(NativeSewFace {
            id: face.id,
            region: FreeTrimRegion::new(placed, outer.clone(), vec![]).map_err(geometry)?,
            reversed: face.reversed,
            arcs: face.arcs.clone(),
        });
    }
    let shell = sew_closed_native_trim_shell(&faces, tolerance_mm)
        .map_err(CylinderBooleanError::Sewing)
        .map_err(OrthogonalCylinderIntersectionError::Geometry)?;
    if (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        shell.euler_characteristic(),
        shell.genus(),
    ) != (6, 12, 8, 2, 0)
    {
        return Err(OrthogonalCylinderIntersectionError::Topology);
    }
    Ok(WorldXNativeCylinder {
        source: source.clone(),
        shell,
    })
}

#[derive(Clone, Debug, PartialEq)]
pub struct OrthogonalCylinderArc {
    pub z_face_id: u64,
    pub x_face_id: u64,
    /// Analytic degree-two rational quarter ellipse on z = plane_sign*x.
    pub world_arc: IsoCurve,
    /// Native chart curves with one shared parameter over the analytic quarter.
    /// Degree-three rational numerator/denominator products; coefficients
    /// formed in floating point and whole-span lift-validated.
    pub z_pcurve: UvCurve,
    pub x_pcurve: UvCurve,
    pub paired_evidence: PcurveEvidence,
    pub z_reference_evidence: PcurveEvidence,
    pub x_reference_evidence: PcurveEvidence,
    /// Original radial normals are parallel at the indicated ends only.
    pub tangent_nodes: [Option<usize>; 2],
}

#[derive(Clone, Debug, PartialEq)]
pub struct OrthogonalCylinderBranch {
    /// +1 or -1, exact world plane z = plane_sign*x.
    pub plane_sign: i8,
    /// Four original rational quarter arcs form the closed planar loop.
    pub segments: Vec<OrthogonalCylinderArc>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct OrthogonalCylinderArcEndpoint {
    pub branch: usize,
    pub segment: usize,
    /// 0 is start, 1 is end in the shared native parameter.
    pub end: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct OrthogonalCylinderTangentNode {
    pub point: [f64; 3],
    /// Two arcs from each of the two loops meet at this shared node.
    pub incident_endpoints: Vec<OrthogonalCylinderArcEndpoint>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct OrthogonalCylinderIntersection {
    pub branches: Vec<OrthogonalCylinderBranch>,
    /// Shared tangent nodes at negative and positive Y, in that order.
    pub tangent_nodes: Vec<OrthogonalCylinderTangentNode>,
}

fn bezier_axis(degree: usize) -> XR<Axis> {
    axis(degree, 0., 1.).map_err(OrthogonalCylinderIntersectionError::Geometry)
}

// Homogeneous degree-two polynomial times degree-one polynomial,
// expressed in the shared cubic Bernstein basis.
fn product(a: [f64; 3], b: [f64; 2]) -> [f64; 4] {
    [
        a[0] * b[0],
        (a[0] * b[1] + 2. * a[1] * b[0]) / 3.,
        (2. * a[1] * b[1] + a[2] * b[0]) / 3.,
        a[2] * b[1],
    ]
}

fn source_pcurve(
    xy: [[f64; 2]; 3],
    weights: [f64; 3],
    height: [f64; 2],
    axial_sign: f64,
    reverse_quarter: bool,
) -> XR<UvCurve> {
    let h = add(height[1], -height[0]).map_err(OrthogonalCylinderIntersectionError::Geometry)?;
    // Exact positive reparameterization of the original circle:
    // t(s) = lambda*s/(1-s+lambda*s), lambda=5/4. Original
    // [1,1/2,1/2] homogeneous conic weights become
    // [1,5/8,25/32] without changing the rational conic.
    // For the reflected quarter, tan(theta/2)=t/(2-t);
    // the reverse chart is (1-t)/(1-t/2). Composing that
    // with t(s) gives (1-s)/(1-s+lambda*s/2). Balanced
    // weights retain whole-quarter certification without changing
    // source charts, tolerances, or geometric shape.
    let (q, r) = if reverse_quarter {
        ([1., 0.], [1., 0.625])
    } else {
        ([0., 1.25], [1., 1.25])
    };
    let v = std::array::from_fn(|i| weights[i] * (axial_sign * xy[i][0] - height[0]) / h);
    let w = product(weights, r);
    let u = product(weights, q);
    let v = product(v, r);
    UvCurve::new(
        bezier_axis(3)?,
        (0..4).map(|i| [u[i] / w[i], v[i] / w[i]]).collect(),
        w.to_vec(),
    )
    .map_err(geometry)
}

// Independent affine analytic plane reference. The original circle
// quarter in world XY lifts to the exact planar intersection arc.
fn reference_plane(radius: f64, sign: f64) -> XR<Surface> {
    let a = axis(1, -radius, radius).map_err(OrthogonalCylinderIntersectionError::Geometry)?;
    Surface::new(
        a.clone(),
        a,
        vec![
            [-radius, -radius, -sign * radius],
            [radius, -radius, sign * radius],
            [-radius, radius, -sign * radius],
            [radius, radius, sign * radius],
        ],
        vec![1.; 4],
    )
    .map_err(geometry)
}

fn source_face(shell: &NativeTrimShell, id: u64) -> XR<&NativeSewFace> {
    shell
        .faces()
        .iter()
        .find(|f| f.id == id)
        .ok_or(OrthogonalCylinderIntersectionError::Topology)
}

/// Complete side-side intersection for two original certified,
/// centered world-Z/world-X cylinders with equal radius and axial
/// intervals strictly encompassing the entire intersection curve.
/// Analytically x²+y²=r² and y²+z²=r² imply z=±x. Each branch
/// retains four original chart pairs with whole-span lift evidence.
/// Their common points at x=z=0, y=±r are explicitly shared
/// tangent nodes; every open quarter interior is transverse.
/// Unequal radii, offsets and clipped/cap-contact cases refuse.
pub fn intersect_orthogonal_equal_radius_native_cylinder_sides(
    z: &EmbeddedNativeCylinder,
    x: &WorldXNativeCylinder,
    tolerance_mm: f64,
) -> XR<OrthogonalCylinderIntersection> {
    use OrthogonalCylinderEvidenceKind as E;
    use OrthogonalCylinderIntersectionError as X;
    validate(z.spec(), tolerance_mm).map_err(X::Geometry)?;
    validate(x.source.spec(), tolerance_mm).map_err(X::Geometry)?;
    let zs = z.spec();
    let xs = x.source.spec();
    if zs.center_mm != [0.; 2] || xs.center_mm != [0.; 2] {
        return Err(X::UnsupportedCenter);
    }
    if zs.radius_mm != xs.radius_mm {
        return Err(X::RadiusMismatch);
    }
    let radius = zs.radius_mm;
    if [zs.z_mm, xs.z_mm].iter().any(|h| {
        (-radius - h[0]).next_down() <= tolerance_mm || (h[1] - radius).next_down() <= tolerance_mm
    }) {
        return Err(X::AxialExtentClipsCurve);
    }
    let mut branches = Vec::with_capacity(2);
    let mut tangent_nodes = [-radius, radius]
        .into_iter()
        .map(|y| OrthogonalCylinderTangentNode {
            point: [0., y, 0.],
            incident_endpoints: Vec::with_capacity(4),
        })
        .collect::<Vec<_>>();

    for (branch, plane_sign) in [-1_i8, 1].into_iter().enumerate() {
        let sign = f64::from(plane_sign);
        let reference = reference_plane(radius, sign)?;
        let mut segments = Vec::with_capacity(4);
        for quarter in 0..4 {
            let z_face_id = quarter as u64 + 1;
            // Proper Y rotation maps local radial x to negative world z.
            // On z=-x the native radial chart is unchanged; on z=+x
            // the native X chart is reflected and traversed in reverse.
            let reverse_quarter = plane_sign == 1;
            let x_face_id = if reverse_quarter {
                (quarter ^ 1) as u64 + 1
            } else {
                z_face_id
            };
            let za = source_face(z.shell(), z_face_id)?.region.surface();
            let xa = source_face(x.shell(), x_face_id)?.region.surface();
            let xy = std::array::from_fn(|i| [za.poles()[i][0], za.poles()[i][1]]);
            let original_weights: [f64; 3] =
                za.weights()[..3].try_into().map_err(|_| X::Topology)?;
            if original_weights != [1., 0.5, 0.5] {
                return Err(X::Topology);
            }
            // Original face poles unchanged; exact analytic ellipse
            // reparameterized with a positive rational Möbius map.
            let weights = [1., 0.625, 0.78125];
            let world_arc = IsoCurve::new(
                bezier_axis(2)?,
                xy.iter().map(|p| [p[0], p[1], sign * p[0]]).collect(),
                weights.to_vec(),
            )
            .map_err(geometry)?;
            let ref_uv =
                UvCurve::new(bezier_axis(2)?, xy.to_vec(), weights.to_vec()).map_err(geometry)?;
            let z_pcurve = source_pcurve(xy, weights, zs.z_mm, sign, false)?;
            let x_pcurve = source_pcurve(xy, weights, xs.z_mm, 1., reverse_quarter)?;
            let checked = |a: &Surface, b: &Surface, ca: &UvCurve, cb: &UvCurve, comparison| {
                validate_paired_pcurves(a, b, ca, cb, tolerance_mm).map_err(|source| X::Pcurve {
                    plane_sign,
                    quarter,
                    comparison,
                    source,
                })
            };
            let paired_evidence = checked(za, xa, &z_pcurve, &x_pcurve, E::PairedOriginal)?;
            let z_reference_evidence =
                checked(za, &reference, &z_pcurve, &ref_uv, E::ZSourceReference)?;
            let x_reference_evidence =
                checked(xa, &reference, &x_pcurve, &ref_uv, E::XSourceReference)?;
            let mut arc_nodes = [None; 2];
            for (end, p) in [xy[0], xy[2]].into_iter().enumerate() {
                if p[0] == 0. {
                    let node = if p[1] == -radius {
                        0
                    } else if p[1] == radius {
                        1
                    } else {
                        return Err(X::Topology);
                    };
                    arc_nodes[end] = Some(node);
                    tangent_nodes[node]
                        .incident_endpoints
                        .push(OrthogonalCylinderArcEndpoint {
                            branch,
                            segment: quarter,
                            end,
                        });
                }
            }
            if arc_nodes.iter().filter(|n| n.is_some()).count() != 1 {
                return Err(X::Topology);
            }
            segments.push(OrthogonalCylinderArc {
                z_face_id,
                x_face_id,
                world_arc,
                z_pcurve,
                x_pcurve,
                paired_evidence,
                z_reference_evidence,
                x_reference_evidence,
                tangent_nodes: arc_nodes,
            });
        }
        // Actual source arc endpoints must close in their original
        // world ordering; no sampled fitted connector or snapping.
        for i in 0..4 {
            if segments[i].world_arc.poles()[2] != segments[(i + 1) % 4].world_arc.poles()[0] {
                return Err(X::Topology);
            }
        }
        branches.push(OrthogonalCylinderBranch {
            plane_sign,
            segments,
        });
    }
    if tangent_nodes
        .iter()
        .any(|n| n.incident_endpoints.len() != 4)
    {
        return Err(X::Topology);
    }
    Ok(OrthogonalCylinderIntersection {
        branches,
        tangent_nodes,
    })
}
