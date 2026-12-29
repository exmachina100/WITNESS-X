//! Certified bounded approximation of a genuine nonplanar unequal-radius
//! orthogonal intersection on original native rational cylinder charts.
//! This family is generally not rational. Each output is a native paired
//! chart curve with an independent analytical true-profile distance bound.
use super::*;
use crate::intersection::{validate_paired_pcurves, PcurveError, PcurveEvidence};

const MAX_DEPTH: u8 = 12;
const MAX_SEGMENTS_PER_BRANCH: usize = 4096;

#[derive(Clone, Debug, PartialEq)]
pub enum UnequalOrthogonalFailure {
    ChartHull,
    OriginalPair(PcurveError),
    ProfileBound {
        z_profile_bound_mm: f64,
        x_profile_bound_mm: f64,
    },
}

#[derive(Clone, Debug, PartialEq)]
pub enum UnequalOrthogonalCylinderError {
    Geometry(CylinderBooleanError),
    UnsupportedCenter,
    /// This profile requires strictly smaller world-Z cylinder radius.
    RadiusOrder,
    AxialExtentClipsCurve,
    InsufficientSeparation {
        half_separation_lower_mm: f64,
        target_mm: f64,
    },
    AdaptiveLimit {
        z_sign: i8,
        quarter: usize,
        interval: [f64; 2],
        reason: UnequalOrthogonalFailure,
    },
    SegmentBudget {
        max_segments: usize,
    },
    Closure {
        z_sign: i8,
        gap_mm: f64,
        target_mm: f64,
    },
    Topology,
}
type UR<T> = Result<T, UnequalOrthogonalCylinderError>;

fn geometry(e: Error) -> UnequalOrthogonalCylinderError {
    UnequalOrthogonalCylinderError::Geometry(CylinderBooleanError::Geometry(e))
}

/// The returned UV paths are approximations, not exact rational
/// representations of the generally nonrational analytical intersection.
/// Each curve remains on its original source surface; the entire paired
/// source discrepancy and independent exact-profile distances are bounded.
#[derive(Clone, Debug, PartialEq)]
pub struct UnequalOrthogonalCylinderSegment {
    pub quarter: usize,
    pub source_parameter: [f64; 2],
    pub z_face_id: u64,
    pub x_face_id: u64,
    pub z_pcurve: UvCurve,
    pub x_pcurve: UvCurve,
    pub paired_evidence: PcurveEvidence,
    /// Entire source-Z lift distance to the true profile at the same
    /// original Z radial chart coordinate. Its chart u is strictly
    /// monotone across this interval; all original quarters are covered.
    pub z_profile_bound_mm: f64,
    /// Entire source-X lift distance to the same true profile, via the
    /// certified original-pair gap and source-Z radial projection.
    pub x_profile_bound_mm: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct UnequalOrthogonalCylinderBranch {
    pub z_sign: i8,
    pub segments: Vec<UnequalOrthogonalCylinderSegment>,
    /// Measured original source endpoint closure and piece joins.
    pub max_join_gap_mm: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct UnequalOrthogonalCylinderIntersection {
    /// Two disconnected nonplanar closed branches, negative then positive Z.
    pub branches: Vec<UnequalOrthogonalCylinderBranch>,
    /// Lower bound for transverse normal sine on the analytical true profile.
    pub transverse_sine_lower: f64,
    /// Conservative lower separation of the two accepted approximate
    /// profiles (and the analytical branches), along world Z.
    pub branch_separation_lower_mm: f64,
}

fn face(shell: &NativeTrimShell, id: u64) -> UR<&Surface> {
    shell
        .faces()
        .iter()
        .find(|f| f.id == id)
        .map(|f| f.region.surface())
        .ok_or(UnequalOrthogonalCylinderError::Topology)
}

#[derive(Clone, Copy)]
struct Endpoint {
    z_uv: [f64; 2],
    z_deriv: [f64; 2],
    x_uv: [f64; 2],
    x_deriv: [f64; 2],
}

struct Quarter<'a> {
    z_surface: &'a Surface,
    x_surface: &'a Surface,
    z_height: [f64; 2],
    x_height: [f64; 2],
    z_span: f64,
    x_span: f64,
    large: f64,
    min_z: f64,
    sign: i8,
    quarter: usize,
    x_quarter: usize,
    pair_target: f64,
    target: f64,
}

fn hermite(p: [f64; 2], dp: [f64; 2], q: [f64; 2], dq: [f64; 2], h: f64) -> [[f64; 2]; 4] {
    [
        p,
        std::array::from_fn(|i| p[i] + h * dp[i] / 3.),
        std::array::from_fn(|i| q[i] - h * dq[i] / 3.),
        q,
    ]
}

fn in_chart(p: &[[f64; 2]; 4]) -> bool {
    p.iter().flatten().all(|v| (0.0..=1.0).contains(v))
}

fn pcurve(poles: [[f64; 2]; 4], interval: [f64; 2]) -> UR<UvCurve> {
    UvCurve::new(
        axis(3, interval[0], interval[1]).map_err(UnequalOrthogonalCylinderError::Geometry)?,
        poles.to_vec(),
        vec![1.; 4],
    )
    .map_err(geometry)
}

/// Radial residual of a source-Z lift to the original X circular
/// cylinder is no larger than the certified paired source distance e.
/// Thus |z² - z_true²| <= e*(2R+e); on the same sign branch,
/// dividing by |z|+|z_true| >= min_z bounds the exact vertical error.
/// The second source is at most e further away by the triangle
/// inequality. All scalar bound operations round outward; the
/// existing native PcurveEvidence retains its own documented floating
/// margin (not an interval arithmetic theorem for source lifting).
fn profile_bounds(e: f64, large: f64, min_z: f64) -> [f64; 2] {
    let radial_factor = ((2. * large).next_up() + e).next_up();
    let z = ((e * radial_factor).next_up() / min_z).next_up();
    [z, (z + e).next_up()]
}

impl Quarter<'_> {
    /// The original source-Z side chart has affine axial parameter
    /// and exact rational radial quarter; evaluate that actual chart
    /// and its original derivative to seed the nonrational profile.
    fn endpoint(&self, t: f64) -> UR<Endpoint> {
        let j = self.z_surface.jet_ordered(t, 0., 1).map_err(geometry)?;
        let [x, y, _] = j[0][0];
        let [dx, dy, _] = j[1][0];
        let z = f64::from(self.sign)
            * if y == 0. {
                self.large
            } else {
                (self.large * self.large - y * y).sqrt()
            };
        let dz = -y * dy / z;
        let [radial_x, radial_dx] = [-z, -dz];
        // World-X native source was properly rotated from local Z:
        // its original radial coordinates are (-world_z, world_y).
        // Express those in the selected original quarter frame.
        let [c, d, dc, dd] = match self.x_quarter {
            0 => [radial_x, y, radial_dx, dy],
            1 => [y, -radial_x, dy, -radial_dx],
            2 => [-radial_x, -y, -radial_dx, -dy],
            3 => [-y, radial_x, -dy, radial_dx],
            _ => return Err(UnequalOrthogonalCylinderError::Topology),
        };
        // Exact original rational quarter relation:
        // tan(theta/2)=u/(2-u), so u=2d/(R+c+d).
        let den = self.large + c + d;
        let u = if d == 0. {
            0.
        } else if c == 0. {
            1.
        } else {
            2. * d / den
        };
        let du = 2. * (dd * den - d * (dc + dd)) / (den * den);
        let ep = Endpoint {
            z_uv: [t, (z - self.z_height[0]) / self.z_span],
            z_deriv: [1., dz / self.z_span],
            x_uv: [u, (x - self.x_height[0]) / self.x_span],
            x_deriv: [du, dx / self.x_span],
        };
        if ![ep.z_uv, ep.z_deriv, ep.x_uv, ep.x_deriv]
            .iter()
            .flatten()
            .all(|v| v.is_finite())
        {
            return Err(UnequalOrthogonalCylinderError::Topology);
        }
        Ok(ep)
    }

    fn attempt(
        &self,
        interval: [f64; 2],
    ) -> UR<Result<UnequalOrthogonalCylinderSegment, UnequalOrthogonalFailure>> {
        let [lo, hi] = interval;
        let a = self.endpoint(lo)?;
        let b = self.endpoint(hi)?;
        let zp = hermite(a.z_uv, a.z_deriv, b.z_uv, b.z_deriv, hi - lo);
        let xp = hermite(a.x_uv, a.x_deriv, b.x_uv, b.x_deriv, hi - lo);
        // The original radial source coordinate is strictly monotone
        // over its interval (positive cubic derivative control hull).
        // Source-Z axial chart is affine; ensure every pole stays on
        // the intended nonzero sign branch, using directed endpoint
        // rounding of the affine height. The convex hull covers all t.
        let sign_hull = zp.iter().all(|p| {
            let z = p[1].mul_add(self.z_span, self.z_height[0]);
            if self.sign > 0 {
                z.next_down() > 0.
            } else {
                z.next_up() < 0.
            }
        });
        if !in_chart(&zp)
            || !in_chart(&xp)
            || !sign_hull
            || !zp.windows(2).all(|w| w[0][0] < w[1][0])
            || zp[0][0] != lo
            || zp[3][0] != hi
        {
            return Ok(Err(UnequalOrthogonalFailure::ChartHull));
        }
        let z_pcurve = pcurve(zp, interval)?;
        let x_pcurve = pcurve(xp, interval)?;
        let paired_evidence = match validate_paired_pcurves(
            self.z_surface,
            self.x_surface,
            &z_pcurve,
            &x_pcurve,
            self.pair_target,
        ) {
            Ok(e) => e,
            Err(e) => return Ok(Err(UnequalOrthogonalFailure::OriginalPair(e))),
        };
        let [z_profile_bound_mm, x_profile_bound_mm] =
            profile_bounds(paired_evidence.lift_gap_bound_mm, self.large, self.min_z);
        if !z_profile_bound_mm.is_finite()
            || !x_profile_bound_mm.is_finite()
            || z_profile_bound_mm > self.target
            || x_profile_bound_mm > self.target
        {
            return Ok(Err(UnequalOrthogonalFailure::ProfileBound {
                z_profile_bound_mm,
                x_profile_bound_mm,
            }));
        }
        Ok(Ok(UnequalOrthogonalCylinderSegment {
            quarter: self.quarter,
            source_parameter: interval,
            z_face_id: self.quarter as u64 + 1,
            x_face_id: self.x_quarter as u64 + 1,
            z_pcurve,
            x_pcurve,
            paired_evidence,
            z_profile_bound_mm,
            x_profile_bound_mm,
        }))
    }

    fn subdivide(
        &self,
        interval: [f64; 2],
        depth: u8,
        out: &mut Vec<UnequalOrthogonalCylinderSegment>,
    ) -> UR<()> {
        if out.len() >= MAX_SEGMENTS_PER_BRANCH {
            return Err(UnequalOrthogonalCylinderError::SegmentBudget {
                max_segments: MAX_SEGMENTS_PER_BRANCH,
            });
        }
        match self.attempt(interval)? {
            Ok(seg) => {
                out.push(seg);
                Ok(())
            }
            Err(reason) => {
                if depth == MAX_DEPTH {
                    return Err(UnequalOrthogonalCylinderError::AdaptiveLimit {
                        z_sign: self.sign,
                        quarter: self.quarter,
                        interval,
                        reason,
                    });
                }
                let mid = (interval[0] + interval[1]) * 0.5;
                self.subdivide([interval[0], mid], depth + 1, out)?;
                self.subdivide([mid, interval[1]], depth + 1, out)
            }
        }
    }
}

fn lift_end(surface: &Surface, pcurve: &UvCurve, end: usize) -> UR<[f64; 3]> {
    let t = pcurve.axis().domain()[end];
    let uv = pcurve.jet(t).map_err(geometry)?[0];
    Ok(surface.jet_ordered(uv[0], uv[1], 0).map_err(geometry)?[0][0])
}

fn closure_gap(
    z: &NativeTrimShell,
    x: &NativeTrimShell,
    segments: &[UnequalOrthogonalCylinderSegment],
) -> UR<f64> {
    let mut gap = 0.0_f64;
    for (a, b) in segments.iter().zip(segments.iter().cycle().skip(1)) {
        for (shell, af, ac, bf, bc) in [
            (z, a.z_face_id, &a.z_pcurve, b.z_face_id, &b.z_pcurve),
            (x, a.x_face_id, &a.x_pcurve, b.x_face_id, &b.x_pcurve),
        ] {
            let p = lift_end(face(shell, af)?, ac, 1)?;
            let q = lift_end(face(shell, bf)?, bc, 0)?;
            gap = gap.max(crate::distance(p, q));
        }
    }
    Ok(gap.next_up())
}

/// Actual unequal-radius orthogonal nonparallel curved intersection,
/// for centered original world-Z/world-X cylinders with r_Z < r_X
/// and full axial coverage of both side intersection branches. The
/// complete analytical family is z=±sqrt(r_X²-y²), with x²+y²=r_Z².
/// Two disconnected transverse nonplanar branches are approximated
/// by native paired UV curves, each with conservative entire-profile
/// error bounds to the analytical branch. No false exact rational
/// representation, offset/oblique axes, or solid Boolean claim.
pub fn intersect_orthogonal_unequal_radius_native_cylinder_sides(
    z: &EmbeddedNativeCylinder,
    x: &WorldXNativeCylinder,
    tolerance_mm: f64,
) -> UR<UnequalOrthogonalCylinderIntersection> {
    use UnequalOrthogonalCylinderError as E;
    let zs = z.spec();
    let xs = x.source().spec();
    validate(zs, tolerance_mm).map_err(E::Geometry)?;
    validate(xs, tolerance_mm).map_err(E::Geometry)?;
    if zs.center_mm != [0.; 2] || xs.center_mm != [0.; 2] {
        return Err(E::UnsupportedCenter);
    }
    let (r, large) = (zs.radius_mm, xs.radius_mm);
    if r >= large {
        return Err(E::RadiusOrder);
    }
    // Entire world-Z profile lies in |z|<=R; entire X-axis
    // profile in |x|<=r. Require strictly positive cap clearance.
    if [(zs.z_mm, large), (xs.z_mm, r)].iter().any(|(h, extent)| {
        (-extent - h[0]).next_down() <= tolerance_mm || (h[1] - extent).next_down() <= tolerance_mm
    }) {
        return Err(E::AxialExtentClipsCurve);
    }
    let min_squared = ((large * large).next_down() - (r * r).next_up()).next_down();
    let min_z = min_squared.max(0.).sqrt().next_down().max(0.);
    // Strict numerical separation from the equal-radius tangency:
    // the two sign branches must be apart by more than sixteen
    // requested tolerances before certified approximation.
    if min_z <= (8. * tolerance_mm).next_up() {
        return Err(E::InsufficientSeparation {
            half_separation_lower_mm: min_z,
            target_mm: tolerance_mm,
        });
    }
    let ratio = (r / large).next_up();
    let transverse_sine_lower = (1. - (ratio * ratio).next_up())
        .next_down()
        .max(0.)
        .sqrt()
        .next_down();
    if transverse_sine_lower <= 0. {
        return Err(E::InsufficientSeparation {
            half_separation_lower_mm: min_z,
            target_mm: tolerance_mm,
        });
    }
    let branch_separation_lower_mm = (2. * (min_z - tolerance_mm).next_down()).next_down();
    // Allocate a stricter internal paired-distance budget so both
    // source lifts meet the unchanged externally requested distance.
    let factor = (((2. * large).next_up() + tolerance_mm).next_up() / min_z).next_up();
    let pair_target = (tolerance_mm / (1. + factor).next_up()).next_down();
    if !pair_target.is_finite() || pair_target <= 0. {
        return Err(E::InsufficientSeparation {
            half_separation_lower_mm: min_z,
            target_mm: tolerance_mm,
        });
    }
    let z_span = add(zs.z_mm[1], -zs.z_mm[0]).map_err(E::Geometry)?;
    let x_span = add(xs.z_mm[1], -xs.z_mm[0]).map_err(E::Geometry)?;
    let mut branches = Vec::with_capacity(2);
    for sign in [-1_i8, 1] {
        let mut segments = Vec::new();
        for quarter in 0..4 {
            let x_quarter = match (sign, quarter < 2) {
                (-1, true) => 0,
                (-1, false) => 3,
                (1, true) => 1,
                (1, false) => 2,
                _ => unreachable!(),
            };
            let context = Quarter {
                z_surface: face(z.shell(), quarter as u64 + 1)?,
                x_surface: face(x.shell(), x_quarter as u64 + 1)?,
                z_height: zs.z_mm,
                x_height: xs.z_mm,
                z_span,
                x_span,
                large,
                min_z,
                sign,
                quarter,
                x_quarter,
                pair_target,
                target: tolerance_mm,
            };
            context.subdivide([0., 1.], 0, &mut segments)?;
        }
        let max_join_gap_mm = closure_gap(z.shell(), x.shell(), &segments)?;
        if !max_join_gap_mm.is_finite() || max_join_gap_mm > tolerance_mm {
            return Err(E::Closure {
                z_sign: sign,
                gap_mm: max_join_gap_mm,
                target_mm: tolerance_mm,
            });
        }
        branches.push(UnequalOrthogonalCylinderBranch {
            z_sign: sign,
            segments,
            max_join_gap_mm,
        });
    }
    Ok(UnequalOrthogonalCylinderIntersection {
        branches,
        transverse_sine_lower,
        branch_separation_lower_mm,
    })
}
