//! Analytically complete bounded parallel vertical-cylinder side
//! intersections, independent of common graph-height charts. Distinct
//! transverse branches, single tangent contact, and no-curve dispositions
//! are explicit. Native source UV lifts are bounded against the exact
//! analytically certified vertical line and each other.
use super::*;
use crate::intersection::{validate_paired_pcurves, PcurveError, PcurveEvidence};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CylinderIntersectionKind {
    TwoTransverseBranches,
    TangentContact,
    Disjoint,
    NestedNoContact,
    CoincidentSurfaces,
    NoPositiveHeightOverlap,
    InsufficientHeightOverlap,
}
#[derive(Clone, Debug, PartialEq)]
pub enum CylinderIntersectionError {
    InvalidInput,
    UnsupportedAxisOffset,
    InexactAnalyticRoot,
    Geometry(CylinderBooleanError),
    Pcurve(PcurveError),
    Topology,
}
type IR<T> = Result<T, CylinderIntersectionError>;
#[derive(Clone, Debug, PartialEq)]
pub struct CylinderNativeLineUse {
    pub original_face_id: u64,
    pub pcurve: UvCurve,
    /// Whole-span original source lift to the exact analytic line.
    pub analytic_line_evidence: PcurveEvidence,
}
#[derive(Clone, Debug, PartialEq)]
pub struct CylinderPairLineEvidence {
    pub a_face: u64,
    pub b_face: u64,
    pub evidence: PcurveEvidence,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeCylinderIntersectionBranch {
    pub exact_world_endpoints: [[f64; 3]; 2],
    pub a_uses: Vec<CylinderNativeLineUse>,
    pub b_uses: Vec<CylinderNativeLineUse>,
    pub original_pair_evidence: Vec<CylinderPairLineEvidence>,
    /// Conservative lower sine of original radial-normal crossing angle.
    /// Zero solely for the exact tangent contact.
    pub transverse_sine_lower: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeCylinderIntersection {
    pub kind: CylinderIntersectionKind,
    pub common_height_mm: Option<[f64; 2]>,
    pub branches: Vec<NativeCylinderIntersectionBranch>,
}
fn sum(a: f64, b: f64) -> IR<f64> {
    add(a, b).map_err(|_| CylinderIntersectionError::InexactAnalyticRoot)
}
fn mul(a: f64, b: f64) -> IR<f64> {
    let p = a * b;
    if !p.is_finite()
        || (a != 0. && b != 0. && (p.abs() < 1e-180 || a.abs() < 1e-180 || b.abs() < 1e-180))
        || a.mul_add(b, -p) != 0.
    {
        return Err(CylinderIntersectionError::InexactAnalyticRoot);
    }
    Ok(p)
}
fn div(a: f64, b: f64) -> IR<f64> {
    let q = a / b;
    if !q.is_finite() || mul(q, b)? != a {
        return Err(CylinderIntersectionError::InexactAnalyticRoot);
    }
    Ok(q)
}
fn owners(s: NativeCylinderSpec, xy: [f64; 2]) -> IR<Vec<(u64, f64)>> {
    let x = sum(xy[0], -s.center_mm[0])?;
    let y = sum(xy[1], -s.center_mm[1])?;
    let r = s.radius_mm;
    if y == 0. {
        if x == r {
            return Ok(vec![(1, 0.), (4, 1.)]);
        }
        if x == -r {
            return Ok(vec![(2, 1.), (3, 0.)]);
        }
    }
    if x == 0. {
        if y == r {
            return Ok(vec![(1, 1.), (2, 0.)]);
        }
        if y == -r {
            return Ok(vec![(3, 1.), (4, 0.)]);
        }
    }
    let (face, c, d) = match (x > 0., y > 0.) {
        (true, true) => (1, x, y),
        (false, true) => (2, y, -x),
        (false, false) => (3, -x, -y),
        (true, false) => (4, -y, x),
    };
    if c <= 0. || d <= 0. {
        return Err(CylinderIntersectionError::Topology);
    }
    // Algebraic inverse of the exact normalized rational quarter:
    // tan(theta/2)=t/(2-t), hence t=2 sin/(1+cos+sin).
    // A nonbinary quotient is allowed ONLY when its original lift is
    // independently whole-span bounded to the exact analytic line.
    let u = (2. * d) / (r + c + d);
    if !u.is_finite() || !(0. < u && u < 1.) {
        return Err(CylinderIntersectionError::Topology);
    }
    Ok(vec![(face, u)])
}
fn analytic_line(xy: [f64; 2], z: [f64; 2]) -> IR<(Surface, UvCurve)> {
    let [l, h] = [sum(xy[0], -1.)?, sum(xy[0], 1.)?];
    let axis = axis(1, 0., 1.).map_err(CylinderIntersectionError::Geometry)?;
    let s = Surface::new(
        axis.clone(),
        axis,
        vec![
            [l, xy[1], z[0]],
            [h, xy[1], z[0]],
            [l, xy[1], z[1]],
            [h, xy[1], z[1]],
        ],
        vec![1.; 4],
    )
    .map_err(|e| CylinderIntersectionError::Geometry(CylinderBooleanError::Geometry(e)))?;
    Ok((
        s,
        line([0.5, 0.], [0.5, 1.]).map_err(CylinderIntersectionError::Geometry)?,
    ))
}
fn source_uses(
    s: &EmbeddedNativeCylinder,
    xy: [f64; 2],
    z: [f64; 2],
    reference: &Surface,
    reference_uv: &UvCurve,
    tol: f64,
) -> IR<Vec<CylinderNativeLineUse>> {
    let [l, h] = s.spec.z_mm;
    let height = sum(h, -l)?;
    let v = [sum(z[0], -l)? / height, sum(z[1], -l)? / height];
    if !(0. <= v[0] && v[0] < v[1] && v[1] <= 1.) {
        return Err(CylinderIntersectionError::Topology);
    }
    owners(s.spec, xy)?
        .into_iter()
        .map(|(id, u)| {
            let f = original_face(s, id).map_err(CylinderIntersectionError::Geometry)?;
            let pc = line([u, v[0]], [u, v[1]]).map_err(CylinderIntersectionError::Geometry)?;
            let evidence =
                validate_paired_pcurves(f.region.surface(), reference, &pc, reference_uv, tol)
                    .map_err(CylinderIntersectionError::Pcurve)?;
            Ok(CylinderNativeLineUse {
                original_face_id: id,
                pcurve: pc,
                analytic_line_evidence: evidence,
            })
        })
        .collect()
}
fn make_branch(
    a: &EmbeddedNativeCylinder,
    b: &EmbeddedNativeCylinder,
    xy: [f64; 2],
    z: [f64; 2],
    sine: f64,
    tol: f64,
) -> IR<NativeCylinderIntersectionBranch> {
    let (reference, uv) = analytic_line(xy, z)?;
    let au = source_uses(a, xy, z, &reference, &uv, tol)?;
    let bu = source_uses(b, xy, z, &reference, &uv, tol)?;
    let mut pairs = vec![];
    for p in &au {
        for q in &bu {
            let fa = original_face(a, p.original_face_id)
                .map_err(CylinderIntersectionError::Geometry)?;
            let fb = original_face(b, q.original_face_id)
                .map_err(CylinderIntersectionError::Geometry)?;
            let evidence = validate_paired_pcurves(
                fa.region.surface(),
                fb.region.surface(),
                &p.pcurve,
                &q.pcurve,
                tol,
            )
            .map_err(CylinderIntersectionError::Pcurve)?;
            pairs.push(CylinderPairLineEvidence {
                a_face: p.original_face_id,
                b_face: q.original_face_id,
                evidence,
            });
        }
    }
    Ok(NativeCylinderIntersectionBranch {
        exact_world_endpoints: [[xy[0], xy[1], z[0]], [xy[0], xy[1], z[1]]],
        a_uses: au,
        b_uses: bu,
        original_pair_evidence: pairs,
        transverse_sine_lower: sine,
    })
}
/// Complete analytic side-side intersection for two original certified
/// vertical cylinder pairs offset along world X. Both cylinder source
/// heights may differ; use their positive overlapping interval. Actual
/// nonrepresentable analytic roots or other axis directions explicitly
/// refuse rather than claiming general intersection support.
pub fn intersect_parallel_native_cylinder_sides(
    a: &EmbeddedNativeCylinder,
    b: &EmbeddedNativeCylinder,
    tolerance_mm: f64,
) -> IR<NativeCylinderIntersection> {
    use CylinderIntersectionKind as K;
    validate(a.spec, tolerance_mm).map_err(CylinderIntersectionError::Geometry)?;
    validate(b.spec, tolerance_mm).map_err(CylinderIntersectionError::Geometry)?;
    if a.spec.center_mm[1] != b.spec.center_mm[1] {
        return Err(CylinderIntersectionError::UnsupportedAxisOffset);
    }
    let z = [
        a.spec.z_mm[0].max(b.spec.z_mm[0]),
        a.spec.z_mm[1].min(b.spec.z_mm[1]),
    ];
    let empty = |kind| NativeCylinderIntersection {
        kind,
        common_height_mm: Some(z),
        branches: vec![],
    };
    if z[1] <= z[0] {
        return Ok(NativeCylinderIntersection {
            kind: K::NoPositiveHeightOverlap,
            common_height_mm: None,
            branches: vec![],
        });
    }
    if (z[1] - z[0]).next_down() <= tolerance_mm {
        return Ok(empty(K::InsufficientHeightOverlap));
    }
    let d = sum(b.spec.center_mm[0], -a.spec.center_mm[0])?;
    let distance = d.abs();
    let [r, s] = [a.spec.radius_mm, b.spec.radius_mm];
    if distance == 0. {
        return Ok(empty(if r == s {
            K::CoincidentSurfaces
        } else {
            K::NestedNoContact
        }));
    }
    let outer = sum(r, s)?;
    let inner = sum(r, -s)?.abs();
    if distance > outer {
        return Ok(empty(K::Disjoint));
    }
    if distance < inner {
        return Ok(empty(K::NestedNoContact));
    }
    let tangent = distance == outer || distance == inner;
    let r2 = mul(r, r)?;
    let s2 = mul(s, s)?;
    let d2 = mul(d, d)?;
    let x = div(sum(sum(r2, -s2)?, d2)?, mul(2., d)?)?;
    let y2 = sum(r2, -mul(x, x)?)?;
    if y2 < 0. || tangent != (y2 == 0.) {
        return Err(CylinderIntersectionError::InexactAnalyticRoot);
    }
    let y = y2.sqrt();
    if mul(y, y)? != y2 {
        return Err(CylinderIntersectionError::InexactAnalyticRoot);
    }
    let x = sum(a.spec.center_mm[0], x)?;
    if tangent {
        let branch = make_branch(a, b, [x, a.spec.center_mm[1]], z, 0., tolerance_mm)?;
        if branch.a_uses.len() != 2 || branch.b_uses.len() != 2 {
            return Err(CylinderIntersectionError::Topology);
        }
        return Ok(NativeCylinderIntersection {
            kind: K::TangentContact,
            common_height_mm: Some(z),
            branches: vec![branch],
        });
    }
    let sine = (mul(distance, y)? / mul(r, s)?).next_down();
    if !sine.is_finite() || sine <= 0. {
        return Err(CylinderIntersectionError::InexactAnalyticRoot);
    }
    let branches = [sum(a.spec.center_mm[1], -y)?, sum(a.spec.center_mm[1], y)?]
        .into_iter()
        .map(|y| make_branch(a, b, [x, y], z, sine, tolerance_mm))
        .collect::<IR<Vec<_>>>()?;
    Ok(NativeCylinderIntersection {
        kind: K::TwoTransverseBranches,
        common_height_mm: Some(z),
        branches,
    })
}

/// Complete side-side intersection for certified world-Z cylinders
/// with any XY center offset, on the admitted exact-root arithmetic
/// profile. The existing X-only entry point retains its original
/// contract. World Cartesian roots must be representable even when
/// their normalized center-line projections are not. Every extracted
/// line retains the original face owner(s) and whole-span paired UV
/// evidence; neither nonparallel cylinder axes nor a solid Boolean
/// result are implied.
pub fn intersect_xy_offset_native_cylinder_sides(
    a: &EmbeddedNativeCylinder,
    b: &EmbeddedNativeCylinder,
    tolerance_mm: f64,
) -> IR<NativeCylinderIntersection> {
    use CylinderIntersectionKind as K;
    validate(a.spec, tolerance_mm).map_err(CylinderIntersectionError::Geometry)?;
    validate(b.spec, tolerance_mm).map_err(CylinderIntersectionError::Geometry)?;
    let z = [
        a.spec.z_mm[0].max(b.spec.z_mm[0]),
        a.spec.z_mm[1].min(b.spec.z_mm[1]),
    ];
    let empty = |kind| NativeCylinderIntersection {
        kind,
        common_height_mm: Some(z),
        branches: vec![],
    };
    if z[1] <= z[0] {
        return Ok(NativeCylinderIntersection {
            kind: K::NoPositiveHeightOverlap,
            common_height_mm: None,
            branches: vec![],
        });
    }
    if (z[1] - z[0]).next_down() <= tolerance_mm {
        return Ok(empty(K::InsufficientHeightOverlap));
    }
    let dx = sum(b.spec.center_mm[0], -a.spec.center_mm[0])?;
    let dy = sum(b.spec.center_mm[1], -a.spec.center_mm[1])?;
    let d2 = sum(mul(dx, dx)?, mul(dy, dy)?)?;
    let [r, s] = [a.spec.radius_mm, b.spec.radius_mm];
    if d2 == 0. {
        return Ok(empty(if r == s {
            K::CoincidentSurfaces
        } else {
            K::NestedNoContact
        }));
    }
    // Compare squared exact distances; no rounded sqrt or normalized
    // direction is needed to classify the complete circle relation.
    let outer = sum(r, s)?;
    let inner = sum(r, -s)?;
    let outer2 = mul(outer, outer)?;
    let inner2 = mul(inner, inner)?;
    if d2 > outer2 {
        return Ok(empty(K::Disjoint));
    }
    if d2 < inner2 {
        return Ok(empty(K::NestedNoContact));
    }
    let tangent = d2 == outer2 || d2 == inner2;
    // d dot p = A/2 and |d cross p| = H/2. Form the Cartesian
    // numerator before division so nonbinary A/(2*d²) does not
    // eliminate an otherwise exactly representable world root.
    let r2 = mul(r, r)?;
    let s2 = mul(s, s)?;
    let projection = sum(sum(r2, -s2)?, d2)?;
    let discriminant = sum(mul(mul(4., d2)?, r2)?, -mul(projection, projection)?)?;
    if discriminant < 0. || tangent != (discriminant == 0.) {
        return Err(CylinderIntersectionError::InexactAnalyticRoot);
    }
    let h = discriminant.sqrt();
    if mul(h, h)? != discriminant {
        return Err(CylinderIntersectionError::InexactAnalyticRoot);
    }
    let denominator = mul(2., d2)?;
    let root = |signed_h: f64| -> IR<[f64; 2]> {
        let x = div(sum(mul(projection, dx)?, -mul(signed_h, dy)?)?, denominator)?;
        let y = div(sum(mul(projection, dy)?, mul(signed_h, dx)?)?, denominator)?;
        // Confirm both exact original radial equations in their
        // own centers before attempting native source chart lifts.
        let bx = sum(x, -dx)?;
        let by = sum(y, -dy)?;
        if sum(mul(x, x)?, mul(y, y)?)? != r2 || sum(mul(bx, bx)?, mul(by, by)?)? != s2 {
            return Err(CylinderIntersectionError::InexactAnalyticRoot);
        }
        Ok([sum(a.spec.center_mm[0], x)?, sum(a.spec.center_mm[1], y)?])
    };
    if tangent {
        // A tangent at a noncardinal parameter has one owner on
        // each cylinder; a cardinal seam may have two. make_branch
        // retains every incident original chart and pair.
        let branch = make_branch(a, b, root(0.)?, z, 0., tolerance_mm)?;
        return Ok(NativeCylinderIntersection {
            kind: K::TangentContact,
            common_height_mm: Some(z),
            branches: vec![branch],
        });
    }
    let sine = (mul(0.5, h)? / mul(r, s)?).next_down();
    if !sine.is_finite() || sine <= 0. {
        return Err(CylinderIntersectionError::InexactAnalyticRoot);
    }
    let mut points = [root(-h)?, root(h)?];
    // Stable world-coordinate ordering, independent of input order.
    points.sort_by(|a, b| {
        a[0].partial_cmp(&b[0])
            .unwrap()
            .then_with(|| a[1].partial_cmp(&b[1]).unwrap())
    });
    if points[0] == points[1] {
        return Err(CylinderIntersectionError::InexactAnalyticRoot);
    }
    let branches = points
        .into_iter()
        .map(|xy| make_branch(a, b, xy, z, sine, tolerance_mm))
        .collect::<IR<Vec<_>>>()?;
    Ok(NativeCylinderIntersection {
        kind: K::TwoTransverseBranches,
        common_height_mm: Some(z),
        branches,
    })
}
