//! Exact complete branch coverage for the bounded equal-cylinder saddle.
//! All middle rectangles and regular node triangles belong to the same
//! rational rolling law; this network is not yet a sewn closed solid.
use super::*;

#[derive(Clone, Debug)]
pub struct OrthogonalSaddleMiddlePatch {
    surface: Surface,
    center: IsoCurve,
    source_uv: [UvCurve; 2],
    source_ids: [u64; 2],
    contact: [PcurveEvidence; 2],
    normal: NormalCertificate,
    half_angle: [f64; 2],
}
impl OrthogonalSaddleMiddlePatch {
    pub fn surface(&self) -> &Surface {
        &self.surface
    }
    pub fn center_curve(&self) -> &IsoCurve {
        &self.center
    }
    pub fn source_contact_pcurves(&self) -> &[UvCurve; 2] {
        &self.source_uv
    }
    pub fn source_face_ids(&self) -> [u64; 2] {
        self.source_ids
    }
    pub fn contact_evidence(&self) -> &[PcurveEvidence; 2] {
        &self.contact
    }
    pub fn normal_certificate(&self) -> NormalCertificate {
        self.normal
    }
    pub fn half_angle_range(&self) -> [f64; 2] {
        self.half_angle
    }
}

#[derive(Clone, Debug)]
pub struct OrthogonalSaddleHalfBranch {
    /// Signs [X,Y,Z] of this half of the center curve.
    pub signs: [i8; 3],
    /// Increasing half angle q=tan(theta/2), from Y=0 towards a node.
    pub middle: Vec<OrthogonalSaddleMiddlePatch>,
    pub node: OrthogonalSaddleNodePatch,
    /// Whole transverse seam evidence, middle pair joins then node join.
    pub seams: Vec<PcurveEvidence>,
}
#[derive(Clone, Debug)]
pub struct OrthogonalSaddleBranchNetwork {
    /// Four quadrants, each with both Y signs.
    pub halves: Vec<OrthogonalSaddleHalfBranch>,
    /// Whole Y=0 transverse seam for the four complete branches.
    pub middle_seams: Vec<PcurveEvidence>,
}

fn curve(a: &[f64], b: &[f64], weights: &[f64]) -> R<UvCurve> {
    let w = bernstein(weights, 3);
    let u = bernstein(a, 3);
    let v = bernstein(b, 3);
    if w.iter().any(|w| !w.is_finite() || *w <= 0.) {
        return Err(OrthogonalSaddleError::Geometry);
    }
    UvCurve::new(
        axis(3)?,
        (0..4).map(|i| [u[i] / w[i], v[i] / w[i]]).collect(),
        w,
    )
    .map_err(geom)
}
fn chart(radial_sign: i8, y_sign: i8) -> (u64, bool) {
    match (radial_sign, y_sign) {
        (1, 1) => (1, true),
        (-1, 1) => (2, false),
        (-1, -1) => (3, true),
        (1, -1) => (4, false),
        _ => unreachable!(),
    }
}
fn contact_uv(
    c: &[f64],
    d: &[f64],
    q: &[f64],
    forward: bool,
    axial: f64,
    height: [f64; 2],
) -> R<UvCurve> {
    let v = scale(
        &add(&scale(c, axial), &scale(d, -height[0])),
        1. / (height[1] - height[0]),
    );
    if forward {
        let gauge = add(&[1.], q);
        curve(&mul(d, &scale(q, 2.)), &mul(&v, &gauge), &mul(d, &gauge))
    } else {
        curve(&mul(d, &add(&[1.], &scale(q, -1.))), &v, d)
    }
}
fn line_uv(a: [f64; 2], b: [f64; 2]) -> R<UvCurve> {
    UvCurve::new(axis(1)?, vec![a, b], vec![1.; 2]).map_err(geom)
}
fn middle_patch(
    z: &EmbeddedNativeCylinder,
    x: &WorldXNativeCylinder,
    rho: f64,
    signs: [i8; 3],
    range: [f64; 2],
    tol: f64,
) -> R<OrthogonalSaddleMiddlePatch> {
    let [sx, sy, sz] = signs.map(f64::from);
    let q = vec![range[0], range[1] - range[0]];
    let q2 = mul(&q, &q);
    let c = add(&[1.], &scale(&q2, -1.));
    let s = scale(&q, 2. * sy);
    let d = add(&[1.], &q2);
    let d2 = mul(&d, &d);
    let s2 = mul(&s, &s);
    let a = add(&d2, &s2);
    let b = add(&d2, &scale(&s2, -1.));
    let n1 = [scale(&c, sx), s.clone(), vec![0.]];
    let n2 = [vec![0.], s.clone(), scale(&c, sz)];
    let center = [scale(&c, sx), s.clone(), scale(&c, sz)];
    let offset = z.spec().radius_mm + rho;
    let mut rows: Vec<Vec<f64>> = vec![vec![]; 12];
    for (i, row) in rows.iter_mut().enumerate() {
        let j = i / 4;
        let k = i % 4;
        let h0 = if k == 3 {
            mul(&d, &a)
        } else {
            add(
                &scale(&mul(&center[k], &a), offset),
                &scale(&mul(&n1[k], &a), -rho),
            )
        };
        let h1 = if k == 3 {
            vec![0.]
        } else {
            scale(
                &add(
                    &mul(&scale(&s2, -2.), &n1[k]),
                    &mul(&scale(&d2, 2.), &n2[k]),
                ),
                -rho,
            )
        };
        let h2 = if k == 3 {
            mul(&d, &b)
        } else {
            add(
                &scale(&mul(&center[k], &b), offset),
                &scale(&mul(&n1[k], &b), rho),
            )
        };
        *row = bernstein(
            &match j {
                0 => h0,
                1 => add(&h0, &scale(&h1, 0.5)),
                _ => add(&add(&h0, &h1), &h2),
            },
            6,
        );
    }
    let mut poles = Vec::with_capacity(21);
    let mut weights = Vec::with_capacity(21);
    for j in 0..3 {
        for i in 0..7 {
            let w = rows[j * 4 + 3][i];
            if !w.is_finite() || w <= 0. {
                return Err(OrthogonalSaddleError::Geometry);
            }
            poles.push(std::array::from_fn(|k| rows[j * 4 + k][i] / w));
            weights.push(w);
        }
    }
    let surface = Surface::new(axis(6)?, axis(2)?, poles, weights).map_err(geom)?;
    let jet = surface.jet_ordered(0.5, 0.5, 1).map_err(geom)?;
    let normal = certify_rational_surface_normal(&surface, cross(jet[1][0], jet[0][1]))
        .map_err(|_| OrthogonalSaddleError::UncertifiedRegularity)?;
    let w = bernstein(&d, 2);
    let xyz = center.map(|p| bernstein(&scale(&p, offset), 2));
    let center = IsoCurve::new(
        axis(2)?,
        (0..3)
            .map(|i| std::array::from_fn(|j| xyz[j][i] / w[i]))
            .collect(),
        w,
    )
    .map_err(geom)?;
    let zc = chart(signs[0], signs[1]);
    let xc = chart(-signs[2], signs[1]);
    let source_ids = [zc.0, xc.0];
    let source_uv = [
        contact_uv(&c, &d, &q, zc.1, sz * offset, z.spec().z_mm)?,
        contact_uv(&c, &d, &q, xc.1, sx * offset, x.source().spec().z_mm)?,
    ];
    let sources = [
        z.shell()
            .faces()
            .iter()
            .find(|f| f.id == zc.0)
            .ok_or(OrthogonalSaddleError::UnsupportedGeometry)?
            .region
            .surface(),
        x.shell()
            .faces()
            .iter()
            .find(|f| f.id == xc.0)
            .ok_or(OrthogonalSaddleError::UnsupportedGeometry)?
            .region
            .surface(),
    ];
    let validate = |i: usize| {
        validate_paired_pcurves(
            &surface,
            sources[i],
            &line_uv([0., i as f64], [1., i as f64])?,
            &source_uv[i],
            tol,
        )
        .map_err(|source| OrthogonalSaddleError::UncertifiedContact { side: i, source })
    };
    let contact = [validate(0)?, validate(1)?];
    Ok(OrthogonalSaddleMiddlePatch {
        surface,
        center,
        source_uv,
        source_ids,
        contact,
        normal,
        half_angle: range,
    })
}

fn transverse(a: &Surface, u: f64, b: &Surface, v: f64, tol: f64) -> R<PcurveEvidence> {
    validate_paired_pcurves(
        a,
        b,
        &line_uv([u, 0.], [u, 1.])?,
        &line_uv([v, 0.], [v, 1.])?,
        tol,
    )
    .map_err(|source| OrthogonalSaddleError::UncertifiedContact { side: 2, source })
}

/// Complete exact rolling branch network for the same bounded centered
/// equal-radius native source profile. Middle patches cover Y=0 to the
/// regular node sectors, with whole transverse seam evidence and actual
/// original contact pcurves. Their complete native solid sewing is a
/// deliberately separate operation.
pub fn build_orthogonal_equal_cylinder_saddle_branch_network(
    z: &EmbeddedNativeCylinder,
    x: &WorldXNativeCylinder,
    rho: f64,
    tol: f64,
) -> R<OrthogonalSaddleBranchNetwork> {
    let mut halves = Vec::with_capacity(8);
    let mut middle_seams = Vec::with_capacity(4);
    let node_span = 0.125;
    let end = (1. - node_span) / (1. + node_span);
    let stations = [0., 0.25, 0.5, 0.75, end];
    for [sx, sz] in [[1, 1], [1, -1], [-1, 1], [-1, -1]] {
        for sy in [1, -1] {
            // The existing actual node API enforces all supported original
            // profile, radius, positive weights, rank and cap constraints.
            let node = build_orthogonal_equal_cylinder_saddle_node_patch_at(
                z,
                x,
                rho,
                sy,
                [sx, sz],
                node_span,
                tol,
            )?;
            let mut middle = Vec::with_capacity(4);
            for w in stations.windows(2) {
                middle.push(middle_patch(z, x, rho, [sx, sy, sz], [w[0], w[1]], tol)?);
            }
            let mut seams = Vec::with_capacity(4);
            for w in middle.windows(2) {
                seams.push(transverse(w[0].surface(), 1., w[1].surface(), 0., tol)?);
            }
            seams.push(transverse(
                middle
                    .last()
                    .ok_or(OrthogonalSaddleError::Geometry)?
                    .surface(),
                1.,
                node.region().surface(),
                1.,
                tol,
            )?);
            halves.push(OrthogonalSaddleHalfBranch {
                signs: [sx, sy, sz],
                middle,
                node,
                seams,
            });
        }
        let n = halves.len();
        middle_seams.push(transverse(
            halves[n - 2].middle[0].surface(),
            0.,
            halves[n - 1].middle[0].surface(),
            0.,
            tol,
        )?);
    }
    Ok(OrthogonalSaddleBranchNetwork {
        halves,
        middle_seams,
    })
}
