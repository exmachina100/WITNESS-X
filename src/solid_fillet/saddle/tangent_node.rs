//! Desingularize the equal-cylinder rolling envelope at its positive-Y
//! tangent node by replacing the collapsed transverse parameter v with
//! W=c*v. The true domain is a rational triangular trim, not a collapsed
//! rectangular patch or a degenerate sewn edge.
use super::*;
use crate::trim::FreeTrimRegion;

#[derive(Clone, Debug)]
pub struct OrthogonalSaddleNodePatch {
    region: FreeTrimRegion,
    center: IsoCurve,
    sources: [Surface; 2],
    source_ids: [u64; 2],
    source_uv: [UvCurve; 2],
    patch_uv: [UvCurve; 2],
    contact: [PcurveEvidence; 2],
    normal: NormalCertificate,
    quadrant: [i8; 2],
    node_sign: i8,
    span: f64,
}

impl OrthogonalSaddleNodePatch {
    pub fn region(&self) -> &FreeTrimRegion {
        &self.region
    }
    pub fn center_curve(&self) -> &IsoCurve {
        &self.center
    }
    pub fn original_supports(&self) -> &[Surface; 2] {
        &self.sources
    }
    pub fn source_face_ids(&self) -> [u64; 2] {
        self.source_ids
    }
    pub fn source_contact_pcurves(&self) -> &[UvCurve; 2] {
        &self.source_uv
    }
    /// Contact pcurves oriented away from the common tangent vertex.
    pub fn patch_contact_pcurves(&self) -> &[UvCurve; 2] {
        &self.patch_uv
    }
    pub fn contact_evidence(&self) -> &[PcurveEvidence; 2] {
        &self.contact
    }
    pub fn normal_certificate(&self) -> NormalCertificate {
        self.normal
    }
    pub fn quadrant(&self) -> [i8; 2] {
        self.quadrant
    }
    pub fn node_sign(&self) -> i8 {
        self.node_sign
    }
    pub fn node_sector_span(&self) -> f64 {
        self.span
    }
}

fn boundary_line(p: [f64; 2], q: [f64; 2]) -> R<UvCurve> {
    UvCurve::new(axis(1)?, vec![p, q], vec![1.; 2]).map_err(geom)
}

fn rational_uv(u: &[f64], v: &[f64], d: &[f64]) -> R<UvCurve> {
    let w = bernstein(d, 3);
    let u = bernstein(u, 3);
    let v = bernstein(v, 3);
    if w.iter().any(|w| *w <= 0. || !w.is_finite()) {
        return Err(OrthogonalSaddleError::Geometry);
    }
    UvCurve::new(
        axis(3)?,
        (0..4).map(|i| [u[i] / w[i], v[i] / w[i]]).collect(),
        w,
    )
    .map_err(geom)
}

fn source_uv(
    c: &[f64],
    d: &[f64],
    k: f64,
    near_chart_end: bool,
    axial: f64,
    height: [f64; 2],
) -> R<UvCurve> {
    let v = scale(
        &add(&scale(c, axial), &scale(d, -height[0])),
        1. / (height[1] - height[0]),
    );
    if near_chart_end {
        rational_uv(&mul(d, &[1., -k]), &v, d)
    } else {
        let q = [1., k];
        rational_uv(&mul(d, &[0., 2. * k]), &mul(&v, &q), &mul(d, &q))
    }
}

/// Exact bounded triangular sector at the common positive-Y tangent
/// node, on one of the four signed X/Z quadrants. The nondegenerate
/// support uses t=tan((π/2−θ)/2), W=c*v, 0≤W≤c. Its vertex has two
/// independent tangents even when c=0, unlike the ordinary rolling
/// ribbon. This does not sew the four sectors into a complete solid.
pub fn build_orthogonal_equal_cylinder_saddle_node_patch(
    z: &EmbeddedNativeCylinder,
    x: &WorldXNativeCylinder,
    radius_mm: f64,
    quadrant: [i8; 2],
    half_angle_span: f64,
    tolerance_mm: f64,
) -> R<OrthogonalSaddleNodePatch> {
    build_orthogonal_equal_cylinder_saddle_node_patch_at(
        z,
        x,
        radius_mm,
        1,
        quadrant,
        half_angle_span,
        tolerance_mm,
    )
}

/// Same bounded regular tangent-sector construction at either signed
/// Y node. The sign changes the original native quarter face and gauge,
/// not the geometry proof or any tolerance/degree budget.
pub fn build_orthogonal_equal_cylinder_saddle_node_patch_at(
    z: &EmbeddedNativeCylinder,
    x: &WorldXNativeCylinder,
    radius_mm: f64,
    node_sign: i8,
    quadrant: [i8; 2],
    half_angle_span: f64,
    tolerance_mm: f64,
) -> R<OrthogonalSaddleNodePatch> {
    let (zs, xs) = (z.spec(), x.source().spec());
    if !radius_mm.is_finite()
        || !half_angle_span.is_finite()
        || !tolerance_mm.is_finite()
        || radius_mm <= 0.
        || half_angle_span <= 0.
        || half_angle_span > 0.125
        || tolerance_mm <= 0.
        || tolerance_mm > 0.01
        || ![-1, 1].contains(&node_sign)
        || quadrant.iter().any(|q| ![-1, 1].contains(q))
    {
        return Err(OrthogonalSaddleError::InvalidInput);
    }
    if zs.center_mm != [0.; 2]
        || xs.center_mm != [0.; 2]
        || zs.radius_mm != xs.radius_mm
        || radius_mm > zs.radius_mm / 4.
    {
        return Err(OrthogonalSaddleError::UnsupportedGeometry);
    }
    let rho = radius_mm;
    let r = zs.radius_mm;
    let offset = r + rho;
    let room = offset + rho + tolerance_mm;
    if !room.is_finite()
        || [zs.z_mm, xs.z_mm]
            .iter()
            .any(|h| h[0] >= -room || h[1] <= room)
    {
        return Err(OrthogonalSaddleError::AxialInterference);
    }
    let k = half_angle_span;
    let [sx, sz] = quadrant.map(f64::from);
    let sy = f64::from(node_sign);
    // c=C/D and s=S/D, near positive-Y (c=0,s=1).
    let c = vec![0., 2. * k];
    let s = vec![sy, 0., -sy * k * k];
    let d = vec![1., 0., k * k];
    let w_max = 2. * k / (1. + k * k);
    let d2 = mul(&d, &d);
    let d3 = mul(&d2, &d);
    let c2 = mul(&c, &c);
    let q = add(&scale(&d2, 2.), &scale(&c2, -1.));
    let cd = mul(&c, &d);
    let d2_minus_c2 = add(&d2, &scale(&c2, -1.));
    let center = [scale(&c, sx), s.clone(), scale(&c, sz)];
    // H=(R*[sx*C,S,sz*C]*G−rho*N, D*G), where
    // G=2D²−C²+W²D², N_x=sx[CQ−CW²D²−2W(D²−C²)D],
    // N_y=S[Q−W²D²+2WCD], N_z=sz*2WD³.
    // W=w_max*v. Coefficients are exact monomials then Bernstein.
    let nh0 = [scale(&mul(&c, &q), sx), mul(&s, &q), vec![0.]];
    let nh1 = [
        scale(&mul(&d2_minus_c2, &d), -2. * sx * w_max),
        scale(&mul(&s, &cd), 2. * w_max),
        scale(&d3, 2. * sz * w_max),
    ];
    let nh2 = [
        scale(&mul(&c, &d2), -sx * w_max * w_max),
        scale(&mul(&s, &d2), -w_max * w_max),
        vec![0.],
    ];
    let g2 = scale(&d2, w_max * w_max);
    let mut rows: Vec<Vec<f64>> = vec![vec![]; 12];
    for (i, row) in rows.iter_mut().enumerate() {
        let j = i / 4;
        let coordinate = i % 4;
        let h0 = if coordinate == 3 {
            mul(&d, &q)
        } else {
            add(
                &scale(&mul(&center[coordinate], &q), offset),
                &scale(&nh0[coordinate], -rho),
            )
        };
        let h1 = if coordinate == 3 {
            vec![0.]
        } else {
            scale(&nh1[coordinate], -rho)
        };
        let h2 = if coordinate == 3 {
            mul(&d, &g2)
        } else {
            add(
                &scale(&mul(&center[coordinate], &g2), offset),
                &scale(&nh2[coordinate], -rho),
            )
        };
        let p = match j {
            0 => h0,
            1 => add(&h0, &scale(&h1, 0.5)),
            _ => add(&add(&h0, &h1), &h2),
        };
        *row = bernstein(&p, 6);
    }
    let mut poles = Vec::with_capacity(21);
    let mut weights = Vec::with_capacity(21);
    for j in 0..3 {
        for i in 0..7 {
            let w = rows[j * 4 + 3][i];
            if !w.is_finite() || w <= 0. {
                return Err(OrthogonalSaddleError::Geometry);
            }
            poles.push(std::array::from_fn(|n| rows[j * 4 + n][i] / w));
            weights.push(w);
        }
    }
    let surface = Surface::new(axis(6)?, axis(2)?, poles, weights).map_err(geom)?;
    // Positive rank at the node; certify the entire rectangular backing
    // chart (stronger than just the triangular admitted region).
    let jet = surface.jet_ordered(0., 0., 1).map_err(geom)?;
    let normal = certify_rational_surface_normal(&surface, cross(jet[1][0], jet[0][1]))
        .map_err(|_| OrthogonalSaddleError::UncertifiedRegularity)?;
    // Rational triangular domain W<=c. Contact arcs meet at one true
    // vertex, with a nonzero third boundary away from the node.
    let patch_uv = [
        boundary_line([0., 0.], [1., 0.])?,
        rational_uv(&mul(&d, &[0., 1.]), &scale(&c, 1. / w_max), &d)?,
    ];
    let reverse = UvCurve::new(
        axis(3)?,
        patch_uv[1].poles().iter().rev().copied().collect(),
        patch_uv[1].weights().iter().rev().copied().collect(),
    )
    .map_err(geom)?;
    let region = FreeTrimRegion::new(
        surface,
        vec![
            patch_uv[0].clone(),
            boundary_line([1., 0.], [1., 1.])?,
            reverse,
        ],
        vec![],
    )
    .map_err(geom)?;
    let source_chart = |radial_positive: bool| match (node_sign, radial_positive) {
        (1, true) => (1, true),
        (1, false) => (2, false),
        (-1, false) => (3, true),
        (-1, true) => (4, false),
        _ => unreachable!(),
    };
    let z_chart = source_chart(sx > 0.);
    let x_chart = source_chart(sz < 0.);
    let source_ids = [z_chart.0, x_chart.0];
    let sources = [
        z.shell()
            .faces()
            .iter()
            .find(|f| f.id == source_ids[0])
            .ok_or(OrthogonalSaddleError::UnsupportedGeometry)?
            .region
            .surface()
            .clone(),
        x.shell()
            .faces()
            .iter()
            .find(|f| f.id == source_ids[1])
            .ok_or(OrthogonalSaddleError::UnsupportedGeometry)?
            .region
            .surface()
            .clone(),
    ];
    let source_uv = [
        source_uv(&c, &d, k, z_chart.1, sz * offset, zs.z_mm)?,
        source_uv(&c, &d, k, x_chart.1, sx * offset, xs.z_mm)?,
    ];
    let validate = |i: usize| {
        validate_paired_pcurves(
            region.surface(),
            &sources[i],
            &patch_uv[i],
            &source_uv[i],
            tolerance_mm,
        )
        .map_err(|source| OrthogonalSaddleError::UncertifiedContact { side: i, source })
    };
    let contact = [validate(0)?, validate(1)?];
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
    Ok(OrthogonalSaddleNodePatch {
        region,
        center,
        sources,
        source_ids,
        source_uv,
        patch_uv,
        contact,
        normal,
        quadrant,
        node_sign,
        span: k,
    })
}
