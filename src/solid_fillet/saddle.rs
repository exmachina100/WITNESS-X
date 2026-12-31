//! Exact rational local rolling-sphere envelope for equal-radius,
//! centered perpendicular original cylinder sides. This is a bounded
//! support patch, not a trimmed/sewn Boolean or closed solid fillet.
use crate::{
    cylinder_boolean::{EmbeddedNativeCylinder, WorldXNativeCylinder},
    differential::{certify_rational_surface_normal, NormalCertificate},
    intersection::{validate_paired_pcurves, PcurveError, PcurveEvidence},
    nurbs::{Axis, IsoCurve, Surface},
    trim::UvCurve,
    Point,
};

#[derive(Clone, Debug, PartialEq)]
pub enum OrthogonalSaddleError {
    InvalidInput,
    UnsupportedGeometry,
    AxialInterference,
    UncertifiedRegularity,
    UncertifiedContact { side: usize, source: PcurveError },
    Geometry,
}

type R<T> = std::result::Result<T, OrthogonalSaddleError>;

#[derive(Clone, Debug)]
pub struct OrthogonalSaddlePatch {
    surface: Surface,
    center: IsoCurve,
    sources: [Surface; 2],
    source_uv: [UvCurve; 2],
    contact: [PcurveEvidence; 2],
    normal: NormalCertificate,
    radius: f64,
    span: f64,
}

impl OrthogonalSaddlePatch {
    pub fn surface(&self) -> &Surface {
        &self.surface
    }
    pub fn center_curve(&self) -> &IsoCurve {
        &self.center
    }
    pub fn source_face_ids(&self) -> [u64; 2] {
        [1, 1]
    }
    pub fn original_supports(&self) -> &[Surface; 2] {
        &self.sources
    }
    pub fn source_contact_pcurves(&self) -> &[UvCurve; 2] {
        &self.source_uv
    }
    pub fn contact_evidence(&self) -> &[PcurveEvidence; 2] {
        &self.contact
    }
    pub fn normal_certificate(&self) -> NormalCertificate {
        self.normal
    }
    pub fn fillet_radius_mm(&self) -> f64 {
        self.radius
    }
    /// Positive tan(theta/2) end of the admitted angular sector.
    pub fn half_angle_span(&self) -> f64 {
        self.span
    }
}

fn geom<T>(_: T) -> OrthogonalSaddleError {
    OrthogonalSaddleError::Geometry
}
fn axis(n: usize) -> R<Axis> {
    Axis::new(n, [vec![0.; n + 1], vec![1.; n + 1]].concat()).map_err(geom)
}
type Poly = Vec<f64>;
fn add(a: &[f64], b: &[f64]) -> Poly {
    (0..a.len().max(b.len()))
        .map(|i| a.get(i).copied().unwrap_or(0.) + b.get(i).copied().unwrap_or(0.))
        .collect()
}
fn scale(a: &[f64], b: f64) -> Poly {
    a.iter().map(|x| x * b).collect()
}
fn mul(a: &[f64], b: &[f64]) -> Poly {
    let mut c = vec![0.; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            c[i + j] += x * y;
        }
    }
    c
}
fn choose(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.;
    }
    (0..k).fold(1., |a, i| a * (n - i) as f64 / (i + 1) as f64)
}
fn bernstein(a: &[f64], n: usize) -> Vec<f64> {
    (0..=n)
        .map(|i| {
            (0..=i.min(a.len() - 1))
                .map(|j| a[j] * choose(i, j) / choose(n, j))
                .sum()
        })
        .collect()
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Exact original local circle chart uses t = 2*tan(theta/2)/(1+tan(theta/2)).
fn pcurve(c: &[f64], d: &[f64], k: f64, axial_radius: f64, h: [f64; 2]) -> R<UvCurve> {
    let gauge = [1., k];
    let w = bernstein(&mul(d, &gauge), 3);
    let u = bernstein(&mul(d, &[0., 2. * k]), 3);
    let v = bernstein(
        &scale(
            &mul(&add(&scale(c, axial_radius), &scale(d, -h[0])), &gauge),
            1. / (h[1] - h[0]),
        ),
        3,
    );
    if w.iter().any(|x| !x.is_finite() || *x <= 0.) {
        return Err(OrthogonalSaddleError::Geometry);
    }
    UvCurve::new(
        axis(3)?,
        (0..4).map(|i| [u[i] / w[i], v[i] / w[i]]).collect(),
        w,
    )
    .map_err(geom)
}

/// Local concave rolling patch in x>0, z<0, y>=0, away from the two
/// equal-cylinder tangent nodes. The original cylinders must have the
/// certified native centered, equal-radius Z/X placement and enough axial
/// room for the full ball. Radius ≤ one quarter of cylinder radius and
/// tan-half-angle ≤ 1/4 are this deliberately bounded profile.
/// The surface is a positive-weight degree-(6,2) rational tensor, with
/// certified whole contact lifts and projected local rank. No global
/// trim, singular apex closure or solid Boolean fillet claim.
pub fn build_orthogonal_equal_cylinder_saddle_patch(
    z: &EmbeddedNativeCylinder,
    x: &WorldXNativeCylinder,
    radius_mm: f64,
    half_angle_span: f64,
    tolerance_mm: f64,
) -> R<OrthogonalSaddlePatch> {
    let (zs, xs) = (z.spec(), x.source().spec());
    if !radius_mm.is_finite()
        || !half_angle_span.is_finite()
        || !tolerance_mm.is_finite()
        || radius_mm <= 0.
        || !(0. ..=0.25).contains(&half_angle_span)
        || half_angle_span == 0.
        || !(0. ..=0.01).contains(&tolerance_mm)
        || tolerance_mm == 0.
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
    let c = vec![1., 0., -k * k];
    let s = vec![0., 2. * k];
    let d = vec![1., 0., k * k];
    let d2 = mul(&d, &d);
    let s2 = mul(&s, &s);
    let a = add(&d2, &s2);
    let b = add(&d2, &scale(&s2, -1.));
    let n1 = [c.clone(), s.clone(), vec![0.]];
    let n2 = [vec![0.], s.clone(), scale(&c, -1.)];
    let center = [c.clone(), s.clone(), scale(&c, -1.)];

    // D^2*g = (D^2+S^2) + v^2(D^2-S^2).
    // n = (((1+d)-2vd-v²(1-d))*n1 + 2v*n2)/g,
    // d=n1·n2. All coefficients below are exact real algebra, then
    // converted from monomial to native Bernstein rows v=0,1/2,1.
    let mut rows: Vec<Vec<f64>> = vec![vec![]; 12];
    for (i, row) in rows.iter_mut().enumerate() {
        let j = i / 4;
        let coordinate = i % 4;
        let h0 = if coordinate == 3 {
            mul(&d, &a)
        } else {
            add(
                &scale(&mul(&center[coordinate], &a), offset),
                &scale(&mul(&n1[coordinate], &a), -rho),
            )
        };
        let h1 = if coordinate == 3 {
            vec![0.]
        } else {
            scale(
                &add(
                    &mul(&scale(&s2, -2.), &n1[coordinate]),
                    &mul(&scale(&d2, 2.), &n2[coordinate]),
                ),
                -rho,
            )
        };
        let h2 = if coordinate == 3 {
            mul(&d, &b)
        } else {
            add(
                &scale(&mul(&center[coordinate], &b), offset),
                &scale(&mul(&n1[coordinate], &b), rho),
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
    let sources = [
        z.shell()
            .faces()
            .iter()
            .find(|f| f.id == 1)
            .ok_or(OrthogonalSaddleError::UnsupportedGeometry)?
            .region
            .surface()
            .clone(),
        x.shell()
            .faces()
            .iter()
            .find(|f| f.id == 1)
            .ok_or(OrthogonalSaddleError::UnsupportedGeometry)?
            .region
            .surface()
            .clone(),
    ];
    let source_uv = [
        pcurve(&c, &d, k, -offset, zs.z_mm)?,
        pcurve(&c, &d, k, offset, xs.z_mm)?,
    ];
    let validate = |i: usize| {
        let seam = UvCurve::new(axis(1)?, vec![[0., i as f64], [1., i as f64]], vec![1.; 2])
            .map_err(geom)?;
        validate_paired_pcurves(&surface, &sources[i], &seam, &source_uv[i], tolerance_mm)
            .map_err(|source| OrthogonalSaddleError::UncertifiedContact { side: i, source })
    };
    let contact = [validate(0)?, validate(1)?];
    Ok(OrthogonalSaddlePatch {
        surface,
        center,
        sources,
        source_uv,
        contact,
        normal,
        radius: rho,
        span: k,
    })
}

mod tangent_node;
pub use tangent_node::{
    build_orthogonal_equal_cylinder_saddle_node_patch,
    build_orthogonal_equal_cylinder_saddle_node_patch_at, OrthogonalSaddleNodePatch,
};

mod branch_network;
pub use branch_network::{
    build_orthogonal_equal_cylinder_saddle_branch_network, OrthogonalSaddleBranchNetwork,
    OrthogonalSaddleHalfBranch, OrthogonalSaddleMiddlePatch,
};

mod closed_solid;
pub use closed_solid::{
    fillet_orthogonal_equal_cylinder_saddle, OrthogonalSaddleSolidError,
    OrthogonalSaddleSolidFillet, SaddleOriginalIdentity,
};
