//! One exact rational nonlinear moving-sphere envelope, with actual
//! world end planes, positive radius and full-domain injectivity bound.
use super::{keyed_face, rect, BoxFillet, OrthogonalBoxSolid};
use crate::{
    bernstein_pullback::choose,
    nurbs::Surface,
    sewing::{
        sew_closed_native_nonlinear_rolling_shell, sew_closed_native_region_shell_legacy,
        NativeSewError, NativeSewFace,
    },
    shell_boolean::measure_shell,
    solid_fillet::{axis, line, Result, SolidFilletError, SEAM, W},
    trim::UvCurve,
};
mod contact;
pub use contact::{NonlinearContactError, NonlinearContactEvidence};
const N: usize = 9;
type Poly = [f64; N + 1];
fn poly(c: &[f64]) -> Poly {
    let mut p = [0.; N + 1];
    p[..c.len()].copy_from_slice(c);
    p
}
fn mul(a: Poly, b: Poly) -> Poly {
    let mut out = [0.; N + 1];
    // All products used below are explicitly degree <=9.
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate().take(N + 1 - i) {
            out[i + j] += x * y;
        }
    }
    out
}
fn scale(a: Poly, s: f64) -> Poly {
    a.map(|v| v * s)
}
fn add(a: Poly, b: Poly) -> Poly {
    std::array::from_fn(|i| a[i] + b[i])
}
fn bernstein(p: Poly, d: usize) -> Vec<f64> {
    (0..=d)
        .map(|i| (0..=i).map(|j| p[j] * choose(i, j) / choose(d, j)).sum())
        .collect()
}
fn rational_arc(p: [[f64; 2]; 3]) -> Result<UvCurve> {
    UvCurve::new(axis(2)?, p.to_vec(), vec![1., W, 1.]).map_err(|_| SolidFilletError::Geometry)
}
fn simpson(n: usize, f: impl Fn(f64) -> f64) -> f64 {
    (0..=n)
        .map(|i| {
            f(i as f64 / n as f64)
                * if i == 0 || i == n {
                    1.
                } else if i % 2 == 0 {
                    2.
                } else {
                    4.
                }
        })
        .sum::<f64>()
        / (3. * n as f64)
}
/// Native mathematical candidate faces, not a sewn or admitted solid.
/// The original body remains immutable. The private source-bound profile
/// rederives the law and every actual contact proof before admitting the
/// specific rolling solid. The generic region profile separately proves
/// full tensor seams without certifying the source law or enclosure.
#[derive(Debug, Clone)]
pub struct NonlinearRollingEnvelope {
    original: OrthogonalBoxSolid,
    edge_id: u64,
    radius_start_mm: f64,
    lambda: f64,
    faces: Vec<NativeSewFace>,
    world_x_derivative_lower_bound_mm: f64,
    analytic_volume_mm3: f64,
    analytic_area_mm2: f64,
}
impl NonlinearRollingEnvelope {
    pub fn faces(&self) -> &[NativeSewFace] {
        &self.faces
    }
    pub fn matches_source(&self, source: &OrthogonalBoxSolid) -> bool {
        self.original.min == source.min
            && self.original.max == source.max
            && self.original.shell == source.shell
    }
    pub fn world_x_derivative_lower_bound_mm(&self) -> f64 {
        self.world_x_derivative_lower_bound_mm
    }
    /// Independent expected physical integrals, not sewn-shell measurement.
    pub fn analytic_volume_mm3(&self) -> f64 {
        self.analytic_volume_mm3
    }
    pub fn analytic_area_mm2(&self) -> f64 {
        self.analytic_area_mm2
    }
    /// Source-specific outward whole-seam proof on the four actual
    /// high-degree blend boundaries only. This source-bound certificate
    /// is distinct from the generic tensor-boundary proof and is not a shell.
    pub fn certify_high_degree_contacts(
        &self,
    ) -> std::result::Result<Vec<NonlinearContactEvidence>, NonlinearContactError> {
        contact::certify(&self.faces, self.original.shell.faces())
    }
    /// Expose the original low-degree-only profile with its seam refusal
    /// and original edge ID. For independent re-sewing under the newer
    /// bounded tensor profile, call the public region shell sewer.
    pub fn verify_sewing(&self) -> std::result::Result<(), NativeSewError> {
        sew_closed_native_region_shell_legacy(&self.faces, SEAM).map(|_| ())
    }
    /// Recreate all exact source law geometry privately and compare the
    /// actual full immutable candidate snapshot before providing the
    /// source-specific sewer with any per-edge certificate. No public
    /// caller-supplied certificates or arbitrary face override.
    pub(crate) fn validated_contact_evidence(
        &self,
    ) -> std::result::Result<Vec<NonlinearContactEvidence>, NativeSewError> {
        let regenerated = self
            .original
            .build_nonlinear_rational_rolling_south_top_envelope(
                self.edge_id,
                self.radius_start_mm,
                self.lambda,
            )
            .map_err(|_| NativeSewError::InvalidInput)?;
        if regenerated.faces != self.faces
            || regenerated.analytic_volume_mm3 != self.analytic_volume_mm3
            || regenerated.analytic_area_mm2 != self.analytic_area_mm2
            || regenerated.world_x_derivative_lower_bound_mm
                != self.world_x_derivative_lower_bound_mm
        {
            return Err(NativeSewError::InvalidInput);
        }
        // Rich per-edge tolerance diagnostics remain available through
        // certify_high_degree_contacts; no fabricated sample is supplied
        // if certification failed before sample evaluation.
        self.certify_high_degree_contacts()
            .map_err(|_| NativeSewError::InvalidInput)
    }
    pub fn into_closed(self) -> Result<BoxFillet> {
        let shell = sew_closed_native_nonlinear_rolling_shell(&self)
            .map_err(|_| SolidFilletError::Sewing)?;
        let measure = measure_shell(&shell).map_err(|_| SolidFilletError::Measurement)?;
        if shell.genus() != 0
            || !measure.volume_mm3.is_finite()
            || measure.volume_mm3 <= 0.
            || (measure.volume_mm3 - self.analytic_volume_mm3).abs()
                > 1e-7 * self.analytic_volume_mm3.max(1.)
            || !measure.area_mm2.is_finite()
            || (measure.area_mm2 - self.analytic_area_mm2).abs()
                > 1e-7 * self.analytic_area_mm2.max(1.)
        {
            return Err(SolidFilletError::Measurement);
        }
        Ok(BoxFillet {
            original: self.original,
            shell,
        })
    }
}
impl OrthogonalBoxSolid {
    /// Exact nonlinear family q(t)=lambda*t*(1-t),
    /// x'=k*(1-q²), r'=2k*q; k=L/(1-lambda²/30).
    /// Positive lambda<=1/4, original actual south-top X edge only.
    /// Both end slopes vanish, so the true envelope meets the actual
    /// original physical end planes without approximate clipping.
    pub fn build_nonlinear_rational_rolling_south_top_envelope(
        &self,
        edge_id: u64,
        r0: f64,
        lambda: f64,
    ) -> Result<NonlinearRollingEnvelope> {
        let invalid = SolidFilletError::InvalidInput;
        let geom = SolidFilletError::Geometry;
        let top = &self.shell.faces()[5];
        let [length, width, height] = std::array::from_fn(|i| self.max[i] - self.min[i]);
        if edge_id != top.arcs[0].edge_id
            || !r0.is_finite()
            || r0 <= 1e-4
            || !lambda.is_finite()
            || lambda <= 0.
            || lambda > 0.25
        {
            return Err(invalid);
        }
        let k = length / (1. - lambda * lambda / 30.);
        let r1 = r0 + k * lambda / 3.;
        let qmax = lambda / 4.;
        // n_x = sqrt(2)*q*B/D with B<=1/2, D>=1/2.
        // |d n_x/dq| <= sqrt(2)+4*sqrt(2)*qmax² < 1.5.
        // x' + r' n_x + r n_x' > x' - 1.5*rmax*lambda.
        // Thus world X strictly increases for each angular parameter;
        // Y/depth=(v/(1-v))² identifies that parameter uniquely.
        let monotone = k * (1. - qmax * qmax) - 1.5 * r1 * lambda;
        let margin = 64. * f64::EPSILON * (k.abs() + r1.abs() + length + 1.);
        if !r1.is_finite() || width - r1 <= 1e-4 || height - r1 <= 1e-4 || monotone <= 1e-4 + margin
        {
            return Err(invalid);
        }
        let q = poly(&[0., lambda, -lambda]);
        let q2 = mul(q, q);
        let w0 = add(poly(&[1.]), q2);
        let w1 = scale(add(poly(&[1.]), scale(q2, -1.)), W);
        let x = poly(&[
            0.,
            k,
            0.,
            -k * lambda * lambda / 3.,
            k * lambda * lambda / 2.,
            -k * lambda * lambda / 5.,
        ]);
        let r = poly(&[r0, 0., k * lambda, -2. * k * lambda / 3.]);
        let xworld = add(x, poly(&[self.min[0]]));
        let zdown = add(poly(&[self.max[2]]), scale(r, -1.));
        let yout = add(poly(&[self.min[1]]), r);
        let rows = [
            [mul(xworld, w0), scale(w0, self.min[1]), mul(zdown, w0), w0],
            [
                add(mul(xworld, w1), scale(mul(r, q), std::f64::consts::SQRT_2)),
                scale(w1, self.min[1]),
                scale(w1, self.max[2]),
                w1,
            ],
            [mul(xworld, w0), mul(yout, w0), scale(w0, self.max[2]), w0],
        ];
        let mut poles = Vec::new();
        let mut weights = Vec::new();
        for (j, row) in rows.into_iter().enumerate() {
            let b = row.map(|p| bernstein(p, N));
            for i in 0..=N {
                let w = b[3][i];
                if !w.is_finite() || w <= 0. {
                    return Err(geom);
                }
                let mut p = [b[0][i] / w, b[1][i] / w, b[2][i] / w];
                let mut wt = w;
                if i == 0 || i == N {
                    let xe = if i == 0 { self.min[0] } else { self.max[0] };
                    let re = if i == 0 { r0 } else { r1 };
                    // Exact endpoint specialization of q=0, not fitting.
                    p = [
                        xe,
                        self.min[1] + if j == 2 { re } else { 0. },
                        self.max[2] - if j == 0 { re } else { 0. },
                    ];
                    wt = if j == 1 { W } else { 1. };
                }
                poles.push(p);
                weights.push(wt);
            }
        }
        let band = Surface::new(axis(N)?, axis(2)?, poles, weights).map_err(|_| geom)?;
        let ux = bernstein(scale(x, 1. / length), 5);
        let side = bernstein(add(poly(&[1.]), scale(r, -1. / height)), 5);
        let cap = bernstein(scale(r, 1. / width), 5);
        let mut side_p: Vec<_> = (0..6).map(|i| [side[i], ux[i]]).collect();
        let mut top_p: Vec<_> = (0..6).map(|i| [ux[i], cap[i]]).collect();
        side_p[0] = [1. - r0 / height, 0.];
        side_p[5] = [1. - r1 / height, 1.];
        top_p[0] = [0., r0 / width];
        top_p[5] = [1., r1 / width];
        let mut faces = Vec::new();
        let (sw, se, tw, te) = (100, 101, 200, 201);
        for (id, rr, s, t, verts) in [(1, r0, sw, tw, [1, 3, 7]), (2, r1, se, te, [2, 4, 8])] {
            let f = &self.shell.faces()[id - 1];
            let a = [rr / width, 1.];
            let c = [0., 1. - rr / height];
            faces.push(keyed_face(
                f.id,
                f.region.surface().clone(),
                vec![
                    line([0., 0.], [1., 0.])?,
                    line([1., 0.], [1., 1.])?,
                    line([1., 1.], a)?,
                    rational_arc([a, [0., 1.], c])?,
                    line(c, [0., 0.])?,
                ],
                &[verts[0], verts[1], verts[2], t, s],
                f.reversed,
            )?);
        }
        let f = &self.shell.faces()[2];
        faces.push(keyed_face(
            f.id,
            f.region.surface().clone(),
            vec![
                line([0., 0.], side_p[0])?,
                UvCurve::new(axis(5)?, side_p.clone(), vec![1.; 6]).map_err(|_| geom)?,
                line(side_p[5], [0., 1.])?,
                line([0., 1.], [0., 0.])?,
            ],
            &[1, sw, se, 2],
            f.reversed,
        )?);
        faces.push(self.shell.faces()[3].clone());
        faces.push(self.shell.faces()[4].clone());
        faces.push(keyed_face(
            top.id,
            top.region.surface().clone(),
            vec![
                UvCurve::new(axis(5)?, top_p.clone(), vec![1.; 6]).map_err(|_| geom)?,
                line(top_p[5], [1., 1.])?,
                line([1., 1.], [0., 1.])?,
                line([0., 1.], top_p[0])?,
            ],
            &[tw, te, 8, 7],
            top.reversed,
        )?);
        faces.push(keyed_face(
            7,
            band,
            rect([[0., 0.], [1., 0.], [1., 1.], [0., 1.]])?,
            &[sw, se, te, tw],
            false,
        )?);
        // Independent physical-coordinate quadrature, not the generated
        // native tensor's evaluation. Green integral of depth dY dX
        // yields removed volume; analytic differential area integral.
        let section = |t: f64, v: f64| {
            let q = lambda * t * (1. - t);
            let qt = lambda * (1. - 2. * t);
            let rr = r0 + k * lambda * (t * t - 2. * t.powi(3) / 3.);
            let rt = 2. * k * q;
            let xt = k * (1. - q * q);
            let w0 = 1. + q * q;
            let w1 = W * (1. - q * q);
            let w0t = 2. * q * qt;
            let w1t = -W * w0t;
            let a = (1. - v).powi(2);
            let b = 2. * v * (1. - v);
            let c = v * v;
            let av = -2. * (1. - v);
            let bv = 2. - 4. * v;
            let cv = 2. * v;
            let d = w0 * (a + c) + w1 * b;
            let dt = w0t * (a + c) + w1t * b;
            let dv = w0 * (av + cv) + w1 * bv;
            let quotient = |num: f64, nt: f64, nv: f64| {
                [
                    num / d,
                    (nt * d - num * dt) / (d * d),
                    (nv * d - num * dv) / (d * d),
                ]
            };
            let nx = quotient(
                std::f64::consts::SQRT_2 * q * b,
                std::f64::consts::SQRT_2 * qt * b,
                std::f64::consts::SQRT_2 * q * bv,
            );
            let y = quotient(w0 * c, w0t * c, w0 * cv);
            let z = quotient(w0 * a, w0t * a, w0 * av);
            let xu = xt + rt * nx[0] + rr * nx[1];
            let xv = rr * nx[2];
            let yu = rt * y[0] + rr * y[1];
            let yv = rr * y[2];
            let zu = rt * z[0] + rr * z[1];
            let zv = rr * z[2];
            let jac = xu * yv - xv * yu;
            let cross = [zu * yv - yu * zv, xu * zv - xv * zu, jac];
            (
                rr * z[0] * jac,
                cross.iter().map(|x| x * x).sum::<f64>().sqrt(),
            )
        };
        let loss = simpson(96, |t| simpson(96, |v| section(t, v).0));
        let band_area = simpson(96, |t| simpson(96, |v| section(t, v).1));
        let strips = simpson(96, |t| {
            let q = lambda * t * (1. - t);
            (r0 + k * lambda * (t * t - 2. * t.powi(3) / 3.)) * k * (1. - q * q)
        });
        let volume = length * width * height - loss;
        let area = 2. * (length * width + length * height + width * height)
            - 2. * strips
            - (1. - std::f64::consts::PI / 4.) * (r0 * r0 + r1 * r1)
            + band_area;
        if !volume.is_finite() || volume <= 0. || !area.is_finite() || area <= 0. {
            return Err(SolidFilletError::Measurement);
        }
        Ok(NonlinearRollingEnvelope {
            original: self.clone(),
            edge_id,
            radius_start_mm: r0,
            lambda,
            faces,
            world_x_derivative_lower_bound_mm: (monotone - margin).next_down(),
            analytic_volume_mm3: volume,
            analytic_area_mm2: area,
        })
    }
    /// Request a strictly sewn solid via the dedicated immutable source
    /// law certificate. Unsupported or perturbed candidates refuse;
    /// this retains the original strict source-law admission.
    pub fn fillet_nonlinear_rational_rolling_south_top_edge(
        &self,
        edge_id: u64,
        r0: f64,
        lambda: f64,
    ) -> Result<BoxFillet> {
        self.build_nonlinear_rational_rolling_south_top_envelope(edge_id, r0, lambda)?
            .into_closed()
    }
}

#[cfg(test)]
mod closed_profile_tests {
    use super::*;
    #[test]
    fn interior_tamper_keeps_boundary_proof_but_refuses_source_law() {
        let source = OrthogonalBoxSolid::new([0.; 3], [40., 30., 20.]).unwrap();
        let edge = source.shell().faces()[5].arcs[0].edge_id;
        let mut preview = source
            .build_nonlinear_rational_rolling_south_top_envelope(edge, 1., 0.25)
            .unwrap();
        let band = preview.faces.iter_mut().find(|f| f.id == 7).unwrap();
        let s = band.region.surface();
        let mut p = s.poles().to_vec();
        p[15][2] += 0.001; // interior row/column, all four boundaries untouched
        let malformed = Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            p,
            s.weights().to_vec(),
        )
        .unwrap();
        band.region =
            crate::trim::FreeTrimRegion::new(malformed, band.region.loops()[0].clone(), vec![])
                .unwrap();
        assert!(preview.certify_high_degree_contacts().is_ok());
        assert!(matches!(
            preview.validated_contact_evidence(),
            Err(NativeSewError::InvalidInput)
        ));
        assert!(matches!(
            preview.into_closed(),
            Err(SolidFilletError::Sewing)
        ));
    }
}
