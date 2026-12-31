//! Closed native station-plane variable circular section on one actual
//! selected south/top edge of an orthogonal box. For a nonconstant law
//! this is not the envelope of moving spheres away from the contacts.
use super::{keyed_face, rect, BoxFillet, OrthogonalBoxSolid};
use crate::{
    nurbs::Surface,
    sewing::{sew_closed_native_region_shell, NativeHoledTrimShell},
    shell_boolean::measure_shell,
    solid_fillet::{axis, line, Result, SolidFilletError, SEAM, UV, W},
    trim::UvCurve,
};

fn quadratic(p: [UV; 3], weights: [f64; 3]) -> Result<UvCurve> {
    UvCurve::new(axis(2)?, p.to_vec(), weights.to_vec()).map_err(|_| SolidFilletError::Geometry)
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
impl OrthogonalBoxSolid {
    /// Exact rational variable-radius circular *sections* perpendicular
    /// to the original south/top X edge. Radii are prescribed at native
    /// axial t=0, 1/2, 1; a quadratic interpolant gives the complete law.
    /// This is not the general variable-radius moving-sphere envelope.
    /// The actual edge identity must match the source top south edge.
    /// Positive Bernstein radius hull strictly inside both face widths
    /// proves every cross-section is disjoint from the opposite faces.
    pub fn fillet_variable_south_top_edge(
        &self,
        edge_id: u64,
        radii: [f64; 3],
    ) -> Result<BoxFillet> {
        let err = SolidFilletError::InvalidInput;
        let top = &self.shell.faces()[5];
        if edge_id != top.arcs[0].edge_id || radii.iter().any(|r| !r.is_finite() || *r <= 1e-4) {
            return Err(err);
        }
        let [length, width, height] = std::array::from_fn(|k| self.max[k] - self.min[k]);
        let [r0, rm, r1] = radii;
        let b = [r0, 2. * rm - (r0 + r1) * 0.5, r1];
        let shell = self.build_south_top_conic(edge_id, b, W)?;
        let m = measure_shell(&shell).map_err(|_| SolidFilletError::Measurement)?;
        // Analytic removed volume from the exact perpendicular circular
        // sections. Independent physical-angle area quadrature; difficult
        // poorly-conditioned cases refuse instead of relaxing the gate.
        let [a, c, d] = [b[0], 2. * (b[1] - b[0]), b[0] - 2. * b[1] + b[2]];
        let square = a * a + a * c + (c * c + 2. * a * d) / 3. + c * d / 2. + d * d / 5.;
        let pi = std::f64::consts::PI;
        let volume = length * width * height - (1. - pi / 4.) * length * square;
        let area_band = length
            * simpson(128, |t| {
                let r = a + c * t + d * t * t;
                let derivative = (c + 2. * d * t) / length;
                r * pi / 2.
                    * simpson(128, |v| {
                        let theta = v * pi / 2.;
                        (1. + derivative * derivative * (theta.sin() + theta.cos() - 1.).powi(2))
                            .sqrt()
                    })
            });
        let area = 2. * (length * width + length * height + width * height)
            - 2. * length * (a + c / 2. + d / 3.)
            - (1. - pi / 4.) * (r0 * r0 + r1 * r1)
            + area_band;
        if shell.genus() != 0
            || !m.volume_mm3.is_finite()
            || m.volume_mm3 <= 0.
            || (m.volume_mm3 - volume).abs() > 1e-7 * volume.max(1.)
            || !m.area_mm2.is_finite()
            || (m.area_mm2 - area).abs() > 1e-7 * area.max(1.)
        {
            return Err(SolidFilletError::Measurement);
        }
        Ok(BoxFillet {
            original: self.clone(),
            shell,
        })
    }

    /// True linear-radius rolling-sphere envelope for the actual selected
    /// south/top X edge. The sphere centre station x (not the world X of
    /// a general surface point) has law r(x)=r0+a*x. Restricted to |a|<=0.5
    /// and positive radius/clearance on the original edge. The envelope's
    /// end-plane clipping is represented exactly by its world-X conic
    /// reparameterization; it is not the perpendicular circular-section
    /// operator above. The centre path is analytically extended at the
    /// end planes only as needed to form the clipped envelope.
    pub fn fillet_linear_rolling_south_top_edge(
        &self,
        edge_id: u64,
        radii: [f64; 2],
    ) -> Result<BoxFillet> {
        let [length, width, height] = std::array::from_fn(|k| self.max[k] - self.min[k]);
        let [r0, r1] = radii;
        let a = (r1 - r0) / length;
        if !a.is_finite() || a.abs() > 0.5 || radii.iter().any(|r| !r.is_finite() || *r <= 1e-4) {
            return Err(SolidFilletError::InvalidInput);
        }
        // n0=(0,-1,0), n1=(0,0,1), T=(a,-1,1).
        // The unit sphere-plane circle n·(1,a,-a)=-a has
        // angular middle weight 1/sqrt(2(1+a²)). Reparameterization
        // X=x+r(x)*n_x divides by 1+a*n_x; this produces M below.
        let meridian_weight = (1. + a * a).sqrt() * W;
        let shell =
            self.build_south_top_conic(edge_id, [r0, 0.5 * (r0 + r1), r1], meridian_weight)?;
        let m = measure_shell(&shell).map_err(|_| SolidFilletError::Measurement)?;
        // Independent fixed-world-X conic integration: normalized
        // depth z=(1-v)^2/D, normalized y=v^2/D.
        let section = |v: f64| {
            let d = 1. + 2. * (meridian_weight - 1.) * v * (1. - v);
            let dd = 2. * (meridian_weight - 1.) * (1. - 2. * v);
            let y = v * v / d;
            let z = (1. - v).powi(2) / d;
            let dy = (2. * v * d - v * v * dd) / (d * d);
            let dz = (-2. * (1. - v) * d - (1. - v).powi(2) * dd) / (d * d);
            (
                z * dy,
                (dy * dy + dz * dz + a * a * (z * dy - y * dz).powi(2)).sqrt(),
            )
        };
        let k = simpson(256, |v| section(v).0);
        let l = simpson(256, |v| section(v).1);
        let volume = length * width * height - k * length * (r0 * r0 + r0 * r1 + r1 * r1) / 3.;
        let area = 2. * (length * width + length * height + width * height)
            - length * (r0 + r1)
            - k * (r0 * r0 + r1 * r1)
            + length * (r0 + r1) * 0.5 * l;
        if shell.genus() != 0
            || !m.volume_mm3.is_finite()
            || m.volume_mm3 <= 0.
            || (m.volume_mm3 - volume).abs() > 1e-7 * volume.max(1.)
            || !m.area_mm2.is_finite()
            || (m.area_mm2 - area).abs() > 1e-7 * area.max(1.)
        {
            return Err(SolidFilletError::Measurement);
        }
        Ok(BoxFillet {
            original: self.clone(),
            shell,
        })
    }

    fn build_south_top_conic(
        &self,
        edge_id: u64,
        b: [f64; 3],
        meridian_weight: f64,
    ) -> Result<NativeHoledTrimShell> {
        let err = SolidFilletError::InvalidInput;
        let top = &self.shell.faces()[5];
        if edge_id != top.arcs[0].edge_id
            || !meridian_weight.is_finite()
            || meridian_weight <= 0.
            || meridian_weight > 1.
        {
            return Err(err);
        }
        let [length, width, height] = std::array::from_fn(|k| self.max[k] - self.min[k]);
        let [r0, _, r1] = b;
        // The complete Bernstein convex hull, not the three stations.
        if b.iter()
            .any(|r| !r.is_finite() || *r <= 1e-4 || width - *r <= 1e-4 || height - *r <= 1e-4)
        {
            return Err(err);
        }
        let u = [0., 0.5, 1.];
        let side_p = std::array::from_fn(|i| [1. - b[i] / height, u[i]]);
        let top_p = std::array::from_fn(|i| [u[i], b[i] / width]);
        let sw = 100;
        let se = 101;
        let tw = 200;
        let te = 201;
        // All six actual source supports and face IDs are retained. The
        // original keyed identity function preserves every unchanged
        // original edge (same original endpoint IDs). New IDs only appear
        // on the shortened edges and the actual new rolling section.
        let mut faces = Vec::with_capacity(7);
        for (id, r, s, t, original_vertices) in
            [(1, r0, sw, tw, [1, 3, 7]), (2, r1, se, te, [2, 4, 8])]
        {
            let f = &self.shell.faces()[id - 1];
            let a = [r / width, 1.];
            let c = [0., 1. - r / height];
            let ring = vec![
                line([0., 0.], [1., 0.])?,
                line([1., 0.], [1., 1.])?,
                line([1., 1.], a)?,
                quadratic([a, [0., 1.], c], [1., meridian_weight, 1.])?,
                line(c, [0., 0.])?,
            ];
            faces.push(keyed_face(
                f.id,
                f.region.surface().clone(),
                ring,
                &[
                    original_vertices[0],
                    original_vertices[1],
                    original_vertices[2],
                    t,
                    s,
                ],
                f.reversed,
            )?);
        }
        let side = &self.shell.faces()[2];
        faces.push(keyed_face(
            side.id,
            side.region.surface().clone(),
            vec![
                line([0., 0.], side_p[0])?,
                quadratic(side_p, [1.; 3])?,
                line(side_p[2], [0., 1.])?,
                line([0., 1.], [0., 0.])?,
            ],
            &[1, sw, se, 2],
            side.reversed,
        )?);
        // Opposite side and bottom remain byte-identical.
        faces.push(self.shell.faces()[3].clone());
        faces.push(self.shell.faces()[4].clone());
        faces.push(keyed_face(
            top.id,
            top.region.surface().clone(),
            vec![
                quadratic(top_p, [1.; 3])?,
                line(top_p[2], [1., 1.])?,
                line([1., 1.], [0., 1.])?,
                line([0., 1.], top_p[0])?,
            ],
            &[tw, te, 8, 7],
            top.reversed,
        )?);
        // World-X section conic, positive tensor weights. With W it is
        // a circular section; with the linear rolling-envelope weight it
        // is the exact oblique sphere envelope re-expressed at fixed X.
        let mut poles = vec![];
        let mut weights = vec![];
        for (y, z, w) in [(0., -1., 1.), (0., 0., meridian_weight), (1., 0., 1.)] {
            for i in 0..3 {
                poles.push([
                    self.min[0] + length * u[i],
                    self.min[1] + y * b[i],
                    self.max[2] + z * b[i],
                ]);
                weights.push(w);
            }
        }
        let band = Surface::new(axis(2)?, axis(2)?, poles, weights)
            .map_err(|_| SolidFilletError::Geometry)?;
        faces.push(keyed_face(
            7,
            band,
            rect([[0., 0.], [1., 0.], [1., 1.], [0., 1.]])?,
            &[sw, se, te, tw],
            false,
        )?);
        let shell =
            sew_closed_native_region_shell(&faces, SEAM).map_err(|_| SolidFilletError::Sewing)?;
        Ok(shell)
    }
}
