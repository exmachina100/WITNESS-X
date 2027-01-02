//! Selected intersecting top edges: exact mitered quarter-cylinder bands.
use super::{corner_point, keyed_face, rect, BoxFillet, OrthogonalBoxSolid};
use crate::{
    nurbs::Surface,
    sewing::{sew_closed_native_region_shell, NativeSewFace},
    shell_boolean::measure_shell,
    solid_fillet::{axis, line, Result, SolidFilletError, P, SEAM, UV, W},
    trim::UvCurve,
};

const CORNERS: [usize; 4] = [0, 1, 3, 2];
const SIDE_IDS: [usize; 4] = [3, 2, 4, 1];

fn bottom(k: usize) -> u64 {
    CORNERS[k % 4] as u64 + 1
}
fn affected(k: usize, chosen: &[bool; 4]) -> bool {
    chosen[k % 4] || chosen[(k + 3) % 4]
}
fn top(k: usize, chosen: &[bool; 4]) -> u64 {
    if affected(k, chosen) {
        200 + CORNERS[k % 4] as u64
    } else {
        bottom(k) + 4
    }
}
fn tangent(k: usize) -> u64 {
    100 + CORNERS[k % 4] as u64
}

// Physical CCW path parameter s along the four plan sides and normalized z.
fn side_uv(k: usize, [s, t]: UV) -> UV {
    match k {
        0 => [t, s],      // y=min; its chart u=z,v=x
        1 => [s, t],      // x=max; u=y,v=z
        2 => [t, 1. - s], // y=max
        _ => [1. - s, t], // x=min
    }
}
fn side_line(k: usize, a: UV, b: UV) -> Result<UvCurve> {
    line(side_uv(k, a), side_uv(k, b))
}
fn side_quarter(k: usize, p: [UV; 3]) -> Result<UvCurve> {
    UvCurve::new(axis(2)?, p.map(|p| side_uv(k, p)).to_vec(), vec![1., W, 1.])
        .map_err(|_| SolidFilletError::Geometry)
}

// The loop is initially oriented physically outward, not necessarily CCW
// in the original native chart. Reverse both arcs and vertices if necessary
// so the original face orientation flag remains unchanged.
fn preserve_side(
    source: &NativeSewFace,
    mut curves: Vec<UvCurve>,
    mut vertices: Vec<u64>,
) -> Result<NativeSewFace> {
    if source.reversed {
        curves = curves
            .iter()
            .rev()
            .map(|c| c.reversed_bezier().map_err(|_| SolidFilletError::Geometry))
            .collect::<Result<Vec<_>>>()?;
        vertices[1..].reverse();
    }
    keyed_face(
        source.id,
        source.region.surface().clone(),
        curves,
        &vertices,
        source.reversed,
    )
}

// At an adjacent selected edge the miter's axial inset is
// d(t)=r*(1-cos(theta(t))) where theta is the rational quarter-circle
// parameter. Represent (d/L,t) exactly as a rational cubic in native UV.
// W2=(1,W,1), D2=(0,0,r/L). Degree-elevated W3,D3 and product t*W2
// have the coefficient vectors below; no sampled curve fitting.
fn miter_uv(inset: f64, right: bool) -> Result<UvCurve> {
    if inset == 0. {
        let u = if right { 1. } else { 0. };
        return line([u, 0.], [u, 1.]);
    }
    let weights = [1., (1. + 2. * W) / 3., (2. * W + 1.) / 3., 1.];
    let d = [0., 0., inset / 3., inset];
    let v = [0., 1. / 3., 2. * W / 3., 1.];
    let poles = (0..4)
        .map(|i| {
            [
                if right {
                    1. - d[i] / weights[i]
                } else {
                    d[i] / weights[i]
                },
                v[i] / weights[i],
            ]
        })
        .collect();
    UvCurve::new(axis(3)?, poles, weights.to_vec()).map_err(|_| SolidFilletError::Geometry)
}

impl OrthogonalBoxSolid {
    /// Round a nonempty selected subset of the four top horizontal edges of
    /// the box at one positive radius. Slots are south/east/north/west, CCW
    /// viewed from +Z. Adjacent selected edges meet along exact curved miter
    /// seams; unselected side surfaces terminate the bands in exact trim arcs.
    /// The vertical corner edges remain sharp. No artificial sphere corner
    /// or fillet is added to an unselected edge.
    pub fn fillet_top_edges(&self, chosen: [bool; 4], r: f64) -> Result<BoxFillet> {
        let size: P = std::array::from_fn(|i| self.max[i] - self.min[i]);
        let nx = (usize::from(chosen[1]) + usize::from(chosen[3])) as f64;
        let ny = (usize::from(chosen[0]) + usize::from(chosen[2])) as f64;
        if !chosen.iter().any(|&x| x)
            || !r.is_finite()
            || r <= 1e-4
            || size[2] - r <= 1e-4
            || size[0] - nx * r <= 1e-4
            || size[1] - ny * r <= 1e-4
        {
            return Err(SolidFilletError::InvalidInput);
        }
        let mut faces = Vec::with_capacity(10);
        let t0 = (size[2] - r) / size[2];
        for k in 0..4 {
            let next = (k + 1) % 4;
            let p = chosen[(k + 3) % 4];
            let q = chosen[next];
            let length = size[k % 2];
            let source = &self.shell.faces()[SIDE_IDS[k] - 1];
            let mut curves = vec![side_line(k, [0., 0.], [1., 0.])?];
            let mut vertices = vec![bottom(k)];
            if chosen[k] {
                // Original side plane stays unchanged and trims at z=H-r.
                curves.push(side_line(k, [1., 0.], [1., t0])?);
                curves.push(side_line(k, [1., t0], [0., t0])?);
                curves.push(side_line(k, [0., t0], [0., 0.])?);
                vertices.extend([bottom(next), tangent(next), tangent(k)]);
            } else {
                // Exact end-cap trim on a neighboring unselected side.
                let left = if p { r / length } else { 0. };
                let right = if q { 1. - r / length } else { 1. };
                let rt = if q { t0 } else { 1. };
                let lt = if p { t0 } else { 1. };
                curves.push(side_line(k, [1., 0.], [1., rt])?);
                vertices.push(bottom(next));
                if q {
                    curves.push(side_quarter(k, [[1., t0], [1., 1.], [right, 1.]])?);
                    vertices.push(tangent(next));
                }
                curves.push(side_line(k, [right, 1.], [left, 1.])?);
                vertices.push(top(next, &chosen));
                if p {
                    curves.push(side_quarter(k, [[left, 1.], [0., 1.], [0., t0]])?);
                    vertices.push(top(k, &chosen));
                }
                curves.push(side_line(k, [0., lt], [0., 0.])?);
                vertices.push(if p { tangent(k) } else { top(k, &chosen) });
            }
            faces.push(preserve_side(source, curves, vertices)?);
        }
        // Bottom source face and sharp bottom topology untouched.
        faces.push(self.shell.faces()[4].clone());
        let u0 = if chosen[3] { r / size[0] } else { 0. };
        let u1 = if chosen[1] { 1. - r / size[0] } else { 1. };
        let v0 = if chosen[0] { r / size[1] } else { 0. };
        let v1 = if chosen[2] { 1. - r / size[1] } else { 1. };
        let upper = &self.shell.faces()[5];
        faces.push(keyed_face(
            upper.id,
            upper.region.surface().clone(),
            rect([[u0, v0], [u1, v0], [u1, v1], [u0, v1]])?,
            &[
                top(0, &chosen),
                top(1, &chosen),
                top(2, &chosen),
                top(3, &chosen),
            ],
            upper.reversed,
        )?);
        for k in 0..4 {
            if !chosen[k] {
                continue;
            }
            let next = (k + 1) % 4;
            let n = 1 - k % 2;
            let inward = if k == 0 || k == 3 { r } else { -r };
            let length = size[k % 2];
            let left = if chosen[(k + 3) % 4] { r / length } else { 0. };
            let right = if chosen[next] { r / length } else { 0. };
            let mut poles = Vec::with_capacity(6);
            let mut weights = Vec::with_capacity(6);
            for j in 0..3 {
                for c in [CORNERS[k], CORNERS[next]] {
                    let mut point = corner_point(self.min, self.max, c);
                    point[2] = if j == 0 { self.max[2] - r } else { self.max[2] };
                    if j == 2 {
                        point[n] += inward;
                    }
                    poles.push(point);
                }
                weights.extend([if j == 1 { W } else { 1. }; 2]);
            }
            let surface = Surface::new(axis(1)?, axis(2)?, poles, weights)
                .map_err(|_| SolidFilletError::Geometry)?;
            let curves = vec![
                line([0., 0.], [1., 0.])?,
                miter_uv(right, true)?,
                line([1. - right, 1.], [left, 1.])?,
                miter_uv(left, false)?
                    .reversed_bezier()
                    .map_err(|_| SolidFilletError::Geometry)?,
            ];
            faces.push(keyed_face(
                7 + k as u64,
                surface,
                curves,
                &[
                    tangent(k),
                    tangent(next),
                    top(next, &chosen),
                    top(k, &chosen),
                ],
                false,
            )?);
        }
        let shell =
            sew_closed_native_region_shell(&faces, SEAM).map_err(|_| SolidFilletError::Sewing)?;
        let m = measure_shell(&shell).map_err(|_| SolidFilletError::Measurement)?;
        let [a, b, h] = size;
        let pi = std::f64::consts::PI;
        let ix = r * r * (1. - pi / 4.);
        let ix2 = r * r * r * (5. / 3. - pi / 2.);
        let volume = a * b * h - (nx * b + ny * a) * ix + nx * ny * ix2;
        let mut area = a * b + (a - nx * r) * (b - ny * r);
        for k in 0..4 {
            let length = size[k % 2];
            let adjacent =
                (usize::from(chosen[(k + 3) % 4]) + usize::from(chosen[(k + 1) % 4])) as f64;
            area += if chosen[k] {
                length * (h - r) + r * length * pi / 2. - adjacent * r * r * (pi / 2. - 1.)
            } else {
                length * h - adjacent * ix
            };
        }
        if !m.volume_mm3.is_finite()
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
}

#[path = "heterogeneous_miter.rs"]
mod heterogeneous_miter;

#[path = "heterogeneous_perimeter.rs"]
mod heterogeneous_perimeter;
