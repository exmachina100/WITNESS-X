//! Volume, area, centroid and winding of closed native shells.
//!
//! Every surface integral over a trimmed face is turned into boundary
//! integrals in native UV by Green's theorem. Only the original support and
//! outline arcs are evaluated; no mesh is involved. The result comes with
//! the difference between two quadrature resolutions, which is an observed
//! error estimate and not an interval bound.
use crate::{
    cross, distance,
    enclosure::SurfaceBounds,
    nurbs::Axis,
    sewing::{NativeHoledTrimShell, NativeSewFace},
    Error, Point,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ShellMeasure {
    /// Signed; positive when face traversals are counterclockwise from
    /// outside, so the shell bounds material on its inner side.
    pub volume_mm3: f64,
    pub area_mm2: f64,
    pub centroid_mm: Point,
    pub volume_estimated_error_mm3: f64,
}

/// Gauss-Legendre rule on [-1, 1] by Newton iteration on the polynomial.
fn rule(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut slope = 1.;
            for _ in 0..64 {
                let (mut p, mut q) = (1., 0.);
                for k in 0..n {
                    let next = ((2 * k + 1) as f64 * x * p - k as f64 * q) / (k + 1) as f64;
                    q = p;
                    p = next;
                }
                slope = n as f64 * (x * p - q) / (x * x - 1.);
                let step = p / slope;
                x -= step;
                if step.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2. / ((1. - x * x) * slope * slope))
        })
        .collect()
}
fn breaks(axis: &Axis) -> Vec<f64> {
    let mut k = axis.knots().to_vec();
    k.dedup();
    k
}
/// +1 when the outward normal is Su x Sv for a positively oriented shell.
pub(super) fn normal_sign(f: &NativeSewFace) -> Result<f64, Error> {
    let ccw = f.region.ring_areas()?[0] > 0.;
    Ok(if ccw != f.reversed { 1. } else { -1. })
}

/// Integral of `density(point, outward area vector)` over one face.
fn integrate<const N: usize>(
    f: &NativeSewFace,
    order: usize,
    parts: usize,
    density: &impl Fn(Point, Point) -> [f64; N],
) -> Result<[f64; N], Error> {
    let s = f.region.surface();
    let sign = if f.reversed { -1. } else { 1. };
    let gauss = rule(order);
    let (us, vs) = (breaks(s.axes().0), breaks(s.axes().1));
    let mut sum = [0.; N];
    for c in f.region.loops().iter().flatten() {
        let [lo, hi] = c.axis().domain();
        // Pieces start at the arc's own ends and at every knot line it
        // crosses, so each piece sees one smooth support cell.
        let mut cuts = vec![lo, hi];
        for (k, knots) in [&us, &vs].into_iter().enumerate() {
            for &x in &knots[1..knots.len() - 1] {
                const SCAN: usize = 32;
                let at = |t: f64| -> Result<f64, Error> { Ok(c.jet(t)?[0][k] - x) };
                let mut a = lo;
                let mut fa = at(a)?;
                for i in 1..=SCAN {
                    let b = if i == SCAN {
                        hi
                    } else {
                        lo + (hi - lo) * i as f64 / SCAN as f64
                    };
                    let fb = at(b)?;
                    if fa * fb < 0. {
                        let (mut l, mut r) = (a, b);
                        for _ in 0..60 {
                            let m = 0.5 * (l + r);
                            if at(m)? * fa > 0. {
                                l = m;
                            } else {
                                r = m;
                            }
                        }
                        cuts.push(0.5 * (l + r));
                    }
                    (a, fa) = (b, fb);
                }
            }
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        for w in cuts.windows(2) {
            let h = 0.5 * (w[1] - w[0]) / parts as f64;
            for part in 0..parts {
                for &(x, wt) in &gauss {
                    let j = c.jet((w[0] + h * (2. * part as f64 + 1. + x)).clamp(lo, hi))?;
                    // Outline arcs lie in the domain; evaluating them may
                    // round a boundary coordinate just past its end.
                    let u = j[0][0].clamp(us[0], us[us.len() - 1]);
                    let v = j[0][1].clamp(vs[0], vs[vs.len() - 1]);
                    let dv = j[1][1];
                    if dv == 0. {
                        continue;
                    }
                    // Inner primitive in U from the domain start, by cell.
                    for cell in us.windows(2) {
                        let end = u.min(cell[1]);
                        if end <= cell[0] {
                            break;
                        }
                        let g = 0.5 * (end - cell[0]);
                        for &(y, wy) in &gauss {
                            let p = s.jet_ordered(cell[0] + g * (1. + y), v, 1)?;
                            let n = cross(p[1][0], p[0][1]).map(|q| q * sign);
                            let d = density(p[0][0], n);
                            for (a, b) in sum.iter_mut().zip(d) {
                                *a += wt * h * dv * wy * g * b;
                            }
                        }
                    }
                }
            }
        }
    }
    if sum.iter().all(|x| x.is_finite()) {
        Ok(sum)
    } else {
        Err(Error::Singular)
    }
}

fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}

fn moments_faces<'a>(
    faces: impl IntoIterator<Item = &'a NativeSewFace>,
    origin: Point,
    order: usize,
    parts: usize,
) -> Result<[f64; 5], Error> {
    let mut sum = [0.; 5];
    for f in faces {
        // Area needs the chart orientation undone, volume does not: a
        // clockwise outline negates both the integral and the normal.
        let ccw = if f.region.ring_areas()?[0] > 0. {
            1.
        } else {
            -1.
        };
        let d = integrate(f, order, parts, &|p: Point, n: Point| {
            let q: Point = std::array::from_fn(|k| p[k] - origin[k]);
            let v = dot(q, n) / 3.;
            [
                v,
                0.75 * v * q[0],
                0.75 * v * q[1],
                0.75 * v * q[2],
                dot(n, n).sqrt() * ccw,
            ]
        })?;
        for (a, b) in sum.iter_mut().zip(d) {
            *a += b;
        }
    }
    Ok(sum)
}

fn moments(
    shell: &NativeHoledTrimShell,
    origin: Point,
    order: usize,
    parts: usize,
) -> Result<[f64; 5], Error> {
    moments_faces(shell.faces(), origin, order, parts)
}

/// Signed volume, area and centroid of one closed shell.
pub fn measure_shell(shell: &NativeHoledTrimShell) -> Result<ShellMeasure, Error> {
    // A nearby origin keeps the divergence integral well conditioned.
    let first = shell.faces().first().ok_or(Error::InvalidInput)?;
    let origin = first.region.surface().poles()[0];
    let rough = moments(shell, origin, 6, 1)?;
    let fine = moments(shell, origin, 9, 2)?;
    // The existing generic estimate remains unchanged outside the exact
    // bounded native profile. This threshold selects resolution, never validity.
    let (origin, rough, fine, roundoff) = if (fine[0] - rough[0]).abs() > 1e-5 {
        if let Some(order) = crate::solid_fillet::exact_world_box_refined_order(shell) {
            let origin = order[0].region.surface().poles()[0];
            let rough = moments_faces(&order, origin, 12, 2)?;
            let fine = moments_faces(&order, origin, 16, 2)?;
            (
                origin,
                rough,
                fine,
                64. * f64::EPSILON * rough[0].abs().max(fine[0].abs()),
            )
        } else {
            (origin, rough, fine, 0.)
        }
    } else {
        (origin, rough, fine, 0.)
    };
    if fine[0] == 0. {
        return Err(Error::Singular);
    }
    Ok(ShellMeasure {
        volume_mm3: fine[0],
        area_mm2: fine[4],
        centroid_mm: std::array::from_fn(|k| origin[k] + fine[k + 1] / fine[0]),
        volume_estimated_error_mm3: (fine[0] - rough[0]).abs() + roundoff,
    })
}

/// Outward hull of every original support. Positive rational weights give
/// a conservative bound even when trimmed regions are not rectangles.
fn support_hull(shell: &NativeHoledTrimShell) -> Result<[Point; 2], Error> {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for face in shell.faces() {
        let b = SurfaceBounds::from_surface(face.region.surface())?;
        for k in 0..3 {
            lo[k] = lo[k].min(b.min()[k]);
            hi[k] = hi[k].max(b.max()[k]);
        }
    }
    Ok([lo, hi])
}

/// Exact restricted solid certificate: six entire single-cell affine
/// axis-aligned rectangles are exactly the six boundary faces of a box.
/// A support's bounding box alone does not imply this. Verify ordered
/// control points, all original trim arcs, and all six distinct sides.
fn rectangular_box(shell: &NativeHoledTrimShell) -> Option<[Point; 2]> {
    if shell.faces().len() != 6 || shell.edges().len() != 12 || shell.vertex_count() != 8 {
        return None;
    }
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for face in shell.faces() {
        for p in face.region.surface().poles() {
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
    }
    if (0..3).any(|k| lo[k] >= hi[k]) {
        return None;
    }
    let mut seen = [[false; 2]; 3];
    for face in shell.faces() {
        let s = face.region.surface();
        if s.axes().0.degree() != 1 || s.axes().1.degree() != 1 || s.weights() != [1.; 4] {
            return None;
        }
        let [a, b, c, d] = *<&[Point; 4]>::try_from(s.poles()).ok()?;
        let axis = |p: Point| {
            let mut delta = (0..3).filter(|&k| p[k] != a[k]);
            let k = delta.next()?;
            delta.next().is_none().then_some(k)
        };
        let u = axis(b)?;
        let v = axis(c)?;
        if u == v {
            return None;
        }
        let w = (0..3).find(|&k| k != u && k != v)?;
        if d[u] != b[u] || d[v] != c[v] || d[w] != a[w] {
            return None;
        }
        for k in [u, v] {
            let q = if k == u { b } else { c };
            if a[k].min(q[k]) != lo[k] || a[k].max(q[k]) != hi[k] {
                return None;
            }
        }
        let side = if a[w] == lo[w] {
            0
        } else if a[w] == hi[w] {
            1
        } else {
            return None;
        };
        // Orientation comes from the exact rectangle traversal, not
        // the fact that the poles' box is convex. Do not classify an
        // inward-oriented (cavity) shell as an outward material box.
        let positive = ((u + 1) % 3 == v) == ((b[u] > a[u]) == (c[v] > a[v]));
        let outward_positive = positive == (normal_sign(face).ok()? > 0.);
        if outward_positive != (side == 1) {
            return None;
        }
        if std::mem::replace(&mut seen[w][side], true) {
            return None;
        }
        let [ring] = face.region.loops() else {
            return None;
        };
        if ring.len() != 4 {
            return None;
        }
        let bounds = [s.axes().0.domain(), s.axes().1.domain()];
        let mut sides = [[false; 2]; 2];
        for arc in ring {
            if arc.axis().degree() != 1 || arc.poles().len() != 2 {
                return None;
            }
            let [p, q] = *<&[[f64; 2]; 2]>::try_from(arc.poles()).ok()?;
            let k = (0..2).find(|&k| {
                let j = 1 - k;
                p[k] == q[k] && p[j].min(q[j]) == bounds[j][0] && p[j].max(q[j]) == bounds[j][1]
            })?;
            let side = bounds[k].iter().position(|&x| x == p[k])?;
            if std::mem::replace(&mut sides[k][side], true) {
                return None;
            }
        }
        if !sides.into_iter().flatten().all(|x| x) {
            return None;
        }
    }
    seen.into_iter().flatten().all(|x| x).then_some([lo, hi])
}

/// Whether a point strictly off the shell lies inside it, from the total
/// solid angle. The answer is an integer; resolution is raised until two
/// consecutive values agree on it closely, or the point stays unresolved.
pub(super) fn contains(
    shell: &NativeHoledTrimShell,
    q: Point,
    tolerance_mm: f64,
) -> Result<Option<bool>, Error> {
    if !q.iter().all(|x| x.is_finite()) || !tolerance_mm.is_finite() || tolerance_mm < 0. {
        return Err(Error::InvalidInput);
    }
    let [lo, hi] = support_hull(shell)?;
    if (0..3).any(|k| {
        q[k] < (lo[k] - tolerance_mm).next_down() || q[k] > (hi[k] + tolerance_mm).next_up()
    }) {
        return Ok(Some(false));
    }
    // A thin inner body may produce points close to a large planar face;
    // fixed-order solid-angle quadrature there can stay unresolved even
    // when all geometry is exact. For the proved rectangular profile the
    // six exact halfspaces decide these points, with the existing caller
    // tolerance and an outward rounding margin. Near-boundary points are
    // intentionally unresolved, not snapped or classified by sampling.
    if let Some([lo, hi]) = rectangular_box(shell) {
        let scale = lo
            .into_iter()
            .chain(hi)
            .chain(q)
            .fold(1.0_f64, |a, x| a.max(x.abs()));
        let margin = (tolerance_mm + 128. * f64::EPSILON * scale).next_up();
        if (0..3).any(|k| q[k] < (lo[k] - margin).next_down() || q[k] > (hi[k] + margin).next_up())
        {
            return Ok(Some(false));
        }
        if (0..3).all(|k| q[k] > (lo[k] + margin).next_up() && q[k] < (hi[k] - margin).next_down())
        {
            return Ok(Some(true));
        }
        return Ok(None);
    }
    let mut last: Option<f64> = None;
    for parts in [1, 2, 4, 8] {
        let mut total = 0.;
        for f in shell.faces() {
            total += integrate(f, 12, parts, &|p: Point, n: Point| {
                let d: Point = std::array::from_fn(|k| p[k] - q[k]);
                let r = distance(p, q);
                [dot(d, n) / (r * r * r)]
            })?[0];
        }
        let w = total / (4. * std::f64::consts::PI);
        if last.is_some_and(|l| (l - w).abs() < 1e-3) && (w - w.round()).abs() < 1e-3 {
            return Ok(match w.round() as i64 {
                0 => Some(false),
                1 => Some(true),
                _ => None,
            });
        }
        last = Some(w);
    }
    Ok(None)
}

#[cfg(test)]
mod bounded_world_box_measurement_tests {
    use super::*;
    use crate::{
        sewing::sew_closed_native_low_degree_box_fillet_shell, solid_fillet::OrthogonalBoxSolid,
    };
    fn legacy(shell: &NativeHoledTrimShell) -> ShellMeasure {
        let origin = shell.faces()[0].region.surface().poles()[0];
        let rough = moments(shell, origin, 6, 1).unwrap();
        let fine = moments(shell, origin, 9, 2).unwrap();
        ShellMeasure {
            volume_mm3: fine[0],
            area_mm2: fine[4],
            centroid_mm: std::array::from_fn(|k| origin[k] + fine[k + 1] / fine[0]),
            volume_estimated_error_mm3: (fine[0] - rough[0]).abs(),
        }
    }

    #[test]
    fn bounded_world_box_refined_measurement_rederives_exact_geometry_and_preserves_legacy() {
        let large = OrthogonalBoxSolid::new([0.; 3], [400., 300., 80.])
            .unwrap()
            .fillet_all_edges(10.)
            .unwrap();
        let shell = large.shell();
        let start = std::time::Instant::now();
        let old = legacy(shell);
        let old_elapsed = start.elapsed();
        let start = std::time::Instant::now();
        let refined = measure_shell(shell).unwrap();
        let refined_elapsed = start.elapsed();
        let pi = std::f64::consts::PI;
        let [a, b, c] = [380., 280., 60.];
        let analytic = a * b * c
            + 20. * (a * b + a * c + b * c)
            + pi * 100. * (a + b + c)
            + 4. * pi * 1000. / 3.;
        assert!((old.volume_mm3 - analytic).abs() > 1e-5);
        assert!((refined.volume_mm3 - analytic).abs() < 1e-5);
        assert!(refined.volume_estimated_error_mm3 < 1e-5);
        let mut faces = shell.faces().to_vec();
        for face in &mut faces {
            face.id = 1000 - face.id;
            for arc in &mut face.arcs {
                arc.edge_id += 1_000_000;
                arc.vertices = arc.vertices.map(|id| id + 1000);
            }
        }
        // Directed cyclic trim start does not change the exact surface.
        let face = &mut faces[0];
        let mut curves = face.region.loops()[0].clone();
        curves.rotate_left(1);
        face.arcs.rotate_left(1);
        face.region =
            crate::trim::FreeTrimRegion::new(face.region.surface().clone(), curves, vec![])
                .unwrap();
        faces.reverse();
        let resewn = sew_closed_native_low_degree_box_fillet_shell(&faces, 1e-7).unwrap();
        assert_eq!(measure_shell(&resewn).unwrap(), refined);
        assert_eq!(measure_shell(&shell.clone()).unwrap(), refined);
        let small = OrthogonalBoxSolid::new([-1.2, 0.6, -0.4], [2.8, 3.6, 1.8]).unwrap();
        let old_small = small.fillet_all_edges(0.31).unwrap();
        assert_eq!(
            measure_shell(old_small.shell()).unwrap(),
            legacy(old_small.shell())
        );
        assert_eq!(measure_shell(small.shell()).unwrap(), legacy(small.shell()));
        println!("RAW_BOX_REFINE old {:.17} estimate {:.17} refined {:.17} estimate {:.17} legacy elapsed {:?} refined elapsed {:?}", old.volume_mm3, old.volume_estimated_error_mm3, refined.volume_mm3, refined.volume_estimated_error_mm3, old_elapsed, refined_elapsed);
    }
}
