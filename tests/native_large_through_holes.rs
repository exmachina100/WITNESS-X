#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;
use witness_x::{
    brep_boolean::NativeBooleanOperation::Difference,
    nurbs::Surface,
    sewing::{sew_closed_native_region_shell, NativeHoledTrimShell},
    shell_boolean::{boolean_shells_flush, measure_shell, ShellBooleanOptions},
    trim::{FreeTrimRegion, TrimLocation, UvCurve},
};
const SIZE: [f64; 3] = [450., 200., 12.];
const RADIUS: f64 = 8.;
fn centers() -> impl Iterator<Item = [f64; 2]> {
    (0..32).map(|i| [30. + 55. * (i % 8) as f64, 25. + 48. * (i / 8) as f64])
}
/// Native original box caps and cylinder supports; no mesh or refit.
/// The cap-hole control poles are mapped affinely from original cylinders.
fn plate(n: usize, scale: f64) -> NativeHoledTrimShell {
    let normalized = plate_normalized(n);
    if scale == 1. / 512. {
        return normalized;
    }
    let mut faces = normalized.faces().to_vec();
    for f in &mut faces {
        let s = f.region.surface();
        let factor = scale * 512.;
        let support = Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            s.poles().iter().map(|p| p.map(|x| x * factor)).collect(),
            s.weights().to_vec(),
        )
        .unwrap();
        let mut rings = f.region.loops().to_vec();
        f.region = FreeTrimRegion::new(support, rings.remove(0), rings).unwrap();
    }
    sew_closed_native_region_shell(&faces, 1e-6).unwrap()
}
fn plate_normalized(n: usize) -> NativeHoledTrimShell {
    let scale = 1. / 512.;
    let size = SIZE.map(|x| x * scale);
    let base = boxed(&UNIT, [0.; 3], size);
    let mut faces = base.faces().to_vec();
    let mut rings = [vec![], vec![]];
    for (i, c) in centers().take(n).enumerate() {
        let cyl = cylinder(
            &UNIT,
            c.map(|x| x * scale),
            RADIUS * scale,
            [0., size[2]],
            0.,
        );
        let offset = 100 + 20 * i as u64;
        for (k, src) in cyl.faces().iter().enumerate() {
            let mut f = src.clone();
            f.id += offset;
            for arc in &mut f.arcs {
                arc.edge_id += offset;
                arc.vertices.iter_mut().for_each(|x| *x += offset);
            }
            if k < 4 {
                f.reversed = !f.reversed;
                faces.push(f);
            } else {
                let cap = k - 4;
                let s = f.region.surface();
                let ring = f.region.loops()[0]
                    .iter()
                    .rev()
                    .map(|a| {
                        let arc = a.reversed_bezier().unwrap();
                        let poles = arc
                            .poles()
                            .iter()
                            .map(|uv| {
                                // Cylinder cap support is an affine map, evaluate its
                                // control-chart coordinate then map to the box chart.
                                let p = s.jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                                [p[0] / size[0], p[1] / size[1]]
                            })
                            .collect();
                        UvCurve::new(arc.axis().clone(), poles, arc.weights().to_vec()).unwrap()
                    })
                    .collect();
                rings[cap].push(ring);
                for mut arc in f.arcs.into_iter().rev() {
                    arc.vertices.swap(0, 1);
                    faces[cap].arcs.push(arc);
                }
            }
        }
    }
    for cap in 0..2 {
        let old = &faces[cap].region;
        faces[cap].region = FreeTrimRegion::new(
            old.surface().clone(),
            old.loops()[0].clone(),
            std::mem::take(&mut rings[cap]),
        )
        .unwrap();
    }
    sew_closed_native_region_shell(&faces, 1e-7).unwrap()
}
fn audit(s: &NativeHoledTrimShell, n: usize, scale: f64, original_segments: bool) {
    assert_eq!(s.genus(), n);
    assert_eq!(s.euler_characteristic(), 2 - 2 * n as isize);
    assert_eq!(s.faces().len(), 6 + 4 * n);
    if original_segments {
        assert_eq!(s.edges().len(), 12 + 12 * n);
        assert_eq!(s.vertex_count(), 8 + 8 * n);
    } else {
        // A valid Boolean may subdivide original edges; preserve Euler
        // characteristic and original support identity, not a fixed
        // segmentation count.
        assert!(s.edges().len() >= 12 + 12 * n);
        assert_eq!(
            s.edges().len() - (12 + 12 * n),
            s.vertex_count() - (8 + 8 * n)
        );
    }
    let m = measure_shell(s).unwrap();
    let vol = (SIZE[0] * SIZE[1] - n as f64 * PI * RADIUS.powi(2)) * SIZE[2];
    let area = 2.
        * (SIZE[0] * SIZE[1] + SIZE[0] * SIZE[2] + SIZE[1] * SIZE[2]
            - n as f64 * PI * RADIUS.powi(2))
        + n as f64 * 2. * PI * RADIUS * SIZE[2];
    let ve = (m.volume_mm3 / scale.powi(3) - vol).abs();
    let ae = (m.area_mm2 / scale.powi(2) - area).abs();
    if original_segments {
        assert!(ve < 1e-4, "raw volume gap {ve}");
        assert!(ae < 1e-4, "raw area gap {ae}");
    } else {
        // The actual Boolean runs on the app's exactly normalized
        // geometry. Retain the existing native absolute measure target,
        // plus a scale-independent analytic check in original dimensions.
        assert!((m.volume_mm3 - vol * scale.powi(3)).abs() < 1e-7);
        assert!((m.area_mm2 - area * scale.powi(2)).abs() < 1e-7);
        assert!(ve / vol < 1e-8, "physical relative volume gap {ve}");
        assert!(ae / area < 1e-8, "physical relative area gap {ae}");
    }
    let g = s
        .edges()
        .iter()
        .map(|e| e.evidence.lift_gap_bound_mm)
        .fold(0_f64, f64::max);
    assert!(g <= 1e-6);
    for f in s.faces().iter().filter(|f| f.region.loops().len() > 1) {
        assert_eq!(f.region.loops().len(), n + 1);
        for c in centers().take(n) {
            assert_eq!(
                f.region.classify([c[0] / SIZE[0], c[1] / SIZE[1]]).unwrap(),
                TrimLocation::Outside
            );
        }
        assert_eq!(f.region.classify([0.5, 0.5]).unwrap(), TrimLocation::Inside);
    }
    println!("{n} through holes: {}F/{}E/{}V, Euler {}, original-volume residual {ve:e} mm^3, area residual {ae:e} mm^2, max whole lift {g:e} mm",s.faces().len(),s.edges().len(),s.vertex_count(),s.euler_characteristic());
}
#[test]
fn actual_part_size_many_rational_through_holes() {
    let s = plate(18, 1.);
    audit(&s, 18, 1., true);
    let s = plate(32, 1.);
    audit(&s, 32, 1., true);
}
#[test]
fn seventeenth_through_hole_is_actual_native_difference() {
    let scale = 1. / 512.;
    let s = plate(16, scale);
    let c = centers().nth(16).unwrap().map(|x| x * scale);
    let tool = cylinder(
        &UNIT,
        c,
        RADIUS * scale,
        [-SIZE[2] * scale, 2. * SIZE[2] * scale],
        0.,
    );
    let result =
        boolean_shells_flush(&s, &tool, Difference, ShellBooleanOptions::default()).unwrap();
    assert_eq!(result.shells().len(), 1);
    for f in result.shells()[0].faces() {
        let source = result.face_source(0, f.id).unwrap();
        let original = if source.operand == 0 { &s } else { &tool };
        let original = original
            .faces()
            .iter()
            .find(|x| x.id == source.face_id)
            .unwrap();
        assert_eq!(f.region.surface(), original.region.surface());
    }
    audit(&result.shells()[0], 17, scale, false);
}

#[test]
fn many_hole_broad_phase_does_not_skip_overlap_nesting_or_budget() {
    let shell = plate(16, 1. / 512.);
    let f = &shell.faces()[0].region;
    let mut rings = f.loops()[1..].to_vec();
    let dup = rings[0].clone();
    rings.push(dup);
    assert!(FreeTrimRegion::new(f.surface().clone(), f.loops()[0].clone(), rings).is_err());
    let mut rings = f.loops()[1..].to_vec();
    let c = centers().next().unwrap();
    let pts = [
        [c[0] - 1., c[1] - 1.],
        [c[0] + 1., c[1] - 1.],
        [c[0], c[1] + 1.],
    ]
    .map(|p| [p[0] / SIZE[0], p[1] / SIZE[1]]);
    rings.push((0..3).map(|i| line(pts[i], pts[(i + 1) % 3])).collect());
    assert!(FreeTrimRegion::new(f.surface().clone(), f.loops()[0].clone(), rings).is_err());
    let too_many = vec![f.loops()[1].clone(); 64];
    assert!(matches!(
        FreeTrimRegion::new(f.surface().clone(), f.loops()[0].clone(), too_many),
        Err(witness_x::Error::InvalidInput)
    ));
}
