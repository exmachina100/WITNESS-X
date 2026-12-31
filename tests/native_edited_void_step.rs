//! Independently invented true-scale oblique cylinder / planar stock fixture.
use witness_x::{
    brep_boolean::NativeBooleanOperation::{Difference, Intersection, Union},
    nurbs::Surface,
    orthogonal::{Box3, OrthogonalSolid},
    sewing::NativeHoledTrimShell,
    shell_boolean::{boolean_shells_flush, ShellBooleanOptions},
    trim::UvCurve,
};
#[path = "fixtures/conic_section_solids.rs"]
mod shell_solids;
use shell_solids::*;

fn add(a: P, b: P) -> P {
    std::array::from_fn(|k| a[k] + b[k])
}
fn scale(a: P, s: f64) -> P {
    a.map(|x| x * s)
}
fn unit(a: P) -> P {
    let n = a[0].hypot(a[1]).hypot(a[2]);
    a.map(|x| x / n)
}
fn round(
    start: P,
    direction: P,
    radii: [f64; 2],
    length: f64,
    factor: f64,
) -> NativeHoledTrimShell {
    let z = unit(direction);
    let h = if z[0].abs() < 0.9 {
        [1., 0., 0.]
    } else {
        [0., 1., 0.]
    };
    let n = unit(z);
    let x = unit(cross(cross(n, h), n));
    let y = cross(z, x);
    let point = |h: f64, uv: [f64; 2]| -> P {
        scale(
            add(
                add(add(start, scale(x, uv[0])), scale(y, uv[1])),
                scale(z, h),
            ),
            factor,
        )
    };
    const RING: [[f64; 2]; 8] = [
        [1., 0.],
        [1., 1.],
        [0., 1.],
        [-1., 1.],
        [-1., 0.],
        [-1., -1.],
        [0., -1.],
        [1., -1.],
    ];
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let mut faces = vec![];
    for q in 0..4 {
        let poles = [0., length]
            .into_iter()
            .zip(radii)
            .flat_map(|(h, r)| (0..3).map(move |k| point(h, RING[(2 * q + k) % 8].map(|x| x * r))))
            .collect();
        let s = Surface::new(
            axis(2, 0., &[], 1.),
            axis(1, 0., &[], 1.),
            poles,
            vec![1., w, 1., 1., w, 1.],
        )
        .unwrap();
        let o = outline(&s, &[], &[]);
        faces.push((s, o));
    }
    for (r, h) in radii.into_iter().zip([0., length]) {
        let b = 1.25 * r;
        let s = Surface::new(
            axis(1, 0., &[], 1.),
            axis(1, 0., &[], 1.),
            [[-b, -b], [b, -b], [-b, b], [b, b]]
                .map(|uv| point(h, uv))
                .to_vec(),
            vec![1.; 4],
        )
        .unwrap();
        let o = (0..4)
            .map(|q| {
                let uv = |k: usize| RING[(2 * q + k) % 8].map(|x| 0.5 + 0.4 * x);
                UvCurve::new(
                    axis(2, 0., &[], 1.),
                    vec![uv(0), uv(1), uv(2)],
                    vec![1., w, 1.],
                )
                .unwrap()
            })
            .collect();
        faces.push((s, o));
    }
    sew(faces, point(0.5 * length, [0.; 2]))
}
fn app_box(hi: P, factor: f64) -> NativeHoledTrimShell {
    let hi = hi.map(|x| x * factor);
    let a = OrthogonalSolid::from_boxes(&[Box3::new([0.; 3], hi).unwrap()]).unwrap();
    let faces = a
        .faces()
        .iter()
        .map(|f| {
            let s = f.surface().unwrap();
            let o = outline(&s, &[], &[]);
            (s, o)
        })
        .collect();
    sew(faces, hi.map(|x| x * 0.5))
}

use witness_x::{
    shell_boolean::{boolean_solids_flush, measure_shell, NativeSolid},
    step::{
        export_edited_shell, export_edited_solid, export_edited_solid_with_voids,
        EditedVoidStepError, StepFile,
    },
};
fn hollow(count: usize) -> NativeSolid {
    let stock = app_box([320., 260., 240.], 1.);
    let tool = round([96., 94., 70.], [1., 2., 3.], [24.; 2], 80., 1.);
    let o = ShellBooleanOptions::default();
    let first = boolean_shells_flush(&stock, &tool, Difference, o).unwrap();
    if count == 1 {
        return first;
    }
    let b = round([210., 160., 60.], [1., -1., 2.], [16.; 2], 65., 1.);
    boolean_solids_flush(&first, &NativeSolid::from_shell(b).unwrap(), Difference, o).unwrap()
}
fn check_hollow(count: usize) {
    let result = hollow(count);
    let o = ShellBooleanOptions::default();
    assert_eq!(result.shells().len(), 1 + count);
    let signs: Vec<_> = result
        .shells()
        .iter()
        .map(|s| measure_shell(s).unwrap().volume_mm3.is_sign_positive())
        .collect();
    assert_eq!(signs.iter().filter(|&&x| x).count(), 1);
    assert_eq!(
        NativeSolid::from_signed_shells(result.shells().to_vec(), o)
            .unwrap()
            .shells(),
        result.shells()
    );
    let pi = std::f64::consts::PI;
    let mut expected = 320. * 260. * 240. - pi * 24. * 24. * 80.;
    let mut area = 2. * (320. * 260. + 260. * 240. + 320. * 240.) + 2. * pi * 24. * (24. + 80.);
    if count == 2 {
        expected -= pi * 16. * 16. * 65.;
        area += 2. * pi * 16. * (16. + 65.);
    }
    assert!((result.measure().volume_mm3 - expected).abs() < 1e-4);
    assert!((result.measure().area_mm2 - area).abs() < 1e-4);
    // The old APIs deliberately remain single-positive-shell APIs.
    assert!(export_edited_solid(&result).is_err());
    for (i, s) in result.shells().iter().enumerate() {
        assert_eq!(export_edited_shell(s).is_ok(), signs[i]);
    }
    let e = export_edited_solid_with_voids(&result).unwrap();
    assert!(e.max_edge_bound_mm <= o.tolerance_mm);
    assert!(e.text.contains("BREP_WITH_VOIDS("));
    assert_eq!(e.text.matches("=ORIENTED_CLOSED_SHELL(").count(), count);
    assert_eq!(e.boundaries.len(), count + 1);
    let file = StepFile::parse(&e.text).unwrap();
    let r = file.edited_native_solid_with_voids(e.solid_id).unwrap();
    assert_eq!(r.shells().len(), count + 1);
    let m = r.measure();
    assert!((m.volume_mm3 - result.measure().volume_mm3).abs() < 1e-4);
    assert!((m.area_mm2 - result.measure().area_mm2).abs() < 1e-4);
    assert!(dist(m.centroid_mm, result.measure().centroid_mm) < 1e-6);
    let mut signed = 0;
    for (i, map) in e.boundaries.iter().enumerate() {
        let old = &result.shells()[map.source_shell_index];
        let got = &r.shells()[i];
        let old_m = measure_shell(old).unwrap();
        let got_m = measure_shell(got).unwrap();
        assert_eq!(
            old_m.volume_mm3.is_sign_positive(),
            got_m.volume_mm3.is_sign_positive()
        );
        signed += usize::from(got_m.volume_mm3 < 0.);
        assert_eq!(
            (
                old.genus(),
                old.faces().len(),
                old.edges().len(),
                old.vertex_count()
            ),
            (
                got.genus(),
                got.faces().len(),
                got.edges().len(),
                got.vertex_count()
            )
        );
        for f in old.faces() {
            let q = got
                .faces()
                .iter()
                .find(|z| z.id == map.faces[&f.id])
                .unwrap();
            assert_eq!(f.region.surface(), q.region.surface());
        }
        assert!(got
            .edges()
            .iter()
            .all(|edge| edge.evidence.lift_gap_bound_mm <= o.tolerance_mm));
    }
    assert_eq!(signed, count);
    assert_eq!(
        e.source_faces.len(),
        result
            .shells()
            .iter()
            .map(|s| s.faces().len())
            .sum::<usize>()
    );
    let void = e.boundaries.iter().find_map(|x| x.orientation_id).unwrap();
    let prefix = format!("#{void}=");
    let line = e.text.lines().find(|x| x.starts_with(&prefix)).unwrap();
    let wrong = e.text.replace(line, &line.replace(".F.", ".T."));
    assert!(matches!(
        StepFile::parse(&wrong)
            .unwrap()
            .edited_native_solid_with_voids(e.solid_id),
        Err(EditedVoidStepError::OrientationRecord { .. })
    ));
    let solid_prefix = format!("#{}=", e.solid_id);
    let line = e
        .text
        .lines()
        .find(|x| x.starts_with(&solid_prefix))
        .unwrap();
    let marker = format!("#{void}");
    let duplicate = e
        .text
        .replace(line, &line.replace(&marker, &format!("{marker},{marker}")));
    assert!(matches!(
        StepFile::parse(&duplicate)
            .unwrap()
            .edited_native_solid_with_voids(e.solid_id),
        Err(EditedVoidStepError::BoundaryInventory)
    ));
    if let Some(dir) = std::env::var_os("WX_NATIVE_VOID_STEP_EMIT") {
        let dir = std::path::PathBuf::from(dir);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join(format!("void-{count}.stp")), &e.text).unwrap();
    }
    println!("NATIVE_VOID_STEP count={count} volume={:.12} area={:.12} centroid={:.12},{:.12},{:.12} bound={:.12e}",m.volume_mm3,m.area_mm2,m.centroid_mm[0],m.centroid_mm[1],m.centroid_mm[2],e.max_edge_bound_mm);
}
#[test]
fn native_one_curved_closed_void_strict_whole_material_step() {
    check_hollow(1);
}
#[test]
fn native_two_disjoint_curved_voids_strict_whole_material_step() {
    check_hollow(2);
}
