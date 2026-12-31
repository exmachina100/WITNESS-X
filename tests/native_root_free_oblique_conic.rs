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

#[test]
fn root_free_near_wall_oblique_round_cut() {
    check_root_free_near_wall(1.);
}
#[test]
fn root_free_near_wall_true_part_scale() {
    check_root_free_near_wall(4.);
}

fn check_root_free_near_wall(factor: f64) {
    // Independent public synthetic: axis (2,3,6)/7. At the upper
    // plane the true projected x maximum is 120+50*sqrt(10/9)
    // <174, but the exact quarter's control polygon reaches >174.
    // Both caps clear both slab planes and no side-wall contact exists.
    let a = app_box([174., 250., 60.], factor);
    let b = round([70., 50., -90.], [2., 3., 6.], [50.; 2], 250., factor);
    let before = (a.clone(), b.clone());
    let va = 174. * 250. * 60. * factor.powi(3);
    let vb = std::f64::consts::PI * 50. * 50. * 250. * factor.powi(3);
    let shared = std::f64::consts::PI * 50. * 50. * 70. * factor.powi(3);
    let mut failures = vec![];
    for (op, want, genus) in [
        (Union, va + vb - shared, 0),
        (Difference, va - shared, 1),
        (Intersection, shared, 0),
    ] {
        match boolean_shells_flush(&a, &b, op, ShellBooleanOptions::default()) {
            Ok(s) => {
                let sh = &s.shells()[0];
                assert_eq!(s.shells().len(), 1);
                assert_eq!(sh.genus(), genus);
                let originals = [&a, &b];
                for f in sh.faces() {
                    let source = s.face_source(0, f.id).unwrap();
                    let original = originals[source.operand]
                        .faces()
                        .iter()
                        .find(|x| x.id == source.face_id)
                        .unwrap();
                    assert_eq!(original.region.surface(), f.region.surface());
                }
                let peak = sh.faces().iter().map(|f| f.arcs.len()).max().unwrap();
                let vol = s.measure().volume_mm3;
                let gap = sh
                    .edges()
                    .iter()
                    .map(|e| e.evidence.lift_gap_bound_mm)
                    .fold(0., f64::max);
                assert!((vol - want).abs() < 1e-8 * want);
                assert!(gap <= ShellBooleanOptions::default().tolerance_mm);
                println!("RAW_ROOT_FREE factor={factor} {op:?} volume={vol:.12} area={:.12} F/E/V={}/{}/{} genus={genus} max_gap={gap:.12e} peak={peak}",s.measure().area_mm2,sh.faces().len(),sh.edges().len(),sh.vertex_count());
                if peak >= 32 {
                    failures.push(op);
                }
            }
            Err(e) => {
                println!(
                    "RAW_ROOT_FREE_REFUSED factor={factor} {op:?}: {}",
                    format!("{e:?}").chars().take(300).collect::<String>()
                );
                failures.push(op);
            }
        }
    }
    assert_eq!(before, (a, b));
    assert!(failures.is_empty(), "{failures:?}");
}

#[test]
fn strict_edited_quadratic_round_source_at_two_physical_scales() {
    let mut refused = vec![];
    for factor in [1., 4.] {
        let b = round([70., 50., -90.], [2., 3., 6.], [50.; 2], 250., factor);
        if !check_strict_quadratic_step(&b, &format!("tool-{factor}")) {
            refused.push(factor);
        }
    }
    assert!(refused.is_empty(), "{refused:?}");
}
#[test]
fn strict_edited_quadratic_boolean_sources_at_two_physical_scales() {
    let mut refused = vec![];
    for factor in [1., 4.] {
        let a = app_box([174., 250., 60.], factor);
        let b = round([70., 50., -90.], [2., 3., 6.], [50.; 2], 250., factor);
        for op in [Union, Difference, Intersection] {
            let s = boolean_shells_flush(&a, &b, op, ShellBooleanOptions::default()).unwrap();
            let [sh] = s.shells() else {
                panic!("one positive public source shell")
            };
            let tag = format!("{op:?}-{factor}");
            if !check_strict_quadratic_step(sh, &tag) {
                refused.push(tag);
            }
        }
    }
    assert!(refused.is_empty(), "{refused:?}");
}
fn check_strict_quadratic_step(sh: &NativeHoledTrimShell, tag: &str) -> bool {
    use witness_x::{
        shell_boolean::measure_shell,
        step::{export_edited_shell_with_tolerance, StepFile, Value},
    };
    let tol = ShellBooleanOptions::default().tolerance_mm;
    match export_edited_shell_with_tolerance(sh, tol) {
        Ok(out) => {
            assert!(out.max_edge_bound_mm <= tol);
            let parsed = StepFile::parse(&out.text).unwrap();
            let read = parsed
                .edited_native_shell_with_tolerance(out.solid_id, tol)
                .unwrap();
            let mut quadratic = vec![];
            for &eid in out.edges.values() {
                let e = parsed.entity(eid).unwrap().component("EDGE_CURVE").unwrap();
                let Value::Ref(sc) = e[3] else {
                    panic!("edge surface curve");
                };
                let sc = parsed
                    .entity(sc)
                    .unwrap()
                    .component("SURFACE_CURVE")
                    .unwrap();
                let Value::Ref(cid) = sc[1] else {
                    panic!("shared 3D curve");
                };
                let c = parsed.curve(cid).unwrap();
                if c.axis().degree() == 2 {
                    assert_eq!(c.poles().len(), 3);
                    quadratic.push((cid, c));
                }
            }
            assert!(
                !quadratic.is_empty(),
                "strict fallback must preserve original rational quadratic controls"
            );
            // The direct 3D curve must have an original source owner, not
            // merely be a close but differently stored rational curve.
            if tag == "tool-1" {
                let (cid, c) = quadratic
                    .iter()
                    .find(|(_, c)| c.weights()[1] != 1.)
                    .unwrap();
                let prefix = format!("#{cid}=");
                let old = out.text.lines().find(|l| l.starts_with(&prefix)).unwrap();
                let mark = "RATIONAL_B_SPLINE_CURVE((";
                let start = old.find(mark).unwrap() + mark.len();
                let end = start + old[start..].find("))").unwrap();
                let mut weights = c.weights().to_vec();
                weights[1] += 1e-12;
                let altered = format!(
                    "{}{}{}",
                    &old[..start],
                    weights
                        .iter()
                        .map(|w| format!("{w:.17e}"))
                        .collect::<Vec<_>>()
                        .join(","),
                    &old[end..]
                );
                let changed = out.text.replace(old, &altered);
                let tampered = StepFile::parse(&changed).unwrap();
                let changed_curve = tampered.curve(*cid).unwrap();
                assert_ne!(changed_curve.weights(), c.weights());
                for i in 0..=16 {
                    let t = i as f64 / 16.;
                    let a = c.jet_ordered(t, 0).unwrap()[0];
                    let b = changed_curve.jet_ordered(t, 0).unwrap()[0];
                    assert!((a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]) < tol);
                }
                assert!(tampered
                    .edited_native_shell_with_tolerance(out.solid_id, tol)
                    .is_err());
            }
            if let Some(dir) = std::env::var_os("WX_STRICT_STEP_EMIT") {
                let dir = std::path::PathBuf::from(dir);
                std::fs::create_dir_all(&dir).unwrap();
                std::fs::write(dir.join(format!("{tag}.stp")), &out.text).unwrap();
            }
            assert_eq!(
                (
                    sh.genus(),
                    sh.faces().len(),
                    sh.edges().len(),
                    sh.vertex_count()
                ),
                (
                    read.genus(),
                    read.faces().len(),
                    read.edges().len(),
                    read.vertex_count()
                )
            );
            let before = measure_shell(sh).unwrap();
            let after = measure_shell(&read).unwrap();
            assert!((before.volume_mm3 - after.volume_mm3).abs() < 1e-8 * before.volume_mm3);
            let max = read
                .edges()
                .iter()
                .map(|e| e.evidence.lift_gap_bound_mm)
                .fold(0., f64::max);
            assert!(max <= tol);
            println!(
                "STRICT_LOW_DEGREE_STEP {tag} bound={:.12e} readback={max:.12e} rational_edges={}",
                out.max_edge_bound_mm,
                quadratic.len()
            );
            true
        }
        Err(e) => {
            println!("STRICT_LOW_DEGREE_STEP_REFUSED {tag}: {e:?}");
            false
        }
    }
}
