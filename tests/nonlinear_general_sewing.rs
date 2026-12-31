use witness_x::{
    brep_boolean::NativeBooleanOperation::Difference,
    nurbs::Surface,
    sewing::{sew_closed_native_region_shell, NativeSewError, NativeSewFace},
    shell_boolean::{boolean_shells_flush, measure_shell, ShellBooleanOptions},
    solid_fillet::OrthogonalBoxSolid,
    step::{export_edited_shell, StepError, StepFile, Value},
    trim::FreeTrimRegion,
};

fn faces() -> Vec<NativeSewFace> {
    let b = OrthogonalBoxSolid::new([0.; 3], [40., 30., 20.]).unwrap();
    let e = b.shell().faces()[5].arcs[0].edge_id;
    b.build_nonlinear_rational_rolling_south_top_envelope(e, 1., 0.25)
        .unwrap()
        .faces()
        .to_vec()
}

fn check_topology(faces: &[NativeSewFace]) {
    let s = sew_closed_native_region_shell(faces, 1e-7).unwrap();
    assert_eq!(s.faces(), faces);
    assert_eq!(
        (
            s.faces().len(),
            s.edges().len(),
            s.vertex_count(),
            s.genus()
        ),
        (7, 15, 10, 0)
    );
    assert_eq!(s.euler_characteristic(), 2);
    assert!(!s.enclosure_verified());
    let m = measure_shell(&s).unwrap();
    assert!((m.volume_mm3 - 23927.34233330008).abs() < 1e-6, "{m:?}");
    assert!((m.area_mm2 - 5150.027658713595).abs() < 1e-5, "{m:?}");
    let gap = s
        .edges()
        .iter()
        .map(|e| e.evidence.lift_gap_bound_mm)
        .fold(0., f64::max);
    eprintln!(
        "re-sew volume {:.15}, area {:.15}, whole seam max {:.3e}",
        m.volume_mm3, m.area_mm2, gap
    );
    for e in s.edges() {
        assert!(e.evidence.lift_gap_bound_mm <= 1e-7);
        assert!(e.evidence.max_sample_gap_mm <= e.evidence.lift_gap_bound_mm);
    }
}

#[test]
fn general_resew_same_original_faces_and_proper_frame() {
    let f = faces();
    check_topology(&f);
    let worlds: [fn([f64; 3]) -> [f64; 3]; 3] = [
        |p| {
            [
                0.6 * p[0] - 0.8 * p[1] + 10.,
                0.8 * p[0] + 0.6 * p[1] - 5.,
                p[2] + 8.,
            ]
        },
        |p| [40. - p[0], p[1], 20. - p[2]], // reverse physical rolling direction, proper frame
        |p| [p[2], p[0], p[1]],             // permute axial direction, proper frame
    ];
    for world in worlds {
        let transformed: Vec<_> = f
            .iter()
            .map(|f| {
                let s = f.region.surface();
                let support = Surface::new(
                    s.axes().0.clone(),
                    s.axes().1.clone(),
                    s.poles().iter().copied().map(world).collect(),
                    s.weights().to_vec(),
                )
                .unwrap();
                NativeSewFace {
                    region: FreeTrimRegion::new(support, f.region.loops()[0].clone(), vec![])
                        .unwrap(),
                    ..f.clone()
                }
            })
            .collect();
        check_topology(&transformed);
    }
}

#[test]
fn general_resew_rejects_perturbed_high_boundary() {
    let mut f = faces();
    let band = f.iter_mut().find(|f| f.id == 7).unwrap();
    let s = band.region.surface();
    let mut poles = s.poles().to_vec();
    poles[5][2] += 0.001;
    let bad = Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        poles,
        s.weights().to_vec(),
    )
    .unwrap();
    band.region = FreeTrimRegion::new(bad, band.region.loops()[0].clone(), vec![]).unwrap();
    let refused = sew_closed_native_region_shell(&f, 1e-7).unwrap_err();
    assert!(
        matches!(refused, NativeSewError::Seam{
        source:witness_x::intersection::PcurveError::Tolerance{lift_gap_bound_mm,..},..
    } if lift_gap_bound_mm>1e-7),
        "{refused:?}"
    );
}

fn check_step(shell: &witness_x::sewing::NativeHoledTrimShell, name: &str) {
    let e = export_edited_shell(shell).unwrap();
    assert!(e.max_edge_bound_mm <= 1e-6);
    let file = StepFile::parse(&e.text).unwrap();
    let read = file.edited_native_shell(e.solid_id).unwrap();
    let as_ref = |v: &Value| match v {
        Value::Ref(id) => *id,
        _ => panic!("reference"),
    };
    let mut high_uv_count = 0;
    for &pc_id in e.pcurves.values() {
        let pc = file.entity(pc_id).unwrap().component("PCURVE").unwrap();
        let rep = file
            .entity(as_ref(&pc[2]))
            .unwrap()
            .component("DEFINITIONAL_REPRESENTATION")
            .unwrap();
        let Value::List(items) = &rep[1] else {
            panic!("representation items")
        };
        let uv_id = as_ref(&items[0]);
        let entity = file.entity(uv_id).unwrap();
        if entity
            .component("B_SPLINE_CURVE_WITH_KNOTS")
            .is_some_and(|a| a.get(1) == Some(&Value::Integer(5)))
        {
            assert!(
                matches!(file.uv_spline(uv_id),Err(StepError::UnsupportedEntity(id)) if id==uv_id)
            );
            high_uv_count += 1;
        }
    }
    assert_eq!(high_uv_count, 2); // old public parser remains strict
                                  // Mutate an actual serialized degree-nine 3D edge interior pole.
                                  // Even a syntactically valid curve with preserved endpoints must not
                                  // be admitted in place of the exact owning native tensor boundary.
    let mut tampered = false;
    for &eid in e.edges.values() {
        let ed = file.entity(eid).unwrap().component("EDGE_CURVE").unwrap();
        let sc = file
            .entity(as_ref(&ed[3]))
            .unwrap()
            .component("SURFACE_CURVE")
            .unwrap();
        let ce = file.entity(as_ref(&sc[1])).unwrap();
        if let Some(c) = ce.component("B_SPLINE_CURVE") {
            if c[0] != Value::Integer(9) {
                continue;
            }
            let Value::List(ids) = &c[1] else {
                panic!("curve poles")
            };
            let pid = as_ref(&ids[5]);
            let point = file
                .entity(pid)
                .unwrap()
                .component("CARTESIAN_POINT")
                .unwrap();
            let Value::List(p) = &point[1] else {
                panic!("position")
            };
            let number = |v: &Value| match v {
                Value::Real(x) => *x,
                Value::Integer(x) => *x as f64,
                _ => panic!("coordinate"),
            };
            let replacement = format!(
                "#{pid}=CARTESIAN_POINT('',({:.17e},{:.17e},{:.17e}));",
                number(&p[0]),
                number(&p[1]),
                number(&p[2]) + 0.001
            );
            let record = e
                .text
                .lines()
                .find(|line| line.starts_with(&format!("#{pid}=")))
                .unwrap();
            let altered = e.text.replacen(record, &replacement, 1);
            let other = StepFile::parse(&altered).unwrap();
            assert!(other.edited_native_shell(e.solid_id).is_err());
            tampered = true;
            break;
        }
    }
    assert!(tampered);
    assert_eq!(read.faces().len(), shell.faces().len());
    assert_eq!(read.edges().len(), shell.edges().len());
    assert_eq!(read.vertex_count(), shell.vertex_count());
    assert!(
        (measure_shell(&read).unwrap().volume_mm3 - measure_shell(shell).unwrap().volume_mm3).abs()
            < 1e-5
    );
    assert!(e.text.matches("B_SPLINE_CURVE(9,").count() >= 2);
    if let Some(dir) = std::env::var_os("WX_NONLINEAR_GENERAL_STEP_DIR") {
        std::fs::write(std::path::PathBuf::from(dir).join(name), &e.text).unwrap();
    }
    let m = measure_shell(shell).unwrap();
    eprintln!(
        "NATIVE_STEP {name} {:.17} {:.17} {:.17} {:.17} {:.17}",
        m.volume_mm3, m.area_mm2, m.centroid_mm[0], m.centroid_mm[1], m.centroid_mm[2]
    );
    eprintln!(
        "{name} {} bytes, exact shared edge max {:.3e}",
        e.text.len(),
        e.max_edge_bound_mm
    );
}
#[test]
fn direct_exact_step_roundtrip() {
    let f = faces();
    let source = sew_closed_native_region_shell(&f, 1e-7).unwrap();
    check_step(&source, "rolling-source.stp");
}
#[test]
fn harmless_cut_clear_of_rolling_band_and_exact_step_roundtrip() {
    let f = faces();
    let source = sew_closed_native_region_shell(&f, 1e-7).unwrap();
    let tool = OrthogonalBoxSolid::new([20., 20., 15.], [25., 25., 22.]).unwrap();
    let cut = boolean_shells_flush(
        &source,
        tool.shell(),
        Difference,
        ShellBooleanOptions::default(),
    )
    .unwrap();
    let [out] = cut.shells() else {
        panic!("one connected shell required")
    };
    let m = measure_shell(out).unwrap();
    assert!(
        (m.volume_mm3 - (23927.34233330008 - 125.)).abs() < 1e-5,
        "{m:?}"
    );
    assert_eq!(out.genus(), 0);
    eprintln!(
        "clear actual cut {}F {}E {}V volume {:.17}",
        out.faces().len(),
        out.edges().len(),
        out.vertex_count(),
        m.volume_mm3
    );
    let retained = out
        .faces()
        .iter()
        .find(|x| x.region.surface() == f[6].region.surface())
        .unwrap();
    assert_eq!(retained.region, f[6].region);
    assert_eq!(cut.face_source(0, retained.id).unwrap().face_id, f[6].id);
    check_step(out, "rolling-cut.stp");
}
