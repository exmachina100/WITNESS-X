use std::fmt::Write;
use witness_x::{
    brep_boolean::NativeBooleanOperation::Difference,
    cylinder_boolean::{
        build_native_cylinder, offset_cylinder_through_difference, NativeCylinderSpec,
    },
    nurbs::{Axis, Surface},
    sewing::{sew_closed_native_region_shell, NativeHoledTrimShell},
    shell_boolean::{
        boolean_shells, boolean_shells_flush, boolean_shells_regularized, ShellBooleanError,
        ShellBooleanOptions,
    },
    step::{export_edited_shell_with_tolerance, export_edited_solid, StepFile},
    trim::{FreeTrimRegion, TrimLocation},
};
const TOL: f64 = 1e-7;
fn options() -> ShellBooleanOptions {
    ShellBooleanOptions {
        tolerance_mm: TOL,
        ..ShellBooleanOptions::default()
    }
}
fn specs() -> [NativeCylinderSpec; 2] {
    [
        NativeCylinderSpec {
            center_mm: [0., 0.],
            radius_mm: 2.,
            z_mm: [0., 3.],
        },
        NativeCylinderSpec {
            center_mm: [0.5, 0.],
            radius_mm: 1.,
            z_mm: [0., 3.],
        },
    ]
}
fn cylinders(
    a: NativeCylinderSpec,
    b: NativeCylinderSpec,
) -> (NativeHoledTrimShell, NativeHoledTrimShell) {
    let a = build_native_cylinder(a, TOL).unwrap();
    let b = build_native_cylinder(b, TOL).unwrap();
    (
        sew_closed_native_region_shell(a.shell().faces(), TOL).unwrap(),
        sew_closed_native_region_shell(b.shell().faces(), TOL).unwrap(),
    )
}
fn renamed(s: &NativeHoledTrimShell, off: u64) -> NativeHoledTrimShell {
    let mut faces = s.faces().to_vec();
    for f in &mut faces {
        f.id = off + 7 - f.id;
        for a in &mut f.arcs {
            a.edge_id += off * 10;
            a.vertices = a.vertices.map(|v| v + off * 100);
        }
    }
    faces.reverse();
    sew_closed_native_region_shell(&faces, TOL).unwrap()
}
fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.into_iter()
        .zip(b)
        .fold(0.0_f64, |d, (x, y)| d.hypot(x - y))
}
#[test]
fn exact_eccentric_through_regularized_preserves_source_and_actual_geometry() {
    let cases = [
        ("G18-eccentric-origin", specs()),
        (
            "G18-eccentric-shifted",
            [
                NativeCylinderSpec {
                    center_mm: [3., -2.],
                    radius_mm: 3.,
                    z_mm: [-1., 4.],
                },
                NativeCylinderSpec {
                    center_mm: [3.5, -2.25],
                    radius_mm: 1.25,
                    z_mm: [-1., 4.],
                },
            ],
        ),
    ];
    let mut rows=String::from("case,cx,cy,r,tx,ty,tr,zlo,zhi,faces,edges,vertices,genus,volume,area,centroid_x,centroid_y,centroid_z,lift,radial\n");
    let mut points = String::from("case,x,y,z,state\n");
    let mut rim_points = String::from("case,face,ring,arc,station,x,y,z\n");
    for (idx, (name, [stock, tool])) in cases.into_iter().enumerate() {
        let (a, b) = cylinders(stock, tool);
        let (a, b) = if idx == 0 {
            (a, b)
        } else {
            (renamed(&a, 100), renamed(&b, 300))
        };
        let before = (a.clone(), b.clone());
        assert!(boolean_shells(&a, &b, Difference, options()).is_err());
        let specialized = offset_cylinder_through_difference(
            &build_native_cylinder(stock, TOL).unwrap(),
            &[build_native_cylinder(tool, TOL).unwrap()],
            TOL,
        )
        .unwrap();
        assert_eq!(specialized.shell().genus(), 1);
        assert_eq!(
            boolean_shells_flush(&a, &b, Difference, options())
                .unwrap()
                .shells()[0]
                .genus(),
            1
        );
        let regular = boolean_shells_regularized(&a, &b, Difference, options());
        println!(
            "{name} regularized={:?}",
            regular.as_ref().map(|s| s.measure())
        );
        let out = regular.expect(
            "exact full-height contained native eccentric cylinder Difference must regularize",
        );
        let [shell] = out.shells() else {
            panic!("single positive shell")
        };
        assert_eq!(
            (
                shell.faces().len(),
                shell.edges().len(),
                shell.vertex_count(),
                shell.euler_characteristic(),
                shell.genus()
            ),
            (10, 24, 16, 0, 1)
        );
        let m = out.measure();
        let pi = std::f64::consts::PI;
        let height = stock.z_mm[1] - stock.z_mm[0];
        let r = stock.radius_mm;
        let t = tool.radius_mm;
        assert!((m.volume_mm3 - pi * (r * r - t * t) * height).abs() < 1e-8);
        assert!((m.area_mm2 - 2. * pi * (r * r - t * t + (r + t) * height)).abs() < 1e-8);
        let centroid = [
            (r * r * stock.center_mm[0] - t * t * tool.center_mm[0]) / (r * r - t * t),
            (r * r * stock.center_mm[1] - t * t * tool.center_mm[1]) / (r * r - t * t),
            (stock.z_mm[0] + stock.z_mm[1]) * 0.5,
        ];
        assert!(dist(m.centroid_mm, centroid) < 1e-8);
        let mut caps = vec![];
        let mut radial = 0.0_f64;
        for f in shell.faces() {
            let source = out.face_source(0, f.id).unwrap();
            let original = [&a, &b][source.operand]
                .faces()
                .iter()
                .find(|x| x.id == source.face_id)
                .unwrap();
            assert_eq!(f.region.surface(), original.region.surface());
            assert_eq!(f.reversed, original.reversed ^ (source.operand == 1));
            if f.region.loops().len() == 2 {
                assert_eq!(source.operand, 0);
                assert_eq!(f.region.loops()[0], original.region.loops()[0]);
                let z = f.region.surface().poles()[0][2];
                let inner = b
                    .faces()
                    .iter()
                    .find(|x| x.region.surface().poles().iter().all(|p| p[2] == z))
                    .unwrap();
                let reverse = inner.region.loops()[0]
                    .iter()
                    .rev()
                    .map(|c| c.reversed_bezier().unwrap())
                    .collect::<Vec<_>>();
                assert_eq!(f.region.loops()[1], reverse);
                for (ring_i, (ring, sp)) in f.region.loops().iter().zip([stock, tool]).enumerate() {
                    for (arc_i, c) in ring.iter().enumerate() {
                        for k in 0..=20 {
                            let [u, v] = c.axis().domain();
                            let uv = c.jet(u + (v - u) * k as f64 / 20.).unwrap()[0];
                            let pt = f.region.surface().jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                            writeln!(
                                rim_points,
                                "{name},{},{ring_i},{arc_i},{k},{:.17e},{:.17e},{:.17e}",
                                f.id, pt[0], pt[1], pt[2]
                            )
                            .unwrap();
                            radial = radial.max(
                                ((pt[0] - sp.center_mm[0]).hypot(pt[1] - sp.center_mm[1])
                                    - sp.radius_mm)
                                    .abs(),
                            );
                        }
                    }
                }
                caps.push(f);
            } else {
                assert_eq!(f.region, original.region);
            }
        }
        assert_eq!(caps.len(), 2);
        assert!(radial < 1e-11);
        let mut lift = 0.0_f64;
        for e in shell.edges() {
            assert!(e.evidence.lift_gap_bound_mm <= TOL);
            lift = lift.max(e.evidence.lift_gap_bound_mm);
            let pair = e.uses.map(|u| {
                (
                    shell.faces().iter().find(|x| x.id == u.face_id).unwrap(),
                    u.arc_index,
                )
            });
            let reversed = pair[0].0.arcs[pair[0].1].vertices != pair[1].0.arcs[pair[1].1].vertices;
            for k in 0..=16 {
                let t = k as f64 / 16.;
                let samples = std::array::from_fn::<_, 2, _>(|i| {
                    let (f, j) = pair[i];
                    let c = f.region.loops().iter().flatten().nth(j).unwrap();
                    let [a, b] = c.axis().domain();
                    let t = if i == 1 && reversed { 1. - t } else { t };
                    let uv = c.jet(a + (b - a) * t).unwrap()[0];
                    f.region.surface().jet_ordered(uv[0], uv[1], 0).unwrap()[0][0]
                });
                assert!(dist(samples[0], samples[1]) <= e.evidence.lift_gap_bound_mm);
            }
        }
        assert!(lift <= 1e-8);
        for i in -4..=4 {
            for j in -4..=4 {
                let uv = [
                    stock.center_mm[0] + r * f64::from(i) * 0.26,
                    stock.center_mm[1] + r * f64::from(j) * 0.27,
                ];
                let outer = (uv[0] - stock.center_mm[0]).hypot(uv[1] - stock.center_mm[1]);
                let inner = (uv[0] - tool.center_mm[0]).hypot(uv[1] - tool.center_mm[1]);
                if (outer - r).abs() < 1e-5 || (inner - t).abs() < 1e-5 {
                    continue;
                }
                let xy = caps[0].region.classify(uv).unwrap();
                assert_eq!(xy, caps[1].region.classify(uv).unwrap());
                assert_eq!(
                    xy,
                    if outer < r && inner > t {
                        TrimLocation::Inside
                    } else {
                        TrimLocation::Outside
                    }
                );
                for v in [-0.2, 0.25, 0.75, 1.2] {
                    let z = stock.z_mm[0] + v * height;
                    let state = if v > 0. && v < 1. && xy == TrimLocation::Inside {
                        "inside"
                    } else {
                        "outside"
                    };
                    writeln!(
                        points,
                        "{name},{:.17e},{:.17e},{z:.17e},{state}",
                        uv[0], uv[1]
                    )
                    .unwrap();
                }
            }
        }
        let step = export_edited_solid(&out).unwrap();
        let precise = export_edited_shell_with_tolerance(shell, 1e-8).unwrap();
        for export in [&step, &precise] {
            let read = StepFile::parse(&export.text)
                .unwrap()
                .edited_native_shell(export.solid_id)
                .unwrap();
            assert_eq!(
                (
                    read.faces().len(),
                    read.edges().len(),
                    read.vertex_count(),
                    read.genus()
                ),
                (10, 24, 16, 1)
            );
            let rm = witness_x::shell_boolean::measure_shell(&read).unwrap();
            assert!(
                (rm.volume_mm3 - m.volume_mm3).abs() < 1e-8
                    && (rm.area_mm2 - m.area_mm2).abs() < 1e-8
            );
        }
        if let Ok(dir) = std::env::var("WX_REGULARIZED_ECCENTRIC_EVIDENCE") {
            let d = std::path::Path::new(&dir);
            std::fs::create_dir_all(d).unwrap();
            std::fs::write(d.join(format!("{name}.stp")), &step.text).unwrap();
            std::fs::write(d.join(format!("{name}-strict.stp")), &precise.text).unwrap();
        }
        writeln!(rows,"{name},{},{},{},{},{},{},{},{},10,24,16,1,{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{lift:.17e},{radial:.17e}",stock.center_mm[0],stock.center_mm[1],r,tool.center_mm[0],tool.center_mm[1],t,stock.z_mm[0],stock.z_mm[1],m.volume_mm3,m.area_mm2,m.centroid_mm[0],m.centroid_mm[1],m.centroid_mm[2]).unwrap();
        assert_eq!((a, b), before);
    }
    if let Ok(dir) = std::env::var("WX_REGULARIZED_ECCENTRIC_EVIDENCE") {
        let d = std::path::Path::new(&dir);
        for (n, s) in [
            ("native.csv", rows),
            ("classifications.csv", points),
            ("native-rims.csv", rim_points),
        ] {
            std::fs::write(d.join(n), s).unwrap();
        }
    }
}
#[test]
fn exact_profile_does_not_admit_tangent_inward_or_folded_operands() {
    let [stock, tool] = specs();
    let (a, b) = cylinders(stock, tool);
    let mut faces = b.faces().to_vec();
    for f in &mut faces {
        f.reversed = !f.reversed;
    }
    let inward = sew_closed_native_region_shell(&faces, TOL).unwrap();
    assert!(matches!(
        boolean_shells_regularized(&a, &inward, Difference, options()),
        Err(ShellBooleanError::InvalidOperand { .. })
    ));
    let (_, tangent) = cylinders(
        stock,
        NativeCylinderSpec {
            center_mm: [1., 0.],
            ..tool
        },
    );
    assert!(boolean_shells_regularized(&a, &tangent, Difference, options()).is_err());
    let mut faces = b.faces().to_vec();
    let f = &mut faces[0];
    let src = f.region.surface();
    let (mut poles, mut weights) = (Vec::new(), Vec::new());
    for j in 0..3 {
        for i in 0..3 {
            let mut p = src.poles()[i];
            p[2] = 1.5 * j as f64;
            if i == 1 && j == 1 {
                p[2] = 10.;
            }
            poles.push(p);
            weights.push(src.weights()[i]);
        }
    }
    let s = Surface::new(
        src.axes().0.clone(),
        Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
        poles,
        weights,
    )
    .unwrap();
    f.region = FreeTrimRegion::new(s, f.region.loops()[0].clone(), vec![]).unwrap();
    let folded = sew_closed_native_region_shell(&faces, TOL).expect("actual sewn fold fixture");
    assert!(boolean_shells_regularized(&a, &folded, Difference, options()).is_err());
}
