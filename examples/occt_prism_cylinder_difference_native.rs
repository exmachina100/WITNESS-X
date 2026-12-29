//! Execute original G20/G18 native fixtures, preserving actual input and result geometry.
use std::{fs, io::Write, path::Path};
use witness_x::{
    cylinder_boolean::{
        build_native_cylinder, cylinder_boolean, CylinderBooleanError, CylinderBooleanOp,
        NativeCylinderSpec,
    },
    graph_lens::{
        extrude_native_planar_region, NativePlanarExtrusionError, NativePlanarExtrusionSpec,
    },
    nurbs::{Axis, Surface},
    sewing::{NativeSewEdge, NativeSewFace},
    trim::{FreeTrimRegion, TrimLocation, UvCurve},
    Point,
};

// Identical G20 fixture constructors from tests/native_planar_extrusion.rs,
// accepted core20 blob aa68d0f1c3d416c86750d517bb219492ee831a50.
fn axis(d: usize, lo: f64, hi: f64) -> Axis {
    Axis::new(d, [vec![lo; d + 1], vec![hi; d + 1]].concat()).unwrap()
}
fn spec(axes: [usize; 3], signs: [i8; 2], length: f64) -> NativePlanarExtrusionSpec {
    NativePlanarExtrusionSpec {
        axes,
        uv_signs: signs,
        signed_distance_mm: length,
        interior_witness_uv: [0., 0.],
        position_tolerance_mm: 1e-6,
        jet_tolerance_mm_per_native_parameter: 1e-8,
        volume_relative_tolerance: 1e-3,
        max_area_subdivision_depth: 16,
    }
}
fn plane(s: NativePlanarExtrusionSpec) -> Surface {
    let mut poles = vec![];
    for v in [0., 12.] {
        for u in [0., 12.] {
            let mut p = [2., -3., 5.];
            p[s.axes[0]] += u * f64::from(s.uv_signs[0]);
            p[s.axes[1]] += v * f64::from(s.uv_signs[1]);
            poles.push(p);
        }
    }
    Surface::new(axis(1, -6., 6.), axis(1, -6., 6.), poles, vec![1.; 4]).unwrap()
}
fn arc(p: Vec<[f64; 2]>, w: Vec<f64>, k: usize) -> UvCurve {
    UvCurve::new(axis(p.len() - 1, 2. * k as f64, 2. * k as f64 + 1.5), p, w).unwrap()
}
fn ellipse(s: NativePlanarExtrusionSpec) -> FreeTrimRegion {
    let points = [
        [2., 0.],
        [2., 3.],
        [0., 3.],
        [-2., 3.],
        [-2., 0.],
        [-2., -3.],
        [0., -3.],
        [2., -3.],
        [2., 0.],
    ];
    let w = [0.5, 0.5, 1., 0.5, 0.5, 0.5, 1., 0.5, 0.5];
    let ring = (0..4)
        .map(|i| {
            arc(
                points[2 * i..=2 * i + 2].to_vec(),
                w[2 * i..=2 * i + 2].to_vec(),
                i,
            )
        })
        .collect();
    FreeTrimRegion::new(plane(s), ring, vec![]).unwrap()
}
fn rounded(s: NativePlanarExtrusionSpec) -> FreeTrimRegion {
    let ring = vec![
        arc(vec![[4., -2.], [4., 2.]], vec![1.; 2], 0),
        arc(vec![[4., 2.], [4., 3.], [3., 3.]], vec![0.5, 0.5, 1.], 1),
        arc(vec![[3., 3.], [-3., 3.]], vec![1.; 2], 2),
        arc(vec![[-3., 3.], [-4., 3.], [-4., 2.]], vec![0.5, 0.5, 1.], 3),
        arc(vec![[-4., 2.], [-4., -2.]], vec![1.; 2], 4),
        arc(
            vec![[-4., -2.], [-4., -3.], [-3., -3.]],
            vec![0.5, 0.5, 1.],
            5,
        ),
        arc(vec![[-3., -3.], [3., -3.]], vec![1.; 2], 6),
        arc(vec![[3., -3.], [4., -3.], [4., -2.]], vec![0.5, 0.5, 1.], 7),
    ];
    FreeTrimRegion::new(plane(s), ring, vec![]).unwrap()
}

fn source_world(src: &FreeTrimRegion, s: NativePlanarExtrusionSpec, uv: [f64; 2]) -> Point {
    let mut p = src.surface().poles()[0];
    let domain = [
        src.surface().axes().0.domain(),
        src.surface().axes().1.domain(),
    ];
    for k in 0..2 {
        p[s.axes[k]] += f64::from(s.uv_signs[k]) * (uv[k] - domain[k][0]);
    }
    p
}
fn loc(q: TrimLocation) -> &'static str {
    match q {
        TrimLocation::Inside => "inside",
        TrimLocation::Outside => "outside",
        TrimLocation::Boundary => "boundary",
    }
}
fn pstr(p: Point) -> String {
    format!("{:.17e},{:.17e},{:.17e}", p[0], p[1], p[2])
}
fn surface_rows(w: &mut impl Write, id: &str, stage: &str, faces: &[NativeSewFace]) {
    for f in faces {
        let s = f.region.surface();
        let [u0, u1] = s.axes().0.domain();
        let [v0, v1] = s.axes().1.domain();
        let mut count = 0;
        for j in 0..13 {
            let v = v0 + (v1 - v0) * (f64::from(j) + 0.379) / 13.;
            for i in 0..13 {
                let u = u0 + (u1 - u0) * (f64::from(i) + 0.613) / 13.;
                if f.region.classify([u, v]).unwrap() != TrimLocation::Inside {
                    continue;
                }
                let q = s.jet_ordered(u, v, 0).unwrap()[0][0];
                writeln!(w, "{id},{stage},{},{u:.17e},{v:.17e},{}", f.id, pstr(q)).unwrap();
                count += 1;
            }
        }
        assert!(
            count > 0,
            "actual trimmed face must contribute interior source stations"
        );
    }
}
fn edges_rows(
    w: &mut impl Write,
    id: &str,
    stage: &str,
    faces: &[NativeSewFace],
    edges: &[NativeSewEdge],
) {
    for e in edges {
        let x = e.uses[0];
        let f = faces.iter().find(|f| f.id == x.face_id).unwrap();
        let c = f.region.loops().iter().flatten().nth(x.arc_index).unwrap();
        let [lo, hi] = c.axis().domain();
        for i in 0..17 {
            let t = lo + (hi - lo) * f64::from(i) / 16.;
            let uv = c.jet(t).unwrap()[0];
            let p = f.region.surface().jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
            writeln!(w, "{id},{stage},{},{t:.17e},{}", e.id, pstr(p)).unwrap();
        }
    }
}
fn classification_rows(w: &mut impl Write, id: &str, p: Point, l: TrimLocation) {
    writeln!(w, "{id},{},{}", pstr(p), loc(l)).unwrap();
}
fn cylinder_spec(center_mm: [f64; 2], radius_mm: f64, z_mm: [f64; 2]) -> NativeCylinderSpec {
    NativeCylinderSpec {
        center_mm,
        radius_mm,
        z_mm,
    }
}
fn main() {
    let args = std::env::args().collect::<Vec<_>>();
    assert_eq!(args.len(), 3);
    assert_eq!(args[1], "--emit");
    let root = Path::new(&args[2]);
    fs::create_dir_all(root).unwrap();
    let mut cases = fs::File::create(root.join("cases.csv")).unwrap();
    let mut profile = fs::File::create(root.join("profile.csv")).unwrap();
    let mut profile_stations = fs::File::create(root.join("profile-stations.csv")).unwrap();
    let mut surface = fs::File::create(root.join("surface.csv")).unwrap();
    let mut boundary = fs::File::create(root.join("boundary.csv")).unwrap();
    let mut classes = fs::File::create(root.join("classification.csv")).unwrap();
    writeln!(cases,"id,operation,dx,dy,dz,cx,cy,outer,inner,zlo,zhi,faces,edges,vertices,euler,genus,analytic_volume_mm3,native_volume_min_mm3,native_volume_max_mm3,native_status").unwrap();
    writeln!(profile, "id,arc,index,degree,lo,hi,weight,x,y,z").unwrap();
    writeln!(profile_stations, "id,arc,t,x,y,z").unwrap();
    writeln!(surface, "id,stage,face,u,v,x,y,z").unwrap();
    writeln!(boundary, "id,stage,edge,t,x,y,z").unwrap();
    writeln!(classes, "id,x,y,z,classification").unwrap();
    for (id, s, round) in [
        ("G20-ellipse", spec([0, 1, 2], [1, 1], 5.), false),
        ("G20-rounded", spec([2, 0, 1], [-1, 1], -3.5), true),
    ] {
        let src = if round { rounded(s) } else { ellipse(s) };
        let q = extrude_native_planar_region(&src, s).unwrap();
        assert_eq!(q.source(), &src);
        let mut d = [0.; 3];
        d[s.axes[2]] = s.signed_distance_mm;
        let sh = q.shell();
        let v = q.volume_bounds_mm3();
        let exact = if round {
            44. + std::f64::consts::PI
        } else {
            6. * std::f64::consts::PI
        } * s.signed_distance_mm.abs();
        assert!(v[0] <= exact && exact <= v[1] && q.enclosure_verified());
        writeln!(
            cases,
            "{id},prism,{},0,0,0,0,0,0,{},{},{},{},{},{exact:.17e},{:.17e},{:.17e},accepted",
            pstr(d),
            sh.faces().len(),
            sh.edges().len(),
            sh.vertex_count(),
            sh.euler_characteristic(),
            sh.genus(),
            v[0],
            v[1]
        )
        .unwrap();
        for (a, c) in src.loops()[0].iter().enumerate() {
            let [lo, hi] = c.axis().domain();
            for (i, (p, w)) in c.poles().iter().zip(c.weights()).enumerate() {
                let xyz = source_world(&src, s, *p);
                writeln!(
                    profile,
                    "{id},{a},{i},{},{lo:.17e},{hi:.17e},{w:.17e},{}",
                    c.axis().degree(),
                    pstr(xyz)
                )
                .unwrap();
            }
            for i in 0..17 {
                let t = lo + (hi - lo) * f64::from(i) / 16.;
                let p = src.boundary_jet(0, a, t).unwrap()[0];
                writeln!(profile_stations, "{id},{a},{t:.17e},{}", pstr(p)).unwrap();
            }
        }
        surface_rows(&mut surface, id, "result", sh.faces());
        edges_rows(&mut boundary, id, "result", sh.faces(), sh.edges());
        for i in -5..=5 {
            for j in -5..=5 {
                for t in [-0.25, 0.25, 0.625, 1.25] {
                    let u = f64::from(i) * 0.875;
                    let v = f64::from(j) * 0.8125;
                    let mut p = source_world(&src, s, [u, v]);
                    p[s.axes[2]] += t * s.signed_distance_mm;
                    let l = q.classify_point(p).unwrap();
                    if l != TrimLocation::Boundary {
                        classification_rows(&mut classes, id, p, l);
                    }
                }
            }
        }
        for t in [0., 1.] {
            let mut p = source_world(&src, s, [0., 0.]);
            p[s.axes[2]] += t * s.signed_distance_mm;
            let l = q.classify_point(p).unwrap();
            assert_eq!(l, TrimLocation::Boundary);
            classification_rows(&mut classes, id, p, l);
        }
    }
    // Identical G18 fixture values from tests/native_cylinder_boolean.rs,
    // core20 blob 33e91a3ebc46f6e95f1503a42fe128f7707e4e6c.
    for (id, center, outer, inner, z) in [
        ("G18-origin", [0., 0.], 2., 1., [0., 3.]),
        ("G18-shifted", [3., -2.], 3., 1.25, [-1., 4.]),
    ] {
        let a = build_native_cylinder(cylinder_spec(center, outer, z), 1e-7).unwrap();
        let b = build_native_cylinder(cylinder_spec(center, inner, z), 1e-7).unwrap();
        let q = cylinder_boolean(&a, &b, CylinderBooleanOp::Difference, 1e-7).unwrap();
        let sh = q.shell();
        let v = q.volume_bounds_mm3();
        let exact = std::f64::consts::PI * (outer * outer - inner * inner) * (z[1] - z[0]);
        assert!(v[0] <= exact && exact <= v[1] && q.enclosure_verified());
        writeln!(cases,"{id},difference,0,0,0,{},{},{outer},{inner},{},{},{},{},{},{},{},{exact:.17e},{:.17e},{:.17e},accepted",center[0],center[1],z[0],z[1],sh.faces().len(),sh.edges().len(),sh.vertex_count(),sh.euler_characteristic(),sh.genus(),v[0],v[1]).unwrap();
        for (stage, x) in [("target", a.shell()), ("tool", b.shell())] {
            surface_rows(&mut surface, id, stage, x.faces());
            edges_rows(&mut boundary, id, stage, x.faces(), x.edges());
        }
        for f in sh.faces() {
            let src = q.original_face(f.id).unwrap();
            let old = if src.operand == witness_x::cylinder_boolean::CylinderOperand::Target {
                a.shell()
            } else {
                b.shell()
            };
            let old = old
                .faces()
                .iter()
                .find(|p| p.id == src.original_face_id)
                .unwrap();
            assert_eq!(f.region.surface(), old.region.surface());
        }
        surface_rows(&mut surface, id, "result", sh.faces());
        edges_rows(&mut boundary, id, "result", sh.faces(), sh.edges());
        // Restricted axial product classification FROM actual retained native cap
        // trim and native cap support z values, not a general public classifier.
        let caps: Vec<_> = sh
            .faces()
            .iter()
            .filter(|f| q.original_face(f.id).unwrap().retrimmed)
            .collect();
        assert_eq!(caps.len(), 2);
        let a_z = caps[0]
            .region
            .surface()
            .jet_ordered(center[0], center[1], 0)
            .unwrap()[0][0][2];
        let b_z = caps[1]
            .region
            .surface()
            .jet_ordered(center[0], center[1], 0)
            .unwrap()[0][0][2];
        let (zlo, zhi) = (a_z.min(b_z), a_z.max(b_z));
        assert_eq!([zlo, zhi], z);
        for i in -5..=5 {
            for j in -5..=5 {
                let uv = [
                    center[0] + f64::from(i) * outer * 0.27,
                    center[1] + f64::from(j) * outer * 0.26,
                ];
                let l = caps[0].region.classify(uv).unwrap();
                assert_eq!(l, caps[1].region.classify(uv).unwrap());
                for t in [-0.21, 0.23, 0.67, 1.24] {
                    let p = [uv[0], uv[1], zlo + t * (zhi - zlo)];
                    let state = if p[2] < zlo || p[2] > zhi {
                        TrimLocation::Outside
                    } else {
                        l
                    };
                    if state != TrimLocation::Boundary {
                        classification_rows(&mut classes, id, p, state);
                    }
                }
            }
        }
        let x = center[0] + (outer + inner) / 2.;
        for z in [zlo, zhi] {
            assert_eq!(
                caps[0].region.classify([x, center[1]]).unwrap(),
                TrimLocation::Inside
            );
            classification_rows(&mut classes, id, [x, center[1], z], TrimLocation::Boundary);
        }
    }
    // Actual native refusals, not promoted to comparison successes.
    let s = spec([0, 1, 2], [1, 1], 5.);
    let src = ellipse(s);
    let mut zero = s;
    zero.signed_distance_mm = 0.;
    assert_eq!(
        extrude_native_planar_region(&src, zero),
        Err(NativePlanarExtrusionError::InvalidInput)
    );
    let a = build_native_cylinder(cylinder_spec([0., 0.], 2., [0., 3.]), 1e-7).unwrap();
    let b = build_native_cylinder(cylinder_spec([0.5, 0.], 1., [0., 3.]), 1e-7).unwrap();
    assert_eq!(
        cylinder_boolean(&a, &b, CylinderBooleanOp::Difference, 1e-7),
        Err(CylinderBooleanError::AxisMismatch)
    );
    writeln!(
        cases,
        "G18-offset-refused,difference,0,0,0,0,0,2,1,0,3,0,0,0,0,0,0,0,0,refused-axis-mismatch"
    )
    .unwrap();
    writeln!(
        cases,
        "G20-zero-refused,prism,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,refused-invalid-input"
    )
    .unwrap();
    // Supply exact source profile for independent zero-length operation.
    for (a, c) in src.loops()[0].iter().enumerate() {
        let [lo, hi] = c.axis().domain();
        for (i, (p, w)) in c.poles().iter().zip(c.weights()).enumerate() {
            let xyz = source_world(&src, s, *p);
            writeln!(
                profile,
                "G20-zero-refused,{a},{i},{},{lo:.17e},{hi:.17e},{w:.17e},{}",
                c.axis().degree(),
                pstr(xyz)
            )
            .unwrap();
        }
    }
}
