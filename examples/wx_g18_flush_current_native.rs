//! Same original fixed G18 geometry through generic flush; separate current capability probe.
use std::{fs, io::Write, path::Path};
use witness_x::{
    brep_boolean::NativeBooleanOperation::Difference,
    cylinder_boolean::{
        build_native_cylinder, cylinder_boolean, offset_cylinder_through_difference,
        CylinderBooleanError, CylinderBooleanOp, NativeCylinderSpec,
    },
    sewing::{sew_closed_native_region_shell, NativeSewEdge, NativeSewFace},
    shell_boolean::{boolean_shells_flush, ShellBooleanOptions},
    trim::TrimLocation,
    Point,
};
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
    let root = Path::new(&std::env::args().nth(1).unwrap()).to_path_buf();
    fs::create_dir_all(&root).unwrap();
    let a = build_native_cylinder(cylinder_spec([0., 0.], 2., [0., 3.]), 1e-7).unwrap();
    let b = build_native_cylinder(cylinder_spec([0.5, 0.], 1., [0., 3.]), 1e-7).unwrap();
    assert_eq!(
        cylinder_boolean(&a, &b, CylinderBooleanOp::Difference, 1e-7),
        Err(CylinderBooleanError::AxisMismatch)
    );
    let d = offset_cylinder_through_difference(&a, std::slice::from_ref(&b), 1e-7).unwrap();
    let sa = sew_closed_native_region_shell(a.shell().faces(), 1e-7).unwrap();
    let sb = sew_closed_native_region_shell(b.shell().faces(), 1e-7).unwrap();
    let imm_a = sa.clone();
    let imm_b = sb.clone();
    let g = boolean_shells_flush(
        &sa,
        &sb,
        Difference,
        ShellBooleanOptions {
            tolerance_mm: 1e-7,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(sa, imm_a);
    assert_eq!(sb, imm_b);
    assert_eq!(g.shells().len(), 1);
    let sh = &g.shells()[0];
    assert_eq!(
        (
            sh.faces().len(),
            sh.edges().len(),
            sh.vertex_count(),
            sh.euler_characteristic(),
            sh.genus()
        ),
        (10, 24, 16, 0, 1)
    );
    let whole = sh
        .edges()
        .iter()
        .map(|e| e.evidence.lift_gap_bound_mm)
        .fold(0., f64::max);
    assert!(whole <= 1e-7);
    for e in sh.edges() {
        assert_eq!(
            e.uses[0].vertices,
            [e.uses[1].vertices[1], e.uses[1].vertices[0]]
        );
    }
    let mut cp = fs::File::create(root.join("cap-pcurve-pairs.csv")).unwrap();
    writeln!(cp, "face,arc,kind,degree,index,u,v,weight").unwrap();
    let mut caps = vec![];
    let mut exact_faces = 0;
    for f in sh.faces() {
        let source = g.face_source(0, f.id).unwrap();
        let peer = d
            .shell()
            .faces()
            .iter()
            .find(|p| {
                let ps = d.original_face(p.id).unwrap();
                ps.original.operand_index == source.operand
                    && ps.original.original_id == source.face_id
            })
            .unwrap();
        let original = if source.operand == 0 { &sa } else { &sb };
        let original = original
            .faces()
            .iter()
            .find(|p| p.id == source.face_id)
            .unwrap();
        assert_eq!(f.region.surface(), original.region.surface());
        assert_eq!(f.reversed, peer.reversed);
        if f.region == peer.region {
            exact_faces += 1;
            assert_eq!(f.region.loops().len(), 1);
            continue;
        }
        assert_eq!(source.operand, 0);
        assert!([5, 6].contains(&source.face_id));
        assert_eq!(f.region.loops().len(), 2);
        assert_eq!(peer.region.loops().len(), 2);
        assert_eq!(f.region.loops()[0], peer.region.loops()[0]);
        let outer = &f.region.loops()[1];
        let base = &peer.region.loops()[1];
        assert_eq!(outer.len(), 4);
        assert_eq!(base.len(), 4);
        for (i, c) in outer.iter().enumerate() {
            let orig = base
                .iter()
                .find(|q| q.poles()[0] == c.poles()[0] && q.poles().last() == c.poles().last())
                .unwrap();
            assert_eq!(c.axis().degree(), 3);
            assert_eq!(orig.axis().degree(), 2);
            assert_eq!(c.axis().domain(), [0., 1.]);
            assert_eq!(orig.axis().domain(), [0., 1.]);
            assert!(c.weights().iter().chain(orig.weights()).all(|w| *w > 0.));
            for (kind, cv) in [("general", c), ("specialized", orig)] {
                for (k, (p, w)) in cv.poles().iter().zip(cv.weights()).enumerate() {
                    writeln!(
                        cp,
                        "{},{i},{kind},{},{k},{:.17e},{:.17e},{:.17e}",
                        f.id,
                        cv.axis().degree(),
                        p[0],
                        p[1],
                        w
                    )
                    .unwrap();
                }
            }
        }
        caps.push(f);
    }
    assert_eq!(exact_faces, 8);
    assert_eq!(caps.len(), 2);
    let id = "G18-offset-refused";
    let measure = g.measure();
    let exact = 9. * std::f64::consts::PI;
    // Generic measure is quadrature, NOT specialized analytic volume interval; keep fields empty.
    let mut cases = fs::File::create(root.join("cases.csv")).unwrap();
    writeln!(cases,"id,operation,dx,dy,dz,cx,cy,outer,inner,zlo,zhi,faces,edges,vertices,euler,genus,analytic_volume_mm3,native_volume_min_mm3,native_volume_max_mm3,native_status").unwrap();
    writeln!(
        cases,
        "{id},difference,0,0,0,0,0,2,1,0,3,10,24,16,0,1,{exact:.17e},,,accepted"
    )
    .unwrap();
    let mut sf = fs::File::create(root.join("surface.csv")).unwrap();
    let mut bd = fs::File::create(root.join("boundary.csv")).unwrap();
    let mut cl = fs::File::create(root.join("classification.csv")).unwrap();
    writeln!(sf, "id,stage,face,u,v,x,y,z").unwrap();
    writeln!(bd, "id,stage,edge,t,x,y,z").unwrap();
    writeln!(cl, "id,x,y,z,classification").unwrap();
    for (n, x) in [("target", &sa), ("tool", &sb), ("result", sh)] {
        surface_rows(&mut sf, id, n, x.faces());
        edges_rows(&mut bd, id, n, x.faces(), x.edges());
    }
    let p0 = caps[0].region.surface().jet_ordered(0., 0., 0).unwrap()[0][0];
    let p1 = caps[1].region.surface().jet_ordered(0., 0., 0).unwrap()[0][0];
    assert_eq!([p0[0], p0[1], p1[0], p1[1]], [0.; 4]);
    let zlo = p0[2].min(p1[2]);
    let zhi = p0[2].max(p1[2]);
    assert_eq!([zlo, zhi], [0., 3.]);
    for i in -5..=5 {
        for j in -5..=5 {
            let uv = [f64::from(i) * 2. * 0.27, f64::from(j) * 2. * 0.26];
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
                    classification_rows(&mut cl, id, p, state);
                }
            }
        }
    }
    for z in [zlo, zhi] {
        assert_eq!(
            caps[0].region.classify([-1.5, 0.]).unwrap(),
            TrimLocation::Inside
        );
        classification_rows(&mut cl, id, [-1.5, 0., z], TrimLocation::Boundary);
    }
    let mut f = fs::File::create(root.join("native-metrics.csv")).unwrap();
    writeln!(
        f,
        "volume,area,cx,cy,cz,estimated_volume_error,whole_edge_bound"
    )
    .unwrap();
    writeln!(
        f,
        "{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
        measure.volume_mm3,
        measure.area_mm2,
        measure.centroid_mm[0],
        measure.centroid_mm[1],
        measure.centroid_mm[2],
        measure.volume_estimated_error_mm3,
        whole
    )
    .unwrap();
    println!("Actual generic flush G18 volume/area/centroid {:?}; whole-edge {:.17e}; 8 exact source wall regions; 2 original cap supports and outer rings; 8 oriented paired hole curves exported for independent Bernstein certification. No generic interval asserted.",measure,whole);
}
