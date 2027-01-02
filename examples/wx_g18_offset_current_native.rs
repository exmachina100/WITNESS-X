//! Current-capability probe only; original frozen G18 example and expectations unchanged.
use std::{fs, io::Write, path::Path};
use witness_x::{
    cylinder_boolean::{
        build_native_cylinder, cylinder_boolean, offset_cylinder_through_difference,
        CylinderBooleanError, CylinderBooleanOp, NativeCylinderSpec,
    },
    sewing::{NativeSewEdge, NativeSewFace},
    shell_boolean::measure_shell,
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
    let args = std::env::args().collect::<Vec<_>>();
    assert_eq!(args.len(), 2);
    let root = Path::new(&args[1]);
    fs::create_dir_all(root).unwrap();
    let a = build_native_cylinder(cylinder_spec([0., 0.], 2., [0., 3.]), 1e-7).unwrap();
    let b = build_native_cylinder(cylinder_spec([0.5, 0.], 1., [0., 3.]), 1e-7).unwrap();
    assert_eq!(
        cylinder_boolean(&a, &b, CylinderBooleanOp::Difference, 1e-7),
        Err(CylinderBooleanError::AxisMismatch)
    );
    println!("legacy original frozen G18: AxisMismatch (unchanged)");
    let imm_a = a.clone();
    let imm_b = b.clone();
    let q = offset_cylinder_through_difference(&a, std::slice::from_ref(&b), 1e-7).unwrap();
    assert_eq!(a, imm_a);
    assert_eq!(b, imm_b);
    assert!(q.enclosure_verified());
    let sh = q.shell();
    let exact = 9. * std::f64::consts::PI;
    let area = 24. * std::f64::consts::PI;
    let v = q.volume_bounds_mm3();
    assert!(v[0] <= exact && exact <= v[1]);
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
    let measure = measure_shell(sh).unwrap();
    let whole = sh
        .edges()
        .iter()
        .map(|e| e.evidence.lift_gap_bound_mm)
        .fold(0., f64::max);
    assert!(whole <= 1e-7 && whole.is_finite());
    for e in sh.edges() {
        assert!(q.original_edge(e.id).is_some());
        assert_eq!(
            e.uses[0].vertices,
            e.uses[1]
                .vertices
                .map(|v| v)
                .into_iter()
                .rev()
                .collect::<Vec<_>>()
                .as_slice()
        );
    }
    let vs = sh
        .edges()
        .iter()
        .flat_map(|e| e.uses[0].vertices)
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(vs.len(), 16);
    assert!(vs.iter().all(|v| q.original_vertex(*v).is_some()));
    let mut caps = vec![];
    let mut inner_walls = 0;
    for f in sh.faces() {
        let src = q.original_face(f.id).unwrap();
        let old = if src.original.operand_index == 0 {
            a.shell()
        } else {
            assert_eq!(src.original.operand_index, 1);
            b.shell()
        };
        let old = old
            .faces()
            .iter()
            .find(|p| p.id == src.original.original_id)
            .unwrap();
        assert_eq!(f.region.surface(), old.region.surface());
        assert_eq!(f.reversed, old.reversed ^ src.reversed_from_source);
        if src.retrimmed {
            assert_eq!(src.original.operand_index, 0);
            assert_eq!(f.region.loops().len(), 2);
            assert_eq!(f.region.loops()[0], old.region.loops()[0]);
            let cap = b
                .shell()
                .faces()
                .iter()
                .find(|p| p.id == src.original.original_id)
                .unwrap();
            let hole = cap.region.loops()[0]
                .iter()
                .rev()
                .map(|c| c.reversed_bezier().unwrap())
                .collect::<Vec<_>>();
            assert_eq!(f.region.loops()[1], hole);
            caps.push(f);
        } else {
            assert_eq!(f.region, old.region);
            if src.original.operand_index == 1 {
                assert!(src.reversed_from_source);
                inner_walls += 1;
            }
        }
    }
    assert_eq!(caps.len(), 2);
    assert_eq!(inner_walls, 4);
    let id = "G18-offset-refused";
    let mut cases = fs::File::create(root.join("cases.csv")).unwrap();
    let mut sf = fs::File::create(root.join("surface.csv")).unwrap();
    let mut bd = fs::File::create(root.join("boundary.csv")).unwrap();
    let mut cl = fs::File::create(root.join("classification.csv")).unwrap();
    writeln!(cases,"id,operation,dx,dy,dz,cx,cy,outer,inner,zlo,zhi,faces,edges,vertices,euler,genus,analytic_volume_mm3,native_volume_min_mm3,native_volume_max_mm3,native_status").unwrap();
    writeln!(
        cases,
        "{id},difference,0,0,0,0,0,2,1,0,3,10,24,16,0,1,{exact:.17e},{:.17e},{:.17e},accepted",
        v[0], v[1]
    )
    .unwrap();
    writeln!(sf, "id,stage,face,u,v,x,y,z").unwrap();
    writeln!(bd, "id,stage,edge,t,x,y,z").unwrap();
    writeln!(cl, "id,x,y,z,classification").unwrap();
    for (n, x) in [("target", a.shell()), ("tool", b.shell())] {
        surface_rows(&mut sf, id, n, x.faces());
        edges_rows(&mut bd, id, n, x.faces(), x.edges());
    }
    surface_rows(&mut sf, id, "result", sh.faces());
    edges_rows(&mut bd, id, "result", sh.faces(), sh.edges());
    let p0 = caps[0].region.surface().jet_ordered(0., 0., 0).unwrap()[0][0];
    let p1 = caps[1].region.surface().jet_ordered(0., 0., 0).unwrap()[0][0];
    assert_eq!([p0[0], p0[1], p1[0], p1[1]], [0.; 4]);
    let zlo = p0[2].min(p1[2]);
    let zhi = p0[2].max(p1[2]);
    assert_eq!([zlo, zhi], [0., 3.]);
    for i in -5..=5 {
        for j in -5..=5 {
            let uv = [f64::from(i) * 2. * 0.27, f64::from(j) * 2. * 0.26];
            let loc = caps[0].region.classify(uv).unwrap();
            assert_eq!(loc, caps[1].region.classify(uv).unwrap());
            for t in [-0.21, 0.23, 0.67, 1.24] {
                let p = [uv[0], uv[1], zlo + t * (zhi - zlo)];
                let l = if p[2] < zlo || p[2] > zhi {
                    TrimLocation::Outside
                } else {
                    loc
                };
                if l != TrimLocation::Boundary {
                    classification_rows(&mut cl, id, p, l);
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
    let mut out = fs::File::create(root.join("native-metrics.csv")).unwrap();
    writeln!(out,"interval_lo,interval_hi,volume,area,cx,cy,cz,estimated_volume_error,whole_edge_bound,analytic_volume,analytic_area").unwrap();
    writeln!(
        out,
        "{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
        v[0],
        v[1],
        measure.volume_mm3,
        measure.area_mm2,
        measure.centroid_mm[0],
        measure.centroid_mm[1],
        measure.centroid_mm[2],
        measure.volume_estimated_error_mm3,
        whole,
        exact,
        area
    )
    .unwrap();
    println!("CURRENT bounded native eccentric Difference: F10 E24 V16 genus1 volume interval {v:?}, measure={measure:?}, whole edge {whole:.17e}; all originals retained");
}
