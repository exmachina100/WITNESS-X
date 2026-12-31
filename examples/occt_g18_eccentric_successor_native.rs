//! Independent successor evidence for the exact historically refused G18 input.
//! The original frozen example and its outputs remain unchanged.
#[path = "support/g18_eccentric.rs"]
mod original;

use std::{fs, io::Write, path::Path};
use witness_x::{
    sewing::{NativeSewEdge, NativeSewFace},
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

fn main() {
    let args = std::env::args().collect::<Vec<_>>();
    assert_eq!(args.len(), 3);
    assert_eq!(args[1], "--emit");
    let root = Path::new(&args[2]);
    fs::create_dir_all(root).unwrap();
    let mut cases = fs::File::create(root.join("cases.csv")).unwrap();
    let mut surface = fs::File::create(root.join("surface.csv")).unwrap();
    let mut boundary = fs::File::create(root.join("boundary.csv")).unwrap();
    let mut classes = fs::File::create(root.join("classification.csv")).unwrap();
    writeln!(cases,"id,operation,dx,dy,dz,cx,cy,outer,inner,zlo,zhi,faces,edges,vertices,euler,genus,analytic_volume_mm3,native_volume_min_mm3,native_volume_max_mm3,native_status,tool_cx,tool_cy,route,tolerance_mm").unwrap();
    writeln!(surface, "id,stage,face,u,v,x,y,z").unwrap();
    writeln!(boundary, "id,stage,edge,t,x,y,z").unwrap();
    writeln!(classes, "id,x,y,z,classification").unwrap();
    let (a, b, q) = original::original_case();
    let sh = q.shell();
    let v = q.volume_bounds_mm3();
    let id = original::ID;
    let target = a.spec();
    let tool = b.spec();
    let exact = 9. * std::f64::consts::PI;
    writeln!(cases,"{id},difference,0,0,0,{},{},{},{},{},{},{},{},{},{},{},{exact:.17e},{:.17e},{:.17e},accepted,{},{},offset_cylinder_through_difference,{:.17e}",
        target.center_mm[0],target.center_mm[1],target.radius_mm,tool.radius_mm,target.z_mm[0],target.z_mm[1],
        sh.faces().len(),sh.edges().len(),sh.vertex_count(),sh.euler_characteristic(),sh.genus(),v[0],v[1],tool.center_mm[0],tool.center_mm[1],original::TOL).unwrap();
    for (stage, x) in [("target", a.shell()), ("tool", b.shell())] {
        surface_rows(&mut surface, id, stage, x.faces());
        edges_rows(&mut boundary, id, stage, x.faces(), x.edges());
    }
    surface_rows(&mut surface, id, "result", sh.faces());
    edges_rows(&mut boundary, id, "result", sh.faces(), sh.edges());

    // Same station grid as the frozen admitted G18 fixtures, lifted from
    // the actual retained native cap trims and cap separation.
    let caps: Vec<_> = sh
        .faces()
        .iter()
        .filter(|f| q.original_face(f.id).unwrap().retrimmed)
        .collect();
    assert_eq!(caps.len(), 2);
    let cap_z = |i: usize| caps[i].region.surface().jet_ordered(-1.5, 0., 0).unwrap()[0][0][2];
    let z = [cap_z(0).min(cap_z(1)), cap_z(0).max(cap_z(1))];
    assert_eq!(z, target.z_mm);
    for i in -5..=5 {
        for j in -5..=5 {
            let uv = [
                f64::from(i) * target.radius_mm * 0.27,
                f64::from(j) * target.radius_mm * 0.26,
            ];
            let l = caps[0].region.classify(uv).unwrap();
            assert_eq!(l, caps[1].region.classify(uv).unwrap());
            for t in [-0.21, 0.23, 0.67, 1.24] {
                let p = [uv[0], uv[1], z[0] + t * (z[1] - z[0])];
                let state = if p[2] < z[0] || p[2] > z[1] {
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
    // Material witness on both actual cap planes. The former coaxial
    // +1.5 witness lies on the displaced tool ring in this exact input.
    for z in z {
        assert_eq!(
            caps[0].region.classify([-1.5, 0.]).unwrap(),
            TrimLocation::Inside
        );
        classification_rows(&mut classes, id, [-1.5, 0., z], TrimLocation::Boundary);
    }
    assert_eq!(
        caps[0].region.classify([1.5, 0.]).unwrap(),
        TrimLocation::Boundary
    );
    classification_rows(&mut classes, id, [1.5, 0., 1.5], TrimLocation::Boundary);
}
