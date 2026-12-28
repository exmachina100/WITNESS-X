use std::collections::BTreeMap;
use witness_x::step_compat::{SolidLocation, StepFile};

const HEADER: &str = "ISO-10303-21;HEADER;FILE_DESCRIPTION(('fixture'),'2;1');FILE_NAME('fixture.stp','',(''),(''),'WX','WX','');FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;";
const UNITS: &str = "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));#2=GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));";
type P = [f64; 3];
fn parse(data: &str) -> StepFile {
    StepFile::parse(&format!("{HEADER}{UNITS}{data}ENDSEC;END-ISO-10303-21;")).unwrap()
}
fn xyz(p: P) -> String {
    format!("({:.17e},{:.17e},{:.17e})", p[0], p[1], p[2])
}
fn sub(a: P, b: P) -> P {
    std::array::from_fn(|i| a[i] - b[i])
}
fn cross(a: P, b: P) -> P {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
const TETRA: [P; 4] = [[0., 0., 0.], [10., 0., 0.], [0., 10., 0.], [0., 0., 10.]];
const FACES: [[usize; 3]; 4] = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]];
fn mesh(points: &[P], faces: &[&[usize]]) -> String {
    let mut s = String::new();
    let mut next = 100_u64;
    let mut add = |name: String| {
        let id = next;
        next += 1;
        s.push_str(&format!("#{id}={name};"));
        id
    };
    let mut vertices = Vec::new();
    let mut coords = Vec::new();
    for &p in points {
        let a = add(format!("CARTESIAN_POINT('',{})", xyz(p)));
        coords.push(a);
        vertices.push(add(format!("VERTEX_POINT('',#{a})")));
    }
    let mut edges = BTreeMap::new();
    let mut face_ids = Vec::new();
    for face in faces {
        let [a, b, c] = [face[0], face[1], face[2]];
        let mut oe = Vec::new();
        for (&i, &j) in face.iter().zip(face.iter().cycle().skip(1)) {
            let key = (i.min(j), i.max(j));
            let edge = *edges.entry(key).or_insert_with(|| {
                let (x, y) = key;
                let d = add(format!("DIRECTION('',{})", xyz(sub(points[y], points[x]))));
                let v = add(format!("VECTOR('',#{d},1.)"));
                let l = add(format!("LINE('',#{},#{v})", coords[x]));
                add(format!(
                    "EDGE_CURVE('',#{},#{},#{l},.T.)",
                    vertices[x], vertices[y]
                ))
            });
            oe.push(add(format!(
                "ORIENTED_EDGE('',*,*,#{edge},.{}.)",
                if i < j { "T" } else { "F" }
            )));
        }
        let d = add(format!(
            "DIRECTION('',{})",
            xyz(cross(sub(points[b], points[a]), sub(points[c], points[a])))
        ));
        let x = add(format!("DIRECTION('',{})", xyz(sub(points[b], points[a]))));
        let pl = add(format!("AXIS2_PLACEMENT_3D('',#{},#{d},#{x})", coords[a]));
        let plane = add(format!("PLANE('',#{pl})"));
        let edge_ids = oe
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        let loop_id = add(format!("EDGE_LOOP('',({edge_ids}))"));
        let bound = add(format!("FACE_OUTER_BOUND('',#{loop_id},.T.)"));
        face_ids.push(add(format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)")));
    }
    let ids = face_ids
        .iter()
        .map(|x| format!("#{x}"))
        .collect::<Vec<_>>()
        .join(",");
    s.push_str(&format!(
        "#9000=CLOSED_SHELL('',({ids}));#9001=MANIFOLD_SOLID_BREP('',#9000);"
    ));
    s
}
fn tetra() -> StepFile {
    parse(&mesh(
        &TETRA,
        &FACES.iter().map(|f| f.as_slice()).collect::<Vec<_>>(),
    ))
}
fn near(a: f64, b: f64) {
    assert!(
        (a - b).abs() <= 1e-8 * a.abs().max(b.abs()).max(1.),
        "{a} != {b}"
    );
}
fn point_near(a: P, b: P) {
    for (a, b) in a.into_iter().zip(b) {
        near(a, b);
    }
}

const BOX: [P; 8] = [
    [0., 0., 0.],
    [10., 0., 0.],
    [10., 20., 0.],
    [0., 20., 0.],
    [0., 0., 30.],
    [10., 0., 30.],
    [10., 20., 30.],
    [0., 20., 30.],
];
const BF: [&[usize]; 6] = [
    &[0, 3, 2, 1],
    &[4, 5, 6, 7],
    &[0, 1, 5, 4],
    &[1, 2, 6, 5],
    &[2, 3, 7, 6],
    &[3, 0, 4, 7],
];
fn cube() -> StepFile {
    parse(&mesh(&BOX, &BF))
}
fn report(d: &StepFile) -> witness_x::step_compat::ConvexSolidReport {
    *d.convex_solid(9001).unwrap().report()
}
fn round(d: &StepFile) -> StepFile {
    StepFile::parse(&d.export_convex_solid(9001).unwrap()).unwrap()
}
#[test]
fn box_vertex_count() {
    assert_eq!(report(&cube()).vertex_count, 8);
}
#[test]
fn box_edge_count() {
    assert_eq!(report(&cube()).edge_count, 12);
}
#[test]
fn box_face_count() {
    assert_eq!(report(&cube()).face_count, 6);
}
#[test]
fn box_euler() {
    assert_eq!(report(&cube()).euler_characteristic, 2);
}
#[test]
fn box_volume() {
    near(report(&cube()).volume_mm3, 6000.);
}
#[test]
fn box_area() {
    near(report(&cube()).area_mm2, 2200.);
}
#[test]
fn box_centroid() {
    point_near(report(&cube()).centroid_mm, [5., 10., 15.]);
}
#[test]
fn box_bounds() {
    assert_eq!(report(&cube()).bounds_mm, [[0., 10.], [0., 20.], [0., 30.]]);
}
#[test]
fn box_inside() {
    assert_eq!(
        cube()
            .convex_solid(9001)
            .unwrap()
            .classify([5., 10., 15.])
            .unwrap(),
        SolidLocation::Inside
    );
}
#[test]
fn box_outside() {
    assert_eq!(
        cube()
            .convex_solid(9001)
            .unwrap()
            .classify([5., 21., 15.])
            .unwrap(),
        SolidLocation::Outside
    );
}
#[test]
fn box_quad_face_boundary() {
    assert_eq!(
        cube()
            .convex_solid(9001)
            .unwrap()
            .classify([5., 10., 30.])
            .unwrap(),
        SolidLocation::Boundary
    );
}
#[test]
fn box_edge_boundary() {
    assert_eq!(
        cube()
            .convex_solid(9001)
            .unwrap()
            .classify([0., 10., 30.])
            .unwrap(),
        SolidLocation::Boundary
    );
}
#[test]
fn box_translation() {
    let p = BOX.map(|p| [p[0] + 100., p[1] - 20., p[2] + 400.]);
    let r = report(&parse(&mesh(&p, &BF)));
    near(r.volume_mm3, 6000.);
    point_near(r.centroid_mm, [105., -10., 415.]);
}
#[test]
fn box_rotation() {
    let p = BOX.map(|p| [-p[1], p[0], p[2]]);
    let r = report(&parse(&mesh(&p, &BF)));
    near(r.volume_mm3, 6000.);
    point_near(r.centroid_mm, [-10., 5., 15.]);
}
#[test]
fn box_reversed_winding_rejected() {
    let f: Vec<Vec<usize>> = BF
        .iter()
        .map(|p| p.iter().copied().rev().collect())
        .collect();
    assert!(parse(&mesh(
        &BOX,
        &f.iter().map(Vec::as_slice).collect::<Vec<_>>()
    ))
    .convex_solid(9001)
    .is_err());
}
#[test]
fn box_nonplanar_face_rejected() {
    let mut p = BOX;
    p[6][2] += 1.;
    assert!(parse(&mesh(&p, &BF)).convex_solid(9001).is_err());
}
#[test]
fn box_missing_face_rejected() {
    assert!(parse(&mesh(&BOX, &BF[..5])).convex_solid(9001).is_err());
}
#[test]
fn coplanar_split_rejected() {
    let f: [&[usize]; 7] = [&[0, 3, 2], &[0, 2, 1], BF[1], BF[2], BF[3], BF[4], BF[5]];
    assert!(parse(&mesh(&BOX, &f)).convex_solid(9001).is_err());
}
const PRISM: [P; 6] = [
    [0., 0., 0.],
    [6., 0., 0.],
    [0., 8., 0.],
    [0., 0., 10.],
    [6., 0., 10.],
    [0., 8., 10.],
];
const PF: [&[usize]; 5] = [
    &[0, 2, 1],
    &[3, 4, 5],
    &[0, 1, 4, 3],
    &[1, 2, 5, 4],
    &[2, 0, 3, 5],
];
#[test]
fn mixed_prism_volume() {
    near(report(&parse(&mesh(&PRISM, &PF))).volume_mm3, 240.);
}
#[test]
fn mixed_prism_area_centroid() {
    let r = report(&parse(&mesh(&PRISM, &PF)));
    near(r.area_mm2, 288.);
    point_near(r.centroid_mm, [2., 8. / 3., 5.]);
}
#[test]
fn solid_export_deterministic() {
    let d = cube();
    assert_eq!(
        d.export_convex_solid(9001).unwrap(),
        d.export_convex_solid(9001).unwrap()
    );
}
#[test]
fn solid_export_ap242() {
    assert_eq!(
        round(&cube()).schema(),
        witness_x::step_compat::Schema::Ap242
    );
}
#[test]
fn solid_export_preserves_root() {
    assert_eq!(round(&cube()).convex_solid(9001).unwrap().id(), 9001);
}
#[test]
fn solid_export_preserves_shell() {
    assert_eq!(round(&cube()).convex_solid(9001).unwrap().shell_id(), 9000);
}
#[test]
fn solid_export_preserves_face_count() {
    assert_eq!(report(&round(&cube())).face_count, 6);
}
#[test]
fn solid_export_preserves_edges() {
    assert_eq!(report(&round(&cube())).edge_count, 12);
}
#[test]
fn solid_export_preserves_vertices() {
    assert_eq!(report(&round(&cube())).vertex_count, 8);
}
#[test]
fn solid_export_preserves_volume() {
    near(report(&round(&cube())).volume_mm3, 6000.);
}
#[test]
fn solid_export_preserves_area() {
    near(report(&round(&cube())).area_mm2, 2200.);
}
#[test]
fn solid_export_preserves_centroid() {
    point_near(report(&round(&cube())).centroid_mm, [5., 10., 15.]);
}
#[test]
fn solid_export_preserves_bounds() {
    assert_eq!(report(&round(&cube())).bounds_mm, report(&cube()).bounds_mm);
}
#[test]
fn solid_export_preserves_vertex_id() {
    assert_eq!(
        round(&cube()).vertex(101).unwrap(),
        cube().vertex(101).unwrap()
    );
}
#[test]
fn solid_export_tetra() {
    assert_eq!(report(&round(&tetra())), report(&tetra()));
}
#[test]
fn solid_export_prism() {
    let d = parse(&mesh(&PRISM, &PF));
    assert_eq!(report(&round(&d)), report(&d));
}
#[test]
fn solid_export_retains_metre_context() {
    let data = mesh(&BOX, &BF);
    let d = StepFile::parse(&format!(
        "{HEADER}{}{data}ENDSEC;END-ISO-10303-21;",
        UNITS.replace(".MILLI.", "$")
    ))
    .unwrap();
    let r = round(&d);
    near(r.length_scale_mm().unwrap(), 1000.);
    near(report(&r).volume_mm3, 6e12);
}
#[test]
fn solid_export_omits_unrelated_geometry() {
    let d = parse(&format!(
        "{}#9999=CARTESIAN_POINT('',(1.,2.,3.));",
        mesh(&BOX, &BF)
    ));
    assert!(round(&d).entity(9999).is_none());
}
#[test]
fn solid_export_retains_escaped_names() {
    let d = parse(&mesh(&BOX, &BF).replace(
        "MANIFOLD_SOLID_BREP(''",
        "MANIFOLD_SOLID_BREP('designer''s box'",
    ));
    let r = round(&d);
    assert_eq!(
        r.entity(9001).unwrap().components[0].args[0],
        witness_x::step_compat::Value::Text("designer's box".into())
    );
}
#[test]
fn solid_export_rejects_invalid_shell() {
    assert!(parse(&mesh(&BOX, &BF[..5]))
        .export_convex_solid(9001)
        .is_err());
}
#[test]
fn solid_export_rejects_wrong_root() {
    assert!(cube().export_convex_solid(9000).is_err());
}
#[test]
fn solid_export_is_idempotent() {
    let d = cube();
    assert_eq!(
        d.export_convex_solid(9001).unwrap(),
        round(&d).export_convex_solid(9001).unwrap()
    );
}
