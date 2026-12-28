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
fn mesh(points: &[P], faces: &[[usize; 3]]) -> String {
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
    for &[a, b, c] in faces {
        let mut oe = Vec::new();
        for (i, j) in [(a, b), (b, c), (c, a)] {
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
        let loop_id = add(format!("EDGE_LOOP('',(#{},#{},#{}))", oe[0], oe[1], oe[2]));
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
    parse(&mesh(&TETRA, &FACES))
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
#[test]
fn solid_source_id() {
    assert_eq!(tetra().convex_solid(9001).unwrap().id(), 9001);
}
#[test]
fn solid_shell_id() {
    assert_eq!(tetra().convex_solid(9001).unwrap().shell_id(), 9000);
}
#[test]
fn tetra_vertex_count() {
    assert_eq!(tetra().convex_solid(9001).unwrap().report().vertex_count, 4);
}
#[test]
fn tetra_edge_count() {
    assert_eq!(tetra().convex_solid(9001).unwrap().report().edge_count, 6);
}
#[test]
fn tetra_face_count() {
    assert_eq!(tetra().convex_solid(9001).unwrap().report().face_count, 4);
}
#[test]
fn tetra_euler_characteristic() {
    assert_eq!(
        tetra()
            .convex_solid(9001)
            .unwrap()
            .report()
            .euler_characteristic,
        2
    );
}
#[test]
fn tetra_volume() {
    near(
        tetra().convex_solid(9001).unwrap().report().volume_mm3,
        1000. / 6.,
    );
}
#[test]
fn tetra_area() {
    near(
        tetra().convex_solid(9001).unwrap().report().area_mm2,
        150. + 50. * 3_f64.sqrt(),
    );
}
#[test]
fn tetra_centroid() {
    point_near(
        tetra().convex_solid(9001).unwrap().report().centroid_mm,
        [2.5; 3],
    );
}
#[test]
fn tetra_bounds() {
    assert_eq!(
        tetra().convex_solid(9001).unwrap().report().bounds_mm,
        [[0., 10.]; 3]
    );
}
#[test]
fn inside() {
    assert_eq!(
        tetra()
            .convex_solid(9001)
            .unwrap()
            .classify([1., 1., 1.])
            .unwrap(),
        SolidLocation::Inside
    );
}
#[test]
fn outside_slanted_face() {
    assert_eq!(
        tetra()
            .convex_solid(9001)
            .unwrap()
            .classify([5., 5., 5.])
            .unwrap(),
        SolidLocation::Outside
    );
}
#[test]
fn outside_negative_axis() {
    assert_eq!(
        tetra()
            .convex_solid(9001)
            .unwrap()
            .classify([-1., 1., 1.])
            .unwrap(),
        SolidLocation::Outside
    );
}
#[test]
fn boundary_face() {
    assert_eq!(
        tetra()
            .convex_solid(9001)
            .unwrap()
            .classify([1., 1., 0.])
            .unwrap(),
        SolidLocation::Boundary
    );
}
#[test]
fn boundary_vertex() {
    assert_eq!(
        tetra()
            .convex_solid(9001)
            .unwrap()
            .classify([0.; 3])
            .unwrap(),
        SolidLocation::Boundary
    );
}
#[test]
fn boundary_edge() {
    assert_eq!(
        tetra()
            .convex_solid(9001)
            .unwrap()
            .classify([5., 0., 0.])
            .unwrap(),
        SolidLocation::Boundary
    );
}
#[test]
fn classification_rejects_nonfinite() {
    assert!(tetra()
        .convex_solid(9001)
        .unwrap()
        .classify([f64::NAN, 0., 0.])
        .is_err());
}
#[test]
fn translated_centroid() {
    let p = TETRA.map(|p| p.map(|x| x + 1000.));
    let s = parse(&mesh(&p, &FACES)).convex_solid(9001).unwrap();
    point_near(s.report().centroid_mm, [1002.5; 3]);
}
#[test]
fn translated_volume() {
    let p = TETRA.map(|p| p.map(|x| x + 1000.));
    near(
        parse(&mesh(&p, &FACES))
            .convex_solid(9001)
            .unwrap()
            .report()
            .volume_mm3,
        1000. / 6.,
    );
}
#[test]
fn scaled_volume() {
    let p = TETRA.map(|p| p.map(|x| 2. * x));
    near(
        parse(&mesh(&p, &FACES))
            .convex_solid(9001)
            .unwrap()
            .report()
            .volume_mm3,
        8000. / 6.,
    );
}
#[test]
fn scaled_area() {
    let p = TETRA.map(|p| p.map(|x| 2. * x));
    near(
        parse(&mesh(&p, &FACES))
            .convex_solid(9001)
            .unwrap()
            .report()
            .area_mm2,
        4. * (150. + 50. * 3_f64.sqrt()),
    );
}
#[test]
fn source_metre_units() {
    let data = mesh(&TETRA, &FACES);
    let d = StepFile::parse(&format!(
        "{HEADER}{}{data}ENDSEC;END-ISO-10303-21;",
        UNITS.replace(".MILLI.", "$")
    ))
    .unwrap();
    near(d.convex_solid(9001).unwrap().report().volume_mm3, 1e12 / 6.);
}
#[test]
fn reversed_shell_rejected() {
    let f = FACES.map(|[a, b, c]| [a, c, b]);
    assert!(parse(&mesh(&TETRA, &f)).convex_solid(9001).is_err());
}
#[test]
fn inconsistent_face_rejected() {
    let mut f = FACES;
    f[0].swap(0, 1);
    assert!(parse(&mesh(&TETRA, &f)).convex_solid(9001).is_err());
}
#[test]
fn missing_face_rejected() {
    assert!(parse(&mesh(&TETRA, &FACES[..3]))
        .convex_solid(9001)
        .is_err());
}
#[test]
fn duplicate_face_rejected() {
    let mut f = FACES.to_vec();
    f.push(FACES[0]);
    assert!(parse(&mesh(&TETRA, &f)).convex_solid(9001).is_err());
}
#[test]
fn open_shell_rejected() {
    assert!(
        parse(&mesh(&TETRA, &FACES).replace("CLOSED_SHELL", "OPEN_SHELL"))
            .convex_solid(9001)
            .is_err()
    );
}
#[test]
fn wrong_entity_rejected() {
    assert!(tetra().convex_solid(9000).is_err());
}
#[test]
fn flat_tetra_rejected() {
    let mut p = TETRA;
    p[3] = [2., 2., 0.];
    assert!(parse(&mesh(&p, &FACES)).convex_solid(9001).is_err());
}
#[test]
fn coincident_vertices_rejected() {
    let mut p = TETRA;
    p[3] = p[0];
    assert!(parse(&mesh(&p, &FACES)).convex_solid(9001).is_err());
}
const OCT: [P; 6] = [
    [10., 0., 0.],
    [0., 10., 0.],
    [-10., 0., 0.],
    [0., -10., 0.],
    [0., 0., 10.],
    [0., 0., -10.],
];
const OCT_F: [[usize; 3]; 8] = [
    [0, 1, 4],
    [1, 2, 4],
    [2, 3, 4],
    [3, 0, 4],
    [1, 0, 5],
    [2, 1, 5],
    [3, 2, 5],
    [0, 3, 5],
];
#[test]
fn octahedron_volume() {
    near(
        parse(&mesh(&OCT, &OCT_F))
            .convex_solid(9001)
            .unwrap()
            .report()
            .volume_mm3,
        4000. / 3.,
    );
}
#[test]
fn octahedron_area() {
    near(
        parse(&mesh(&OCT, &OCT_F))
            .convex_solid(9001)
            .unwrap()
            .report()
            .area_mm2,
        400. * 3_f64.sqrt(),
    );
}
#[test]
fn octahedron_centroid() {
    point_near(
        parse(&mesh(&OCT, &OCT_F))
            .convex_solid(9001)
            .unwrap()
            .report()
            .centroid_mm,
        [0.; 3],
    );
}
#[test]
fn concave_indented_octahedron_rejected() {
    let mut p = OCT;
    p[4] = [0., 0., -2.];
    assert!(parse(&mesh(&p, &OCT_F)).convex_solid(9001).is_err());
}
const SURF:&str="#10=CARTESIAN_POINT('',(0.,0.,0.));#11=CARTESIAN_POINT('',(0.,1.,0.));#12=CARTESIAN_POINT('',(1.,0.,0.));#13=CARTESIAN_POINT('',(1.,1.,2.));#14=(BOUNDED_SURFACE() B_SPLINE_SURFACE(1,1,((#10,#11),(#12,#13)),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS((2,2),(2,2),(2.,4.),(5.,9.),.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(((2.,4.),(3.,6.))) REPRESENTATION_ITEM('') SURFACE());";
fn reimport(d: &StepFile) -> StepFile {
    StepFile::parse(&d.export_source_surface(14).unwrap()).unwrap()
}
#[test]
fn source_weight_export_exact() {
    let d = parse(SURF);
    let r = reimport(&d);
    assert_eq!(
        r.raw_surface_weights(r.surface_ids()[0]).unwrap(),
        vec![2., 3., 4., 6.]
    );
}
#[test]
fn source_export_exact_knots() {
    let d = parse(SURF);
    let r = reimport(&d);
    let s = r.surface(r.surface_ids()[0]).unwrap();
    assert_eq!(s.axes().0.knots(), &[2., 2., 4., 4.]);
    assert_eq!(s.axes().1.knots(), &[5., 5., 9., 9.]);
}
#[test]
fn source_export_exact_geometry() {
    let d = parse(SURF);
    let r = reimport(&d);
    assert_eq!(
        d.surface(14).unwrap(),
        r.surface(r.surface_ids()[0]).unwrap()
    );
}
#[test]
fn source_export_exact_jets() {
    let d = parse(SURF);
    let r = reimport(&d);
    let a = d.surface(14).unwrap();
    let b = r.surface(r.surface_ids()[0]).unwrap();
    for u in [2., 3., 4.] {
        for v in [5., 7., 9.] {
            assert_eq!(a.jet(u, v).unwrap(), b.jet(u, v).unwrap());
        }
    }
}
#[test]
fn source_export_deterministic() {
    let d = parse(SURF);
    assert_eq!(
        d.export_source_surface(14).unwrap(),
        d.export_source_surface(14).unwrap()
    );
}
#[test]
fn source_export_rejects_wrong_entity() {
    assert!(parse(SURF).export_source_surface(10).is_err());
}

#[test]
fn canonical_document_exposes_convex_solid_and_source_export() {
    let encoded = format!(
        "{HEADER}{UNITS}{}ENDSEC;END-ISO-10303-21;",
        mesh(&TETRA, &FACES)
    );
    let canonical = witness_x::step::StepFile::parse(&encoded).unwrap();
    let solid = canonical.convex_solid(9001).unwrap();
    near(solid.report().volume_mm3, 1000. / 6.);
    assert_eq!(solid.report(), tetra().convex_solid(9001).unwrap().report());
    let out = canonical.export_convex_solid(9001).unwrap();
    let round = witness_x::step::StepFile::parse(&out).unwrap();
    assert_eq!(round.convex_solid(9001).unwrap().report(), solid.report());
}
