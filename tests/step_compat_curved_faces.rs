use witness_x::step_compat::StepFile;
use witness_x::trim::TrimLocation;
type U = [f64; 2];
const HEADER:&str="ISO-10303-21;HEADER;FILE_DESCRIPTION(('fixture'),'2;1');FILE_NAME('fixture.stp','',(''),(''),'WX','WX','');FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;";
const BASE:&str="#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));#2=GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));#3=(GEOMETRIC_REPRESENTATION_CONTEXT(2) REPRESENTATION_CONTEXT('',''));#10=CARTESIAN_POINT('',(0.,0.,0.));#11=CARTESIAN_POINT('',(10.,0.,0.));#12=CARTESIAN_POINT('',(0.,20.,0.));#13=CARTESIAN_POINT('',(10.,20.,4.));#14=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#10,#12),(#11,#13)),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);";
fn parse(s: &str) -> StepFile {
    StepFile::parse(&format!("{HEADER}{s}ENDSEC;END-ISO-10303-21;")).unwrap()
}
fn polygon(p: &[U]) -> Vec<Vec<U>> {
    p.iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(&a, &b)| vec![a, b])
        .collect()
}
fn outer() -> Vec<Vec<U>> {
    let mut p = polygon(&[
        [0.125, 0.125],
        [0.875, 0.125],
        [0.875, 0.875],
        [0.125, 0.875],
    ]);
    p[1] = vec![[0.875, 0.125], [0.75, 0.5], [0.875, 0.875]];
    p
}
fn hole() -> Vec<Vec<U>> {
    let mut p = polygon(&[[0.25, 0.25], [0.25, 0.5], [0.5, 0.5], [0.5, 0.25]]);
    p[0] = vec![[0.25, 0.25], [0.3125, 0.375], [0.25, 0.5]];
    p
}
fn reverse(p: &[Vec<U>]) -> Vec<Vec<U>> {
    p.iter()
        .rev()
        .map(|a| a.iter().rev().copied().collect())
        .collect()
}
fn lift([u, v]: U) -> [f64; 3] {
    [10. * u, 20. * v, 4. * u * v]
}
fn xyz(p: &[f64]) -> String {
    format!(
        "({})",
        p.iter()
            .map(|x| format!("{x:.17e}"))
            .collect::<Vec<_>>()
            .join(",")
    )
}
fn choose(n: usize, k: usize) -> f64 {
    if k > n {
        0.
    } else {
        (0..k).fold(1., |x, i| x * (n - i) as f64 / (i + 1) as f64)
    }
}
// Independent fixture builder: polynomial coefficients of the known bilinear
// graph, via degree elevation of x/y and Bernstein multiplication of u*v.
fn lifted_poles(p: &[U]) -> Vec<[f64; 3]> {
    let n = p.len() - 1;
    (0..=2 * n)
        .map(|k| {
            let mut q = [0.; 3];
            for i in 0..=n {
                if k >= i && k - i <= n {
                    let j = k - i;
                    let w = choose(n, i) * choose(n, j) / choose(2 * n, k);
                    q[0] += w * 10. * p[i][0];
                    q[1] += w * 20. * p[j][1];
                    q[2] += w * 4. * p[i][0] * p[j][1];
                }
            }
            q
        })
        .collect()
}
fn fixture(loops: &[Vec<Vec<U>>], sense: bool, flip_bounds: bool) -> String {
    let mut s = BASE.to_owned();
    let mut next = 100_u64;
    let mut add = |name: String| {
        let id = next;
        next += 1;
        s.push_str(&format!("#{id}={name};"));
        id
    };
    let mut bounds = Vec::new();
    for (li, arcs) in loops.iter().enumerate() {
        let mut verts = Vec::new();
        for p in arcs {
            let a = add(format!("CARTESIAN_POINT('',{})", xyz(&lift(p[0]))));
            verts.push(add(format!("VERTEX_POINT('',#{a})")));
        }
        let mut oes = Vec::new();
        for (i, p) in arcs.iter().enumerate() {
            let n = p.len() - 1;
            let mut uv = Vec::new();
            let mut world = Vec::new();
            for a in p {
                uv.push(add(format!("CARTESIAN_POINT('',{})", xyz(a))));
            }
            for a in lifted_poles(p) {
                world.push(add(format!("CARTESIAN_POINT('',{})", xyz(&a))));
            }
            let ids = |v: &[u64]| {
                v.iter()
                    .map(|x| format!("#{x}"))
                    .collect::<Vec<_>>()
                    .join(",")
            };
            let curve = |d: usize, v: &[u64]| {
                format!("B_SPLINE_CURVE_WITH_KNOTS('',{d},({}),.UNSPECIFIED.,.F.,.F.,({},{}),(0.,1.),.UNSPECIFIED.)",ids(v),d+1,d+1)
            };
            let pc = add(curve(n, &uv));
            let wc = add(curve(2 * n, &world));
            let rep = add(format!("DEFINITIONAL_REPRESENTATION('',(#{pc}),#3)"));
            let pcurve = add(format!("PCURVE('',#14,#{rep})"));
            let sc = add(format!("SURFACE_CURVE('',#{wc},(#{pcurve}),.CURVE_3D.)"));
            let e = add(format!(
                "EDGE_CURVE('',#{},#{},#{sc},.T.)",
                verts[i],
                verts[(i + 1) % verts.len()]
            ));
            oes.push(add(format!("ORIENTED_EDGE('',*,*,#{e},.T.)")));
        }
        let ids = oes
            .iter()
            .map(|x| format!("#{x}"))
            .collect::<Vec<_>>()
            .join(",");
        let l = add(format!("EDGE_LOOP('',({ids}))"));
        bounds.push(add(format!(
            "{}('',#{l},.{}.)",
            if li == 0 {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            },
            if flip_bounds { "F" } else { "T" }
        )));
    }
    let ids = bounds
        .iter()
        .map(|x| format!("#{x}"))
        .collect::<Vec<_>>()
        .join(",");
    s.push_str(
        &format!(
            "#9000=ADVANCED_FACE('',({ids}),#14,.{} .);",
            if sense { "T" } else { "F" }
        )
        .replace(" .)", ".)"),
    );
    s
}
fn data() -> String {
    fixture(&[outer(), hole()], true, false)
}
fn d() -> StepFile {
    parse(&data())
}
fn f() -> witness_x::step_compat::CurvedNurbsFace {
    d().curved_nurbs_face(9000).unwrap()
}
fn close(a: [f64; 3], b: [f64; 3]) {
    for (a, b) in a.into_iter().zip(b) {
        assert!((a - b).abs() < 1e-8, "{a} != {b}");
    }
}
fn edge_ids(doc: &StepFile) -> Vec<u64> {
    (100..9000)
        .filter(|&id| {
            doc.entity(id)
                .is_some_and(|e| e.components[0].name == "EDGE_CURVE")
        })
        .collect()
}
#[test]
fn face_source_id() {
    assert_eq!(f().id(), 9000);
}
#[test]
fn face_support_id() {
    assert_eq!(f().support_id(), 14);
}
#[test]
fn face_sense() {
    assert!(f().same_sense());
}
#[test]
fn outer_four_arcs() {
    assert_eq!(f().domain().outer().curves().len(), 4);
}
#[test]
fn one_hole() {
    assert_eq!(f().domain().holes().len(), 1);
}
#[test]
fn hole_four_arcs() {
    assert_eq!(f().domain().holes()[0].curves().len(), 4);
}
#[test]
fn original_surface() {
    assert_eq!(f().surface(), &d().surface(14).unwrap());
}
#[test]
fn original_domain() {
    assert_eq!(f().domain().outer().bounds(), [[0., 1.]; 2]);
}
#[test]
fn interior_exact() {
    close(f().point(0.625, 0.5).unwrap(), lift([0.625, 0.5]));
}
#[test]
fn interior_classification() {
    assert_eq!(
        f().domain().classify([0.625, 0.5]).unwrap(),
        TrimLocation::Inside
    );
}
#[test]
fn exterior_classification() {
    assert_eq!(
        f().domain().classify([0.85, 0.5]).unwrap(),
        TrimLocation::Outside
    );
}
#[test]
fn hole_classification() {
    assert_eq!(
        f().domain().classify([0.4, 0.375]).unwrap(),
        TrimLocation::Outside
    );
}
#[test]
fn hole_point_rejected() {
    assert!(f().point(0.4, 0.375).is_err());
}
#[test]
fn exterior_point_rejected() {
    assert!(f().point(0.85, 0.5).is_err());
}
#[test]
fn curved_outer_boundary() {
    assert_eq!(
        f().domain().classify([0.8125, 0.5]).unwrap(),
        TrimLocation::Boundary
    );
}
#[test]
fn curved_hole_boundary() {
    assert_eq!(
        f().domain().classify([0.28125, 0.375]).unwrap(),
        TrimLocation::Boundary
    );
}
#[test]
fn curved_outer_exact_lift() {
    let id = edge_ids(&d())[1];
    close(f().boundary_jet(id, 0.5).unwrap()[0], lift([0.8125, 0.5]));
}
#[test]
fn curved_hole_exact_lift() {
    let id = edge_ids(&d())[4];
    close(
        f().boundary_jet(id, 0.5).unwrap()[0],
        lift([0.28125, 0.375]),
    );
}
#[test]
fn curved_outer_first_derivative() {
    let id = edge_ids(&d())[1];
    close(f().boundary_jet(id, 0.5).unwrap()[1], [0., 15., 2.4375]);
}
#[test]
fn curved_outer_second_derivative() {
    let id = edge_ids(&d())[1];
    close(f().boundary_jet(id, 0.5).unwrap()[2], [5., 0., 1.]);
}
#[test]
fn curved_outer_third_derivative() {
    let id = edge_ids(&d())[1];
    close(f().boundary_jet(id, 0.5).unwrap()[3], [0., 0., 4.5]);
}
#[test]
fn edge_world_matches_uv() {
    let doc = d();
    let face = f();
    for id in edge_ids(&doc) {
        for t in [0., 0.25, 0.5, 0.75, 1.] {
            close(
                doc.edge_point(id, t).unwrap(),
                face.boundary_jet(id, t).unwrap()[0],
            );
        }
    }
}
#[test]
fn noniso_straight_diagonal() {
    let p = polygon(&[[0.125, 0.125], [0.875, 0.125], [0.5, 0.875]]);
    let doc = parse(&fixture(&[p], true, false));
    let face = doc.curved_nurbs_face(9000).unwrap();
    close(
        face.boundary_jet(edge_ids(&doc)[1], 0.5).unwrap()[0],
        lift([0.6875, 0.5]),
    );
}
#[test]
fn no_hole_admitted() {
    assert!(parse(&fixture(&[outer()], true, false))
        .curved_nurbs_face(9000)
        .is_ok());
}
#[test]
fn reversed_face_admitted() {
    let doc = parse(&fixture(
        &[reverse(&outer()), reverse(&hole())],
        false,
        false,
    ));
    assert!(!doc.curved_nurbs_face(9000).unwrap().same_sense());
}
#[test]
fn reverse_bound_admitted() {
    let doc = parse(&fixture(&[reverse(&outer()), reverse(&hole())], true, true));
    assert!(doc.curved_nurbs_face(9000).is_ok());
}
#[test]
fn inconsistent_face_sense_rejected() {
    assert!(parse(&fixture(&[outer(), hole()], false, false))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn wrong_hole_orientation_rejected() {
    assert!(parse(&fixture(&[outer(), reverse(&hole())], true, false))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn outside_hole_rejected() {
    let h = polygon(&[[0.01, 0.01], [0.01, 0.1], [0.1, 0.1], [0.1, 0.01]]);
    assert!(parse(&fixture(&[outer(), h], true, false))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn touching_hole_rejected() {
    let h = polygon(&[[0.125, 0.25], [0.125, 0.5], [0.5, 0.5], [0.5, 0.25]]);
    assert!(parse(&fixture(&[outer(), h], true, false))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn overlapping_holes_rejected() {
    assert!(parse(&fixture(&[outer(), hole(), hole()], true, false))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn two_disjoint_holes() {
    let h = polygon(&[[0.5625, 0.25], [0.5625, 0.5], [0.6875, 0.5], [0.6875, 0.25]]);
    assert_eq!(
        parse(&fixture(&[outer(), hole(), h], true, false))
            .curved_nurbs_face(9000)
            .unwrap()
            .domain()
            .holes()
            .len(),
        2
    );
}
#[test]
fn uv_out_of_support_rejected() {
    let p = polygon(&[[-0.1, 0.125], [0.875, 0.125], [0.5, 0.875]]);
    assert!(parse(&fixture(&[p], true, false))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn self_crossing_rejected() {
    let p = polygon(&[
        [0.125, 0.125],
        [0.875, 0.875],
        [0.125, 0.875],
        [0.875, 0.125],
    ]);
    assert!(parse(&fixture(&[p], true, false))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn invalid_edge_parameter() {
    assert!(f().boundary_jet(edge_ids(&d())[0], 1.1).is_err());
}
#[test]
fn unknown_edge_rejected() {
    assert!(f().boundary_jet(99999, 0.5).is_err());
}
#[test]
fn nonfinite_edge_parameter() {
    assert!(f().boundary_jet(edge_ids(&d())[0], f64::NAN).is_err());
}
#[test]
fn altered_support_rejected() {
    assert!(parse(&data().replace("(10.,20.,4.)", "(10.,20.,5.)"))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn wrong_entity_rejected() {
    assert!(d().curved_nurbs_face(14).is_err());
}
#[test]
fn nonmonotone_arc_rejected() {
    let mut p = outer();
    p[1] = vec![[0.875, 0.125], [0.75, 0.99], [0.875, 0.875]];
    assert!(parse(&fixture(&[p], true, false))
        .curved_nurbs_face(9000)
        .is_err());
}
