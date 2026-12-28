use witness_x::step_native::{Schema, StepFile};
use witness_x::trim::TrimLocation;
type U = [f64; 2];
type P = [f64; 3];
const HEADER: &str = "ISO-10303-21;HEADER;FILE_DESCRIPTION(('fixture'),'2;1');FILE_NAME('fixture.stp','',(''),(''),'WX','WX','');FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;";
const BASE: &str = "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));#2=GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));#3=(GEOMETRIC_REPRESENTATION_CONTEXT(2) REPRESENTATION_CONTEXT('',''));#10=CARTESIAN_POINT('',(0.,0.,0.));#11=CARTESIAN_POINT('',(10.,0.,0.));#12=CARTESIAN_POINT('',(0.,20.,0.));#13=CARTESIAN_POINT('',(10.,20.,4.));";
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
fn lift([u, v]: U, k: f64) -> P {
    let d = (1. - u) * (1. - v) + k * (u * (1. - v) + (1. - u) * v) + u * v;
    [
        10. * (k * u * (1. - v) + u * v) / d,
        20. * (k * (1. - u) * v + u * v) / d,
        4. * u * v / d,
    ]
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
    (0..k).fold(1., |x, i| x * (n - i) as f64 / (i + 1) as f64)
}
fn weights(n: usize) -> Vec<f64> {
    match n {
        1 => vec![1., 1.],
        2 => vec![1., 0.5, 1.],
        3 => vec![1., 0.5, 0.5, 1.],
        _ => panic!("fixture degree"),
    }
}
// Independent coefficients of the known rational graph, expressed through
// W^2, UW, VW and UV rather than the kernel's four tensor basis products.
fn composed(p: &[U], w: &[f64], k: f64) -> Vec<(P, f64)> {
    let n = p.len() - 1;
    (0..=2 * n)
        .map(|l| {
            let mut q = [0.; 3];
            let mut den = 0.;
            for i in l.saturating_sub(n)..=l.min(n) {
                let j = l - i;
                let f = choose(n, i) * choose(n, j) / choose(2 * n, l) * w[i] * w[j];
                let u = p[i][0];
                let v = p[j][1];
                den += f * (1. + (k - 1.) * (u + v) + (2. - 2. * k) * u * v);
                q[0] += f * 10. * (k * u + (1. - k) * u * v);
                q[1] += f * 20. * (k * v + (1. - k) * u * v);
                q[2] += f * 4. * u * v;
            }
            (q.map(|x| x / den), den)
        })
        .collect()
}
fn fixture(loops: &[Vec<Vec<U>>], sense: bool, flip: bool, k: f64) -> String {
    let mut s = BASE.to_owned();
    s.push_str(&format!("#14=(BOUNDED_SURFACE() B_SPLINE_SURFACE(1,1,((#10,#12),(#11,#13)),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS((2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(((1.,{k:.17e}),({k:.17e},1.))) REPRESENTATION_ITEM('') SURFACE());"));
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
            let a = add(format!("CARTESIAN_POINT('',{})", xyz(&lift(p[0], k))));
            verts.push(add(format!("VERTEX_POINT('',#{a})")));
        }
        let mut oes = Vec::new();
        for (i, p) in arcs.iter().enumerate() {
            let n = p.len() - 1;
            let w = weights(n);
            let world = composed(p, &w, k);
            let mut uv = Vec::new();
            let mut xyz_ids = Vec::new();
            for a in p {
                uv.push(add(format!("CARTESIAN_POINT('',{})", xyz(a))));
            }
            for (a, _) in &world {
                xyz_ids.push(add(format!("CARTESIAN_POINT('',{})", xyz(a))));
            }
            let ids = |v: &[u64]| {
                v.iter()
                    .map(|x| format!("#{x}"))
                    .collect::<Vec<_>>()
                    .join(",")
            };
            let curve = |d: usize, v: &[u64], w: &[f64]| {
                format!("(BOUNDED_CURVE() B_SPLINE_CURVE({d},({}),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS(({},{}),(0.,1.),.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE({}) REPRESENTATION_ITEM(''))",ids(v),d+1,d+1,xyz(w))
            };
            let pc = add(curve(n, &uv, &w));
            let wc = add(curve(
                2 * n,
                &xyz_ids,
                &world.iter().map(|(_, w)| *w).collect::<Vec<_>>(),
            ));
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
            if flip { "F" } else { "T" }
        )));
    }
    let ids = bounds
        .iter()
        .map(|x| format!("#{x}"))
        .collect::<Vec<_>>()
        .join(",");
    s.push_str(&format!(
        "#9000=ADVANCED_FACE('',({ids}),#14,.{}.);",
        if sense { "T" } else { "F" }
    ));
    s
}
fn data(k: f64) -> String {
    fixture(&[outer(), hole()], true, false, k)
}
fn d(k: f64) -> StepFile {
    parse(&data(k))
}
fn f(k: f64) -> witness_x::step_native::CurvedNurbsFace {
    d(k).curved_nurbs_face(9000).unwrap()
}
fn close(a: P, b: P) {
    for (a, b) in a.into_iter().zip(b) {
        assert!((a - b).abs() < 1e-8, "{a} != {b}");
    }
}
fn edges(doc: &StepFile) -> Vec<u64> {
    (100..9000)
        .filter(|&id| {
            doc.entity(id)
                .is_some_and(|e| e.components[0].name == "EDGE_CURVE")
        })
        .collect()
}
fn round(doc: &StepFile) -> StepFile {
    StepFile::parse(&doc.export_curved_face(9000).unwrap()).unwrap()
}
#[test]
fn rational_trim_face_id() {
    assert_eq!(f(1.).id(), 9000);
}
#[test]
fn rational_trim_original_weights() {
    assert_eq!(f(1.).domain().outer().curves()[1].weights(), &[1., 0.5, 1.]);
}
#[test]
fn rational_trim_hole_weights() {
    assert_eq!(
        f(1.).domain().holes()[0].curves()[0].weights(),
        &[1., 0.5, 1.]
    );
}
#[test]
fn rational_trim_native_domain() {
    assert_eq!(f(1.).domain().outer().bounds(), [[0., 1.]; 2]);
}
#[test]
fn rational_outer_boundary() {
    assert_eq!(
        f(1.).domain().classify([5. / 6., 0.5]).unwrap(),
        TrimLocation::Boundary
    );
}
#[test]
fn rational_hole_boundary() {
    assert_eq!(
        f(1.).domain().classify([13. / 48., 0.375]).unwrap(),
        TrimLocation::Boundary
    );
}
#[test]
fn rational_hole_exterior() {
    assert_eq!(
        f(1.).domain().classify([0.4, 0.375]).unwrap(),
        TrimLocation::Outside
    );
}
#[test]
fn rational_outer_exterior() {
    assert_eq!(
        f(1.).domain().classify([0.85, 0.5]).unwrap(),
        TrimLocation::Outside
    );
}
#[test]
fn rational_interior() {
    close(f(1.).point(0.625, 0.5).unwrap(), lift([0.625, 0.5], 1.));
}
#[test]
fn rational_midpoint() {
    close(
        f(1.).boundary_jet(edges(&d(1.))[1], 0.5).unwrap()[0],
        lift([5. / 6., 0.5], 1.),
    );
}
#[test]
fn rational_first_derivative() {
    close(
        f(1.).boundary_jet(edges(&d(1.))[1], 0.5).unwrap()[1],
        [0., 20., 10. / 3.],
    );
}
#[test]
fn rational_second_derivative() {
    close(
        f(1.).boundary_jet(edges(&d(1.))[1], 0.5).unwrap()[2],
        [40. / 9., 0., 8. / 9.],
    );
}
#[test]
fn rational_third_derivative() {
    close(
        f(1.).boundary_jet(edges(&d(1.))[1], 0.5).unwrap()[3],
        [0., -160., -64. / 3.],
    );
}
#[test]
fn rational_curve_matches_world() {
    let doc = d(1.);
    let face = f(1.);
    for id in edges(&doc) {
        for t in [0., 0.125, 0.5, 0.875, 1.] {
            close(
                doc.edge_point(id, t).unwrap(),
                face.boundary_jet(id, t).unwrap()[0],
            );
        }
    }
}
#[test]
fn rational_support_weights() {
    assert_eq!(f(0.5).surface().weights(), &[1., 0.5, 0.5, 1.]);
}
#[test]
fn rational_support_interior() {
    close(f(0.5).point(0.625, 0.5).unwrap(), lift([0.625, 0.5], 0.5));
}
#[test]
fn rational_support_boundary() {
    close(
        f(0.5).boundary_jet(edges(&d(0.5))[1], 0.5).unwrap()[0],
        lift([5. / 6., 0.5], 0.5),
    );
}
#[test]
fn rational_support_hole_boundary() {
    close(
        f(0.5).boundary_jet(edges(&d(0.5))[4], 0.5).unwrap()[0],
        lift([13. / 48., 0.375], 0.5),
    );
}
#[test]
fn rational_support_world_agreement() {
    let doc = d(0.5);
    let face = f(0.5);
    for id in edges(&doc) {
        for t in [0., 0.25, 0.5, 0.75, 1.] {
            close(
                doc.edge_point(id, t).unwrap(),
                face.boundary_jet(id, t).unwrap()[0],
            );
        }
    }
}
#[test]
fn rational_face_reversed() {
    assert!(!parse(&fixture(
        &[reverse(&outer()), reverse(&hole())],
        false,
        false,
        0.5
    ))
    .curved_nurbs_face(9000)
    .unwrap()
    .same_sense());
}
#[test]
fn rational_face_reversed_bound() {
    assert!(parse(&fixture(
        &[reverse(&outer()), reverse(&hole())],
        true,
        true,
        0.5
    ))
    .curved_nurbs_face(9000)
    .is_ok());
}
#[test]
fn rational_face_wrong_sense() {
    assert!(parse(&fixture(&[outer(), hole()], false, false, 0.5))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn rational_face_wrong_hole_sense() {
    assert!(
        parse(&fixture(&[outer(), reverse(&hole())], true, false, 0.5))
            .curved_nurbs_face(9000)
            .is_err()
    );
}
#[test]
fn rational_face_overlapping_holes() {
    assert!(
        parse(&fixture(&[outer(), hole(), hole()], true, false, 0.5))
            .curved_nurbs_face(9000)
            .is_err()
    );
}
#[test]
fn rational_face_touching_hole() {
    let h = polygon(&[[0.125, 0.25], [0.125, 0.5], [0.5, 0.5], [0.5, 0.25]]);
    assert!(parse(&fixture(&[outer(), h], true, false, 0.5))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn rational_face_changed_support() {
    assert!(parse(&data(0.5).replace("(10.,20.,4.)", "(10.,20.,4.1)"))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn rational_face_cubic_arc() {
    let mut p = outer();
    p[1] = vec![[0.875, 0.125], [0.75, 0.375], [0.75, 0.625], [0.875, 0.875]];
    let doc = parse(&fixture(&[p], true, false, 0.5));
    assert_eq!(
        doc.curved_nurbs_face(9000)
            .unwrap()
            .domain()
            .outer()
            .curves()[1]
            .axis()
            .degree(),
        3
    );
}
#[test]
fn rational_face_degree_limit() {
    let s = fixture(&[outer()], true, false, 0.5);
    assert!(parse(&s.replace("B_SPLINE_CURVE(2,", "B_SPLINE_CURVE(4,"))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn curved_export_deterministic() {
    let doc = d(0.5);
    assert_eq!(
        doc.export_curved_face(9000).unwrap(),
        doc.export_curved_face(9000).unwrap()
    );
}
#[test]
fn curved_export_schema() {
    assert_eq!(round(&d(0.5)).schema(), Schema::Ap242);
}
#[test]
fn curved_export_original_support() {
    assert_eq!(
        round(&d(0.5)).surface(14).unwrap(),
        d(0.5).surface(14).unwrap()
    );
}
#[test]
fn curved_export_original_weights() {
    assert_eq!(
        round(&d(0.5)).raw_surface_weights(14).unwrap(),
        vec![1., 0.5, 0.5, 1.]
    );
}
#[test]
fn curved_export_hole_count() {
    assert_eq!(
        round(&d(0.5))
            .curved_nurbs_face(9000)
            .unwrap()
            .domain()
            .holes()
            .len(),
        1
    );
}
#[test]
fn curved_export_edge_ids() {
    assert_eq!(edges(&round(&d(0.5))), edges(&d(0.5)));
}
#[test]
fn curved_export_exact_jets() {
    let doc = d(0.5);
    let a = doc.curved_nurbs_face(9000).unwrap();
    let b = round(&doc).curved_nurbs_face(9000).unwrap();
    for id in edges(&doc) {
        for t in [0., 0.5, 1.] {
            assert_eq!(
                a.boundary_jet(id, t).unwrap(),
                b.boundary_jet(id, t).unwrap()
            );
        }
    }
}
#[test]
fn curved_export_idempotent() {
    let doc = d(0.5);
    assert_eq!(
        doc.export_curved_face(9000).unwrap(),
        round(&doc).export_curved_face(9000).unwrap()
    );
}
#[test]
fn curved_export_omits_unrelated() {
    let doc = parse(&format!(
        "{}#9999=CARTESIAN_POINT('',(1.,2.,3.));",
        data(0.5)
    ));
    assert!(round(&doc).entity(9999).is_none());
}
#[test]
fn curved_export_rejects_wrong_root() {
    assert!(d(0.5).export_curved_face(14).is_err());
}
#[test]
fn curved_export_rejects_invalid_face() {
    assert!(parse(&fixture(&[outer(), hole()], false, false, 0.5))
        .export_curved_face(9000)
        .is_err());
}
#[test]
fn curved_export_preserves_reverse_sense() {
    let doc = parse(&fixture(
        &[reverse(&outer()), reverse(&hole())],
        false,
        false,
        0.5,
    ));
    assert!(!round(&doc).curved_nurbs_face(9000).unwrap().same_sense());
}
