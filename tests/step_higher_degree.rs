use witness_x::step_native::{Schema, StepFile};
use witness_x::trim::TrimLocation;
type U = [f64; 2];
type P = [f64; 3];
const HEADER: &str = "ISO-10303-21;HEADER;FILE_DESCRIPTION(('fixture'),'2;1');FILE_NAME('fixture.stp','',(''),(''),'WX','WX','');FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;";
const BASE: &str = "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));#2=GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));#3=(GEOMETRIC_REPRESENTATION_CONTEXT(2) REPRESENTATION_CONTEXT('',''));";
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
    let d = 1. + k * u;
    [
        10. * u * (1. + k) / d,
        20. * v,
        (4. * u * v + 2. * u * u + 3. * v * v) / d,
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
// Independent reference: convert the UV rational polynomials to the
// power basis, evaluate the known graph numerator/denominator, then
// convert back to degree 4n Bernstein coefficients.
fn mul(a: &[f64], b: &[f64]) -> Vec<f64> {
    let mut c = vec![0.; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            c[i + j] += x * y;
        }
    }
    c
}
fn power(a: &[f64]) -> Vec<f64> {
    let n = a.len() - 1;
    let mut b = vec![0.; n + 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter_mut().enumerate().skip(i) {
            *y += x * choose(n, i) * choose(n - i, j - i) * if (j - i) % 2 == 0 { 1. } else { -1. };
        }
    }
    b
}
fn bern(a: &[f64], n: usize, i: usize) -> f64 {
    a.iter()
        .enumerate()
        .take(i + 1)
        .map(|(j, x)| x * choose(i, j) / choose(n, j))
        .sum()
}
fn composed(p: &[U], w: &[f64], k: f64) -> Vec<(P, f64)> {
    let n = p.len() - 1;
    let u = power(&p.iter().zip(w).map(|(p, w)| p[0] * w).collect::<Vec<_>>());
    let v = power(&p.iter().zip(w).map(|(p, w)| p[1] * w).collect::<Vec<_>>());
    let w = power(w);
    let d: Vec<_> = w.iter().zip(&u).map(|(w, u)| w + k * u).collect();
    let w2 = mul(&w, &w);
    let den = mul(&mul(&d, &w), &w2);
    let x = mul(&mul(&u, &w), &w2)
        .iter()
        .map(|x| x * 10. * (1. + k))
        .collect::<Vec<_>>();
    let y = mul(&mul(&v, &d), &w2)
        .iter()
        .map(|x| x * 20.)
        .collect::<Vec<_>>();
    let uv = mul(&u, &v);
    let uu = mul(&u, &u);
    let vv = mul(&v, &v);
    let z = mul(
        &uv.iter()
            .zip(uu)
            .zip(vv)
            .map(|((uv, uu), vv)| 4. * uv + 2. * uu + 3. * vv)
            .collect::<Vec<_>>(),
        &w2,
    );
    (0..=4 * n)
        .map(|i| {
            let d = bern(&den, 4 * n, i);
            (
                [
                    bern(&x, 4 * n, i) / d,
                    bern(&y, 4 * n, i) / d,
                    bern(&z, 4 * n, i) / d,
                ],
                d,
            )
        })
        .collect()
}
fn fixture(loops: &[Vec<Vec<U>>], sense: bool, flip: bool, k: f64) -> String {
    let mut s = BASE.to_owned();
    // Biquadratic graph with denominator 1+k*u. Homogeneous
    // control coefficients follow directly from the monomials.
    for j in 0..3 {
        for i in 0..3 {
            let u = i as f64 / 2.;
            let v = j as f64 / 2.;
            let d = 1. + k * u;
            let z = (4. * u * v + if i == 2 { 2. } else { 0. } + if j == 2 { 3. } else { 0. }) / d;
            let p = [10. * u * (1. + k) / d, 20. * v, z];
            s.push_str(&format!(
                "#{}=CARTESIAN_POINT('',{});",
                20 + j * 3 + i,
                xyz(&p)
            ));
        }
    }
    let ws = xyz(&[1.; 3]);
    let wm = xyz(&[1. + k * 0.5; 3]);
    let wh = xyz(&[1. + k; 3]);
    s.push_str(&format!("#14=(BOUNDED_SURFACE() B_SPLINE_SURFACE(2,2,((#20,#23,#26),(#21,#24,#27),(#22,#25,#28)),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS((3,3),(3,3),(0.,1.),(0.,1.),.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(({ws},{wm},{wh})) REPRESENTATION_ITEM('') SURFACE());"));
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
                4 * n,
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
fn biquadratic_face_id() {
    assert_eq!(f(0.).id(), 9000);
}
#[test]
fn biquadratic_support_id() {
    assert_eq!(f(0.).support_id(), 14);
}
#[test]
fn biquadratic_degree_u() {
    assert_eq!(f(0.).surface().axes().0.degree(), 2);
}
#[test]
fn biquadratic_degree_v() {
    assert_eq!(f(0.).surface().axes().1.degree(), 2);
}
#[test]
fn biquadratic_original_poles() {
    assert_eq!(f(0.).surface().poles().len(), 9);
}
#[test]
fn biquadratic_original_knots() {
    assert_eq!(f(0.).surface().axes().0.knots(), &[0., 0., 0., 1., 1., 1.]);
}
#[test]
fn biquadratic_interior() {
    close(f(0.).point(0.625, 0.5).unwrap(), lift([0.625, 0.5], 0.));
}
#[test]
fn biquadratic_outer_boundary() {
    close(
        f(0.).boundary_jet(edges(&d(0.))[1], 0.5).unwrap()[0],
        lift([5. / 6., 0.5], 0.),
    );
}
#[test]
fn biquadratic_hole_boundary() {
    close(
        f(0.).boundary_jet(edges(&d(0.))[4], 0.5).unwrap()[0],
        lift([13. / 48., 0.375], 0.),
    );
}
#[test]
fn biquadratic_hole_rejected() {
    assert!(f(0.).point(0.4, 0.375).is_err());
}
#[test]
fn biquadratic_exterior_rejected() {
    assert!(f(0.).point(0.9, 0.5).is_err());
}
#[test]
fn biquadratic_boundary_classification() {
    assert_eq!(
        f(0.).domain().classify([5. / 6., 0.5]).unwrap(),
        TrimLocation::Boundary
    );
}
#[test]
fn biquadratic_first_derivative() {
    close(
        f(0.).boundary_jet(edges(&d(0.))[1], 0.5).unwrap()[1],
        [0., 20., 19. / 3.],
    );
}
#[test]
fn biquadratic_second_derivative() {
    close(
        f(0.).boundary_jet(edges(&d(0.))[1], 0.5).unwrap()[2],
        [40. / 9., 0., 226. / 27.],
    );
}
#[test]
fn biquadratic_third_derivative() {
    close(
        f(0.).boundary_jet(edges(&d(0.))[1], 0.5).unwrap()[3],
        [0., -160., -136. / 3.],
    );
}
#[test]
fn biquadratic_world_curve_agreement() {
    let doc = d(0.);
    let face = f(0.);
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
fn rational_biquadratic_support() {
    assert_eq!(
        f(1.).surface().weights(),
        &[0.5, 0.75, 1., 0.5, 0.75, 1., 0.5, 0.75, 1.]
    );
}
#[test]
fn rational_biquadratic_interior() {
    close(f(1.).point(0.625, 0.5).unwrap(), lift([0.625, 0.5], 1.));
}
#[test]
fn rational_biquadratic_boundary() {
    close(
        f(1.).boundary_jet(edges(&d(1.))[1], 0.5).unwrap()[0],
        lift([5. / 6., 0.5], 1.),
    );
}
#[test]
fn rational_biquadratic_hole() {
    close(
        f(1.).boundary_jet(edges(&d(1.))[4], 0.5).unwrap()[0],
        lift([13. / 48., 0.375], 1.),
    );
}
#[test]
fn rational_biquadratic_world_agreement() {
    let doc = d(1.);
    let face = f(1.);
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
fn rational_biquadratic_reversed() {
    assert!(!parse(&fixture(
        &[reverse(&outer()), reverse(&hole())],
        false,
        false,
        1.
    ))
    .curved_nurbs_face(9000)
    .unwrap()
    .same_sense());
}
#[test]
fn rational_biquadratic_reversed_bounds() {
    assert!(parse(&fixture(
        &[reverse(&outer()), reverse(&hole())],
        true,
        true,
        1.
    ))
    .curved_nurbs_face(9000)
    .is_ok());
}
#[test]
fn rational_biquadratic_wrong_sense() {
    assert!(parse(&fixture(&[outer(), hole()], false, false, 1.))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn rational_biquadratic_wrong_hole() {
    assert!(
        parse(&fixture(&[outer(), reverse(&hole())], true, false, 1.))
            .curved_nurbs_face(9000)
            .is_err()
    );
}
#[test]
fn rational_biquadratic_cubic_arc() {
    let mut p = outer();
    p[1] = vec![[0.875, 0.125], [0.75, 0.375], [0.75, 0.625], [0.875, 0.875]];
    let doc = parse(&fixture(&[p], true, false, 1.));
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
fn rational_biquadratic_degree_twelve_world() {
    let mut p = outer();
    p[1] = vec![[0.875, 0.125], [0.75, 0.375], [0.75, 0.625], [0.875, 0.875]];
    let doc = parse(&fixture(&[p], true, false, 0.));
    assert_eq!(
        doc.curve(
            doc.surface_curve(doc.edge(edges(&doc)[1]).unwrap().geometry)
                .unwrap()
                .curve_id()
        )
        .unwrap()
        .axis()
        .degree(),
        12
    );
}
#[test]
fn rational_biquadratic_wrong_support() {
    let s = data(1.).replace("#28=CARTESIAN_POINT('',", "#28=CARTESIAN_POINT('changed',");
    let e = d(1.).entity(28).unwrap().components[0].args[1].clone();
    assert!(matches!(e, witness_x::step_native::Value::List(_)));
    assert!(
        parse(&s.replace(&xyz(&lift([1., 1.], 1.)), &xyz(&[10., 20., 7.])))
            .curved_nurbs_face(9000)
            .is_err()
    );
}
#[test]
fn rational_biquadratic_two_holes() {
    let h = polygon(&[[0.5625, 0.25], [0.5625, 0.5], [0.6875, 0.5], [0.6875, 0.25]]);
    assert_eq!(
        parse(&fixture(&[outer(), hole(), h], true, false, 1.))
            .curved_nurbs_face(9000)
            .unwrap()
            .domain()
            .holes()
            .len(),
        2
    );
}
#[test]
fn rational_biquadratic_overlap_rejected() {
    assert!(parse(&fixture(&[outer(), hole(), hole()], true, false, 1.))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn rational_biquadratic_export_schema() {
    assert_eq!(round(&d(1.)).schema(), Schema::Ap242);
}
#[test]
fn rational_biquadratic_export_identity() {
    assert_eq!(round(&d(1.)).curved_nurbs_face(9000).unwrap(), f(1.));
}
#[test]
fn rational_biquadratic_export_weights() {
    assert_eq!(
        round(&d(1.)).raw_surface_weights(14).unwrap(),
        vec![1., 1.5, 2., 1., 1.5, 2., 1., 1.5, 2.]
    );
}
#[test]
fn rational_biquadratic_export_support() {
    assert_eq!(
        round(&d(1.)).surface(14).unwrap(),
        d(1.).surface(14).unwrap()
    );
}
#[test]
fn rational_biquadratic_export_edges() {
    assert_eq!(edges(&round(&d(1.))), edges(&d(1.)));
}
#[test]
fn rational_biquadratic_export_jets() {
    let a = f(1.);
    let b = round(&d(1.)).curved_nurbs_face(9000).unwrap();
    for id in edges(&d(1.)) {
        for t in [0., 0.5, 1.] {
            assert_eq!(
                a.boundary_jet(id, t).unwrap(),
                b.boundary_jet(id, t).unwrap()
            );
        }
    }
}
#[test]
fn rational_biquadratic_export_deterministic() {
    let doc = d(1.);
    assert_eq!(
        doc.export_curved_face(9000).unwrap(),
        doc.export_curved_face(9000).unwrap()
    );
}
#[test]
fn rational_biquadratic_export_idempotent() {
    let doc = d(1.);
    assert_eq!(
        doc.export_curved_face(9000).unwrap(),
        round(&doc).export_curved_face(9000).unwrap()
    );
}
#[test]
fn rational_biquadratic_export_invalid() {
    assert!(parse(&fixture(&[outer(), hole()], false, false, 1.))
        .export_curved_face(9000)
        .is_err());
}
#[test]
fn rational_biquadratic_export_no_unrelated() {
    let doc = parse(&format!(
        "{}#9999=CARTESIAN_POINT('',(1.,2.,3.));",
        data(1.)
    ));
    assert!(round(&doc).entity(9999).is_none());
}
