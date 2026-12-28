use witness_x::step_compat::StepFile;
use witness_x::trim::TrimLocation;
type U = [f64; 2];
type P = [f64; 3];
const HEADER: &str = "ISO-10303-21;HEADER;FILE_DESCRIPTION(('fixture'),'2;1');FILE_NAME('fixture.stp','',(''),(''),'WX','WX','');FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;";
const BASE: &str = "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));#2=GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));#3=(GEOMETRIC_REPRESENTATION_CONTEXT(2) REPRESENTATION_CONTEXT('',''));#10=CARTESIAN_POINT('',(0.,0.,0.));#11=CARTESIAN_POINT('',(5.,0.,0.));#12=CARTESIAN_POINT('',(10.,0.,0.));#13=CARTESIAN_POINT('',(0.,20.,0.));#14=CARTESIAN_POINT('',(5.,20.,2.));#15=CARTESIAN_POINT('',(10.,20.,6.));#16=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#10,#13),(#11,#14),(#12,#15)),.UNSPECIFIED.,.F.,.F.,.F.,(2,1,2),(2,2),(0.,0.5,1.),(0.,1.),.UNSPECIFIED.);";
fn parse(s: &str) -> StepFile {
    StepFile::parse(&format!("{HEADER}{s}ENDSEC;END-ISO-10303-21;")).unwrap()
}
fn lift([u, v]: U) -> P {
    [
        10. * u,
        20. * v,
        if u <= 0.5 {
            4. * u * v
        } else {
            (8. * u - 2.) * v
        },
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
fn polygon(p: &[U]) -> Vec<Vec<U>> {
    p.iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(&a, &b)| vec![a, b])
        .collect()
}
fn outer() -> Vec<Vec<U>> {
    let mut p = polygon(&[
        [0.125, 0.125],
        [0.875, 0.375],
        [0.875, 0.875],
        [0.125, 0.875],
    ]);
    p[0] = vec![[0.125, 0.125], [0.5, 0.125], [0.875, 0.375]];
    p
}
fn left_hole() -> Vec<Vec<U>> {
    let mut p = polygon(&[[0.25, 0.25], [0.25, 0.5], [0.375, 0.5], [0.375, 0.25]]);
    p[0] = vec![[0.25, 0.25], [0.3125, 0.375], [0.25, 0.5]];
    p
}
fn right_hole() -> Vec<Vec<U>> {
    let mut p = polygon(&[[0.625, 0.5], [0.625, 0.75], [0.75, 0.75], [0.75, 0.5]]);
    p[0] = vec![[0.625, 0.5], [0.6875, 0.625], [0.625, 0.75]];
    p
}

fn choose(n: usize, k: usize) -> f64 {
    (0..k).fold(1., |x, i| x * (n - i) as f64 / (i + 1) as f64)
}
// Independent homogeneous half-subdivision and reference Bernstein
// coefficients of the known piecewise bilinear graph. Keep the original
// homogeneous scale shared by the two source curve spans.
fn weights(n: usize) -> Vec<f64> {
    match n {
        1 => vec![1., 1.],
        2 => vec![1., 0.5, 1.],
        3 => vec![1., 0.5, 0.5, 1.],
        _ => panic!("fixture degree"),
    }
}
fn half(p: &[U], w: &[f64]) -> (Vec<[f64; 3]>, Vec<[f64; 3]>) {
    let mut a: Vec<_> = p
        .iter()
        .zip(w)
        .map(|(p, w)| [p[0] * w, p[1] * w, *w])
        .collect();
    let mut l = vec![a[0]];
    let mut r = vec![a[a.len() - 1]];
    while a.len() > 1 {
        a = a
            .windows(2)
            .map(|q| std::array::from_fn(|i| 0.5 * (q[0][i] + q[1][i])))
            .collect();
        l.push(a[0]);
        r.push(a[a.len() - 1]);
    }
    r.reverse();
    (l, r)
}
fn span_poles(h: &[[f64; 3]], left: bool) -> Vec<(P, f64)> {
    let n = h.len() - 1;
    let (a, b) = if left { (4., 0.) } else { (8., -2.) };
    (0..=2 * n)
        .map(|k| {
            let mut q = [0.; 3];
            let mut den = 0.;
            for i in k.saturating_sub(n)..=k.min(n) {
                let j = k - i;
                let f = choose(n, i) * choose(n, j) / choose(2 * n, k);
                den += f * h[i][2] * h[j][2];
                q[0] += f * 10. * h[i][0] * h[j][2];
                q[1] += f * 20. * h[j][1] * h[i][2];
                q[2] += f * (a * h[i][0] + b * h[i][2]) * h[j][1];
            }
            (q.map(|x| x / den), den)
        })
        .collect()
}
fn uv_at(p: &[U], t: f64) -> U {
    let n = p.len() - 1;
    let w = weights(n);
    let mut q = [0.; 2];
    let mut den = 0.;
    for (i, p) in p.iter().enumerate() {
        let f = choose(n, i) * t.powi(i as i32) * (1. - t).powi((n - i) as i32) * w[i];
        den += f;
        for k in 0..2 {
            q[k] += f * p[k];
        }
    }
    q.map(|x| x / den)
}
fn fixture_with(loops: &[Vec<Vec<U>>], sense: bool, flip: bool, simple: bool) -> String {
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
            for a in p {
                uv.push(add(format!("CARTESIAN_POINT('',{})", xyz(a))));
            }
            let w = weights(n);
            let a = p[0];
            let b = p[n];
            let crossing = (a[0] - 0.5) * (b[0] - 0.5) < 0.;
            let (world, knots, mult) = if crossing {
                let (l, r) = half(p, &w);
                let mut world = span_poles(&l, a[0] < 0.5);
                world.extend(span_poles(&r, b[0] < 0.5).into_iter().skip(1));
                (world, vec![0., 0.5, 1.], vec![2 * n + 1, 2 * n, 2 * n + 1])
            } else {
                let h = p
                    .iter()
                    .zip(&w)
                    .map(|(p, w)| [p[0] * w, p[1] * w, *w])
                    .collect::<Vec<_>>();
                (
                    span_poles(&h, p.iter().all(|p| p[0] <= 0.5)),
                    vec![0., 1.],
                    vec![2 * n + 1, 2 * n + 1],
                )
            };
            let ids = |v: &[u64]| {
                v.iter()
                    .map(|x| format!("#{x}"))
                    .collect::<Vec<_>>()
                    .join(",")
            };
            let curve = |d: usize, v: &[u64], w: &[f64], m: &[usize], k: &[f64]| {
                let m = m
                    .iter()
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
                    .join(",");
                format!("(BOUNDED_CURVE() B_SPLINE_CURVE({d},({}),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS(({m}),{},.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE({}) REPRESENTATION_ITEM(''))",ids(v),xyz(k),xyz(w))
            };
            let pc = if crossing && n > 1 {
                let (l, r) = half(p, &w);
                let h = if simple && n == 2 {
                    let orig: Vec<_> = p
                        .iter()
                        .zip(&w)
                        .map(|(p, w)| [p[0] * w, p[1] * w, *w])
                        .collect();
                    vec![orig[0], l[1], r[1], orig[2]]
                } else {
                    let mut h = l;
                    h.extend(r.into_iter().skip(1));
                    h
                };
                let mut pts = Vec::new();
                for q in &h {
                    pts.push(add(format!(
                        "CARTESIAN_POINT('',{})",
                        xyz(&[q[0] / q[2], q[1] / q[2]])
                    )));
                }
                let m = if simple && n == 2 { 1 } else { n };
                add(curve(
                    n,
                    &pts,
                    &h.iter().map(|q| q[2]).collect::<Vec<_>>(),
                    &[n + 1, m, n + 1],
                    &[0., 0.5, 1.],
                ))
            } else {
                add(curve(n, &uv, &w, &[n + 1, n + 1], &[0., 1.]))
            };
            let mut wp = Vec::new();
            for (q, _) in &world {
                wp.push(add(format!("CARTESIAN_POINT('',{})", xyz(q))));
            }
            let wc = add(curve(
                2 * n,
                &wp,
                &world.iter().map(|(_, w)| *w).collect::<Vec<_>>(),
                &mult,
                &knots,
            ));
            let rep = add(format!("DEFINITIONAL_REPRESENTATION('',(#{pc}),#3)"));
            let pcurve = add(format!("PCURVE('',#16,#{rep})"));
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
        "#9000=ADVANCED_FACE('',({ids}),#16,.{}.);",
        if sense { "T" } else { "F" }
    ));
    s
}
fn fixture(loops: &[Vec<Vec<U>>], sense: bool, flip: bool) -> String {
    fixture_with(loops, sense, flip, false)
}
fn data() -> String {
    fixture(&[outer(), left_hole(), right_hole()], true, false)
}
fn d() -> StepFile {
    parse(&data())
}
fn f() -> witness_x::step_compat::CurvedNurbsFace {
    d().curved_nurbs_face(9000).unwrap()
}
fn edges(doc: &StepFile) -> Vec<u64> {
    (100..9000)
        .filter(|&id| {
            doc.entity(id)
                .is_some_and(|e| e.components[0].name == "EDGE_CURVE")
        })
        .collect()
}
fn close(a: P, b: P) {
    for (a, b) in a.into_iter().zip(b) {
        assert!((a - b).abs() < 1e-8, "{a} != {b}");
    }
}
fn round(doc: &StepFile) -> StepFile {
    StepFile::parse(&doc.export_curved_face(9000).unwrap()).unwrap()
}

fn e(doc: &StepFile) -> u64 {
    edges(doc)[0]
}
fn source(doc: &StepFile) -> witness_x::step_compat::ImportedPcurve {
    let sc = doc
        .surface_curve(doc.edge(e(doc)).unwrap().geometry)
        .unwrap();
    doc.pcurve(sc.pcurve_ids()[0]).unwrap()
}
fn crossing_at(t: f64) -> P {
    lift(uv_at(&outer()[0], t))
}
fn cubic() -> Vec<Vec<U>> {
    let mut p = outer();
    p[0] = vec![
        [0.125, 0.125],
        [0.375, 0.125],
        [0.625, 0.25],
        [0.875, 0.375],
    ];
    p
}
fn smooth() -> StepFile {
    parse(&fixture_with(&[outer()], true, false, true))
}
#[test]
fn multi_uv_face_id() {
    assert_eq!(f().id(), 9000);
}
#[test]
fn multi_uv_source_degree() {
    assert_eq!(source(&d()).curve().axis().degree(), 2);
}
#[test]
fn multi_uv_source_knots() {
    assert_eq!(
        source(&d()).curve().axis().knots(),
        &[0., 0., 0., 0.5, 0.5, 1., 1., 1.]
    );
}
#[test]
fn multi_uv_source_count() {
    assert_eq!(source(&d()).curve().poles().len(), 5);
}
#[test]
fn multi_uv_source_weights() {
    assert_eq!(source(&d()).curve().weights(), &[1., 0.75, 0.75, 0.75, 1.]);
}
#[test]
fn multi_uv_original_edge_retained() {
    assert_eq!(
        f().boundary_source_uv(e(&d())).unwrap(),
        source(&d()).curve()
    );
}
#[test]
fn multi_uv_outer_decomposition() {
    assert_eq!(f().domain().outer().curves().len(), 5);
}
#[test]
fn multi_uv_original_edge_count() {
    assert_eq!(edges(&d()).len(), 12);
}
#[test]
fn multi_uv_native_support() {
    assert_eq!(f().surface(), &d().surface(16).unwrap());
}
#[test]
fn multi_uv_native_domain() {
    assert_eq!(
        f().boundary_source_uv(e(&d())).unwrap().axis().domain(),
        [0., 1.]
    );
}
#[test]
fn multi_uv_start() {
    close(
        f().boundary_jet_ordered(e(&d()), 0., 0).unwrap()[0],
        crossing_at(0.),
    );
}
#[test]
fn multi_uv_left_eighth() {
    close(
        f().boundary_jet(e(&d()), 0.125).unwrap()[0],
        crossing_at(0.125),
    );
}
#[test]
fn multi_uv_left_quarter() {
    close(
        f().boundary_jet(e(&d()), 0.25).unwrap()[0],
        crossing_at(0.25),
    );
}
#[test]
fn multi_uv_knot_position() {
    close(
        f().boundary_jet_ordered(e(&d()), 0.5, 0).unwrap()[0],
        crossing_at(0.5),
    );
}
#[test]
fn multi_uv_right_quarter() {
    close(
        f().boundary_jet(e(&d()), 0.75).unwrap()[0],
        crossing_at(0.75),
    );
}
#[test]
fn multi_uv_end() {
    close(
        f().boundary_jet_ordered(e(&d()), 1., 0).unwrap()[0],
        crossing_at(1.),
    );
}
#[test]
fn multi_uv_knot_first_guard() {
    assert!(f().boundary_jet_ordered(e(&d()), 0.5, 1).is_err());
}
#[test]
fn multi_uv_knot_second_guard() {
    assert!(f().boundary_jet_ordered(e(&d()), 0.5, 2).is_err());
}
#[test]
fn multi_uv_knot_third_guard() {
    assert!(f().boundary_jet(e(&d()), 0.5).is_err());
}
#[test]
fn multi_uv_world_agreement() {
    let doc = d();
    let face = f();
    for id in edges(&doc) {
        for t in [0., 0.25, 0.5, 0.75, 1.] {
            close(
                doc.edge_point(id, t).unwrap(),
                face.boundary_jet_ordered(id, t, 0).unwrap()[0],
            );
        }
    }
}
#[test]
fn multi_uv_world_jet() {
    let doc = d();
    let id = e(&doc);
    let sc = doc.surface_curve(doc.edge(id).unwrap().geometry).unwrap();
    let c = doc.curve(sc.curve_id()).unwrap();
    for t in [0.25, 0.75] {
        let a = f().boundary_jet(id, t).unwrap();
        let b = c.jet(t).unwrap();
        for k in 0..4 {
            close(a[k], b[k]);
        }
    }
}
#[test]
fn multi_uv_classification() {
    assert_eq!(
        f().domain().classify(uv_at(&outer()[0], 0.25)).unwrap(),
        TrimLocation::Boundary
    );
}
#[test]
fn multi_uv_internal_join_boundary() {
    assert_eq!(
        f().domain().classify(uv_at(&outer()[0], 0.5)).unwrap(),
        TrimLocation::Boundary
    );
}
#[test]
fn multi_uv_holes() {
    assert_eq!(f().domain().holes().len(), 2);
}
#[test]
fn multi_uv_left_hole() {
    assert_eq!(
        f().domain().classify([0.33, 0.375]).unwrap(),
        TrimLocation::Outside
    );
}
#[test]
fn multi_uv_right_hole() {
    assert_eq!(
        f().domain().classify([0.705, 0.625]).unwrap(),
        TrimLocation::Outside
    );
}
#[test]
fn multi_uv_smooth_knot_source() {
    assert_eq!(
        source(&smooth()).curve().axis().knots(),
        &[0., 0., 0., 0.5, 1., 1., 1.]
    );
}
#[test]
fn multi_uv_smooth_knot_admission() {
    assert!(smooth().curved_nurbs_face(9000).is_ok());
}
#[test]
fn multi_uv_smooth_knot_decomposition() {
    assert_eq!(
        smooth()
            .curved_nurbs_face(9000)
            .unwrap()
            .domain()
            .outer()
            .curves()
            .len(),
        5
    );
}
#[test]
fn multi_uv_smooth_knot_world() {
    let doc = smooth();
    let face = doc.curved_nurbs_face(9000).unwrap();
    for t in [0.25, 0.5, 0.75] {
        close(
            face.boundary_jet_ordered(e(&doc), t, 0).unwrap()[0],
            crossing_at(t),
        );
    }
}
#[test]
fn multi_uv_cubic() {
    let doc = parse(&fixture(&[cubic()], true, false));
    assert_eq!(
        doc.curved_nurbs_face(9000)
            .unwrap()
            .boundary_source_uv(e(&doc))
            .unwrap()
            .axis()
            .degree(),
        3
    );
}
#[test]
fn multi_uv_reversed_bound() {
    let p: Vec<_> = outer()
        .iter()
        .rev()
        .map(|a| a.iter().rev().copied().collect())
        .collect();
    let doc = parse(&fixture(&[p], true, true));
    assert!(doc.curved_nurbs_face(9000).is_ok());
}
#[test]
fn multi_uv_wrong_sense() {
    assert!(parse(&fixture(&[outer()], false, false))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn multi_uv_wrong_support() {
    assert!(parse(&data().replace("(10.,20.,6.)", "(10.,20.,7.)"))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn multi_uv_unknown_edge() {
    assert!(f().boundary_source_uv(99999).is_err());
}
#[test]
fn multi_uv_export_face() {
    assert_eq!(round(&d()).curved_nurbs_face(9000).unwrap(), f());
}
#[test]
fn multi_uv_export_original_curve() {
    assert_eq!(source(&round(&d())).curve(), source(&d()).curve());
}
#[test]
fn multi_uv_export_edges() {
    assert_eq!(edges(&round(&d())), edges(&d()));
}
#[test]
fn multi_uv_export_smooth() {
    let doc = smooth();
    assert_eq!(source(&round(&doc)).curve(), source(&doc).curve());
}
#[test]
fn multi_uv_export_idempotent() {
    let doc = d();
    assert_eq!(
        doc.export_curved_face(9000).unwrap(),
        round(&doc).export_curved_face(9000).unwrap()
    );
}

#[test]
fn canonical_document_exposes_original_multispan_face_and_export() {
    let input = format!("{HEADER}{}ENDSEC;END-ISO-10303-21;", data());
    let doc = witness_x::step::StepFile::parse(&input).unwrap();
    let face = doc.curved_nurbs_face(9000).unwrap();
    assert_eq!(face, f());
    let exported = doc.export_curved_face(9000).unwrap();
    let round = witness_x::step::StepFile::parse(&exported).unwrap();
    assert_eq!(round.curved_nurbs_face(9000).unwrap(), face);
    let id = e(&d());
    close(doc.edge_point(id, 0.25).unwrap(), crossing_at(0.25));
}
