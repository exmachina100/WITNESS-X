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
fn fixture(loops: &[Vec<Vec<U>>], sense: bool, flip: bool) -> String {
    build_fixture(loops, sense, flip, None)
}

fn build_fixture(loops: &[Vec<Vec<U>>], sense: bool, flip: bool, offset: Option<f64>) -> String {
    make_source(loops, sense, flip, offset, false)
}

// The same bilinear graph z = 4uv on all four cells. The independent
// world spline needs no internal knots, even across support cell boundaries.
fn make_source(
    loops: &[Vec<Vec<U>>],
    sense: bool,
    flip: bool,
    offset: Option<f64>,
    smooth: bool,
) -> String {
    generate(loops, sense, flip, offset, smooth, None)
}

// For a pair, the second loop shares its first edge with the first loop.
// Its support represents the same graph on [0,2]^2 without internal knots.
fn generate(
    loops: &[Vec<Vec<U>>],
    sense: bool,
    flip: bool,
    offset: Option<f64>,
    smooth: bool,
    pair: Option<(f64, usize)>,
) -> String {
    let mut s = if smooth {
        BASE.replace("(10.,20.,6.)", "(10.,20.,4.)")
            .replace("#16=", "#17=CARTESIAN_POINT('',(0.,10.,0.));#18=CARTESIAN_POINT('',(5.,10.,1.));#19=CARTESIAN_POINT('',(10.,10.,2.));#16=")
            .replace("((#10,#13),(#11,#14),(#12,#15))", "((#10,#17,#13),(#11,#18,#14),(#12,#19,#15))")
            .replace("(2,2),(0.,0.5,1.),(0.,1.)", "(2,1,2),(0.,0.5,1.),(0.,0.5,1.)")
    } else {
        BASE.to_owned()
    };
    if pair.is_some() {
        s.push_str("#20=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#10,#13),(#12,#15)),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,2.),(0.,2.),.UNSPECIFIED.);");
    }
    let mut shared = Vec::new();
    let common = pair.map_or(0, |(_, count)| count);
    let mut first_vertices = Vec::new();
    let mut next = 100_u64;
    let mut add = |name: String| {
        let id = next;
        next += 1;
        s.push_str(&format!("#{id}={name};"));
        id
    };
    let mut bounds = Vec::new();
    for (li, arcs) in loops.iter().enumerate() {
        let second = pair.is_some() && li == 1;
        let support = if second { 20 } else { 16 };
        let mut verts = Vec::new();
        for p in arcs {
            let mut vertex = lift(p[0]);
            if smooth {
                vertex[2] = 4. * p[0][0] * p[0][1];
            }
            let a = add(format!("CARTESIAN_POINT('',{})", xyz(&vertex)));
            verts.push(add(format!("VERTEX_POINT('',#{a})")));
        }
        if second {
            let n = (common + 1).min(verts.len());
            verts[..n].copy_from_slice(&first_vertices[..n]);
        } else if pair.is_some() {
            first_vertices = verts.clone();
        }
        let mut oes = Vec::new();
        for (i, p) in arcs.iter().enumerate() {
            if second && i < common {
                let edge: u64 = shared[i];
                oes.push(add(format!("ORIENTED_EDGE('',*,*,#{edge},.T.)")));
                continue;
            }
            let n = p.len() - 1;
            let mut uv = Vec::new();
            for a in p {
                uv.push(add(format!(
                    "CARTESIAN_POINT('',{})",
                    xyz(&a.map(|x| if second { x * 2. } else { x }))
                )));
            }
            let w = weights(n);
            let a = p[0];
            let b = p[n];
            let crossing = (a[0] - 0.5) * (b[0] - 0.5) < 0.;
            let (world, knots, mult) = if crossing && !smooth {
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
                    span_poles(&h, smooth || p.iter().all(|p| p[0] <= 0.5)),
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
            let pc = if let Some(delta) = offset.filter(|_| li == 0 && i == 0) {
                // Insert one knot into the quadratic UV arc in homogeneous coordinates.
                assert_eq!(n, 2);
                let (left, right) = half(p, &w);
                let mut ids = vec![uv[0]];
                for [u, v, h] in [left[1], right[1]] {
                    let q = [u / h, v / h + if u / h > 0.5 { delta } else { 0. }];
                    ids.push(add(format!("CARTESIAN_POINT('',{})", xyz(&q))));
                }
                ids.push(uv[2]);
                add(curve(
                    2,
                    &ids,
                    &[1., 0.75, 0.75, 1.],
                    &[3, 1, 3],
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
            let pcurve = add(format!("PCURVE('',#{support},#{rep})"));
            let mut refs = format!("#{pcurve}");
            if let Some((delta, _)) = pair.filter(|_| li == 0 && i < common) {
                let ids = p
                    .iter()
                    .enumerate()
                    .map(|(j, [u, v])| {
                        let q = [2. * u, 2. * v + if j == 1 { delta } else { 0. }];
                        add(format!("CARTESIAN_POINT('',{})", xyz(&q)))
                    })
                    .collect::<Vec<_>>();
                let uv2 = add(curve(n, &ids, &w, &[n + 1, n + 1], &[0., 1.]));
                let rep2 = add(format!("DEFINITIONAL_REPRESENTATION('',(#{uv2}),#3)"));
                let pc2 = add(format!("PCURVE('',#20,#{rep2})"));
                refs.push_str(&format!(",#{pc2}"));
            }
            let sc = add(format!("SURFACE_CURVE('',#{wc},({refs}),.CURVE_3D.)"));
            let e = add(format!(
                "EDGE_CURVE('',#{},#{},#{sc},.T.)",
                verts[i],
                verts[(i + 1) % verts.len()]
            ));
            if li == 0 && i < common {
                shared.push(e);
            }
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
            if li == 0 || second {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            },
            if flip || second { "F" } else { "T" }
        )));
    }
    if pair.is_some() {
        let other = bounds.pop().unwrap();
        s.push_str(&format!("#9001=ADVANCED_FACE('',(#{other}),#20,.T.);"));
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

fn crossing_doc() -> StepFile {
    d()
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
fn curve_id(doc: &StepFile, edge: u64) -> u64 {
    doc.surface_curve(doc.edge(edge).unwrap().geometry)
        .unwrap()
        .curve_id()
}
fn crossing_at(t: f64) -> P {
    lift(uv_at(&outer()[0], t))
}
#[test]
fn nonlinear_crossing_face() {
    assert_eq!(f().id(), 9000);
}
#[test]
fn nonlinear_original_support() {
    assert_eq!(f().surface(), &d().surface(16).unwrap());
}
#[test]
fn nonlinear_original_uv_degree() {
    assert_eq!(f().domain().outer().curves()[0].axis().degree(), 2);
}
#[test]
fn nonlinear_original_uv_weights() {
    assert_eq!(f().domain().outer().curves()[0].weights(), &[1., 0.5, 1.]);
}
#[test]
fn nonlinear_source_world_degree() {
    let doc = d();
    assert_eq!(
        doc.curve(curve_id(&doc, edges(&doc)[0]))
            .unwrap()
            .axis()
            .degree(),
        4
    );
}
#[test]
fn nonlinear_source_world_knots() {
    let doc = d();
    assert_eq!(
        doc.curve(curve_id(&doc, edges(&doc)[0]))
            .unwrap()
            .axis()
            .knots(),
        &[0., 0., 0., 0., 0., 0.5, 0.5, 0.5, 0.5, 1., 1., 1., 1., 1.]
    );
}
#[test]
fn nonlinear_world_domain() {
    assert_eq!(d().edge_curve_domain(edges(&d())[0]).unwrap(), [0., 1.]);
}
#[test]
fn nonlinear_start() {
    close(
        f().boundary_jet_ordered(edges(&d())[0], 0., 0).unwrap()[0],
        crossing_at(0.),
    );
}
#[test]
fn nonlinear_left_eighth() {
    close(
        f().boundary_jet(edges(&d())[0], 0.125).unwrap()[0],
        crossing_at(0.125),
    );
}
#[test]
fn nonlinear_left_quarter() {
    close(
        f().boundary_jet(edges(&d())[0], 0.25).unwrap()[0],
        crossing_at(0.25),
    );
}
#[test]
fn nonlinear_knot() {
    close(
        f().boundary_jet_ordered(edges(&d())[0], 0.5, 0).unwrap()[0],
        crossing_at(0.5),
    );
}
#[test]
fn nonlinear_right_quarter() {
    close(
        f().boundary_jet(edges(&d())[0], 0.75).unwrap()[0],
        crossing_at(0.75),
    );
}
#[test]
fn nonlinear_right_eighth() {
    close(
        f().boundary_jet(edges(&d())[0], 0.875).unwrap()[0],
        crossing_at(0.875),
    );
}
#[test]
fn nonlinear_end() {
    close(
        f().boundary_jet(edges(&d())[0], 1.).unwrap()[0],
        crossing_at(1.),
    );
}
#[test]
fn nonlinear_knot_derivative_guard() {
    assert!(f().boundary_jet_ordered(edges(&d())[0], 0.5, 1).is_err());
}
#[test]
fn nonlinear_knot_second_guard() {
    assert!(f().boundary_jet_ordered(edges(&d())[0], 0.5, 2).is_err());
}
#[test]
fn nonlinear_knot_third_guard() {
    assert!(f().boundary_jet(edges(&d())[0], 0.5).is_err());
}
#[test]
fn nonlinear_world_agreement() {
    let doc = crossing_doc();
    let face = f();
    let e = edges(&doc)[0];
    for t in [0., 0.125, 0.25, 0.5, 0.75, 0.875, 1.] {
        close(
            doc.edge_point(e, t).unwrap(),
            face.boundary_jet_ordered(e, t, 0).unwrap()[0],
        );
    }
}
#[test]
fn nonlinear_exact_left_first_jet() {
    let doc = d();
    let e = edges(&doc)[0];
    let world = doc.curve(curve_id(&doc, e)).unwrap();
    close(
        f().boundary_jet(e, 0.25).unwrap()[1],
        world.jet(0.25).unwrap()[1],
    );
}
#[test]
fn nonlinear_exact_right_second_jet() {
    let doc = d();
    let e = edges(&doc)[0];
    let world = doc.curve(curve_id(&doc, e)).unwrap();
    close(
        f().boundary_jet(e, 0.75).unwrap()[2],
        world.jet(0.75).unwrap()[2],
    );
}
#[test]
fn nonlinear_exact_right_third_jet() {
    let doc = d();
    let e = edges(&doc)[0];
    let world = doc.curve(curve_id(&doc, e)).unwrap();
    close(
        f().boundary_jet(e, 0.75).unwrap()[3],
        world.jet(0.75).unwrap()[3],
    );
}
#[test]
fn nonlinear_boundary_classification() {
    assert_eq!(
        f().domain().classify(uv_at(&outer()[0], 0.25)).unwrap(),
        TrimLocation::Boundary
    );
}
#[test]
fn nonlinear_interior() {
    assert_eq!(
        f().domain().classify([0.5, 0.75]).unwrap(),
        TrimLocation::Inside
    );
}
#[test]
fn nonlinear_holes() {
    assert_eq!(f().domain().holes().len(), 2);
}
#[test]
fn nonlinear_left_hole() {
    assert_eq!(
        f().domain().classify([0.33, 0.375]).unwrap(),
        TrimLocation::Outside
    );
}
#[test]
fn nonlinear_right_hole() {
    assert_eq!(
        f().domain().classify([0.705, 0.625]).unwrap(),
        TrimLocation::Outside
    );
}
#[test]
fn nonlinear_reversed_face() {
    let p: Vec<_> = outer()
        .iter()
        .rev()
        .map(|a| a.iter().rev().copied().collect())
        .collect();
    assert!(!parse(&fixture(&[p], false, false))
        .curved_nurbs_face(9000)
        .unwrap()
        .same_sense());
}
#[test]
fn nonlinear_reversed_bound() {
    let p: Vec<_> = outer()
        .iter()
        .rev()
        .map(|a| a.iter().rev().copied().collect())
        .collect();
    assert!(parse(&fixture(&[p], true, true))
        .curved_nurbs_face(9000)
        .is_ok());
}
#[test]
fn nonlinear_cubic_arc() {
    let doc = parse(&fixture(&[cubic()], true, false));
    assert_eq!(
        doc.curved_nurbs_face(9000)
            .unwrap()
            .domain()
            .outer()
            .curves()[0]
            .axis()
            .degree(),
        3
    );
}
#[test]
fn nonlinear_cubic_world_degree() {
    let doc = parse(&fixture(&[cubic()], true, false));
    assert_eq!(
        doc.curve(curve_id(&doc, edges(&doc)[0]))
            .unwrap()
            .axis()
            .degree(),
        6
    );
}
#[test]
fn nonlinear_cubic_world_match() {
    let p = cubic();
    let doc = parse(&fixture(std::slice::from_ref(&p), true, false));
    let face = doc.curved_nurbs_face(9000).unwrap();
    for t in [0.25, 0.5, 0.75] {
        close(
            face.boundary_jet_ordered(edges(&doc)[0], t, 0).unwrap()[0],
            lift(uv_at(&p[0], t)),
        );
    }
}
#[test]
fn nonlinear_wrong_source_partition() {
    let s = data().replace(
        "(0.00000000000000000e0,5.00000000000000000e-1,1.00000000000000000e0)",
        "(0.,0.6,1.)",
    );
    assert_ne!(s, data());
    assert!(parse(&s).curved_nurbs_face(9000).is_err());
}
#[test]
fn nonlinear_mismatched_support() {
    assert!(parse(&data().replace("(10.,20.,6.)", "(10.,20.,7.)"))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn nonlinear_wrong_sense() {
    assert!(parse(&fixture(&[outer()], false, false))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn nonlinear_wrong_crossing() {
    let mut p = outer();
    p[0][1][0] = 0.625;
    assert!(parse(&fixture(&[p], true, false))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn nonlinear_export_face() {
    assert_eq!(round(&d()).curved_nurbs_face(9000).unwrap(), f());
}
#[test]
fn nonlinear_export_original_surface() {
    assert_eq!(round(&d()).surface(16).unwrap(), d().surface(16).unwrap());
}
#[test]
fn nonlinear_export_edges() {
    assert_eq!(edges(&round(&d())), edges(&d()));
}
#[test]
fn nonlinear_export_idempotent() {
    let doc = d();
    assert_eq!(
        doc.export_curved_face(9000).unwrap(),
        round(&doc).export_curved_face(9000).unwrap()
    );
}
#[test]
fn nonlinear_export_invalid() {
    let doc = parse(&fixture(&[outer()], false, false));
    assert!(doc.export_curved_face(9000).is_err());
}

fn multi_span_edge(delta: f64) -> Result<(), witness_x::step_compat::StepError> {
    let doc = parse(&build_fixture(&[outer()], true, false, Some(delta)));
    let id = doc.edge(edges(&doc)[0])?.geometry;
    doc.surface_curve(id).map(|_| ())
}

#[test]
fn multi_span_uv_crossing() {
    multi_span_edge(0.).unwrap();
}

#[test]
fn multi_span_uv_rejects_changed_pole() {
    assert!(multi_span_edge(0.001).is_err());
}

#[test]
fn multi_span_face_preserves_edge_parameter() {
    let doc = parse(&build_fixture(&[outer()], true, false, Some(0.)));
    let face = doc.curved_nurbs_face(9000).unwrap();
    let edge = edges(&doc)[0];
    for t in [0., 0.25, 0.5, 0.75, 1.] {
        close(
            face.boundary_jet_ordered(edge, t, 0).unwrap()[0],
            lift(uv_at(&outer()[0], t)),
        );
    }
    assert!(face.boundary_jet(edge, 0.5).is_err());
}

#[test]
fn multi_span_reversed_bound_round_trip() {
    let doc = parse(&build_fixture(&[outer()], false, true, Some(0.)));
    let edge = edges(&doc)[0];
    let expected = doc.curve(curve_id(&doc, edge)).unwrap().jet(0.75).unwrap();
    for source in [&doc, &round(&doc)] {
        let face = source.curved_nurbs_face(9000).unwrap();
        let actual = face.boundary_jet(edge, 0.25).unwrap();
        for k in 0..=3 {
            close(
                actual[k],
                expected[k].map(|x| if k % 2 == 0 { x } else { -x }),
            );
        }
    }
}

fn uncut(arc: &[U]) -> StepFile {
    let mut path = outer();
    path[0] = arc.to_vec();
    path[1][0] = *arc.last().unwrap();
    path[3][1] = arc[0];
    parse(&make_source(&[path], true, false, None, true))
}

fn check_uncut(arc: &[U]) {
    let doc = uncut(arc);
    let edge = edges(&doc)[0];
    let world = doc.curve(curve_id(&doc, edge)).unwrap();
    for t in [0., 0.25, 0.5, 0.75, 1.] {
        let [u, v] = uv_at(arc, t);
        close(world.jet(t).unwrap()[0], [10. * u, 20. * v, 4. * u * v]);
    }
}

#[test]
fn uncut_quadratic_u() {
    check_uncut(&outer()[0]);
}

#[test]
fn uncut_cubic_v() {
    check_uncut(&cubic()[0].iter().map(|p| [p[1], p[0]]).collect::<Vec<_>>());
}

#[test]
fn uncut_corner() {
    check_uncut(&[[0.125, 0.25], [0.5, 0.5], [0.875, 0.75]]);
}

#[test]
fn uncut_twice() {
    check_uncut(&[[0.40625, 0.125], [0.8125, 0.25], [0.40625, 0.375]]);
}

#[test]
fn uncut_tangent() {
    check_uncut(&[[0.375, 0.125], [0.75, 0.25], [0.375, 0.375]]);
}

#[test]
fn uncut_reverse() {
    check_uncut(&[[0.875, 0.375], [0.5, 0.125], [0.125, 0.125]]);
}

#[test]
fn uncut_multi_span_face() {
    let doc = parse(&make_source(&[outer()], true, false, Some(0.), true));
    doc.curved_nurbs_face(9000).unwrap();
}

#[test]
fn uncut_round_trip() {
    let doc = uncut(&outer()[0]);
    let copy = round(&doc);
    let face = copy.curved_nurbs_face(9000).unwrap();
    let edge = edges(&copy)[0];
    let [u, v] = uv_at(&outer()[0], 0.5);
    close(
        face.boundary_jet_ordered(edge, 0.5, 0).unwrap()[0],
        [10. * u, 20. * v, 4. * u * v],
    );
    assert!(face.boundary_jet(edge, 0.5).is_err());
}

#[test]
fn uncut_bad_cell() {
    let source = make_source(&[outer()], true, false, None, true);
    let doc = parse(&source.replace("(10.,10.,2.)", "(10.,10.,2.01)"));
    assert!(doc.edge(edges(&doc)[0]).is_err());
}

#[test]
fn uncut_asymmetric_line() {
    check_uncut(&[[0.25, 0.125], [1., 0.375]]);
}

#[test]
fn trim_audit_tracks_source_and_subdivision() {
    let doc = uncut(&outer()[0]);
    let edge = edges(&doc)[0];
    let audit = doc.trim_audit(edge).unwrap();
    assert_eq!(audit, doc.trim_audit(edge).unwrap());
    assert_eq!(audit.edge_id, edge);
    assert_eq!(audit.world_id, curve_id(&doc, edge));
    assert_eq!(audit.trims.len(), 1);
    let t = &audit.trims[0];
    assert_eq!(t.source_spans, 1);
    assert_eq!(t.checked_cells, 2);
    assert_eq!(t.max_depth, 1);
    assert!(t.max_bound_mm.unwrap() <= 1e-9);
    assert!(t.failure.is_none());
    assert_eq!(audit.result, Ok(()));
}

#[test]
fn trim_audit_locates_damaged_cell() {
    use witness_x::step_compat::TrimIssue;
    let source = make_source(&[outer()], true, false, None, true);
    let doc = parse(&source.replace("(10.,10.,2.)", "(10.,10.,2.01)"));
    let edge = edges(&doc)[0];
    let audit = doc.trim_audit(edge).unwrap();
    assert_eq!(audit.result.unwrap_err(), doc.edge(edge).unwrap_err());
    let t = &audit.trims[0];
    assert_eq!(t.failure, Some(TrimIssue::BoundExceeded));
    assert_eq!(t.interval, Some([0.5, 1.]));
    assert!(t.max_bound_mm.unwrap() > 1e-9);
}

#[test]
fn trim_audit_preserves_source_partition() {
    let doc = parse(&build_fixture(&[outer()], true, false, Some(0.)));
    let edge = edges(&doc)[0];
    let audit = doc.trim_audit(edge).unwrap();
    let t = &audit.trims[0];
    assert_eq!(t.source_spans, 2);
    assert_eq!(t.max_depth, 0);
    assert_eq!(t.checked_cells, 2);
    let p = doc.pcurve(t.pcurve_id).unwrap();
    assert_eq!(p.support_id(), t.support_id);
    assert_eq!(p.curve_id(), t.uv_curve_id);
    assert_eq!(audit.surface_curve_id, doc.edge(edge).unwrap().geometry);
}

#[test]
fn trim_audit_survives_export() {
    let doc = uncut(&outer()[0]);
    let copy = round(&doc);
    for edge in edges(&doc) {
        assert_eq!(
            doc.trim_audit(edge).unwrap(),
            copy.trim_audit(edge).unwrap()
        );
    }
}

#[test]
fn trim_audit_rejects_non_edge() {
    let doc = uncut(&outer()[0]);
    assert!(doc.trim_audit(9000).is_err());
}

#[test]
fn trim_audit_tangent() {
    let doc = uncut(&[[0.375, 0.125], [0.75, 0.25], [0.375, 0.375]]);
    let audit = doc.trim_audit(edges(&doc)[0]).unwrap();
    assert_eq!(audit.result, Ok(()));
    assert!(audit.trims[0].checked_cells >= 2);
    assert_eq!(audit.trims[0].interval, None);
}

#[test]
fn trim_audit_reverse() {
    let doc = uncut(&[[0.875, 0.375], [0.5, 0.125], [0.125, 0.125]]);
    let audit = doc.trim_audit(edges(&doc)[0]).unwrap();
    assert_eq!(audit.result, Ok(()));
    assert_eq!(audit.trims[0].checked_cells, 2);
    assert_eq!(audit.trims[0].failure, None);
}

fn adjacent_source(delta: f64) -> String {
    let upper = outer();
    let mut lower = polygon(&[
        [0.125, 0.125],
        [0.875, 0.375],
        [0.875, 0.0625],
        [0.125, 0.0625],
    ]);
    lower[0] = upper[0].clone();
    generate(&[upper, lower], true, false, None, true, Some((delta, 1)))
}

#[test]
fn adjacent_unequal_domains_and_partitions() {
    let doc = parse(&adjacent_source(0.));
    let report = doc.curved_adjacency(9000, 9001).unwrap();
    assert_eq!(report.edge_id, edges(&doc)[0]);
    assert_eq!(report.support_ids, [16, 20]);
    assert_eq!(report.reversed, [false, true]);
    assert!(report.max_sample_gap_mm < 1e-12);
    assert_eq!(report.gap_bound_mm, 2e-9);
    let reverse = doc.curved_adjacency(9001, 9000).unwrap();
    assert_eq!(reverse.reversed, [true, false]);
    assert_eq!(reverse.edge_id, report.edge_id);
}

#[test]
fn adjacent_rejects_changed_interior_with_fixed_endpoints() {
    let doc = parse(&adjacent_source(0.001));
    let audit = doc.trim_audit(edges(&doc)[0]).unwrap();
    assert_eq!(audit.trims.len(), 2);
    assert!(audit.trims[0].failure.is_none());
    assert!(audit.trims[1].failure.is_some());
    assert!(doc.curved_adjacency(9000, 9001).is_err());
}

#[test]
fn adjacent_rejects_equal_traversal() {
    let source = adjacent_source(0.)
        .replace(",.F.);#9001=", ",.T.);#9001=")
        .replace("#20,.T.);#9000=", "#20,.F.);#9000=");
    let doc = parse(&source);
    doc.curved_nurbs_face(9001).unwrap();
    assert!(doc.curved_adjacency(9000, 9001).is_err());
}

#[test]
fn adjacent_rejects_self_and_missing_face() {
    let doc = parse(&adjacent_source(0.));
    assert!(doc.curved_adjacency(9000, 9000).is_err());
    assert!(doc.curved_adjacency(9000, 9999).is_err());
}

#[test]
fn adjacent_rejects_coincident_distinct_edges() {
    let mut source = adjacent_source(0.);
    let doc = parse(&source);
    let edge = doc.edge(edges(&doc)[0]).unwrap();
    let needle = format!("ORIENTED_EDGE('',*,*,#{},.T.)", edge.id);
    let pos = source.rfind(&needle).unwrap();
    source.replace_range(pos..pos + needle.len(), "ORIENTED_EDGE('',*,*,#8000,.T.)");
    source.push_str(&format!(
        "#8000=EDGE_CURVE('',#{},#{},#{},.T.);",
        edge.start, edge.end, edge.geometry
    ));
    let doc = parse(&source);
    doc.curved_nurbs_face(9000).unwrap();
    doc.curved_nurbs_face(9001).unwrap();
    assert!(doc.curved_adjacency(9000, 9001).is_err());
}

#[test]
fn adjacent_rejects_multiple_common_edges() {
    let source = generate(&[outer(), outer()], true, false, None, true, Some((0., 4)))
        .replace("#20,.T.);#9000=", "#20,.F.);#9000=");
    let doc = parse(&source);
    doc.curved_nurbs_face(9000).unwrap();
    doc.curved_nurbs_face(9001).unwrap();
    assert_eq!(
        doc.curved_adjacency(9000, 9001),
        Err(witness_x::step_compat::StepError::UnsupportedEntity(9001))
    );
}

#[test]
fn adjacent_reports_nonzero_gap_inside_tolerance() {
    let doc = parse(&adjacent_source(1e-11));
    let report = doc.curved_adjacency(9000, 9001).unwrap();
    assert!(report.max_sample_gap_mm > 1e-12);
    assert!(report.max_sample_gap_mm < report.gap_bound_mm);
}

#[test]
fn adjacent_rejects_duplicate_support_assignment() {
    let doc = parse(&adjacent_source(0.).replacen("PCURVE('',#20,", "PCURVE('',#16,", 1));
    assert!(doc.curved_adjacency(9000, 9001).is_err());
}

#[test]
fn adjacent_rejects_inconsistent_bound_winding() {
    let doc = parse(&adjacent_source(0.).replace(",.F.);#9001=", ",.T.);#9001="));
    assert!(doc.curved_adjacency(9000, 9001).is_err());
}

#[test]
fn adjacent_validates_independent_trim_partitions() {
    let doc = parse(&adjacent_source(0.));
    let result = doc.curved_adjacency(9000, 9001).unwrap();
    let audit = doc.trim_audit(result.edge_id).unwrap();
    assert_eq!(audit.trims[0].checked_cells, 2);
    assert_eq!(audit.trims[1].checked_cells, 1);
    assert_eq!(result, doc.curved_adjacency(9000, 9001).unwrap());
}

fn open_shell(source: String, members: &str) -> StepFile {
    parse(&format!("{source}#9100=OPEN_SHELL('',({members}));"))
}

#[test]
fn shell_nonlinear_pair() {
    let doc = open_shell(adjacent_source(0.), "#9000,#9001");
    let r = doc.curved_shell(9100).unwrap();
    assert_eq!(
        r.shared_edges,
        [doc.curved_adjacency(9000, 9001).unwrap().edge_id]
    );
    assert_eq!(r.boundary_loops[0].len(), 6);
}

#[test]
fn shell_measured_gap_matches_pair() {
    let doc = open_shell(adjacent_source(1e-11), "#9000,#9001");
    assert_eq!(
        doc.curved_shell(9100).unwrap().max_sample_gap_mm,
        Some(doc.curved_adjacency(9000, 9001).unwrap().max_sample_gap_mm)
    );
}

#[test]
fn shell_rejects_interior_damage() {
    assert!(open_shell(adjacent_source(0.001), "#9000,#9001")
        .curved_shell(9100)
        .is_err());
}

#[test]
fn shell_keeps_hole_cycles() {
    let r = open_shell(data(), "#9000").curved_shell(9100).unwrap();
    assert_eq!(r.boundary_loops.len(), 3);
    assert_eq!(r.boundary_edges.len(), r.edge_count);
}
