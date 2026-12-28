use witness_x::step_native::StepFile;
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
    polygon(&[
        [0.125, 0.125],
        [0.875, 0.125],
        [0.875, 0.875],
        [0.125, 0.875],
    ])
}
fn left_hole() -> Vec<Vec<U>> {
    let mut p = polygon(&[[0.25, 0.25], [0.25, 0.5], [0.375, 0.5], [0.375, 0.25]]);
    p[0] = vec![[0.25, 0.25], [0.3125, 0.375], [0.25, 0.5]];
    p
}
fn right_hole() -> Vec<Vec<U>> {
    let mut p = polygon(&[[0.625, 0.25], [0.625, 0.5], [0.75, 0.5], [0.75, 0.25]]);
    p[0] = vec![[0.625, 0.25], [0.6875, 0.375], [0.625, 0.5]];
    p
}
fn lerp(a: U, b: U, t: f64) -> U {
    std::array::from_fn(|i| a[i] + t * (b[i] - a[i]))
}
fn choose(n: usize, k: usize) -> f64 {
    (0..k).fold(1., |x, i| x * (n - i) as f64 / (i + 1) as f64)
}
// Reference formula for polynomial arcs contained in a single bilinear cell.
fn span_poles(p: &[U]) -> Vec<P> {
    let n = p.len() - 1;
    let (a, b) = if p.iter().all(|q| q[0] <= 0.5) {
        (4., 0.)
    } else {
        (8., -2.)
    };
    (0..=2 * n)
        .map(|k| {
            let mut q = [0.; 3];
            for i in k.saturating_sub(n)..=k.min(n) {
                let j = k - i;
                let w = choose(n, i) * choose(n, j) / choose(2 * n, k);
                q[0] += w * 10. * p[i][0];
                q[1] += w * 20. * p[j][1];
                q[2] += w * (a * p[i][0] + b) * p[j][1];
            }
            q
        })
        .collect()
}
fn fixture(loops: &[Vec<Vec<U>>], sense: bool, flip: bool) -> String {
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
            let mut world = Vec::new();
            let mut knots = vec![0., 1.];
            let mut mult = vec![2 * n + 1, 2 * n + 1];
            let a = p[0];
            let b = p[n];
            if n == 1 && (a[0] - 0.5) * (b[0] - 0.5) < 0. {
                let t = (0.5 - a[0]) / (b[0] - a[0]);
                let mut m = lerp(a, b, t);
                m[0] = 0.5;
                let l = span_poles(&[a, m]);
                let r = span_poles(&[m, b]);
                world.extend(l);
                world.extend(r.into_iter().skip(1));
                knots = vec![0., t, 1.];
                mult = vec![3, 2, 3];
            } else {
                world.extend(span_poles(p));
            }
            let ids = |v: &[u64]| {
                v.iter()
                    .map(|x| format!("#{x}"))
                    .collect::<Vec<_>>()
                    .join(",")
            };
            let pc=add(format!("B_SPLINE_CURVE_WITH_KNOTS('',{n},({}),.UNSPECIFIED.,.F.,.F.,({},{}),(0.,1.),.UNSPECIFIED.)",ids(&uv),n+1,n+1));
            let mut wp = Vec::new();
            for q in world {
                wp.push(add(format!("CARTESIAN_POINT('',{})", xyz(&q))));
            }
            let mult = mult
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(",");
            let wc=add(format!("B_SPLINE_CURVE_WITH_KNOTS('',{},({}),.UNSPECIFIED.,.F.,.F.,({mult}),{},.UNSPECIFIED.)",2*n,ids(&wp),xyz(&knots)));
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
fn data() -> String {
    fixture(&[outer(), left_hole(), right_hole()], true, false)
}
fn d() -> StepFile {
    parse(&data())
}
fn f() -> witness_x::step_native::CurvedNurbsFace {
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
#[test]
fn multispan_identity() {
    assert_eq!(f().support_id(), 16);
}
#[test]
fn multispan_original_support() {
    assert_eq!(f().surface(), &d().surface(16).unwrap());
}
#[test]
fn multispan_original_knots() {
    assert_eq!(f().surface().axes().0.knots(), &[0., 0., 0.5, 1., 1.]);
}
#[test]
fn multispan_original_poles() {
    assert_eq!(f().surface().poles().len(), 6);
}
#[test]
fn multispan_two_holes() {
    assert_eq!(f().domain().holes().len(), 2);
}
#[test]
fn multispan_left_interior() {
    close(f().point(0.25, 0.75).unwrap(), lift([0.25, 0.75]));
}
#[test]
fn multispan_right_interior() {
    close(f().point(0.75, 0.75).unwrap(), lift([0.75, 0.75]));
}
#[test]
fn multispan_internal_knot_point() {
    close(f().point(0.5, 0.75).unwrap(), lift([0.5, 0.75]));
}
#[test]
fn multispan_left_hole() {
    assert_eq!(
        f().domain().classify([0.33, 0.375]).unwrap(),
        TrimLocation::Outside
    );
}
#[test]
fn multispan_right_hole() {
    assert_eq!(
        f().domain().classify([0.705, 0.375]).unwrap(),
        TrimLocation::Outside
    );
}
#[test]
fn multispan_left_curved_boundary() {
    close(
        f().boundary_jet(edges(&d())[4], 0.5).unwrap()[0],
        lift([0.28125, 0.375]),
    );
}
#[test]
fn multispan_right_curved_boundary() {
    close(
        f().boundary_jet(edges(&d())[8], 0.5).unwrap()[0],
        lift([0.65625, 0.375]),
    );
}
#[test]
fn multispan_crossing_first_half() {
    close(
        f().boundary_jet(edges(&d())[0], 0.25).unwrap()[0],
        lift([0.3125, 0.125]),
    );
}
#[test]
fn multispan_crossing_second_half() {
    close(
        f().boundary_jet(edges(&d())[0], 0.75).unwrap()[0],
        lift([0.6875, 0.125]),
    );
}
#[test]
fn multispan_crossing_reverse() {
    close(
        f().boundary_jet(edges(&d())[2], 0.25).unwrap()[0],
        lift([0.6875, 0.875]),
    );
}
#[test]
fn multispan_crossing_point_at_knot() {
    close(
        f().boundary_jet_ordered(edges(&d())[0], 0.5, 0).unwrap()[0],
        lift([0.5, 0.125]),
    );
}
#[test]
fn multispan_crossing_derivative_at_knot_rejected() {
    assert!(f().boundary_jet(edges(&d())[0], 0.5).is_err());
}
#[test]
fn multispan_crossing_left_derivative() {
    close(
        f().boundary_jet(edges(&d())[0], 0.25).unwrap()[1],
        [7.5, 0., 0.375],
    );
}
#[test]
fn multispan_crossing_right_derivative() {
    close(
        f().boundary_jet(edges(&d())[0], 0.75).unwrap()[1],
        [7.5, 0., 0.75],
    );
}
#[test]
fn multispan_face_jet_at_knot_rejected() {
    assert!(f().jet(0.5, 0.75).is_err());
}
#[test]
fn multispan_face_order_zero() {
    close(
        f().jet_ordered(0.5, 0.75, 0).unwrap()[0][0],
        lift([0.5, 0.75]),
    );
}
#[test]
fn multispan_face_first_partial_left() {
    close(f().jet_ordered(0.25, 0.75, 1).unwrap()[1][0], [10., 0., 3.]);
}
#[test]
fn multispan_face_first_partial_right() {
    close(f().jet_ordered(0.75, 0.75, 1).unwrap()[1][0], [10., 0., 6.]);
}
#[test]
fn multispan_face_invalid_order() {
    assert!(f().jet_ordered(0.25, 0.75, 4).is_err());
}
#[test]
fn multispan_boundary_invalid_order() {
    assert!(f().boundary_jet_ordered(edges(&d())[0], 0.25, 4).is_err());
}
#[test]
fn multispan_boundary_zero_high_derivatives() {
    let j = f().boundary_jet_ordered(edges(&d())[0], 0.25, 0).unwrap();
    assert_eq!(j[1..], [[0.; 3]; 3]);
}
#[test]
fn multispan_native_edge_domain() {
    assert_eq!(d().edge_curve_domain(edges(&d())[0]).unwrap(), [0., 1.]);
}
#[test]
fn multispan_native_edge_point() {
    close(
        d().edge_point(edges(&d())[0], 0.5).unwrap(),
        lift([0.5, 0.125]),
    );
}
#[test]
fn multispan_native_edge_match() {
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
fn multispan_changed_support_rejected() {
    assert!(parse(&data().replace("(10.,20.,6.)", "(10.,20.,7.)"))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn multispan_nonlinear_crossing_rejected() {
    let mut p = outer();
    p[0] = vec![[0.125, 0.125], [0.5, 0.15], [0.875, 0.125]];
    assert!(parse(&fixture(&[p], true, false))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn multispan_reversed_bound() {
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
fn multispan_wrong_face_sense() {
    assert!(parse(&fixture(&[outer()], false, false))
        .curved_nurbs_face(9000)
        .is_err());
}
#[test]
fn multispan_export_support() {
    assert_eq!(round(&d()).surface(16).unwrap(), d().surface(16).unwrap());
}
#[test]
fn multispan_export_face() {
    assert_eq!(round(&d()).curved_nurbs_face(9000).unwrap(), f());
}
#[test]
fn multispan_export_edges() {
    assert_eq!(edges(&round(&d())), edges(&d()));
}
#[test]
fn multispan_export_exact_points() {
    let doc = d();
    let r = round(&doc);
    for e in edges(&doc) {
        for t in [0., 0.5, 1.] {
            assert_eq!(doc.edge_point(e, t).unwrap(), r.edge_point(e, t).unwrap());
        }
    }
}
#[test]
fn multispan_export_deterministic() {
    let doc = d();
    assert_eq!(
        doc.export_curved_face(9000).unwrap(),
        doc.export_curved_face(9000).unwrap()
    );
}
#[test]
fn multispan_export_idempotent() {
    let doc = d();
    assert_eq!(
        doc.export_curved_face(9000).unwrap(),
        round(&doc).export_curved_face(9000).unwrap()
    );
}
#[test]
fn multispan_export_invalid() {
    assert!(parse(&data().replace("(10.,20.,6.)", "(10.,20.,7.)"))
        .export_curved_face(9000)
        .is_err());
}
