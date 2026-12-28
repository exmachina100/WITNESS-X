use std::collections::BTreeMap;
use witness_x::step_compat::{CurvedShellReport, StepError, StepFile};

const ALL: &[usize] = &[0, 1, 2, 3, 4, 5];
fn refs(items: impl IntoIterator<Item = usize>) -> String {
    items
        .into_iter()
        .map(|i| format!("#{i}"))
        .collect::<Vec<_>>()
        .join(",")
}
fn curve(id: usize, a: usize, b: usize) -> String {
    format!("#{id}=B_SPLINE_CURVE_WITH_KNOTS('',1,(#{a},#{b}),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);")
}
// Eight vertices indexed by x + 2y + 4z. Warp the roof to z=1+xy.
// Each face has independent native support, pcurves and bound orientation.
fn model() -> String {
    let mut s=String::from("#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));#2=GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));#3=(GEOMETRIC_REPRESENTATION_CONTEXT(2) REPRESENTATION_CONTEXT('',''));");
    for i in 0..8 {
        let (x, y, z) = (i % 2, i / 2 % 2, i / 4 + usize::from(i == 7));
        s += &format!(
            "#{}=CARTESIAN_POINT('',({x}.,{y}.,{z}.));#{}=VERTEX_POINT('',#{});",
            10 + i,
            20 + i,
            10 + i
        );
        if i < 4 {
            s += &format!("#{}=CARTESIAN_POINT('',({x}.,{y}.));", 30 + i);
        }
    }
    let mut map = BTreeMap::new();
    for (f, (base, u, v, positive)) in [
        (0, 1, 2, false),
        (4, 1, 2, true),
        (0, 1, 4, true),
        (2, 1, 4, false),
        (0, 2, 4, false),
        (1, 2, 4, true),
    ]
    .into_iter()
    .enumerate()
    {
        let support = 100 + f;
        let sense = if positive { "T" } else { "F" };
        let a = 10 + base;
        s+=&format!("#{support}=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#{a},#{}),(#{},#{})),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);",a+v,a+u,a+u+v);
        let start = 200 + f * 20;
        for (j, (p, q, dir)) in [(0, 1, "T"), (1, 3, "T"), (2, 3, "F"), (0, 2, "F")]
            .into_iter()
            .enumerate()
        {
            let vertex = |k: usize| base + (k % 2) * u + (k / 2) * v;
            let key = (vertex(p), vertex(q));
            let next = 400 + map.len() * 3;
            let (edge, pcs) = map.entry(key).or_insert((next, Vec::new()));
            let n = start + 4 * j;
            s += &curve(n, 30 + p, 30 + q);
            s+=&format!("#{}=DEFINITIONAL_REPRESENTATION('',(#{n}),#3);#{}=PCURVE('',#{support},#{});#{}=ORIENTED_EDGE('',*,*,#{edge},.{dir}.);",n+1,n+2,n+1,n+3);
            pcs.push(n + 2);
        }
        let ids = refs((0..4).map(|k| start + 4 * k + 3));
        s+=&format!("#{}=EDGE_LOOP('',({ids}));#{}=FACE_OUTER_BOUND('',#{},.{sense}.);#{}=ADVANCED_FACE('',(#{}),#{support},.{sense}.);",start+16,start+17,start+16,500+f,start+17);
    }
    for ((a, b), (id, pcs)) in map {
        s += &curve(id + 1, 10 + a, 10 + b);
        s += &format!(
            "#{}=SURFACE_CURVE('',#{},({}),.CURVE_3D.);#{id}=EDGE_CURVE('',#{},#{},#{},.T.);",
            id + 2,
            id + 1,
            refs(pcs),
            20 + a,
            20 + b,
            id + 2
        );
    }
    s
}
fn file(s: &str, kind: &str, items: &str) -> StepFile {
    StepFile::parse(&format!("ISO-10303-21;HEADER;FILE_DESCRIPTION(('fixture'),'2;1');FILE_NAME('shell.stp','',(''),(''),'WX','WX','');FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;{s}#600={kind}('',({items}));ENDSEC;END-ISO-10303-21;")).unwrap()
}
fn build(s: &str, faces: &[usize], closed: bool) -> StepFile {
    file(
        s,
        if closed { "CLOSED_SHELL" } else { "OPEN_SHELL" },
        &refs(faces.iter().map(|i| 500 + i)),
    )
}
fn report(faces: &[usize]) -> CurvedShellReport {
    build(&model(), faces, faces.len() == 6)
        .curved_shell(600)
        .unwrap()
}
macro_rules! counts {
    ($name:ident,$faces:expr,$v:expr,$e:expr,$b:expr,$loops:expr) => {
        #[test]
        fn $name() {
            let r = report($faces);
            assert_eq!(
                (
                    r.face_ids.len(),
                    r.vertex_count,
                    r.edge_count,
                    r.boundary_edges.len(),
                    r.boundary_loops.len()
                ),
                ($faces.len(), $v, $e, $b, $loops)
            );
            assert_eq!(r.shared_edges.len() + $b, $e);
            assert_eq!(r.closed, $b == 0);
        }
    };
}
counts!(single_roof, &[1], 4, 4, 4, 1);
counts!(negative_bound, &[0], 4, 4, 4, 1);
counts!(open_strip, &[1, 2], 6, 7, 6, 1);
counts!(two_negative_bounds, &[0, 4], 6, 7, 6, 1);
counts!(corner, &[1, 2, 5], 7, 9, 6, 1);
counts!(three_wall_strip, &[2, 4, 3], 8, 10, 8, 1);
counts!(open_tube, &[2, 3, 4, 5], 8, 12, 8, 2);
counts!(four_face_disk, &[0, 1, 2, 4], 8, 11, 6, 1);
counts!(missing_roof, &[0, 2, 3, 4, 5], 8, 12, 4, 1);
counts!(warped_enclosure, ALL, 8, 12, 0, 0);

#[test]
fn face_order_invariant() {
    assert_eq!(report(ALL), report(&[5, 2, 1, 3, 4, 0]));
}
#[test]
fn boundary_order_invariant() {
    assert_eq!(report(&[3, 2, 4, 5]), report(&[4, 5, 2, 3]));
}
#[test]
fn stable_source_ids() {
    let r = report(&[0]);
    assert_eq!(r.shell_id, 600);
    assert_eq!(r.face_ids, [500]);
    assert_eq!(r.boundary_edges, [400, 403, 406, 409]);
}
#[test]
fn tube_has_two_rims() {
    let r = report(&[2, 3, 4, 5]);
    assert!(r.boundary_loops.iter().all(|l| l.len() == 4));
}
#[test]
fn closed_gap() {
    let r = report(ALL);
    assert!(r.max_sample_gap_mm.unwrap() < 1e-12);
}
#[test]
fn no_gap_without_pair() {
    assert_eq!(report(&[0]).max_sample_gap_mm, None);
}
#[test]
fn preserve_warp() {
    let d = build(&model(), ALL, true);
    d.curved_shell(600).unwrap();
    assert_eq!(
        d.curved_nurbs_face(501).unwrap().point(0.5, 0.5).unwrap(),
        [0.5, 0.5, 1.25]
    );
}
#[test]
fn shared_edge_id() {
    assert_eq!(report(&[0, 2]).shared_edges, [400]);
}
#[test]
fn closed_does_not_imply_solid() {
    let d = build(&model(), ALL, true);
    d.curved_shell(600).unwrap();
    assert!(d.convex_solid(600).is_err());
}
#[test]
fn boundary_cycles_follow_vertices() {
    let d = build(&model(), &[1, 2, 5], false);
    let r = d.curved_shell(600).unwrap();
    for cycle in r.boundary_loops {
        for (&a, &b) in cycle.iter().zip(cycle.iter().cycle().skip(1)) {
            let a = d.edge(a).unwrap();
            let b = d.edge(b).unwrap();
            assert!([a.start, a.end]
                .iter()
                .any(|v| [b.start, b.end].contains(v)));
        }
    }
}
#[test]
fn closed_with_free_edges() {
    assert!(build(&model(), &[0, 1, 2, 3, 4], true)
        .curved_shell(600)
        .is_err());
}
#[test]
fn open_without_free_edges() {
    assert!(build(&model(), ALL, false).curved_shell(600).is_err());
}
#[test]
fn disconnected_caps() {
    assert!(build(&model(), &[0, 1], false).curved_shell(600).is_err());
}
#[test]
fn duplicate_face() {
    assert!(build(&model(), &[0, 0], false).curved_shell(600).is_err());
}
#[test]
fn empty_shell() {
    assert_eq!(
        build(&model(), &[], false).curved_shell(600),
        Err(StepError::Limit)
    );
}
#[test]
fn face_budget() {
    assert_eq!(
        build(&model(), &[0; 257], false).curved_shell(600),
        Err(StepError::Limit)
    );
}
#[test]
fn missing_shell() {
    assert_eq!(
        build(&model(), ALL, true).curved_shell(700),
        Err(StepError::MissingReference(700))
    );
}
#[test]
fn wrong_entity() {
    assert!(build(&model(), ALL, true).curved_shell(500).is_err());
}
#[test]
fn wrong_member() {
    assert!(file(&model(), "OPEN_SHELL", "#400")
        .curved_shell(600)
        .is_err());
}
#[test]
fn non_reference_member() {
    assert!(file(&model(), "OPEN_SHELL", "500")
        .curved_shell(600)
        .is_err());
}
#[test]
fn triple_use() {
    let s = model() + "#506=ADVANCED_FACE('',(#217),#100,.F.);";
    assert!(build(&s, &[0, 2, 6], false).curved_shell(600).is_err());
}
#[test]
fn flipped_face() {
    let s = model()
        .replace("#216,.F.", "#216,.T.")
        .replace("#100,.F.", "#100,.T.");
    let d = build(&s, ALL, true);
    d.curved_nurbs_face(500).unwrap();
    assert!(d.curved_shell(600).is_err());
}
