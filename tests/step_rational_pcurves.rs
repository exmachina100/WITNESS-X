use witness_x::step::StepFile;
use witness_x::trim::TrimLocation;

type Uv = [f64; 2];
type P = [f64; 3];
const BASE:&str="#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));#2=GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));#3=CARTESIAN_POINT('',(0.,0.,0.));#4=CARTESIAN_POINT('',(0.,10.,0.));#5=CARTESIAN_POINT('',(10.,0.,0.));#6=CARTESIAN_POINT('',(10.,10.,4.));#7=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#3,#4),(#5,#6)),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);#8=(GEOMETRIC_REPRESENTATION_CONTEXT(2) REPRESENTATION_CONTEXT('',''));";
fn parse(s: &str) -> StepFile {
    StepFile::parse(&format!("ISO-10303-21;HEADER;FILE_DESCRIPTION(('fixture'),'2;1');FILE_NAME('fixture','',(''),(''),'WX','WX','');FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;{s}ENDSEC;END-ISO-10303-21;")).unwrap()
}
fn close(x: f64, y: f64) {
    assert!((x - y).abs() <= 1e-8, "{x} != {y}");
}
fn xyz(q: Uv) -> P {
    [10. * q[0], 10. * q[1], 4. * q[0] * q[1]]
}
fn real(x: f64) -> String {
    format!("{x:.17E}")
}
fn choose(n: usize, k: usize) -> f64 {
    (0..k).fold(1., |a, i| a * (n - i) as f64 / (i + 1) as f64)
}
struct B {
    data: String,
    id: u64,
}
#[derive(Clone, Copy)]
struct E {
    edge: u64,
    pc: u64,
    uv: u64,
    world: u64,
    oriented: u64,
    wrapper: u64,
}
impl B {
    fn new() -> Self {
        Self {
            data: BASE.into(),
            id: 100,
        }
    }
    fn add(&mut self, s: String) -> u64 {
        self.id += 1;
        self.data += &format!("#{}={s};", self.id);
        self.id
    }
    fn point(&mut self, p: &[f64]) -> u64 {
        self.add(format!(
            "CARTESIAN_POINT('',({}))",
            p.iter().map(|&x| real(x)).collect::<Vec<_>>().join(",")
        ))
    }
    fn vertex(&mut self, p: Uv) -> u64 {
        let id = self.point(&xyz(p));
        self.add(format!("VERTEX_POINT('',#{id})"))
    }
    fn spline(&mut self, p: &[Vec<f64>], w: &[f64], domain: [f64; 2]) -> u64 {
        let ids = p
            .iter()
            .map(|x| format!("#{}", self.point(x)))
            .collect::<Vec<_>>()
            .join(",");
        let d = p.len() - 1;
        let m = d + 1;
        let k = format!("({},{})", real(domain[0]), real(domain[1]));
        if w.iter().all(|&x| x == 1.) {
            self.add(format!("B_SPLINE_CURVE_WITH_KNOTS('',{d},({ids}),.UNSPECIFIED.,.F.,.F.,({m},{m}),{k},.UNSPECIFIED.)"))
        } else {
            self.add(format!("(BOUNDED_CURVE() B_SPLINE_CURVE({d},({ids}),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS(({m},{m}),{k},.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(({})) REPRESENTATION_ITEM(''))",w.iter().map(|&x|real(x)).collect::<Vec<_>>().join(",")))
        }
    }
    // Independent reference for S=(10u,10v,4uv): directly multiply
    // the two rational coordinate numerators and their shared denominator.
    fn lifted(&mut self, p: &[Uv], w: &[f64]) -> u64 {
        let n = p.len() - 1;
        let mut poles = Vec::new();
        let mut weights = Vec::new();
        for k in 0..=2 * n {
            let mut h = [0.; 4];
            for i in 0..=n {
                if k < i || k - i > n {
                    continue;
                }
                let j = k - i;
                let f = choose(n, i) * choose(n, j) / choose(2 * n, k) * w[i] * w[j];
                h[0] += f * 10. * p[i][0];
                h[1] += f * 10. * p[i][1];
                h[2] += f * 4. * p[i][0] * p[j][1];
                h[3] += f;
            }
            poles.push(h[..3].iter().map(|x| x / h[3]).collect());
            weights.push(h[3]);
        }
        self.spline(&poles, &weights, [-3., 5.])
    }
    fn edge(
        &mut self,
        p: &[Uv],
        w: &[f64],
        vs: [u64; 2],
        reverse_pc: bool,
        reverse_edge: bool,
    ) -> E {
        let mut uv = p.to_vec();
        let mut uw = w.to_vec();
        if reverse_pc {
            uv.reverse();
            uw.reverse();
        }
        let uv = self.spline(
            &uv.iter().map(|x| x.to_vec()).collect::<Vec<_>>(),
            &uw,
            [2., 4.],
        );
        let rep = self.add(format!("DEFINITIONAL_REPRESENTATION('',(#{uv}),#8)"));
        let pc = self.add(format!("PCURVE('',#7,#{rep})"));
        let mut pp = p.to_vec();
        let mut ww = w.to_vec();
        if reverse_edge {
            pp.reverse();
            ww.reverse();
        }
        let world = self.lifted(&pp, &ww);
        let wrapper = self.add(format!("SURFACE_CURVE('',#{world},(#{pc}),.CURVE_3D.)"));
        let edge = self.add(format!(
            "EDGE_CURVE('',#{},#{},#{wrapper},.{}.)",
            vs[0],
            vs[1],
            if reverse_edge { "F" } else { "T" }
        ));
        let oriented = self.add(format!("ORIENTED_EDGE('',*,*,#{edge},.T.)"));
        E {
            edge,
            pc,
            uv,
            world,
            oriented,
            wrapper,
        }
    }
    fn single(&mut self, p: &[Uv], w: &[f64], rp: bool, re: bool) -> E {
        let a = self.vertex(p[0]);
        let b = self.vertex(*p.last().unwrap());
        self.edge(p, w, [a, b], rp, re)
    }
    fn bound(&mut self, p: &[Uv], curved: bool, outer: bool, forward: bool) -> u64 {
        let vs: Vec<_> = p.iter().map(|&x| self.vertex(x)).collect();
        let mut refs = Vec::new();
        for i in 0..p.len() {
            let j = (i + 1) % p.len();
            let (q, w) = if curved && i == 1 {
                (vec![p[i], [0.8, 0.6], p[j]], vec![1., 0.5, 1.])
            } else {
                (vec![p[i], p[j]], vec![1., 1.])
            };
            let e = self.edge(&q, &w, [vs[i], vs[j]], false, false);
            refs.push(format!("#{}", e.oriented));
        }
        let l = self.add(format!("EDGE_LOOP('',({}))", refs.join(",")));
        self.add(format!(
            "{}('',#{l},.{}.)",
            if outer {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            },
            if forward { "T" } else { "F" }
        ))
    }
    fn face(&mut self, b: &[u64], sense: bool) -> u64 {
        self.add(format!(
            "ADVANCED_FACE('',({}),#7,.{}.)",
            b.iter()
                .map(|x| format!("#{x}"))
                .collect::<Vec<_>>()
                .join(","),
            if sense { "T" } else { "F" }
        ))
    }
    fn done(&self) -> StepFile {
        parse(&self.data)
    }
    fn replace_record(&mut self, id: u64, f: impl FnOnce(&str) -> String) {
        let start = self.data.find(&format!("#{id}=")).unwrap();
        let end = start + self.data[start..].find(';').unwrap() + 1;
        let s = f(&self.data[start..end]);
        self.data.replace_range(start..end, &s);
    }
}
const DIAG: [Uv; 2] = [[0., 0.], [1., 1.]];
const RECT: [Uv; 4] = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
const HOLE: [Uv; 4] = [[0.25, 0.25], [0.25, 0.5], [0.5, 0.5], [0.5, 0.25]];
fn one(w: &[f64], rp: bool, re: bool) -> (B, E) {
    let mut b = B::new();
    let e = b.single(&DIAG, w, rp, re);
    (b, e)
}
fn face(hole: bool) -> (B, u64) {
    let mut b = B::new();
    let o = b.bound(&RECT, false, true, true);
    let mut ids = vec![o];
    if hole {
        ids.push(b.bound(&HOLE, false, false, true));
    }
    let id = b.face(&ids, true);
    (b, id)
}
#[test]
fn uv_polynomial_import() {
    let (b, e) = one(&[1., 1.], false, false);
    let c = b.done().uv_spline(e.uv).unwrap();
    assert_eq!(c.poles(), &DIAG);
}

#[test]
fn uv_rational_weights() {
    let (b, e) = one(&[0.5, 1.], false, false);
    assert_eq!(b.done().uv_spline(e.uv).unwrap().weights(), &[0.5, 1.]);
}

#[test]
fn uv_native_domain() {
    let (b, e) = one(&[1., 1.], false, false);
    assert_eq!(b.done().uv_spline(e.uv).unwrap().axis().domain(), [2., 4.]);
}

#[test]
fn uv_dimensionless() {
    let (mut b, e) = one(&[1., 1.], false, false);
    b.data = b.data.replace(".MILLI.", "$");
    assert_eq!(b.done().uv_spline(e.uv).unwrap().poles(), &DIAG);
}

#[test]
fn reject_wrong_uv_dimension() {
    let (b, e) = one(&[1., 1.], false, false);
    assert!(b.done().uv_spline(e.world).is_err());
}

#[test]
fn reject_uv_weights() {
    let (mut b, e) = one(&[0.5, 1.], false, false);
    b.replace_record(e.uv, |s| {
        s.replace(
            "RATIONAL_B_SPLINE_CURVE((5.00000000000000000E-1,",
            "RATIONAL_B_SPLINE_CURVE((0.,",
        )
    });
    assert!(b.done().uv_spline(e.uv).is_err());
}

#[test]
fn bounded_uv_degree() {
    let mut b = B::new();
    let id = b.spline(&vec![vec![0., 0.]; 5], &[1.; 5], [0., 1.]);
    assert!(b.done().uv_spline(id).is_err());
}

#[test]
fn reject_closed_uv() {
    let (mut b, e) = one(&[1., 1.], false, false);
    b.replace_record(e.uv, |s| s.replace(".F.,.F.,", ".T.,.F.,"));
    assert!(b.done().uv_spline(e.uv).is_err());
}

#[test]
fn uv_native_derivatives() {
    let (b, e) = one(&[1., 1.], false, false);
    let j = b.done().uv_spline(e.uv).unwrap().jet(3.).unwrap();
    assert_eq!(j[0], [0.5; 2]);
    assert_eq!(j[1], [0.5; 2]);
}

#[test]
fn uv_outside_parameter() {
    let (b, e) = one(&[1., 1.], false, false);
    assert!(b.done().uv_spline(e.uv).unwrap().jet(5.).is_err());
}

#[test]
fn explicit_nurbs_pcurve() {
    let (b, e) = one(&[1., 1.], false, false);
    assert_eq!(
        b.done().nurbs_pcurve(e.pc, e.edge).unwrap().pcurve_id(),
        e.pc
    );
}

#[test]
fn support_id() {
    let (b, e) = one(&[1., 1.], false, false);
    assert_eq!(b.done().nurbs_pcurve(e.pc, e.edge).unwrap().surface_id(), 7);
}

#[test]
fn edge_id() {
    let (b, e) = one(&[1., 1.], false, false);
    assert_eq!(
        b.done().nurbs_pcurve(e.pc, e.edge).unwrap().edge_id(),
        e.edge
    );
}

#[test]
fn wrong_rep_context() {
    let (mut b, e) = one(&[1., 1.], false, false);
    b.data = b.data.replace("CONTEXT(2)", "CONTEXT(3)");
    assert!(b.done().edge(e.edge).is_err());
}

#[test]
fn out_of_support() {
    let mut b = B::new();
    let e = b.single(&[[0., 0.], [1.5, 1.]], &[1., 1.], false, false);
    assert!(b.done().edge(e.edge).is_err());
}

#[test]
fn composed_bernstein_degree() {
    let (b, e) = one(&[1., 1.], false, false);
    assert_eq!(
        b.done()
            .nurbs_pcurve(e.pc, e.edge)
            .unwrap()
            .composition_degree(),
        2
    );
}

#[test]
fn polynomial_world_curve() {
    let (b, e) = one(&[1., 1.], false, false);
    let j = b
        .done()
        .nurbs_pcurve(e.pc, e.edge)
        .unwrap()
        .jet(0.5, 3)
        .unwrap();
    assert_eq!(j[0], [5., 5., 1.]);
    assert_eq!(j[2], [0., 0., 8.]);
}

#[test]
fn rational_world_curve() {
    let (b, e) = one(&[0.5, 1.], false, false);
    let j = b
        .done()
        .nurbs_pcurve(e.pc, e.edge)
        .unwrap()
        .jet(0.5, 3)
        .unwrap();
    close(j[0][0], 20. / 3.);
    close(j[0][2], 16. / 9.);
}

#[test]
fn differing_edge_degree() {
    let mut b = B::new();
    let e = b.single(&[[0., 0.], [1., 0.]], &[1., 1.], false, false);
    let a = b.point(&[0., 0., 0.]);
    let z = b.point(&[10., 0., 0.]);
    let world=b.add(format!("B_SPLINE_CURVE_WITH_KNOTS('',1,(#{a},#{z}),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.)"));
    b.replace_record(e.wrapper, |s| {
        s.replace(&format!("#{}", e.world), &format!("#{world}"))
    });
    assert!(b.done().edge(e.edge).is_ok());
}

#[test]
fn whole_curve_bound() {
    let (b, e) = one(&[0.5, 1.], false, false);
    assert!(
        b.done()
            .nurbs_pcurve(e.pc, e.edge)
            .unwrap()
            .position_bound_mm()
            <= 1e-8
    );
}

#[test]
fn reject_interior_mismatch() {
    let (mut b, e) = one(&[1., 1.], false, false);
    let bad = b.spline(
        &[vec![0., 0., 0.], vec![5., 5., 1.], vec![10., 10., 4.]],
        &[1.; 3],
        [-3., 5.],
    );
    b.replace_record(e.wrapper, |s| {
        s.replace(&format!("#{}", e.world), &format!("#{bad}"))
    });
    assert!(b.done().edge(e.edge).is_err());
}

#[test]
fn reverse_uv_map() {
    let (b, e) = one(&[0.5, 1.], true, false);
    let p = b.done().nurbs_pcurve(e.pc, e.edge).unwrap();
    assert!(p.reversed());
    close(p.jet(0.5, 3).unwrap()[0][0], 20. / 3.);
}

#[test]
fn reverse_world_edge() {
    let (b, e) = one(&[0.5, 1.], false, true);
    let d = b.done();
    assert_eq!(d.edge(e.edge).unwrap().parameters(), [5., -3.]);
    close(
        d.nurbs_pcurve(e.pc, e.edge).unwrap().jet(0.5, 3).unwrap()[0][0],
        20. / 3.,
    );
}

#[test]
fn third_order_rational_derivatives() {
    let (b, e) = one(&[0.5, 1.], false, false);
    let j = b
        .done()
        .nurbs_pcurve(e.pc, e.edge)
        .unwrap()
        .jet(0.5, 3)
        .unwrap();
    close(j[3][0], 120. / 1.5_f64.powi(4));
}

#[test]
fn admit_multispan_uv() {
    let mut b = B::new();
    let a = b.point(&[0., 0.]);
    let m = b.point(&[0.5, 0.5]);
    let z = b.point(&[1., 1.]);
    let id=b.add(format!("B_SPLINE_CURVE_WITH_KNOTS('',1,(#{a},#{m},#{z}),.UNSPECIFIED.,.F.,.F.,(2,1,2),(0.,0.5,1.),.UNSPECIFIED.)"));
    assert_eq!(b.done().uv_spline(id).unwrap().axis().pole_count(), 3);
}

#[test]
fn surface_curve_association() {
    let (b, e) = one(&[1., 1.], false, false);
    assert_eq!(b.done().edge(e.edge).unwrap().curve_id(), e.wrapper);
}

#[test]
fn reject_wrong_master() {
    let (mut b, e) = one(&[1., 1.], false, false);
    b.replace_record(e.wrapper, |s| s.replace(".CURVE_3D.", ".PCURVE_S1."));
    assert!(b.done().edge(e.edge).is_err());
}

#[test]
fn reject_duplicate_surface() {
    let (mut b, e) = one(&[1., 1.], false, false);
    b.replace_record(e.wrapper, |s| {
        s.replace(&format!("(#{}", e.pc), &format!("(#{},#{}", e.pc, e.pc))
    });
    assert!(b.done().edge(e.edge).is_err());
}

#[test]
fn preserve_original_surface() {
    let (b, id) = face(false);
    let d = b.done();
    assert_eq!(d.nurbs_face(id).unwrap().surface(), &d.surface(7).unwrap());
}

#[test]
fn trim_loop_identity() {
    let (b, id) = face(false);
    let f = b.done().nurbs_face(id).unwrap();
    assert_eq!(f.bound_ids().len(), 1);
    assert_eq!(f.edge_ids(0).unwrap().len(), 4);
}

#[test]
fn curved_uv_boundary() {
    let mut b = B::new();
    let o = b.bound(&[[0., 0.], [1., 0.], [0., 1.]], true, true, true);
    let id = b.face(&[o], true);
    let f = b.done().nurbs_face(id).unwrap();
    let uv = f.domain().outer().curves()[1].bezier_point(3.).unwrap();
    assert_eq!(f.classify(uv).unwrap(), TrimLocation::Boundary);
    assert_eq!(f.classify([0.9, 0.9]).unwrap(), TrimLocation::Outside);
}

#[test]
fn trimmed_ordered_jet() {
    let (b, id) = face(false);
    let d = b.done();
    let f = d.nurbs_face(id).unwrap();
    assert_eq!(
        f.jet([0.3, 0.7], 2).unwrap(),
        d.surface(7).unwrap().jet_ordered(0.3, 0.7, 2).unwrap()
    );
    assert!(f.jet([1.1, 0.5], 0).is_err());
}

#[test]
fn trim_hole() {
    let (b, id) = face(true);
    let f = b.done().nurbs_face(id).unwrap();
    assert_eq!(f.classify([0.375, 0.375]).unwrap(), TrimLocation::Outside);
    assert_eq!(f.classify([0.75, 0.75]).unwrap(), TrimLocation::Inside);
    assert!(f.jet([0.375, 0.375], 3).is_err());
}

#[test]
fn wrong_winding() {
    let mut b = B::new();
    let o = b.bound(&RECT, false, true, false);
    let id = b.face(&[o], true);
    assert!(b.done().nurbs_face(id).is_err());
}

#[test]
fn disconnected_edge_ids() {
    let (mut b, id) = face(false);
    let p = b.data.find("=EDGE_LOOP(").unwrap();
    let start = b.data[..p].rfind('#').unwrap();
    let lid = b.data[start + 1..p].parse().unwrap();
    b.replace_record(lid, |s| {
        let x = s.find("('',(").unwrap() + 5;
        let end = s[x..].find(')').unwrap() + x;
        let mut parts = s[x..end].split(',').collect::<Vec<_>>();
        parts.swap(1, 2);
        format!("{}{}{}", &s[..x], parts.join(","), &s[end..])
    });
    assert!(b.done().nurbs_face(id).is_err());
}

#[test]
fn missing_pcurve() {
    let (mut b, id) = face(false);
    let p = b.data.find("=SURFACE_CURVE(").unwrap();
    let start = b.data[..p].rfind('#').unwrap();
    let wid = b.data[start + 1..p].parse::<u64>().unwrap();
    let world = b.data[p..]
        .split("'',#")
        .nth(1)
        .unwrap()
        .split(',')
        .next()
        .unwrap()
        .parse::<u64>()
        .unwrap();
    let edge_start = b.data.find(&format!(",#{wid},.T.);")).unwrap();
    let record_start = b.data[..edge_start].rfind("=EDGE_CURVE(").unwrap();
    let eid_start = b.data[..record_start].rfind('#').unwrap();
    let eid = b.data[eid_start + 1..record_start].parse::<u64>().unwrap();
    b.replace_record(eid, |s| {
        s.replace(&format!(",#{wid},.T.);"), &format!(",#{world},.T.);"))
    });
    let f = b.done();
    assert!(f.edge(eid).is_ok());
    assert!(f.nurbs_face(id).is_err());
}

#[test]
fn touching_hole() {
    let mut b = B::new();
    let o = b.bound(&RECT, false, true, true);
    let h = b.bound(
        &[[0., 0.25], [0., 0.5], [0.5, 0.5], [0.5, 0.25]],
        false,
        false,
        true,
    );
    let id = b.face(&[o, h], true);
    assert!(b.done().nurbs_face(id).is_err());
}

#[test]
fn reject_bad_graph_support() {
    let (mut b, id) = face(false);
    b.data = b.data.replace("(10.,10.,4.)", "(0.,10.,4.)");
    assert!(b.done().nurbs_face(id).is_err());
}

#[test]
fn oriented_normal_and_boundary() {
    let mut b = B::new();
    let o = b.bound(&RECT, false, true, false);
    let id = b.face(&[o], false);
    let f = b.done().nurbs_face(id).unwrap();
    assert!(f.normal([0.5, 0.5]).unwrap()[2] < 0.);
    assert_eq!(f.boundary_jet(0, 0, 0.5, 3).unwrap().len(), 4);
}

#[test]
fn deterministic_native_lift() {
    let (b, e) = one(&[0.5, 1.], false, false);
    let d = b.done();
    let a = d.nurbs_pcurve(e.pc, e.edge).unwrap();
    let z = b.done().nurbs_pcurve(e.pc, e.edge).unwrap();
    for i in 0..=16 {
        let t = i as f64 / 16.;
        assert_eq!(a.jet(t, 3).unwrap(), z.jet(t, 3).unwrap());
    }
}

fn multi_spline(
    b: &mut B,
    p: &[Vec<f64>],
    w: &[f64],
    degree: usize,
    knots: &[f64],
    mults: &[usize],
) -> u64 {
    let ids = p
        .iter()
        .map(|p| format!("#{}", b.point(p)))
        .collect::<Vec<_>>()
        .join(",");
    let k = knots.iter().map(|&x| real(x)).collect::<Vec<_>>().join(",");
    let m = mults
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    if w.iter().all(|&x| x == 1.) {
        b.add(format!("B_SPLINE_CURVE_WITH_KNOTS('',{degree},({ids}),.UNSPECIFIED.,.F.,.F.,({m}),({k}),.UNSPECIFIED.)"))
    } else {
        let w = w.iter().map(|&x| real(x)).collect::<Vec<_>>().join(",");
        b.add(format!("(BOUNDED_CURVE() B_SPLINE_CURVE({degree},({ids}),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS(({m}),({k}),.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(({w})) REPRESENTATION_ITEM(''))"))
    }
}

fn replace_ref(b: &mut B, id: u64, old: u64, new: u64) {
    b.replace_record(id, |s| s.replace(&format!("#{old}"), &format!("#{new}")));
}

fn multi_support(b: &mut B, uk: Option<f64>, vk: Option<f64>) {
    let axis = |k: Option<f64>| -> (usize, Vec<f64>, String, String) {
        match k {
            Some(k) => (
                2,
                vec![0., k / 2., (1. + k) / 2., 1.],
                "(3,1,3)".into(),
                format!("(0.,{},1.)", real(k)),
            ),
            None => (1, vec![0., 1.], "(2,2)".into(), "(0.,1.)".into()),
        }
    };
    let (du, us, um, uk) = axis(uk);
    let (dv, vs, vm, vk) = axis(vk);
    let mut rows = Vec::new();
    for u in us {
        let row = vs
            .iter()
            .map(|&v| format!("#{}", b.point(&xyz([u, v]))))
            .collect::<Vec<_>>()
            .join(",");
        rows.push(format!("({row})"));
    }
    b.replace_record(7,|_|format!("#7=B_SPLINE_SURFACE_WITH_KNOTS('',{du},{dv},({}),.UNSPECIFIED.,.F.,.F.,.F.,{um},{vm},{uk},{vk},.UNSPECIFIED.);",rows.join(",")));
}

fn lerp3(a: P, b: P, t: f64) -> P {
    std::array::from_fn(|i| (1. - t) * a[i] + t * b[i])
}
fn refine_edge(b: &mut B, e: E, a: Uv, z: Uv, uv_k: Option<f64>, world_k: Option<f64>) {
    if let Some(t) = uv_k {
        let m: Uv = std::array::from_fn(|i| (1. - t) * a[i] + t * z[i]);
        let uv = multi_spline(
            b,
            &[a.to_vec(), m.to_vec(), z.to_vec()],
            &[1.; 3],
            1,
            &[2., 2. + 2. * t, 4.],
            &[2, 1, 2],
        );
        let rep = b.add(format!("DEFINITIONAL_REPRESENTATION('',(#{uv}),#8)"));
        b.replace_record(e.pc, |_| format!("#{}=PCURVE('',#7,#{rep});", e.pc));
    }
    if let Some(t) = world_k {
        let p = xyz(a);
        let q = xyz(z);
        let m = [
            5. * (a[0] + z[0]),
            5. * (a[1] + z[1]),
            2. * (a[0] * z[1] + z[0] * a[1]),
        ];
        let poles = [p, lerp3(p, m, t), lerp3(m, q, t), q].map(|p| p.to_vec());
        let world = multi_spline(b, &poles, &[1.; 4], 2, &[-3., -3. + 8. * t, 5.], &[3, 1, 3]);
        replace_ref(b, e.wrapper, e.world, world);
    }
}

fn multiedge(uk: Option<f64>, vk: Option<f64>, u: Option<f64>, w: Option<f64>) -> (B, E) {
    let (mut b, e) = one(&[1., 1.], false, false);
    multi_support(&mut b, uk, vk);
    refine_edge(&mut b, e, DIAG[0], DIAG[1], u, w);
    (b, e)
}
fn multi_check(b: &B, e: E, expected: &[[f64; 2]]) {
    let d = b.done();
    let p = d.nurbs_pcurve(e.pc, e.edge).unwrap();
    assert_eq!(p.partitions(), expected);
    assert!(p.position_bound_mm() <= 1e-8);
    for t in [0., 0.125, 0.375, 0.625, 0.875, 1.] {
        let j = p.jet(t, 3).unwrap();
        for (actual, want) in j.iter().zip([
            [10. * t, 10. * t, 4. * t * t],
            [10., 10., 8. * t],
            [0., 0., 8.],
            [0.; 3],
        ]) {
            for (&x, y) in actual.iter().zip(want) {
                close(x, y);
            }
        }
    }
}

fn multi_face(with_hole: bool, reversed: bool) -> (B, u64) {
    let mut b = B::new();
    multi_support(&mut b, Some(0.5), Some(0.5));
    let vs: Vec<_> = RECT.iter().map(|&p| b.vertex(p)).collect();
    let mut edges = Vec::new();
    for i in 0..4 {
        let j = (i + 1) % 4;
        let e = b.edge(&[RECT[i], RECT[j]], &[1., 1.], [vs[i], vs[j]], false, false);
        refine_edge(&mut b, e, RECT[i], RECT[j], Some(0.5), Some(0.25));
        edges.push(format!("#{}", e.oriented));
    }
    let l = b.add(format!("EDGE_LOOP('',({}))", edges.join(",")));
    let o = b.add(format!(
        "FACE_OUTER_BOUND('',#{l},.{}.)",
        if reversed { "F" } else { "T" }
    ));
    let mut bounds = vec![o];
    if with_hole {
        bounds.push(b.bound(&HOLE, false, false, !reversed));
    }
    let id = b.face(&bounds, !reversed);
    (b, id)
}
const TWO: [[f64; 2]; 2] = [[0., 0.5], [0.5, 1.]];
const THREE: [[f64; 2]; 3] = [[0., 0.25], [0.25, 0.75], [0.75, 1.]];

#[test]
fn multi_uv_original_knots() {
    let mut b = B::new();
    let id = multi_spline(
        &mut b,
        &[vec![0., 0.], vec![0.25, 0.25], vec![1., 1.]],
        &[1.; 3],
        1,
        &[2., 2.5, 4.],
        &[2, 1, 2],
    );
    let d = b.done();
    assert_eq!(
        d.uv_spline(id).unwrap().axis().knots(),
        &[2., 2., 2.5, 4., 4.]
    );
}

#[test]
fn multi_uv_rational_weights() {
    let mut b = B::new();
    let id = multi_spline(
        &mut b,
        &[vec![0., 0.], vec![0.5, 0.5], vec![1., 1.]],
        &[0.5, 1., 0.75],
        1,
        &[2., 3., 4.],
        &[2, 1, 2],
    );
    assert_eq!(b.done().uv_spline(id).unwrap().weights(), &[0.5, 1., 0.75]);
}

#[test]
fn multi_uv_span_domains() {
    let mut b = B::new();
    let id = multi_spline(
        &mut b,
        &[vec![0., 0.], vec![0.5, 0.5], vec![1., 1.]],
        &[1.; 3],
        1,
        &[2., 3., 4.],
        &[2, 1, 2],
    );
    let c = b.done().uv_spline(id).unwrap();
    let p = c.bezier_spans().unwrap();
    assert_eq!(p.len(), 2);
    assert_eq!(p[0].axis().domain(), [2., 3.]);
    assert_eq!(p[1].axis().domain(), [3., 4.]);
}

#[test]
fn multi_uv_preserve_domain() {
    let mut b = B::new();
    let id = multi_spline(
        &mut b,
        &[vec![0., 0.], vec![0.5, 0.5], vec![1., 1.]],
        &[1.; 3],
        1,
        &[-3., 1., 5.],
        &[2, 1, 2],
    );
    let c = b.done().uv_spline(id).unwrap();
    assert_eq!(c.reversed().unwrap().axis().domain(), [-3., 5.]);
}

#[test]
fn multi_uv_reflect_nonuniform_knots() {
    let mut b = B::new();
    let id = multi_spline(
        &mut b,
        &[vec![0., 0.], vec![0.25, 0.25], vec![1., 1.]],
        &[1.; 3],
        1,
        &[2., 2.5, 4.],
        &[2, 1, 2],
    );
    let c = b.done().uv_spline(id).unwrap();
    assert_eq!(c.reversed().unwrap().axis().knots(), &[2., 2., 3.5, 4., 4.]);
}

#[test]
fn multi_uv_quadratic_extraction() {
    let mut b = B::new();
    let id = multi_spline(
        &mut b,
        &[
            vec![0., 0.],
            vec![0.25, 0.25],
            vec![0.75, 0.75],
            vec![1., 1.],
        ],
        &[1.; 4],
        2,
        &[0., 0.5, 1.],
        &[3, 1, 3],
    );
    let p = b.done().uv_spline(id).unwrap().bezier_spans().unwrap();
    assert_eq!(p[0].poles(), &[[0., 0.], [0.25, 0.25], [0.5, 0.5]]);
    assert_eq!(p[1].poles(), &[[0.5, 0.5], [0.75, 0.75], [1., 1.]]);
}

#[test]
fn multi_uv_shared_endpoint() {
    let mut b = B::new();
    let id = multi_spline(
        &mut b,
        &[vec![0., 0.], vec![0.3, 0.4], vec![0.7, 0.8], vec![1., 1.]],
        &[1., 0.5, 0.75, 1.],
        2,
        &[0., 0.5, 1.],
        &[3, 1, 3],
    );
    let p = b.done().uv_spline(id).unwrap().bezier_spans().unwrap();
    assert_eq!(p[0].poles().last(), p[1].poles().first());
}

#[test]
fn multi_uv_reject_span_budget() {
    let mut b = B::new();
    let p = (0..34).map(|i| vec![i as f64, 0.]).collect::<Vec<_>>();
    let k = (0..34).map(|i| i as f64).collect::<Vec<_>>();
    let mut m = vec![1; 34];
    m[0] = 2;
    m[33] = 2;
    let id = multi_spline(&mut b, &p, &[1.; 34], 1, &k, &m);
    assert!(b.done().uv_spline(id).is_err());
}

#[test]
fn multi_world_edge_spans() {
    let (b, e) = multiedge(None, None, None, Some(0.5));
    multi_check(&b, e, &TWO);
}

#[test]
fn multi_uv_partition() {
    let (b, e) = multiedge(None, None, Some(0.5), None);
    multi_check(&b, e, &TWO);
}

#[test]
fn multi_unequal_domains() {
    let (b, e) = multiedge(None, None, Some(0.25), Some(0.25));
    multi_check(&b, e, &[[0., 0.25], [0.25, 1.]]);
}

#[test]
fn multi_distinct_partitions() {
    let (b, e) = multiedge(None, None, Some(0.25), Some(0.75));
    multi_check(&b, e, &THREE);
}

#[test]
fn multi_reverse_world() {
    let (mut b, e) = one(&[1., 1.], false, true);
    let w = multi_spline(
        &mut b,
        &[
            vec![10., 10., 4.],
            vec![7.5, 7.5, 2.],
            vec![2.5, 2.5, 0.],
            vec![0., 0., 0.],
        ],
        &[1.; 4],
        2,
        &[-3., 1., 5.],
        &[3, 1, 3],
    );
    replace_ref(&mut b, e.wrapper, e.world, w);
    multi_check(&b, e, &TWO);
}

#[test]
fn multi_reverse_uv() {
    let (mut b, e) = one(&[1., 1.], true, false);
    let id = multi_spline(
        &mut b,
        &[vec![1., 1.], vec![0.75, 0.75], vec![0., 0.]],
        &[1.; 3],
        1,
        &[2., 2.5, 4.],
        &[2, 1, 2],
    );
    let rep = b.add(format!("DEFINITIONAL_REPRESENTATION('',(#{id}),#8)"));
    b.replace_record(e.pc, |_| format!("#{}=PCURVE('',#7,#{rep});", e.pc));
    multi_check(&b, e, &[[0., 0.75], [0.75, 1.]]);
    assert!(b.done().nurbs_pcurve(e.pc, e.edge).unwrap().reversed());
}

#[test]
fn multi_knot_roundtrip() {
    let (b, e) = multiedge(None, None, Some(0.125), Some(0.875));
    multi_check(&b, e, &[[0., 0.125], [0.125, 0.875], [0.875, 1.]]);
}

#[test]
fn multi_reject_collapsed_partition() {
    let (mut b, e) = one(&[1., 1.], false, false);
    refine_edge(&mut b, e, DIAG[0], DIAG[1], Some(1e-14), None);
    assert!(b.done().edge(e.edge).is_err());
}

#[test]
fn multi_support_u() {
    let (b, e) = multiedge(Some(0.5), None, None, None);
    multi_check(&b, e, &TWO);
}

#[test]
fn multi_support_v() {
    let (b, e) = multiedge(None, Some(0.5), None, None);
    multi_check(&b, e, &TWO);
}

#[test]
fn multi_support_crossings() {
    let (b, e) = multiedge(Some(0.25), Some(0.75), None, None);
    multi_check(&b, e, &THREE);
}

#[test]
fn multi_support_coincident_crossings() {
    let (b, e) = multiedge(Some(0.5), Some(0.5), None, None);
    multi_check(&b, e, &TWO);
}

#[test]
fn multi_support_with_edge_breaks() {
    let (b, e) = multiedge(Some(0.5), None, Some(0.25), Some(0.75));
    multi_check(&b, e, &[[0., 0.25], [0.25, 0.5], [0.5, 0.75], [0.75, 1.]]);
}

#[test]
fn multi_rational_crossing() {
    let (mut b, e) = one(&[0.5, 1.], false, false);
    multi_support(&mut b, Some(2. / 3.), None);
    let p = b.done().nurbs_pcurve(e.pc, e.edge).unwrap();
    assert_eq!(p.partitions(), &TWO);
    close(p.jet(0.5, 3).unwrap()[0][0], 20. / 3.);
}

#[test]
fn multi_composed_degree() {
    let (b, e) = multiedge(Some(0.5), Some(0.5), None, None);
    assert_eq!(
        b.done()
            .nurbs_pcurve(e.pc, e.edge)
            .unwrap()
            .composition_degree(),
        4
    );
}

#[test]
fn multi_global_bound() {
    let (b, e) = multiedge(Some(0.25), Some(0.75), Some(0.5), Some(0.25));
    assert!(
        b.done()
            .nurbs_pcurve(e.pc, e.edge)
            .unwrap()
            .position_bound_mm()
            <= 1e-8
    );
}

#[test]
fn multi_partition_endpoint_positions() {
    let (b, e) = multiedge(Some(0.25), Some(0.75), None, None);
    let p = b.done().nurbs_pcurve(e.pc, e.edge).unwrap();
    for &t in &[0., 0.25, 0.75, 1.] {
        let j = p.jet(t, 0).unwrap();
        for (&a, z) in j[0].iter().zip(xyz([t, t])) {
            close(a, z);
        }
    }
}

#[test]
fn multi_original_jet() {
    let (b, e) = multiedge(Some(0.5), None, Some(0.5), Some(0.5));
    let d = b.done();
    let p = d.nurbs_pcurve(e.pc, e.edge).unwrap();
    for t in [0.125, 0.875] {
        for (a, z) in p
            .jet(t, 3)
            .unwrap()
            .iter()
            .zip(d.edge(e.edge).unwrap().jet(t, 3).unwrap())
        {
            for (&x, y) in a.iter().zip(z) {
                close(x, y);
            }
        }
    }
}

#[test]
fn multi_reject_interior_mismatch() {
    let (mut b, e) = one(&[1., 1.], false, false);
    multi_support(&mut b, Some(0.5), None);
    let w = multi_spline(
        &mut b,
        &[
            vec![0., 0., 0.],
            vec![2.5, 2.5, 0.],
            vec![7.5, 7.5, 3.],
            vec![10., 10., 4.],
        ],
        &[1.; 4],
        2,
        &[-3., 1., 5.],
        &[3, 1, 3],
    );
    replace_ref(&mut b, e.wrapper, e.world, w);
    assert!(b.done().edge(e.edge).is_err());
}

#[test]
fn multi_reject_nonmonotone_crossing() {
    let mut b = B::new();
    let e = b.single(
        &[[0., 0.], [0.9, 0.25], [0.2, 0.75], [1., 1.]],
        &[1.; 4],
        false,
        false,
    );
    multi_support(&mut b, Some(0.5), None);
    assert!(b.done().edge(e.edge).is_err());
}

#[test]
fn multi_reject_c0_support() {
    let (mut b, e) = one(&[1., 1.], false, false);
    let a = b.point(&[5., 0., 0.]);
    let z = b.point(&[5., 10., 2.]);
    b.replace_record(7,|_|format!("#7=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#3,#4),(#{a},#{z}),(#5,#6)),.UNSPECIFIED.,.F.,.F.,.F.,(2,1,2),(2,2),(0.,0.5,1.),(0.,1.),.UNSPECIFIED.);"));
    assert!(b.done().edge(e.edge).is_err());
}

#[test]
fn multi_reject_outside_domain() {
    let mut b = B::new();
    let e = b.single(&[[0., 0.], [1.1, 0.5]], &[1.; 2], false, false);
    multi_support(&mut b, Some(0.5), None);
    assert!(b.done().edge(e.edge).is_err());
}

#[test]
fn multi_preserve_single_span() {
    let (b, e) = one(&[0.5, 1.], false, false);
    assert_eq!(
        b.done().nurbs_pcurve(e.pc, e.edge).unwrap().partitions(),
        &[[0., 1.]]
    );
}

#[test]
fn multi_deterministic_partitions() {
    let (b, e) = multiedge(Some(0.25), Some(0.75), Some(0.5), None);
    assert_eq!(
        b.done().nurbs_pcurve(e.pc, e.edge).unwrap(),
        b.done().nurbs_pcurve(e.pc, e.edge).unwrap()
    );
}

#[test]
fn multi_trim_span_count() {
    let (b, id) = multi_face(false, false);
    let d = b.done();
    let f = d.nurbs_face(id).unwrap();
    assert_eq!(f.domain().outer().curves().len(), 8);
    assert_eq!(f.edge_ids(0).unwrap().len(), 4);
}

#[test]
fn multi_trim_arc_edge_mapping() {
    let (b, id) = multi_face(false, false);
    let f = b.done().nurbs_face(id).unwrap();
    let e = f.edge_ids(0).unwrap();
    for i in 0..8 {
        assert_eq!(f.trim_arc_edge(0, i).unwrap(), e[i / 2]);
    }
    assert!(f.trim_arc_edge(0, 8).is_err());
}

#[test]
fn multi_trim_reversal() {
    let (b, id) = multi_face(false, true);
    let f = b.done().nurbs_face(id).unwrap();
    assert_eq!(f.domain().outer().curves().len(), 8);
    assert!(f.normal([0.5, 0.5]).unwrap()[2] < 0.);
}

#[test]
fn multi_trim_original_support() {
    let (b, id) = multi_face(false, false);
    let d = b.done();
    let f = d.nurbs_face(id).unwrap();
    assert_eq!(f.surface(), &d.surface(7).unwrap());
    assert_eq!(
        f.jet([0.25, 0.75], 3).unwrap(),
        d.surface(7).unwrap().jet_ordered(0.25, 0.75, 3).unwrap()
    );
}

#[test]
fn multi_trim_hole() {
    let (b, id) = multi_face(true, false);
    let f = b.done().nurbs_face(id).unwrap();
    assert_eq!(f.classify([0.375, 0.375]).unwrap(), TrimLocation::Outside);
    assert_eq!(f.classify([0.75, 0.75]).unwrap(), TrimLocation::Inside);
}

#[test]
fn multi_trim_boundary_classification() {
    let (b, id) = multi_face(false, false);
    let f = b.done().nurbs_face(id).unwrap();
    assert_eq!(f.classify([0.5, 0.]).unwrap(), TrimLocation::Boundary);
    assert_eq!(f.classify([0.5, 0.5]).unwrap(), TrimLocation::Inside);
}

#[test]
fn multi_trim_arc_derivatives() {
    let (b, id) = multi_face(false, false);
    let f = b.done().nurbs_face(id).unwrap();
    let j = f.trim_arc_boundary_jet(0, 1, 0.5, 3).unwrap();
    close(j[0][0], 7.5);
    close(j[1][0], 5.);
    close(j[2][0], 0.);
}

#[test]
fn multi_analytic_evaluation() {
    let (b, e) = multiedge(Some(0.5), Some(0.5), Some(0.25), Some(0.75));
    let d = b.done();
    let p = d.nurbs_pcurve(e.pc, e.edge).unwrap();
    for i in 0..=32 {
        let t = i as f64 / 32.;
        let j = p.jet(t, 3).unwrap();
        close(j[0][2], 4. * t * t);
        close(j[1][2], 8. * t);
        close(j[2][2], 8.);
        close(j[3][2], 0.);
    }
}
