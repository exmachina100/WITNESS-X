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
fn reject_multispan_uv() {
    let mut b = B::new();
    let a = b.point(&[0., 0.]);
    let m = b.point(&[0.5, 0.5]);
    let z = b.point(&[1., 1.]);
    let id=b.add(format!("B_SPLINE_CURVE_WITH_KNOTS('',1,(#{a},#{m},#{z}),.UNSPECIFIED.,.F.,.F.,(2,1,2),(0.,0.5,1.),.UNSPECIFIED.)"));
    assert!(b.done().uv_spline(id).is_err());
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
