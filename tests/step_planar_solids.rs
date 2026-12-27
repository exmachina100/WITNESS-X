use witness_x::orthogonal::{BooleanOp, Box3, OrthogonalSolid, PointLocation};
use witness_x::step::{export_box, StepFile};
use witness_x::trim::TrimLocation;
const BASE:&str="#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));#2=GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));#3=CARTESIAN_POINT('',(0.,0.,0.));#4=AXIS2_PLACEMENT_3D('',#3,$,$);#5=PLANE('',#4);#6=DIRECTION('',(1.,0.,0.));#7=VECTOR('',#6,1.);#8=LINE('',#3,#7);#9=CARTESIAN_POINT('',(4.,0.,0.));#10=VERTEX_POINT('',#3);#11=VERTEX_POINT('',#9);#12=EDGE_CURVE('',#10,#11,#8,.T.);";
const PC:&str="#20=CARTESIAN_POINT('',(0.,0.));#21=DIRECTION('',(1.,0.));#22=VECTOR('',#21,2.);#23=LINE('',#20,#22);#24=(GEOMETRIC_REPRESENTATION_CONTEXT(2) REPRESENTATION_CONTEXT('',''));#25=DEFINITIONAL_REPRESENTATION('',(#23),#24);#26=PCURVE('',#5,#25);";
fn parse(data: &str) -> StepFile {
    StepFile::parse(&format!("ISO-10303-21;HEADER;FILE_DESCRIPTION(('test'),'2;1');FILE_NAME('fixture','',(''),(''),'WX','WX','');FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;{data}ENDSEC;END-ISO-10303-21;")).unwrap()
}
fn f(data: &str) -> StepFile {
    parse(&format!("{BASE}{data}"))
}
fn close(x: f64, y: f64) {
    assert!((x - y).abs() <= 1e-8, "{x} != {y}");
}
#[test]
fn planar_inverse() {
    assert_eq!(
        f("")
            .analytic_surface(5)
            .unwrap()
            .plane_uv([2., 3., 0.])
            .unwrap(),
        [2., 3.]
    );
}
#[test]
fn reject_off_plane() {
    assert!(f("")
        .analytic_surface(5)
        .unwrap()
        .plane_uv([2., 3., 0.01])
        .is_err());
}
#[test]
fn projected_line_edge() {
    let d = f("");
    let p = d.planar_edge(5, 12).unwrap();
    assert_eq!(p.jet(0.5, 1).unwrap()[0], [2., 0.]);
    assert_eq!(p.jet(0.5, 1).unwrap()[1], [4., 0.]);
}
#[test]
fn explicit_pcurve() {
    let d = f(PC);
    let p = d.planar_pcurve(26, 12).unwrap();
    assert_eq!(p.jet(0.5, 3).unwrap()[0], [2., 0.]);
    assert_eq!(p.jet(0.5, 3).unwrap()[2], [0.; 2]);
}
#[test]
fn pcurve_context_dimension() {
    assert!(f(&PC.replace("CONTEXT(2)", "CONTEXT(3)"))
        .planar_pcurve(26, 12)
        .is_err());
}
#[test]
fn pcurve_native_parameters() {
    assert_eq!(f(PC).planar_pcurve(26, 12).unwrap().parameters(), [0., 2.]);
}
#[test]
fn pcurve_surface_identity() {
    let d = f(PC);
    let p = d.planar_pcurve(26, 12).unwrap();
    assert_eq!(p.surface_id(), 5);
    assert_eq!(p.edge_id(), 12);
    assert_eq!(p.pcurve_id(), Some(26));
}
#[test]
fn surface_curve_wrapper() {
    let d = f(&format!(
        "{PC}#27=SURFACE_CURVE('',#8,(#26),.CURVE_3D.);#28=EDGE_CURVE('',#10,#11,#27,.T.);"
    ));
    assert_eq!(d.edge(28).unwrap().curve_id(), 27);
    assert_eq!(d.planar_edge(5, 28).unwrap().pcurve_id(), Some(26));
}
#[test]
fn reversed_pcurve() {
    let d = f(&PC.replace("('',(1.,0.))", "('',(-1.,0.))"));
    let p = d.planar_pcurve(26, 12).unwrap();
    assert_eq!(p.parameters(), [0., -2.]);
    assert_eq!(p.jet(0.75, 1).unwrap()[1], [4., 0.]);
}
#[test]
fn reject_inconsistent_pcurve() {
    assert!(f(&PC.replace("(0.,0.)", "(0.,1.)"))
        .planar_pcurve(26, 12)
        .is_err());
    let d = f(&format!(
        "{PC}#27=SURFACE_CURVE('',#8,(#26),.PCURVE_S1.);#28=EDGE_CURVE('',#10,#11,#27,.T.);"
    ));
    assert!(d.edge(28).is_err());
}

// Deterministic planar fixture builder. All vertices remain distinct by ID.
struct B {
    data: String,
    id: u64,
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
    fn vertex(&mut self, p: [f64; 2]) -> (u64, u64) {
        let c = self.add(format!(
            "CARTESIAN_POINT('',({:.17E},{:.17E},0.))",
            p[0], p[1]
        ));
        let v = self.add(format!("VERTEX_POINT('',#{c})"));
        (c, v)
    }
    fn bound(&mut self, p: &[[f64; 2]], outer: bool, forward: bool) -> u64 {
        let vs: Vec<_> = p.iter().map(|&q| self.vertex(q)).collect();
        let mut es = Vec::new();
        for i in 0..p.len() {
            let j = (i + 1) % p.len();
            let dx = p[j][0] - p[i][0];
            let dy = p[j][1] - p[i][1];
            let d = self.add(format!("DIRECTION('',({dx:.17E},{dy:.17E},0.))"));
            let v = self.add(format!("VECTOR('',#{d},1.)"));
            let l = self.add(format!("LINE('',#{},#{v})", vs[i].0));
            let e = self.add(format!("EDGE_CURVE('',#{},#{},#{l},.T.)", vs[i].1, vs[j].1));
            let o = self.add(format!("ORIENTED_EDGE('',*,*,#{e},.T.)"));
            es.push(format!("#{o}"));
        }
        let l = self.add(format!("EDGE_LOOP('',({}))", es.join(",")));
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
    fn face(&mut self, bounds: &[u64], sense: bool) -> u64 {
        self.add(format!(
            "ADVANCED_FACE('',({}),#5,.{}.)",
            bounds
                .iter()
                .map(|id| format!("#{id}"))
                .collect::<Vec<_>>()
                .join(","),
            if sense { "T" } else { "F" }
        ))
    }
    fn done(&self) -> StepFile {
        parse(&self.data)
    }
}
const RECT: [[f64; 2]; 4] = [[0., 0.], [4., 0.], [4., 4.], [0., 4.]];
const HOLE: [[f64; 2]; 4] = [[1., 1.], [1., 2.], [2., 2.], [2., 1.]];
fn face(hole: bool) -> (StepFile, u64) {
    let mut b = B::new();
    let o = b.bound(&RECT, true, true);
    let mut v = vec![o];
    if hole {
        v.push(b.bound(&HOLE, false, true));
    }
    let id = b.face(&v, true);
    (b.done(), id)
}
#[test]
fn outer_bound() {
    let (d, i) = face(false);
    let f = d.advanced_face(i).unwrap();
    assert_eq!(f.bound_ids().len(), 1);
    assert_eq!(f.surface_id(), 5);
}
#[test]
fn face_hole() {
    let (d, i) = face(true);
    let f = d.advanced_face(i).unwrap();
    assert_eq!(f.domain().holes().len(), 1);
    close(f.area_mm2(), 15.);
}
#[test]
fn bound_orientation() {
    let mut b = B::new();
    let mut p = RECT;
    p.reverse();
    let o = b.bound(&p, true, false);
    let id = b.face(&[o], true);
    assert!(b.done().advanced_face(id).is_ok());
}
#[test]
fn face_same_sense() {
    let mut b = B::new();
    let mut p = RECT;
    p.reverse();
    let o = b.bound(&p, true, true);
    let id = b.face(&[o], false);
    assert_eq!(b.done().advanced_face(id).unwrap().normal(), [0., 0., -1.]);
}
#[test]
fn reject_wrong_winding() {
    let mut b = B::new();
    let o = b.bound(&RECT, true, false);
    let id = b.face(&[o], true);
    assert!(b.done().advanced_face(id).is_err());
}
#[test]
fn reject_crossing_loop() {
    let mut b = B::new();
    let o = b.bound(&[[0., 0.], [4., 4.], [0., 4.], [4., 0.]], true, true);
    let id = b.face(&[o], true);
    assert!(b.done().advanced_face(id).is_err());
}
#[test]
fn reject_external_hole() {
    let mut b = B::new();
    let o = b.bound(&RECT, true, true);
    let h = b.bound(&HOLE.map(|p| [p[0] + 5., p[1]]), false, true);
    let id = b.face(&[o, h], true);
    assert!(b.done().advanced_face(id).is_err());
}
#[test]
fn trimmed_classification() {
    let (d, i) = face(true);
    let f = d.advanced_face(i).unwrap();
    assert_eq!(f.classify([3., 3.]).unwrap(), TrimLocation::Inside);
    assert_eq!(f.classify([1.5, 1.5]).unwrap(), TrimLocation::Outside);
    assert_eq!(f.classify([1., 1.5]).unwrap(), TrimLocation::Boundary);
}
#[test]
fn trimmed_ordered_jets() {
    let (d, i) = face(true);
    let f = d.advanced_face(i).unwrap();
    assert_eq!(f.jet([3., 3.], 3).unwrap()[0][0], [3., 3., 0.]);
    assert!(f.jet([1.5, 1.5], 0).is_err());
    assert!(f.jet([3., 3.], 4).is_err());
}
#[test]
fn face_area_normal() {
    let (d, i) = face(false);
    let f = d.advanced_face(i).unwrap();
    assert_eq!(f.normal(), [0., 0., 1.]);
    close(f.area_mm2(), 16.);
}

fn solid() -> OrthogonalSolid {
    OrthogonalSolid::from_boxes(&[Box3::new([0., 0., 0.], [2., 3., 4.]).unwrap()]).unwrap()
}
fn box_data() -> String {
    export_box(&solid()).unwrap()
}
fn imported() -> (StepFile, u64) {
    let d = StepFile::parse(&box_data()).unwrap();
    let id = d.solid_ids()[0];
    (d, id)
}
fn shell_data(edit: impl FnOnce(&mut String)) -> StepFile {
    let mut t = box_data();
    edit(&mut t);
    StepFile::parse(&t).unwrap()
}
fn shell_line(t: &str) -> &str {
    t.lines().find(|l| l.contains("=CLOSED_SHELL(")).unwrap()
}
fn first_face(t: &str) -> String {
    shell_line(t)
        .split("('',(")
        .nth(1)
        .unwrap()
        .split([',', ')'])
        .next()
        .unwrap()
        .into()
}
#[test]
fn open_shell_identity() {
    let d = shell_data(|t| *t = t.replace("=CLOSED_SHELL(", "=OPEN_SHELL("));
    let id = d.shell_ids()[0];
    let s = d.shell(id).unwrap();
    assert!(!s.is_closed());
    assert_eq!(s.id(), id);
}
#[test]
fn paired_closed_shell() {
    let (d, _) = imported();
    let s = d.shell(d.shell_ids()[0]).unwrap();
    assert!(s.is_closed());
    assert_eq!(s.edge_count(), 12);
    assert_eq!(s.vertex_count(), 8);
    assert_eq!(s.faces().len(), 6);
}
#[test]
fn opposite_edge_directions() {
    let d = shell_data(|t| {
        let l = t
            .lines()
            .find(|l| l.contains("=ORIENTED_EDGE("))
            .unwrap()
            .to_owned();
        let new = if l.ends_with(".T.);") {
            l.replace(".T.);", ".F.);")
        } else {
            l.replace(".F.);", ".T.);")
        };
        *t = t.replace(&l, &new)
    });
    assert!(d.shell(d.shell_ids()[0]).is_err());
}
#[test]
fn missing_closed_face() {
    let d = shell_data(|t| {
        let l = shell_line(t).to_owned();
        let a = first_face(t);
        *t = t.replace(&l, &l.replace(&format!("{a},"), ""));
    });
    assert!(d.shell(d.shell_ids()[0]).is_err());
}
#[test]
fn duplicate_face_ids() {
    let d = shell_data(|t| {
        let l = shell_line(t).to_owned();
        let a = first_face(t);
        *t = t.replace(&l, &l.replace(&a, &format!("{a},{a}")));
    });
    assert!(d.shell(d.shell_ids()[0]).is_err());
}
#[test]
fn disconnected_shell_rejection() {
    let mut b = B::new();
    let o = b.bound(&RECT, true, true);
    let a = b.face(&[o], true);
    let o = b.bound(&RECT.map(|p| [p[0] + 10., p[1]]), true, true);
    let c = b.face(&[o], true);
    let id = b.add(format!("OPEN_SHELL('',(#{a},#{c}))"));
    assert!(b.done().shell(id).is_err());
}
#[test]
fn box_topology_and_volume() {
    let (d, id) = imported();
    let s = d.solid(id).unwrap();
    assert_eq!(s.volume_mm3(), 24.);
    assert_eq!(s.area_mm2(), 52.);
    assert_eq!(s.classify([1., 1., 1.]).unwrap(), PointLocation::Inside);
}
#[test]
fn solid_exact_native_roundtrip() {
    let (d, id) = imported();
    assert_eq!(d.solid(id).unwrap(), solid());
    assert_eq!(export_box(&d.solid(id).unwrap()).unwrap(), box_data());
}
#[test]
fn reject_nonbox_and_open_solid() {
    let a = solid();
    let b =
        OrthogonalSolid::from_boxes(&[Box3::new([1., 1., -1.], [3., 2., 5.]).unwrap()]).unwrap();
    assert!(export_box(&a.boolean(&b, BooleanOp::Difference).unwrap()).is_err());
    let d = shell_data(|t| *t = t.replace("=CLOSED_SHELL(", "=OPEN_SHELL("));
    assert!(d.solid(d.solid_ids()[0]).is_err());
}
#[test]
fn deterministic_export_and_original_ids() {
    let t = box_data();
    assert_eq!(t, box_data());
    let (d, id) = imported();
    let shell = d.shell(d.shell_ids()[0]).unwrap();
    assert_eq!(
        shell
            .faces()
            .iter()
            .map(|f| f.id())
            .collect::<std::collections::BTreeSet<_>>()
            .len(),
        6
    );
    assert_eq!(d.solid(id).unwrap(), solid());
}
