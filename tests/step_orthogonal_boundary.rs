use witness_x::orthogonal::{BooleanOp, Box3, OrthogonalSolid, PointLocation};
use witness_x::step::{export_orthogonal, StepFile};
type Quad = [[f64; 3]; 4];
fn b(a: [f64; 3], z: [f64; 3]) -> OrthogonalSolid {
    OrthogonalSolid::from_boxes(&[Box3::new(a, z).unwrap()]).unwrap()
}
fn cube() -> OrthogonalSolid {
    b([0.; 3], [4.; 3])
}
fn lshape() -> OrthogonalSolid {
    b([0.; 3], [4., 2., 2.])
        .boolean(&b([0., 2., 0.], [2., 4., 2.]), BooleanOp::Union)
        .unwrap()
}
fn hole() -> OrthogonalSolid {
    cube()
        .boolean(&b([1., 1., -1.], [3., 3., 5.]), BooleanOp::Difference)
        .unwrap()
}
fn cavity() -> OrthogonalSolid {
    cube()
        .boolean(&b([1.; 3], [3.; 3]), BooleanOp::Difference)
        .unwrap()
}
fn quads(s: &OrthogonalSolid) -> Vec<Quad> {
    s.faces().iter().map(|f| *f.vertices()).collect()
}
fn reconstruct(s: &OrthogonalSolid) -> OrthogonalSolid {
    OrthogonalSolid::from_oriented_rectangles(&quads(s)).unwrap()
}
fn bad(mut edit: impl FnMut(&mut Vec<Quad>)) {
    let mut q = quads(&cube());
    edit(&mut q);
    assert!(OrthogonalSolid::from_oriented_rectangles(&q).is_err());
}
fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-8, "{a} != {b}");
}
fn exchange(s: &OrthogonalSolid) -> OrthogonalSolid {
    let t = export_orthogonal(s).unwrap();
    let f = StepFile::parse(&t).unwrap();
    let ids = f.solid_ids();
    assert_eq!(ids.len(), 1);
    f.solid(ids[0]).unwrap()
}
fn mutate(s: &OrthogonalSolid, edit: impl FnOnce(&mut String)) -> StepFile {
    let mut t = export_orthogonal(s).unwrap();
    edit(&mut t);
    StepFile::parse(&t).unwrap()
}
fn bad_step(s: &OrthogonalSolid, edit: impl FnOnce(&mut String)) {
    let f = mutate(s, edit);
    assert!(f.solid(f.solid_ids()[0]).is_err());
}
#[test]
fn rectangle_cube() {
    assert_eq!(reconstruct(&cube()), cube());
}

#[test]
fn rectangle_translated() {
    let s = b([-5., 10., 100.], [-1., 13., 102.]);
    assert_eq!(reconstruct(&s), s);
}

#[test]
fn reject_nonfinite() {
    bad(|q| q[0][0][0] = f64::NAN);
}

#[test]
fn reject_degenerate() {
    bad(|q| q[0][1] = q[0][0]);
}

#[test]
fn reject_diagonal() {
    bad(|q| q[0].swap(1, 2));
}

#[test]
fn reject_nonplanar() {
    bad(|q| q[0][0][0] += 0.1);
}

#[test]
fn reject_excessive_grid() {
    let q: Vec<_> = (0..100)
        .flat_map(|i| quads(&b([3. * i as f64, 0., 0.], [3. * i as f64 + 1., 1., 1.])))
        .collect();
    assert!(OrthogonalSolid::from_oriented_rectangles(&q).is_err());
}

#[test]
fn signed_coverage_order_independent() {
    let s = lshape();
    let mut q = quads(&s);
    q.reverse();
    assert_eq!(
        OrthogonalSolid::from_oriented_rectangles(&q)
            .unwrap()
            .compact()
            .unwrap(),
        s.compact().unwrap()
    );
}

#[test]
fn reject_duplicate_tile() {
    bad(|q| q.push(q[0]));
}

#[test]
fn concave_sweep_classification() {
    let s = reconstruct(&lshape());
    assert_eq!(s.classify([3., 3., 1.]).unwrap(), PointLocation::Outside);
    assert_eq!(s.classify([1., 3., 1.]).unwrap(), PointLocation::Inside);
}

#[test]
fn reject_missing_exit() {
    bad(|q| {
        q.remove(1);
    });
}

#[test]
fn reject_inward_shell() {
    bad(|q| q.iter_mut().for_each(|f| f.reverse()));
}

#[test]
fn reject_single_reversed_face() {
    bad(|q| q[0].reverse());
}

#[test]
fn reject_missing_transverse_face() {
    bad(|q| {
        q.remove(4);
    });
}

#[test]
fn reject_pinched_vertex() {
    let mut q = quads(&cube());
    q.extend(quads(&b([4.; 3], [5.; 3])));
    assert!(OrthogonalSolid::from_oriented_rectangles(&q).is_err());
}

#[test]
fn concave_volume() {
    close(reconstruct(&lshape()).volume_mm3(), 24.);
}

#[test]
fn through_hole_genus() {
    let s = reconstruct(&hole());
    assert_eq!(s.topology().unwrap().shells[0].genus, 1);
}

#[test]
fn native_cavity() {
    let s = reconstruct(&cavity());
    assert_eq!(s.shell_count(), 2);
    close(s.volume_mm3(), 56.);
}

#[test]
fn native_disconnected() {
    let mut q = quads(&cube());
    q.extend(quads(&b([5.; 3], [6.; 3])));
    assert_eq!(
        OrthogonalSolid::from_oriented_rectangles(&q)
            .unwrap()
            .body_count(),
        2
    );
}

#[test]
fn compact_invariance() {
    let s = hole();
    assert_eq!(reconstruct(&s).compact().unwrap(), s.compact().unwrap());
}

#[test]
fn step_original_shell_ids() {
    let f = StepFile::parse(&export_orthogonal(&lshape()).unwrap()).unwrap();
    let id = f.shell_ids()[0];
    assert_eq!(f.shell(id).unwrap().id(), id);
}

#[test]
fn step_concave() {
    assert_eq!(
        exchange(&lshape()).compact().unwrap(),
        lshape().compact().unwrap()
    );
}

#[test]
fn step_reject_curved_support() {
    bad_step(&cube(), |t| {
        *t = t.replace("=PLANE(", "=CYLINDRICAL_SURFACE(")
    });
}

#[test]
fn step_reject_missing_face() {
    bad_step(&cube(), |t| {
        let l = t
            .lines()
            .find(|l| l.contains("=CLOSED_SHELL("))
            .unwrap()
            .to_owned();
        let a = l.split("('',(").nth(1).unwrap().split(',').next().unwrap();
        *t = t.replace(&l, &l.replace(&format!("{a},"), ""));
    });
}

#[test]
fn step_reject_duplicate_face() {
    bad_step(&cube(), |t| {
        let l = t
            .lines()
            .find(|l| l.contains("=CLOSED_SHELL("))
            .unwrap()
            .to_owned();
        let a = l.split("('',(").nth(1).unwrap().split(',').next().unwrap();
        *t = t.replace(&l, &l.replace(a, &format!("{a},{a}")));
    });
}

#[test]
fn step_edge_identity() {
    let f = StepFile::parse(&export_orthogonal(&cube()).unwrap()).unwrap();
    let s = f.shell(f.shell_ids()[0]).unwrap();
    assert_eq!((s.vertex_count(), s.edge_count()), (8, 12));
}

#[test]
fn step_inward_outer() {
    bad_step(&cube(), |t| {
        *t = t
            .lines()
            .map(|l| {
                if l.contains("=FACE_OUTER_BOUND(") || l.contains("=ADVANCED_FACE(") {
                    l.replace(".T.);", ".F.);")
                } else {
                    l.to_owned()
                }
            })
            .collect::<Vec<_>>()
            .join("\n")
    });
}

#[test]
fn step_void_entity() {
    let t = export_orthogonal(&cavity()).unwrap();
    assert!(t.contains("=BREP_WITH_VOIDS("));
    assert_eq!(exchange(&cavity()).shell_count(), 2);
}

#[test]
fn step_void_orientation() {
    let t = export_orthogonal(&cavity()).unwrap();
    assert!(t
        .lines()
        .any(|l| l.contains("=ORIENTED_CLOSED_SHELL(") && l.ends_with(".F.);")));
}

#[test]
fn step_reject_void_orientation() {
    bad_step(&cavity(), |t| {
        *t = t
            .lines()
            .map(|l| {
                if l.contains("=ORIENTED_CLOSED_SHELL(") {
                    l.replace(".F.);", ".T.);")
                } else {
                    l.to_owned()
                }
            })
            .collect::<Vec<_>>()
            .join("\n")
    });
}

#[test]
fn step_reject_duplicate_void() {
    bad_step(&cavity(), |t| {
        let l = t
            .lines()
            .find(|l| l.contains("=BREP_WITH_VOIDS("))
            .unwrap()
            .to_owned();
        let a = l.rsplit('(').next().unwrap().split(')').next().unwrap();
        *t = t.replace(&l, &l.replace(&format!("({a})"), &format!("({a},{a})")));
    });
}

#[test]
fn step_reject_disconnected_material() {
    let s = cube()
        .boolean(&b([5.; 3], [6.; 3]), BooleanOp::Union)
        .unwrap();
    assert!(export_orthogonal(&s).is_err());
}

#[test]
fn step_through_hole() {
    let s = exchange(&hole());
    assert_eq!(s.topology().unwrap().shells[0].genus, 1);
    close(s.volume_mm3(), 48.);
}

#[test]
fn step_deterministic() {
    let s = lshape();
    let a = export_orthogonal(&s).unwrap();
    assert_eq!(a, export_orthogonal(&s).unwrap());
    assert_eq!(a, export_orthogonal(&exchange(&s)).unwrap());
}

#[test]
fn step_cavity_flux() {
    let s = exchange(&cavity());
    let t = s.topology().unwrap();
    assert_eq!(
        t.shells.iter().filter(|s| s.signed_volume_mm3 < 0.).count(),
        1
    );
}

#[test]
fn step_canonical_cut_removal() {
    let s = hole().compact().unwrap();
    assert_eq!(exchange(&s), s);
}

#[test]
fn analytic_cavity_volume() {
    close(exchange(&cavity()).volume_mm3(), 56.);
}

#[test]
fn analytic_cavity_area() {
    close(exchange(&cavity()).area_mm2(), 120.);
}

#[test]
fn boolean_after_exchange() {
    let s = exchange(&lshape());
    let c = b([0., 0., 0.], [1., 1., 2.]);
    let result = s.boolean(&c, BooleanOp::Difference).unwrap();
    close(exchange(&result).volume_mm3(), 22.);
}

#[test]
fn step_void_classification() {
    let s = exchange(&cavity());
    assert_eq!(s.classify([2.; 3]).unwrap(), PointLocation::Outside);
    assert_eq!(s.classify([1.; 3]).unwrap(), PointLocation::Boundary);
    assert_eq!(s.classify([0.5; 3]).unwrap(), PointLocation::Inside);
}
