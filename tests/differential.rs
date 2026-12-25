use witness_x::differential::{analyze, compare, NormalAlignment};
use witness_x::nurbs::{Axis, Surface};
use witness_x::{Error, Jet, Patch};

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-10, "{a} != {b}");
}

fn graph_jet(kx: f64, ky: f64) -> Jet {
    let mut j = [[[0.0; 3]; 4]; 4];
    j[1][0] = [1.0, 0.0, 0.0];
    j[0][1] = [0.0, 1.0, 0.0];
    j[2][0][2] = kx;
    j[0][2][2] = ky;
    j
}

#[test]
fn plane_and_saddle_have_known_principal_curvatures() {
    let p = analyze(&graph_jet(0.0, 0.0)).unwrap();
    assert_eq!(p.normal, [0.0, 0.0, 1.0]);
    close(p.mean, 0.0);
    close(p.gaussian, 0.0);
    let s = analyze(&graph_jet(0.02, -0.01)).unwrap();
    close(s.principal[0], -0.01);
    close(s.principal[1], 0.02);
    close(s.mean, 0.005);
    close(s.gaussian, -0.0002);
}

#[test]
fn skewed_parameterization_preserves_curvature() {
    let a = graph_jet(0.02, -0.01);
    let mut b = a;
    b[1][0] = [2.0, 0.0, 0.0];
    b[0][1] = [3.0, 4.0, 0.0];
    b[2][0][2] = 0.08;
    b[1][1][2] = 0.12;
    b[0][2][2] = 0.02;
    let p = analyze(&a).unwrap();
    let q = analyze(&b).unwrap();
    close(p.principal[0], q.principal[0]);
    close(p.principal[1], q.principal[1]);
    let report = compare(&a, &b, NormalAlignment::Same).unwrap();
    close(report.normal_angle_deg, 0.0);
    close(report.shape_operator_gap, 0.0);
    close(report.curvature_gradient_gap, 0.0);
}

#[test]
fn rational_cylinder_has_exact_geometric_curvature() {
    let u = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let poles = [0.0, 120.0]
        .into_iter()
        .flat_map(|z| [[50.0, 0.0, z], [50.0, 50.0, z], [0.0, 50.0, z]])
        .collect();
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let s = Surface::new(u, v, poles, vec![1.0, w, 1.0, 1.0, w, 1.0]).unwrap();
    for t in [0.0, 0.2, 0.5, 0.8, 1.0] {
        let d = analyze(&s.jet(t, 0.4).unwrap()).unwrap();
        close(d.principal[0], -0.02);
        close(d.principal[1], 0.0);
        close(d.gaussian, 0.0);
        close(d.mean, -0.01);
        close(d.curvature_gradient_norm, 0.0);
    }
}

#[test]
fn seam_diagnostics_detect_curvature_direction_and_third_order_change() {
    let a = graph_jet(0.02, 0.01);
    let b = graph_jet(0.01, 0.02);
    let r = compare(&a, &b, NormalAlignment::Same).unwrap();
    close(r.normal_angle_deg, 0.0);
    close(r.shape_operator_gap, 0.0002_f64.sqrt());
    let mut c = a;
    c[3][0][2] = 0.004;
    let r = compare(&a, &c, NormalAlignment::Same).unwrap();
    close(r.shape_operator_gap, 0.0);
    close(r.curvature_gradient_gap, 0.004);
}

#[test]
fn explicit_reversed_normal_alignment_and_singular_rejection() {
    let a = graph_jet(0.02, -0.01);
    let mut b = a;
    b[0][1] = [0.0, -1.0, 0.0];
    let r = compare(&a, &b, NormalAlignment::Opposite).unwrap();
    close(r.normal_angle_deg, 0.0);
    close(r.shape_operator_gap, 0.0);
    close(
        compare(&a, &b, NormalAlignment::Same)
            .unwrap()
            .normal_angle_deg,
        180.0,
    );
    let mut bad = a;
    bad[0][1] = bad[1][0];
    assert_eq!(analyze(&bad), Err(Error::Singular));
    bad = a;
    bad[3][0][2] = f64::NAN;
    assert_eq!(analyze(&bad), Err(Error::InvalidInput));
}

#[test]
fn curved_panel_seams_match_differential_invariants() {
    let p = witness_x::Panel::new(37.0).unwrap();
    for pair in p.patches().windows(2) {
        for t in [0.0, 0.3, 0.7, 1.0] {
            let a = pair[0].jet(1.0, t).unwrap();
            let b = pair[1].jet(0.0, t).unwrap();
            let r = compare(&a, &b, NormalAlignment::Same).unwrap();
            assert!(r.position_gap_mm < 1e-8);
            assert!(r.normal_angle_deg < 1e-8);
            assert!(r.shape_operator_gap < 1e-10);
            assert!(r.curvature_gradient_gap < 1e-10);
        }
    }
}

#[test]
fn quality_preview_commit_uses_identical_candidate() {
    use witness_x::network::{Edit, Network, NetworkDocument, NetworkError};
    let poles = std::array::from_fn(|v| {
        std::array::from_fn(|u| [100.0 * u as f64 / 3.0, 120.0 * v as f64 / 3.0, 0.0])
    });
    let p = Patch::new(poles, [[1.0; 4]; 4]).unwrap();
    let mut d = NetworkDocument::new(Network::new(vec![p.clone()], vec![]).unwrap()).unwrap();
    let edits = [Edit::Point {
        patch: 0,
        uv: [0.5, 0.5],
        target: [50.0, 60.0, 12.0],
    }];
    let proposal = d.preview_with_quality(&edits, &[1.0; 16], 20.0).unwrap();
    let stale = d.preview_with_quality(&edits, &[1.0; 16], 20.0).unwrap();
    let expected = proposal.candidate().patches.clone();
    assert_eq!(d.network().patches(), std::slice::from_ref(&p));
    d.commit(proposal).unwrap();
    assert_eq!(d.network().patches(), expected);
    assert_eq!(d.commit(stale), Err(NetworkError::StaleProposal));
    d.undo().unwrap();
    assert_eq!(d.network().patches(), &[p]);
}
