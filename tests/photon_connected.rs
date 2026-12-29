#[path = "support/photon_connected.rs"]
mod fixture;
use fixture::fixture;
use witness_x::{network::Edge, photon::preview_connected_panels};

#[test]
fn forty_connected_multi_panel_optical_recovery_cases() {
    for i in 0..40 {
        let (surfaces, seams, edits) = fixture(i);
        let before = surfaces.clone();
        let p = preview_connected_panels(&surfaces, &seams, &edits)
            .unwrap_or_else(|e| panic!("case {i} {e:?}"));
        assert!(p.before_rms > 1e-7);
        assert!(p.after_rms <= p.before_rms * 0.05);
        assert_eq!(p.seams_before, p.seams_after);
        assert_eq!(surfaces, before);
        assert_eq!(p.panels.len(), surfaces.len());
        for (k, result) in p.panels.iter().enumerate() {
            assert!(result.after.rms_chord <= result.before.rms_chord * 0.05);
            let s = &surfaces[k];
            let t = &result.surface;
            assert_eq!(s.axes(), t.axes());
            assert_eq!(s.weights(), t.weights());
            for edge in [Edge::UMin, Edge::UMax, Edge::VMin, Edge::VMax] {
                let [u0, u1] = s.axes().0.domain();
                let [v0, v1] = s.axes().1.domain();
                for j in 0..=10 {
                    let f = j as f64 / 10.;
                    let u = u0 + (u1 - u0) * f;
                    let v = v0 + (v1 - v0) * f;
                    let uv = match edge {
                        Edge::UMin => [u0, v],
                        Edge::UMax => [u1, v],
                        Edge::VMin => [u, v0],
                        Edge::VMax => [u, v1],
                    };
                    let order = edits[k].edit.boundary_order;
                    let a = s.jet_ordered(uv[0], uv[1], order).unwrap();
                    let b = t.jet_ordered(uv[0], uv[1], order).unwrap();
                    assert_eq!(a, b);
                }
            }
            for uv in &edits[k].edit.hardpoints {
                assert_eq!(
                    s.jet_ordered(uv[0], uv[1], 0).unwrap(),
                    t.jet_ordered(uv[0], uv[1], 0).unwrap()
                )
            }
        }
    }
}

#[test]
fn invalid_initial_seam_cannot_be_healed_or_partially_edited() {
    use witness_x::nurbs::Surface;
    let (mut surfaces, seams, edits) = fixture(2);
    let s = &surfaces[1];
    let mut poles = s.poles().to_vec();
    poles[0][2] += 0.01;
    surfaces[1] = Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        poles,
        s.weights().to_vec(),
    )
    .unwrap();
    let before = surfaces.clone();
    assert!(preview_connected_panels(&surfaces, &seams, &edits).is_err());
    assert_eq!(surfaces, before);
}
#[test]
fn connected_panel_refusals_for_insufficient_locks_disconnect_and_duplicate_edges() {
    let (surfaces, seams, mut edits) = fixture(3);
    edits[0].edit.boundary_order = 2;
    assert!(preview_connected_panels(&surfaces, &seams, &edits).is_err());
    let (surfaces, seams, edits) = fixture(3);
    assert!(preview_connected_panels(&surfaces, &seams[..1], &edits).is_err());
    let mut duplicate = seams.clone();
    duplicate.push(seams[0]);
    assert!(preview_connected_panels(&surfaces, &duplicate, &edits).is_err());
}
#[test]
fn connected_profile_refuses_rational_and_wrong_orientation() {
    use witness_x::nurbs::Surface;
    let (mut surfaces, mut seams, edits) = fixture(1);
    seams[0].reverse = !seams[0].reverse;
    assert!(preview_connected_panels(&surfaces, &seams, &edits).is_err());
    let (_, seams, _) = fixture(1);
    let s = &surfaces[0];
    let mut w = s.weights().to_vec();
    w[0] = 0.75;
    surfaces[0] = Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        s.poles().to_vec(),
        w,
    )
    .unwrap();
    assert!(preview_connected_panels(&surfaces, &seams, &edits).is_err());
}
