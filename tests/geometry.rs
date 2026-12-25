use witness_x::{Document, Error, Panel, Patch};

#[test]
fn rational_surface_derivatives() {
    let poles = std::array::from_fn(|v| {
        std::array::from_fn(|u| [u as f64 / 3.0, v as f64 / 3.0, 0.0])
    });
    let weights = std::array::from_fn(|_| std::array::from_fn(|u| (u + 1) as f64));
    let patch = Patch::new(poles, weights).unwrap();
    let jet = patch.jet(0.5, 0.4).unwrap();
    for (order, expected) in [0.6, 0.88, -0.512, 1.8432].into_iter().enumerate() {
        assert!((jet[order][0][0] - expected).abs() < 1e-10);
    }
    assert!((jet[0][0][1] - 0.4).abs() < 1e-12);
    assert!((jet[0][1][1] - 1.0).abs() < 1e-12);
    assert_eq!(patch.jet(-0.1, 0.0), Err(Error::InvalidInput));
    assert_eq!(patch.jet(f64::NAN, 0.0), Err(Error::InvalidInput));
    assert!(Patch::new(poles, [[0.0; 4]; 4]).is_err());
}

#[test]
fn living_panel_preserves_seams_and_perimeter() {
    for delta in [-60.0, -23.5, 0.0, 37.0, 60.0] {
        let panel = Panel::new(delta).unwrap();
        let report = panel.validate().unwrap();
        assert!(report.seam_position_mm <= 1e-8);
        assert!(report.seam_derivative <= 1e-7);
        assert!(report.perimeter_mm <= 1e-8);
        assert!(report.crown_error_mm <= 1e-8);
        assert!(report.min_normal_magnitude > 100_000.0);
    }
    let base = Panel::new(0.0).unwrap();
    let changed = Panel::new(37.0).unwrap();
    for (a, b) in base.patches().iter().zip(changed.patches()) {
        assert!(b.jet(0.5, 0.5).unwrap()[0][0][2] > a.jet(0.5, 0.5).unwrap()[0][0][2]);
    }
}

#[test]
fn preview_commit_and_failure_are_transactional() {
    let mut doc = Document::new().unwrap();
    let candidate = doc.preview_crown(37.0).unwrap();
    let stale = doc.preview_crown(23.0).unwrap();
    assert_eq!(doc.revision(), 0);
    assert_eq!(doc.panel().delta_mm(), 0.0);
    assert_eq!(candidate.panel().delta_mm(), 37.0);
    doc.commit(candidate).unwrap();
    assert_eq!(doc.revision(), 1);
    assert_eq!(doc.commit(stale), Err(Error::StaleProposal));
    let other = Document::new().unwrap();
    assert_eq!(
        doc.commit(other.preview_crown(10.0).unwrap()),
        Err(Error::StaleProposal)
    );
    assert!(doc.preview_crown(f64::INFINITY).is_err());
    assert!(doc.preview_crown(61.0).is_err());
    assert_eq!(doc.panel().delta_mm(), 37.0);
}
