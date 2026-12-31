use witness_x::{
    intersection::PcurveError, sewing::NativeSewError, solid_fillet::OrthogonalBoxSolid,
};

#[test]
fn all_four_actual_high_degree_rolling_contacts_have_whole_interval_bounds() {
    let source = OrthogonalBoxSolid::new([0.; 3], [40., 30., 20.]).unwrap();
    let edge = source.shell().faces()[5].arcs[0].edge_id;
    let preview = source
        .build_nonlinear_rational_rolling_south_top_envelope(edge, 1., 0.25)
        .unwrap();
    let evidence = preview.certify_high_degree_contacts().unwrap();
    assert_eq!(evidence.len(), 4);
    assert_eq!(
        evidence
            .iter()
            .map(|e| e.edge_id)
            .collect::<std::collections::BTreeSet<_>>(),
        [100101, 100200, 101201, 200201].into_iter().collect()
    );
    for e in evidence {
        eprintln!(
            "actual high-degree edge {} whole lift {:.12e} denominator lower {:.12e}",
            e.edge_id, e.lift_gap_bound_mm, e.denominator_lower_bound
        );
        assert!(e.lift_gap_bound_mm < 1e-7 && e.denominator_lower_bound > 0.);
    }
    // Existing general-purpose global seam admission is unchanged.
    assert!(matches!(
        preview.verify_sewing(),
        Err(NativeSewError::Seam {
            source: PcurveError::UnsupportedDegree,
            ..
        })
    ));
}
