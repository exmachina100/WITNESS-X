use witness_x::{
    intersection::{validate_paired_pcurves, PcurveError},
    sewing::NativeSewError,
    shell_boolean::measure_shell,
    solid_fillet::OrthogonalBoxSolid,
};
#[test]
fn source_bound_nonlinear_rolling_solid_checks_every_other_native_seam() {
    for (case, lo, hi, r0, lambda) in [
        (0, [0.; 3], [40., 30., 20.], 1., 0.25),
        (1, [5., -4., 2.], [29., 14., 14.], 0.8, 0.2),
    ] {
        let source = OrthogonalBoxSolid::new(lo, hi).unwrap();
        let before = source.shell().clone();
        let edge = before.faces()[5].arcs[0].edge_id;
        let preview = source
            .build_nonlinear_rational_rolling_south_top_envelope(edge, r0, lambda)
            .unwrap();
        let proof = preview.certify_high_degree_contacts().unwrap();
        assert!(matches!(
            preview.verify_sewing(),
            Err(NativeSewError::Seam {
                source: PcurveError::UnsupportedDegree,
                ..
            })
        ));
        let result = preview.clone().into_closed().unwrap();
        let shell = result.shell();
        assert_eq!(source.shell(), &before);
        assert!(result.matches_source(&source));
        assert_eq!(shell.faces().len(), 7);
        assert_eq!(shell.edges().len(), 15);
        assert_eq!(shell.vertex_count(), 10);
        assert_eq!(shell.genus(), 0);
        assert_eq!(shell.euler_characteristic(), 2);
        assert!(!shell.enclosure_verified());
        assert_eq!(
            before
                .edges()
                .iter()
                .filter(|e| shell.edges().iter().any(|n| n.id == e.id))
                .count(),
            7
        );
        for f in before.faces() {
            let o = shell.faces().iter().find(|o| o.id == f.id).unwrap();
            assert_eq!(o.region.surface(), f.region.surface());
            if [4, 5].contains(&f.id) {
                assert_eq!(o, f);
            }
        }
        let mut ordinary = 0;
        for e in shell.edges() {
            if let Some(p) = proof.iter().find(|p| p.edge_id == e.id) {
                assert!(e.evidence.lift_gap_bound_mm >= p.lift_gap_bound_mm);
                assert!(e.evidence.max_sample_gap_mm <= e.evidence.lift_gap_bound_mm);
                assert_eq!(e.evidence.stations, 17);
            } else {
                let [a, b] = e.uses;
                let fa = shell.faces().iter().find(|f| f.id == a.face_id).unwrap();
                let fb = shell.faces().iter().find(|f| f.id == b.face_id).unwrap();
                let (ra, ia) = shell.ring_arc(a.face_id, a.arc_index).unwrap();
                let (rb, ib) = shell.ring_arc(b.face_id, b.arc_index).unwrap();
                let ca = &fa.region.loops()[ra][ia];
                let cb = &fb.region.loops()[rb][ib];
                let rev;
                let cb = if fa.arcs[a.arc_index].vertices == fb.arcs[b.arc_index].vertices {
                    cb
                } else {
                    rev = cb.reversed_bezier().unwrap();
                    &rev
                };
                let check =
                    validate_paired_pcurves(fa.region.surface(), fb.region.surface(), ca, cb, 1e-7)
                        .unwrap();
                assert_eq!(e.evidence, check);
                ordinary += 1;
            }
        }
        assert_eq!(ordinary, 11);
        let m = measure_shell(shell).unwrap();
        let (iv, ia) = if case == 0 {
            (23927.34233330008, 5150.027658713595)
        } else {
            (5169.2156711684975, 1854.1609993511831)
        };
        assert!((m.volume_mm3 - iv).abs() < 1e-6);
        assert!((m.area_mm2 - ia).abs() < 1e-5);
        assert!((m.volume_mm3 - preview.analytic_volume_mm3()).abs() < 1e-6);
        assert!((m.area_mm2 - preview.analytic_area_mm2()).abs() < 1e-5);
        let gap = shell
            .edges()
            .iter()
            .map(|e| e.evidence.lift_gap_bound_mm)
            .fold(0., f64::max);
        assert!(gap <= 1e-7);
        println!(
            "NATIVE_NONLINEAR_CLOSED {case} {:.17} {:.17}",
            m.volume_mm3, m.area_mm2
        );
        eprintln!("actual nonlinear closed {case}: 7F/15E/10V ordinary seams {ordinary}, whole lift {gap:.3e}, signed mass {:.12}/{:.12}",m.volume_mm3,m.area_mm2);
    }
}
