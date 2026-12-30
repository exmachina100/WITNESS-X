use witness_x::{
    brep_boolean::NativeBooleanOperation::{Difference, Union},
    shell_boolean::{
        boolean_shells, boolean_shells_flush, boolean_shells_regularized, ShellBooleanError,
        ShellBooleanOptions, SolidShellDocument,
    },
};
#[path = "fixtures/flush_contact_cases.rs"]
mod flush_contact_cases;
#[allow(dead_code)]
#[path = "fixtures/polygon_contacts.rs"]
mod polygon_contacts;
#[path = "fixtures/shell_solids.rs"]
mod shell_solids;

#[test]
fn original_refusals_and_opt_in_positive_contacts_coexist() {
    let opts = ShellBooleanOptions::default();
    for case in flush_contact_cases::cases() {
        let before = (case.plate.clone(), case.tool.clone());
        for (reversed, (a, b)) in [(&case.plate, &case.tool), (&case.tool, &case.plate)]
            .into_iter()
            .enumerate()
        {
            assert!(boolean_shells(a, b, Union, opts).is_err());
            assert!(boolean_shells_regularized(a, b, Union, opts).is_err());
            let result = boolean_shells_flush(a, b, Union, opts).unwrap();
            let [shell] = result.shells() else {
                panic!("one native closed shell required")
            };
            let m = result.measure();
            let v = (m.volume_mm3 - case.volume).abs();
            let area = (m.area_mm2 - case.area).abs();
            let lift = shell
                .edges()
                .iter()
                .map(|e| e.evidence.lift_gap_bound_mm)
                .fold(0., f64::max);
            println!("{} order{reversed}: volume gap {v:e} area gap {area:e} lift {lift:e} F/E/V {}/{}/{}",case.name,shell.faces().len(),shell.edges().len(),shell.vertex_count());
            assert_eq!((shell.euler_characteristic(), shell.genus()), (2, 0));
            assert!(v < case.volume_tol && area < case.area_tol);
            assert!(lift <= opts.tolerance_mm);
            // Every surviving face retains a valid original source identity.
            for f in shell.faces() {
                let source = result.face_source(0, f.id).unwrap();
                assert!([a, b][source.operand]
                    .faces()
                    .iter()
                    .any(|old| old.id == source.face_id));
            }
        }
        assert_eq!(before, (case.plate, case.tool));
    }
}

#[test]
fn explicit_caller_dispatch_and_revision_identity() {
    use shell_solids::*;
    let o = ShellBooleanOptions::default();
    let cube = boxed(&UNIT, [0.; 3], [1.; 3]);
    let tool = boxed(&UNIT, [0.2, 0.2, 0.], [0.7, 0.8, 1.4]);
    assert!(boolean_shells(&cube, &tool, Difference, o).is_err());
    assert!(boolean_shells_regularized(&cube, &tool, Difference, o).is_err());
    let mut d = SolidShellDocument::new(cube).unwrap();
    let before = d.solid().clone();
    assert!(d.preview(&tool, Difference, o).is_err());
    let p = d.preview_flush(&tool, Difference, o).unwrap();
    let stale = p.clone();
    assert_eq!(d.solid(), &before);
    let edited = p.solid().clone();
    assert!((edited.measure().volume_mm3 - 0.7).abs() < 1e-9);
    d.commit(p).unwrap();
    assert_eq!(d.solid(), &edited);
    assert!(matches!(
        d.commit(stale),
        Err(ShellBooleanError::StaleRevision { .. })
    ));
    d.undo().unwrap();
    assert_eq!(d.solid(), &before);
    d.redo().unwrap();
    assert_eq!(d.solid(), &edited);
}
