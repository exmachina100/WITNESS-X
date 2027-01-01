use witness_x::{
    differential::offset_health::{
        refit_surface_normal_offset_conforming, ConformingOffsetError, OffsetHealthSpec,
        OffsetHealthState, OffsetRefitError,
    },
    nurbs::{Axis, Surface},
};
fn hairpin() -> Surface {
    hairpin_with(0.99)
}
fn hairpin_with(k: f64) -> Surface {
    // Analytic original polynomial (x,y,z) = (t²,t(1-k*t²),v), -1..1.
    // Injective: x equality gives t'=±t, and y has the same sign as t
    // for nonzero t because k<1. Native cubic Bernstein controls over t.
    let xs = [1., -1. / 3., -1. / 3., 1.];
    let ys = [
        -1. + k,
        -1. + k + (1. - 3. * k) * 2. / 3.,
        1. - k - (1. - 3. * k) * 2. / 3.,
        1. - k,
    ];
    let mut poles = Vec::new();
    for v in [0., 2.] {
        for i in 0..4 {
            poles.push([xs[i], ys[i], v]);
        }
    }
    Surface::new(
        Axis::new(3, vec![-1., -1., -1., -1., 1., 1., 1., 1.]).unwrap(),
        Axis::new(1, vec![0., 0., 2., 2.]).unwrap(),
        poles,
        vec![1.; 8],
    )
    .unwrap()
}

fn health(d: f64) -> OffsetHealthSpec {
    OffsetHealthSpec {
        distance_mm: d,
        uv: None,
        max_boxes: 16_384,
        max_depth: 20,
    }
}
#[test]
fn conforming_refuses_c0_focal_contact_and_invalid_budget() {
    let s = Surface::new(
        Axis::new(1, vec![0., 0., 1., 2., 2.]).unwrap(),
        Axis::new(1, vec![0., 0., 1., 1.]).unwrap(),
        vec![
            [0., 0., 0.],
            [1., 0., 0.],
            [2., 0., 1.],
            [0., 1., 0.],
            [1., 1., 0.],
            [2., 1., 1.],
        ],
        vec![1.; 6],
    )
    .unwrap();
    assert!(matches!(
        refit_surface_normal_offset_conforming(&s, health(0.1), 0.01),
        Err(ConformingOffsetError::Refit(
            OffsetRefitError::DiscontinuousNormal
        ))
    ));
    assert!(matches!(
        refit_surface_normal_offset_conforming(&s, health(0.1), f64::NAN),
        Err(ConformingOffsetError::Refit(OffsetRefitError::InvalidSpec))
    ));
    assert!(refit_surface_normal_offset_conforming(
        &s,
        OffsetHealthSpec {
            max_boxes: 16385,
            ..health(0.1)
        },
        0.01
    )
    .is_err());
    let h = hairpin();
    assert!(matches!(
        refit_surface_normal_offset_conforming(&h, health(0.5), 0.01),
        Err(ConformingOffsetError::Refit(OffsetRefitError::LocalHealth(
            OffsetHealthState::WitnessRejected
        )))
    ));
    let a = 31. / 32.;
    let d = (1. - 0.99 * a * a) * f64::hypot(2. * a, 1. - 3. * 0.99 * a * a) / 2.;
    let refused = refit_surface_normal_offset_conforming(&h, health(d), 0.01);
    if let Err(ref e) = refused {
        eprintln!("known nonlocal contact refused: {e:?}");
    }
    assert!(refused.is_err());
}

#[test]
fn cubic_g1_preserves_original_refusals_and_own_additional_budget() {
    use witness_x::differential::offset_health::refit_surface_normal_offset_g1;
    let s = Surface::new(
        Axis::new(1, vec![0., 0., 1., 2., 2.]).unwrap(),
        Axis::new(1, vec![0., 0., 1., 1.]).unwrap(),
        vec![
            [0., 0., 0.],
            [1., 0., 0.],
            [2., 0., 1.],
            [0., 1., 0.],
            [1., 1., 0.],
            [2., 1., 1.],
        ],
        vec![1.; 6],
    )
    .unwrap();
    assert!(matches!(
        refit_surface_normal_offset_g1(&s, health(0.1), 0.01),
        Err(ConformingOffsetError::Refit(
            OffsetRefitError::DiscontinuousNormal
        ))
    ));
    assert!(matches!(
        refit_surface_normal_offset_g1(&s, health(0.1), f64::NAN),
        Err(ConformingOffsetError::Refit(OffsetRefitError::InvalidSpec))
    ));
    let h = hairpin();
    assert!(matches!(
        refit_surface_normal_offset_g1(&h, health(0.5), 0.01),
        Err(ConformingOffsetError::Refit(OffsetRefitError::LocalHealth(
            OffsetHealthState::WitnessRejected
        )))
    ));
    let a = 31. / 32.;
    let d = (1. - 0.99 * a * a) * f64::hypot(2. * a, 1. - 3. * 0.99 * a * a) / 2.;
    assert!(matches!(
        refit_surface_normal_offset_g1(&h, health(d), 0.01),
        Err(ConformingOffsetError::TrueFieldProjectionUnresolved)
    ));
    let axis = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let plane = Surface::new(
        axis.clone(),
        axis,
        vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [1., 1., 0.]],
        vec![1.; 4],
    )
    .unwrap();
    let old = refit_surface_normal_offset_conforming(&plane, health(0.1), 0.01).unwrap();
    let bounded = OffsetHealthSpec {
        max_boxes: old.checked_boxes,
        ..health(0.1)
    };
    assert!(refit_surface_normal_offset_conforming(&plane, bounded, 0.01).is_ok());
    assert!(matches!(
        refit_surface_normal_offset_g1(&plane, bounded, 0.01),
        Err(ConformingOffsetError::BudgetExhausted)
    ));
}
