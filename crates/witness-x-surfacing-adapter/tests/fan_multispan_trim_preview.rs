use witness_x::differential::{compare_ordered, NormalAlignment};
use witness_x_surfacing_adapter::{
    fill_surface, fill_surface_json, Continuity, FillRequest, FillResponse, GridSide, NeighborData,
    OutputLocation,
};
const FIXTURE: &str = include_str!("fixtures/fan_multispan_trim_request.json");
#[test]
fn real_multispan_trim_fan_native_and_json() {
    let req: FillRequest = serde_json::from_str(FIXTURE).unwrap();
    let saved = req.clone();
    let r = fill_surface(&req).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(req, saved);
    let value: FillResponse = serde_json::from_str(&fill_surface_json(FIXTURE)).unwrap();
    assert_eq!(
        value,
        FillResponse::Success {
            result: Box::new(r.clone())
        }
    );
    assert_eq!(r.base_revision, req.base_revision);
    assert_eq!(r.patches.len(), 4);
    assert_eq!(r.boundaries[0].requested_continuity, Continuity::G2);
    let b = &r.boundaries[0];
    assert_eq!(
        b.neighbor_face_id.as_deref(),
        Some("actual-c2-multispan-face")
    );
    assert_eq!(b.fan_trim_halves.len(), 2);
    assert_eq!(b.segments.len(), 2);
    assert!(!b.used_auxiliary_jet_strip);
    assert!(
        b.max_neighbor_gap_mm.unwrap() < 1e-8
            && b.max_neighbor_shape_operator_gap.unwrap() < 1e-7
            && b.max_neighbor_normal_angle_deg.unwrap() < 0.1
    );
    assert_eq!(
        r.boundaries[3].neighbor_face_id.as_deref(),
        Some("immutable-native-left")
    );
    assert!(
        r.boundaries[3].max_neighbor_gap_mm.unwrap() < 1e-8
            && r.boundaries[3].max_neighbor_shape_operator_gap.is_none()
    );
    assert!(r
        .fan_joins
        .iter()
        .all(|s| s.requested_order == 0 && s.max_gap_mm < 1e-8));
    let NeighborData::Trimmed { surface, .. } = req.boundaries[0].neighbor.as_ref().unwrap() else {
        panic!("fixture")
    };
    let source = surface.native().unwrap();
    for (i, h) in b.fan_trim_halves.iter().enumerate() {
        assert_eq!(h.patch, i);
        assert_eq!(
            h.side,
            if i == 0 {
                GridSide::VMin
            } else {
                GridSide::UMin
            }
        );
        assert_eq!(h.neighbor_span, if i == 0 { [1., 4.] } else { [4., 7.] });
        assert_eq!(h.reverse, i == 1);
        assert_eq!(h.ring, 0);
        assert_eq!(h.arc, 0);
        assert_eq!(h.requested_order, 2);
        assert!(
            h.stations > 33
                && h.max_gap_mm < 1e-8
                && h.max_shape_operator_gap.unwrap() < 1e-7
                && !h.used_auxiliary_jet_strip
        );
        let s = r.patches[i].surface.native().unwrap();
        let axis = if i == 0 { s.axes().0 } else { s.axes().1 };
        assert!(axis.knots().windows(2).filter(|w| w[0] < w[1]).count() > 1);
        let [lo, hi] = axis.domain();
        let OutputLocation::Grid {
            patch,
            side,
            native_span,
            ..
        } = b.segments[i].output
        else {
            panic!("grid")
        };
        assert_eq!(patch, i);
        assert_eq!(side, h.side);
        assert_eq!(native_span, if i == 0 { [lo, hi] } else { [hi, lo] });
        for f in [0., 0.137, 1. / 3., 0.473, 2. / 3., 0.817, 1.] {
            let t = lo + (hi - lo) * f;
            let uv = if i == 0 {
                [t, s.axes().1.domain()[0]]
            } else {
                [s.axes().0.domain()[0], t]
            };
            let x = if i == 0 { 2. + 3. * f } else { 8. - 3. * f };
            let q = compare_ordered(
                &s.jet_ordered(uv[0], uv[1], 2).unwrap(),
                &source.jet_ordered(x, 2., 2).unwrap(),
                NormalAlignment::Same,
                2,
            )
            .unwrap();
            assert!(
                q.position_gap_mm < 1e-8
                    && q.normal_angle_deg.unwrap() < 0.1
                    && q.shape_operator_gap.unwrap() < 1e-7
            );
        }
    }
    println!(
        "B23 ADAPTER true multi-span G2: {:?}, final original stations={}",
        b.fan_trim_halves, b.neighbor_sampled_stations
    );
}
