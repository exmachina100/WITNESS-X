//! Cumulative position budget. The candidate edge stays within 1e-8 mm of
//! the reconstructed parent and the parent within 1e-8 mm of the original
//! arc, yet the two displacements add. The excess peaks between the 33
//! stations, so only a whole-segment proof can see it.
use witness_x::{
    boundary::{
        match_segmented_neighbors, SegmentedMatchError, SegmentedTrimMatch, TrimSideSegment,
    },
    network::Edge,
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
};

const GATE: f64 = 1e-8;
const X0: f64 = 5000. / 256.;

fn bezier(p: usize) -> Axis {
    Axis::new(p, [vec![0.; p + 1], vec![1.; p + 1]].concat()).unwrap()
}
fn plate(x: [f64; 2]) -> Surface {
    let p = vec![
        [x[0], 0., 0.],
        [x[1], 0., 0.],
        [x[0], 500., 0.],
        [x[1], 500., 0.],
    ];
    Surface::new(bezier(1), bezier(1), p, vec![1.; 4]).unwrap()
}
fn arc(p: Vec<[f64; 2]>) -> UvCurve {
    let n = p.len();
    UvCurve::new(bezier(n - 1), p, vec![1.; n]).unwrap()
}
/// S = (5000u, 500v, 0) retained on u <= 1/256. The second right-hand
/// segment bows by 3 d y (1-y)^2 mm away from the plate, peak 4d/9 at 1/3.
fn face(d: f64) -> FreeTrimRegion {
    let u = 1. / 256.;
    let v = |y: f64| 0.6 + 0.4 * y;
    let ring = vec![
        arc(vec![[0., 0.], [u, 0.]]),
        arc(vec![[u, 0.], [u, 0.6]]),
        arc(vec![
            [u, 0.6],
            [u - d / 5000., v(1. / 3.)],
            [u, v(2. / 3.)],
            [u, 1.],
        ]),
        arc(vec![[u, 1.], [0., 1.]]),
        arc(vec![[0., 1.], [0., 0.]]),
    ];
    FreeTrimRegion::new(plate([0., 5000.]), ring, vec![]).unwrap()
}
fn run(shift: f64, bow: f64) -> (bool, f64, f64) {
    let region = face(bow);
    let segments = [1, 2].map(|arc| TrimSideSegment {
        neighbor: &region,
        ring: 0,
        arc,
        span: [0., 1.],
        order: 0,
    });
    let side = SegmentedTrimMatch::new(Edge::UMin, &segments, false, [-1. / 256., 0.]);
    let candidate = plate([X0 + shift, X0 + 200.]);
    let actual = |y: f64| {
        let q = region.loops()[0][2].jet(y).unwrap()[0];
        candidate.jet(0., q[1]).unwrap()[0][0][0] - 5000. * q[0]
    };
    let station = (0..=32).map(|i| actual(i as f64 / 32.)).fold(0., f64::max);
    let peak = actual(1. / 3.);
    let r = match_segmented_neighbors(&candidate, &[], &[], &[side], [0., 0., 1.]);
    println!(
        "shift={shift:e} bow={bow:e} station={station:e} peak={peak:e} -> {:?}",
        r.as_ref().map(|_| ())
    );
    match &r {
        Ok(r) => assert!(r.sides[0].segments[1].proved.position_mm >= peak),
        Err(e) => assert!(
            matches!(e, SegmentedMatchError::ContinuityNotProved { segment: 1, bound, .. }
                if bound.position_mm > GATE && bound.position_mm < 1.01 * GATE),
            "{e:?}"
        ),
    }
    (r.is_ok(), station, peak)
}

#[test]
fn two_sub_gate_displacements_cannot_exceed_the_gate_together() {
    let bow = 4.5e-9;
    let peak_bow = 4. / 9. * bow;
    // Total 0.8e-12 mm above the gate, hidden from every station.
    let (accepted, station, peak) = run(GATE + 0.8e-12 - peak_bow, bow);
    assert!(station < GATE && GATE < peak);
    assert!(!accepted, "total gap {peak:e} mm exceeds {GATE:e} mm");
    // The refusal is not a blanket rejection of nonzero residuals.
    let (accepted, _, peak) = run(0.95 * GATE - peak_bow, bow);
    assert!(accepted && peak > 0.94 * GATE);
}
