//! A single-arc trim match whose boundary gap exceeds 1e-8 mm only between
//! the 33 validation stations.
use witness_x::{
    boundary::{
        certify_trimmed_continuity, match_trimmed_neighbors, CertifiedTrimError, TrimEdgeMatch,
    },
    network::Edge,
    nurbs::{Axis, Surface},
    trim::FreeTrimRegion,
};

const GATE: f64 = 1e-8;

fn bezier(p: usize) -> Axis {
    Axis::new(p, [vec![0.; p + 1], vec![1.; p + 1]].concat()).unwrap()
}
/// Plane z = 0 on [-10, 0] x [0, 10], untrimmed; its U = 1 side is x = 0.
fn face() -> FreeTrimRegion {
    let p = vec![[-10., 0., 0.], [0., 0., 0.], [-10., 10., 0.], [0., 10., 0.]];
    FreeTrimRegion::untrimmed(Surface::new(bezier(1), bezier(1), p, vec![1.; 4]).unwrap()).unwrap()
}
/// Plate on x >= 0 whose edge height is peak * (27/4) t (1-t)^2.
fn plate(peak: f64) -> Surface {
    let mut p = vec![];
    for j in 0..4 {
        for x in [0., 10.] {
            let z = if j == 1 { peak * 2.25 } else { 0. };
            p.push([x, 10. * j as f64 / 3., z]);
        }
    }
    Surface::new(bezier(1), bezier(3), p, vec![1.; 8]).unwrap()
}
fn side(face: &FreeTrimRegion) -> TrimEdgeMatch<'_> {
    TrimEdgeMatch::new(Edge::UMin, face, 0, 1, [0., 1.], false, 0, [-0.5, 0.])
}

#[test]
fn whole_edge_proof_sees_a_peak_that_every_station_misses() {
    let face = face();
    let m = side(&face);
    let height = |c: &Surface, t: f64| c.jet(0., t).unwrap()[0][0][2];
    let bad = plate(1.0003 * GATE);
    let station = (0..=32)
        .map(|i| height(&bad, i as f64 / 32.))
        .fold(0., f64::max);
    assert!(station < GATE && height(&bad, 1. / 3.) > GATE);
    let e = certify_trimmed_continuity(&bad, &m).unwrap_err();
    assert!(
        matches!(e, CertifiedTrimError::ContinuityNotProved { edge: 0, order: 0, bound }
            if bound.position_mm > GATE && bound.position_mm < 1.001 * GATE),
        "{e:?}"
    );
    let b = certify_trimmed_continuity(&plate(0.9997 * GATE), &m).unwrap();
    assert!((0.9997 * GATE..=GATE).contains(&b.position_mm));
    // The published station-checked solve happens to refuse both through
    // its stricter coefficient residual. No accepted violation is claimed.
    for peak in [1.0003, 0.9997] {
        assert!(match_trimmed_neighbors(&plate(peak * GATE), &[m], [0., 0., 1.]).is_err());
    }
}
