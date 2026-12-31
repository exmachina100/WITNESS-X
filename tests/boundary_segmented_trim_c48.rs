//! Reproduction, on unmodified C48 public API, of the segmented-side
//! refusal. These assertions stay valid afterwards: the single-arc entry
//! point must never quietly stretch one arc over a longer candidate edge.
use witness_x::{
    boundary::{match_trimmed_neighbors, TrimEdgeMatch, TrimMatchError},
    network::Edge,
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
};

fn unit(p: usize) -> Axis {
    Axis::new(p, [vec![0.; p + 1], vec![1.; p + 1]].concat()).unwrap()
}
fn line(a: [f64; 2], b: [f64; 2]) -> UvCurve {
    UvCurve::new(unit(1), vec![a, b], vec![1.; 2]).unwrap()
}
/// S(u,v) = (100u, 100v, 0), retained on u <= 0.5.
fn plane_face(split: bool) -> FreeTrimRegion {
    let mut p = vec![[0., 0.], [0.5, 0.]];
    if split {
        p.push([0.5, 0.5]);
    }
    p.extend([[0.5, 1.], [0., 1.]]);
    let support = Surface::new(
        unit(1),
        unit(1),
        vec![
            [0., 0., 0.],
            [100., 0., 0.],
            [0., 100., 0.],
            [100., 100., 0.],
        ],
        vec![1.; 4],
    )
    .unwrap();
    let ring = (0..p.len())
        .map(|i| line(p[i], p[(i + 1) % p.len()]))
        .collect();
    FreeTrimRegion::new(support, ring, vec![]).unwrap()
}
fn candidate() -> Surface {
    Surface::new(
        unit(1),
        unit(1),
        vec![
            [50., 0., 0.],
            [100., 0., 0.],
            [50., 100., 0.],
            [100., 100., 0.],
        ],
        vec![1.; 4],
    )
    .unwrap()
}
fn side(face: &FreeTrimRegion, arc: usize) -> TrimEdgeMatch<'_> {
    TrimEdgeMatch::new(Edge::UMin, face, 0, arc, [0., 1.], false, 1, [-0.5, 0.])
}

#[test]
fn unsplit_control_side_is_admitted() {
    let face = plane_face(false);
    let r = match_trimmed_neighbors(&candidate(), &[side(&face, 1)], [0., 0., 1.]).unwrap();
    assert!(r.edges[0].max_gap_mm < 1e-12);
}

#[test]
fn single_arc_entry_point_reports_boundary_gap_for_the_two_segment_side() {
    let face = plane_face(true);
    for matches in [
        vec![side(&face, 1)],
        vec![side(&face, 2)],
        vec![side(&face, 1), side(&face, 2)],
    ] {
        let e = match_trimmed_neighbors(&candidate(), &matches, [0., 0., 1.]).unwrap_err();
        println!("C48 refusal: {e:?}");
        // Half the 100 mm side is missing: the analytic worst gap is 50 mm.
        assert!(
            matches!(e, TrimMatchError::BoundaryGap { gap_mm, .. } if (gap_mm - 50.).abs() < 1e-9)
        );
    }
}
