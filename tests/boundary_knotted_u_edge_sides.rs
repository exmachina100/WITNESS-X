//! The transposed profile: knotted original faces on `UMin` and `UMax`.
#[path = "support/knotted_fixture.rs"]
mod fixture;

use fixture::*;
use witness_x::{
    boundary::{match_certified_knotted_sides, NeighborSideMatch},
    network::Edge,
};

const ORIGINAL: Layout = Layout {
    knot: [[0.125, 0.75], [0.3125, 0.875]],
    jump: [[2e-4, -3e-4], [-2.5e-4, 1.5e-4]],
    reversed: [[true, false], [false, false]],
};
/// One redundant knot, two faces with a knot at the same fraction, and the
/// other trims stored backwards.
const UNEQUAL: Layout = Layout {
    knot: [[0.25, 0.8125], [0.40625, 0.8125]],
    jump: [[-2e-4, 2.5e-4], [0., -1.5e-4]],
    reversed: [[false, true], [true, true]],
};
const DOWN: [f64; 3] = [0., 0., -1.];

fn on_u<'a>(m: NeighborSideMatch<'a>) -> NeighborSideMatch<'a> {
    NeighborSideMatch {
        candidate_edge: match m.candidate_edge {
            Edge::UMin => Edge::VMin,
            Edge::UMax => Edge::VMax,
            Edge::VMin => Edge::UMin,
            Edge::VMax => Edge::UMax,
        },
        ..m
    }
}

#[test]
fn transposed_originals_give_the_transposed_patch_bit_for_bit() {
    for l in [ORIGINAL, UNEQUAL] {
        let n = Faces::new(&l);
        let before = n.faces.clone();
        let start = bent(&exact(&l), 0.5);
        for (orders, junction) in [
            ([[2, 1], [1, 2]], 1),
            ([[1, 2], [2, 1]], 1),
            ([[2, 0], [0, 1]], 1),
            ([[1, 1], [1, 1]], 1),
            ([[0, 2], [2, 0]], 0),
        ] {
            let s = [n.segments(&l, 0, orders[0]), n.segments(&l, 1, orders[1])];
            let m = [side(0, &s[0], junction), side(1, &s[1], junction)];
            let v = match_certified_knotted_sides(&start, &m, UP).unwrap();
            let u = match_certified_knotted_sides(&turned(&start), &m.map(on_u), DOWN);
            let u = u.unwrap_or_else(|e| panic!("{orders:?}: {e:?}"));
            assert_eq!(
                u.boundary.patch.surface,
                turned(&v.boundary.patch.surface),
                "{orders:?}"
            );
            assert_eq!(n.faces, before);
        }
    }
}
