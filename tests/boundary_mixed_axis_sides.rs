//! Genuine inner knots and order changes on U edges and V edges at once.
#[path = "support/knotted_fixture.rs"]
mod domains;
#[path = "support/mixed_axis_fixture.rs"]
mod fixture;

use domains::on_domain;
use fixture::*;
use witness_x::boundary::{certify_neighbor_side, match_certified_knotted_sides};

const DOMAIN: [[f64; 2]; 2] = [[-2., 6.], [3., 3.5]];

/// The source is compatible: its own exact patch passes every proof.
#[test]
fn the_source_satisfies_all_sides() {
    let f = Faces::new(&SOURCE);
    let s = f.segments();
    let e = on_domain(&SOURCE.exact(), DOMAIN);
    for m in sides(&s, 1) {
        let r = certify_neighbor_side(&e, &m, UP).unwrap();
        println!("{:?} {:?}", m.candidate_edge, r.proved);
        assert!(r.proved.iter().all(|b| b.within_gates()));
    }
}

#[test]
fn compatible_knots_in_both_directions_are_solved() {
    let f = Faces::new(&SOURCE);
    let s = f.segments();
    let start = on_domain(&bent(&SOURCE.exact(), 0.5), DOMAIN);
    match_certified_knotted_sides(&start, &sides(&s, 1), UP).unwrap();
}
