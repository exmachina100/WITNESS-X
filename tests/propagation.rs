use witness_x::network::{Edge, EdgeRef, Edit, NetworkError, Seam};
use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::{align_network, elevate_bezier, Direction};
use witness_x::spline_network::SplineNetwork;

fn sheet(start: f64, knot: f64, reverse: bool) -> Surface {
    let u = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = Axis::new(2, vec![0.0, 0.0, 0.0, knot, 1.0, 1.0, 1.0]).unwrap();
    let mut poles = Vec::new();
    for j in 0..4 {
        let t = (v.knots()[j + 1] + v.knots()[j + 2]) / 2.0;
        for i in 0..3 {
            poles.push([
                start + i as f64 * 50.0,
                120.0 * if reverse { 1.0 - t } else { t },
                0.0,
            ]);
        }
    }
    Surface::new(u, v, poles, vec![1.0; 12]).unwrap()
}

fn seam(a: usize, b: usize) -> Seam {
    Seam {
        a: EdgeRef {
            patch: a,
            edge: Edge::UMax,
        },
        b: EdgeRef {
            patch: b,
            edge: Edge::UMin,
        },
        reverse: true,
        order: 2,
        widths: [100.0; 2],
    }
}

fn check_geometry(a: &Surface, b: &Surface) {
    let (u, v) = a.axes();
    let [u0, u1] = u.domain();
    let [v0, v1] = v.domain();
    for i in 0..=10 {
        for j in 0..=10 {
            let x = u0 + (u1 - u0) * i as f64 / 10.0;
            let y = v0 + (v1 - v0) * j as f64 / 10.0;
            let a = a.jet(x, y).unwrap();
            let b = b.jet(x, y).unwrap();
            for (k, row) in a.iter().enumerate() {
                for (l, p) in row.iter().enumerate().take(4 - k) {
                    for (x, y) in p.iter().zip(b[k][l]) {
                        assert!((x - y).abs() < 1e-7, "{x} != {y}");
                    }
                }
            }
        }
    }
}

#[test]
fn refinement_propagates_across_three_reversed_seams_until_stable() {
    let original = vec![
        sheet(0.0, 0.2, false),
        sheet(100.0, 0.5, true),
        sheet(200.0, 0.7, false),
    ];
    let seams = [seam(0, 1), seam(1, 2)];
    let aligned = align_network(&original, &seams).unwrap();
    for (a, b) in original.iter().zip(&aligned) {
        check_geometry(a, b);
        assert_eq!(b.axes().1.pole_count(), 6);
    }
    assert_eq!(align_network(&aligned, &seams).unwrap(), aligned);
    let n = SplineNetwork::new(aligned, seams.to_vec()).unwrap();
    let edits = [Edit::Point {
        patch: 1,
        uv: [0.5, 0.5],
        target: [150.0, 60.0, 7.0],
    }];
    let candidate = n.propose(&edits).unwrap();
    assert!(candidate.max_seam_residual <= 1e-8);
    assert!(candidate.max_edit_residual <= 1e-8);
}

#[test]
fn invalid_graph_is_rejected_before_refinement() {
    let original = vec![sheet(0.0, 0.2, false), sheet(100.0, 0.5, true)];
    assert!(matches!(
        align_network(&original, &[seam(0, 2)]),
        Err(NetworkError::InvalidInput)
    ));
    assert!(matches!(
        align_network(&original, &[seam(0, 1), seam(0, 1)]),
        Err(NetworkError::InvalidInput)
    ));
}

#[test]
fn homogeneous_degree_elevation_preserves_rational_shape_and_jets() {
    let u = Axis::new(2, vec![2.0, 2.0, 2.0, 5.0, 5.0, 5.0]).unwrap();
    let v = Axis::new(1, vec![-1.0, -1.0, 3.0, 3.0]).unwrap();
    let poles = [0.0, 100.0]
        .into_iter()
        .flat_map(|z| [[50.0, 0.0, z], [50.0, 50.0, z], [0.0, 50.0, z]])
        .collect();
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let s = Surface::new(u, v, poles, vec![1.0, w, 1.0, 1.0, w, 1.0]).unwrap();
    let elevated = elevate_bezier(&s, Direction::U).unwrap();
    let elevated = elevate_bezier(&elevated, Direction::V).unwrap();
    assert_eq!(elevated.axes().0.degree(), 3);
    assert_eq!(elevated.axes().1.degree(), 2);
    assert_eq!(elevated.axes().0.domain(), s.axes().0.domain());
    assert_eq!(elevated.axes().1.domain(), s.axes().1.domain());
    check_geometry(&s, &elevated);
    assert!(elevate_bezier(&sheet(0.0, 0.2, false), Direction::V).is_err());
}
