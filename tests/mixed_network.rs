use witness_x::network::{Edge, EdgeRef, Edit, Seam};
use witness_x::nurbs::{Axis, Surface};
use witness_x::refine::align_mixed_network;
use witness_x::spline_network::SplineNetwork;

fn sheet(start: f64, degree: usize, knot: f64, reverse: bool) -> Surface {
    let u = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut knots = vec![0.0; degree + 1];
    knots.push(knot);
    knots.extend(vec![1.0; degree + 1]);
    let v = Axis::new(degree, knots).unwrap();
    let mut poles = Vec::new();
    for j in 0..v.pole_count() {
        let t = v.knots()[j + 1..=j + degree].iter().sum::<f64>() / degree as f64;
        for i in 0..3 {
            poles.push([
                start + 50.0 * i as f64,
                120.0 * if reverse { 1.0 - t } else { t },
                0.0,
            ]);
        }
    }
    let count = poles.len();
    Surface::new(u, v, poles, vec![1.0; count]).unwrap()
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

#[test]
fn degree_and_knot_changes_propagate_through_mixed_network() {
    let original = vec![
        sheet(0.0, 1, 0.2, false),
        sheet(100.0, 2, 0.5, true),
        sheet(200.0, 3, 0.7, false),
    ];
    let seams = [seam(0, 1), seam(1, 2)];
    let aligned = align_mixed_network(&original, &seams).unwrap();
    for (a, b) in original.iter().zip(&aligned) {
        assert_eq!(b.axes().1.degree(), 3);
        assert_eq!(a.axes().0, b.axes().0);
        for u in [0.0, 0.4, 1.0] {
            for v in [0.0, 0.15, 0.2, 0.5, 0.7, 0.9, 1.0] {
                let x = a.jet(u, v).unwrap();
                let y = b.jet(u, v).unwrap();
                for (i, row) in x.iter().enumerate() {
                    for (j, p) in row.iter().enumerate().take(4 - i) {
                        for (m, n) in p.iter().zip(y[i][j]) {
                            assert!((m - n).abs() < 1e-7);
                        }
                    }
                }
            }
        }
    }
    assert_eq!(align_mixed_network(&aligned, &seams).unwrap(), aligned);
    let network = SplineNetwork::new(aligned, seams.to_vec()).unwrap();
    let edits = [Edit::Point {
        patch: 1,
        uv: [0.5, 0.5],
        target: [150.0, 60.0, 8.0],
    }];
    let candidate = network.propose(&edits).unwrap();
    assert!(candidate.max_edit_residual <= 1e-8);
    assert!(candidate.max_seam_residual <= 1e-8);
    assert!(align_mixed_network(&original, &[seam(0, 3)]).is_err());
    assert!(align_mixed_network(&original, &[seam(0, 1), seam(0, 1)]).is_err());
}
