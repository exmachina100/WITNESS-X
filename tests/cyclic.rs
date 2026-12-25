use witness_x::differential::{compare, NormalAlignment};
use witness_x::network::{Edge, EdgeRef, Edit, Network, Seam};
use witness_x::Patch;

fn patch(index: usize) -> Patch {
    let poles = std::array::from_fn(|v| {
        std::array::from_fn(|u| {
            let s = 100.0 * u as f64 / 3.0;
            let t = 100.0 * v as f64 / 3.0;
            match index {
                0 => [s, t, 0.0],
                1 => [100.0 + t, 100.0 - s, 0.0],
                2 => [100.0 + s, 100.0 + t, 0.0],
                _ => [100.0 - s, 200.0 - t, 0.0],
            }
        })
    });
    Patch::new(poles, [[1.0; 4]; 4]).unwrap()
}

fn seam(a: usize, ae: Edge, b: usize, be: Edge, reverse: bool) -> Seam {
    Seam {
        a: EdgeRef { patch: a, edge: ae },
        b: EdgeRef { patch: b, edge: be },
        reverse,
        order: 2,
        widths: [100.0; 2],
    }
}

fn uv(edge: Edge, t: f64) -> [f64; 2] {
    match edge {
        Edge::UMin => [0.0, t],
        Edge::UMax => [1.0, t],
        Edge::VMin => [t, 0.0],
        Edge::VMax => [t, 1.0],
    }
}

#[test]
fn rotated_cycle_propagates_center_edit_and_preserves_outer_boundary() {
    let patches: Vec<_> = (0..4).map(patch).collect();
    let seams = vec![
        seam(0, Edge::UMax, 1, Edge::VMin, true),
        seam(1, Edge::UMin, 2, Edge::VMin, false),
        seam(2, Edge::UMin, 3, Edge::UMin, true),
        seam(3, Edge::VMax, 0, Edge::VMax, true),
    ];
    let network = Network::new(patches.clone(), seams.clone()).unwrap();
    let mut edits = Vec::new();
    for (i, p) in patches.iter().enumerate() {
        for (v, row) in p.poles().iter().enumerate() {
            for (u, target) in row.iter().enumerate() {
                if [target[0], target[1]]
                    .iter()
                    .any(|x| x.abs() < 1e-8 || (x - 200.0).abs() < 1e-8)
                {
                    edits.push(Edit::Pole {
                        patch: i,
                        u,
                        v,
                        target: *target,
                    });
                }
            }
        }
    }
    edits.push(Edit::Point {
        patch: 0,
        uv: [1.0, 1.0],
        target: [100.0, 100.0, 8.0],
    });
    let result = network.propose(&edits).unwrap();
    assert!(result.max_edit_residual <= 1e-8);
    assert!(result.max_seam_residual <= 1e-8);
    for p in &result.patches {
        assert!(p.jet(0.5, 0.5).unwrap()[0][0][2] > 0.5);
    }
    for s in &seams {
        for i in 0..=20 {
            let t = i as f64 / 20.0;
            let [u, v] = uv(s.a.edge, t);
            let a = result.patches[s.a.patch].jet(u, v).unwrap();
            let [u, v] = uv(s.b.edge, if s.reverse { 1.0 - t } else { t });
            let b = result.patches[s.b.patch].jet(u, v).unwrap();
            let report = compare(&a, &b, NormalAlignment::Same).unwrap();
            assert!(report.position_gap_mm < 1e-8);
            assert!(report.normal_angle_deg < 1e-8);
            assert!(report.shape_operator_gap < 1e-8);
        }
    }
    assert_eq!(network.patches(), patches);
}
