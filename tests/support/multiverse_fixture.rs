use witness_x::{
    multiverse::{HandleSweep, MultiverseOptions, MultiverseRequest, SourceLock},
    network::{Edge, EdgeRef, Seam},
    nurbs::{Axis, Surface},
    spline_network::{SplineDocument, SplineNetwork},
};
pub fn fixture() -> (SplineDocument, MultiverseRequest) {
    let axis = Axis::new(3, vec![0., 0., 0., 0., 0.5, 1., 1., 1., 1.]).unwrap();
    let g = [0., 1. / 6., 0.5, 5. / 6., 1.];
    let surfaces: Vec<_> = (0..2)
        .map(|patch| {
            let mut poles = Vec::new();
            for (j, v) in g.into_iter().enumerate() {
                for u in g {
                    poles.push([100. * (patch as f64 + u), 120. * v, [0., 1., 2., 1., 0.][j]]);
                }
            }
            Surface::new(axis.clone(), axis.clone(), poles, vec![1.; 25]).unwrap()
        })
        .collect();
    let seam = Seam {
        a: EdgeRef {
            patch: 0,
            edge: Edge::UMax,
        },
        b: EdgeRef {
            patch: 1,
            edge: Edge::UMin,
        },
        reverse: false,
        order: 2,
        widths: [100.; 2],
    };
    let mut locks = Vec::new();
    for patch in 0..2 {
        for v in 0..5 {
            for u in 0..5 {
                if v == 0 || v == 4 || (patch == 0 && u == 0) || (patch == 1 && u == 4) {
                    locks.push(SourceLock::Pole { patch, u, v });
                }
            }
        }
    }
    // An independently evaluated world-space point is locked in addition
    // to the perimeter pole rows.
    locks.push(SourceLock::Point {
        patch: 0,
        uv: [0., 0.5],
    });
    let document = SplineDocument::new(
        SplineNetwork::new(surfaces, vec![seam])
            .unwrap()
            .with_projected_normals(vec![[0., 0., 1.]; 2])
            .unwrap(),
    )
    .unwrap();
    let request = MultiverseRequest {
        shared_locks: locks,
        handles: vec![
            HandleSweep {
                patch: 0,
                uv: [1., 0.5],
                direction: [0., 0., 2.],
                levels_mm: vec![-4., 2., 6., 2., 0., 100.],
            },
            // A deliberately conflicting target on the protected point yields
            // explicit rejected alternatives, never a ranked pseudo-solution.
            HandleSweep {
                patch: 0,
                uv: [0., 0.5],
                direction: [0., 0., 1.],
                levels_mm: vec![0., 1.],
            },
        ],
        options: MultiverseOptions::default(),
    };
    (document, request)
}
