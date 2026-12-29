use witness_x::{
    network::{Edge, EdgeRef, Seam},
    nurbs::{Axis, Surface},
    photon::{MultiPoleEdit, OpticalTarget, PhotonPanelEdit, PoleVariable},
};
pub fn fixture(case: usize) -> (Vec<Surface>, Vec<Seam>, Vec<PhotonPanelEdit>) {
    let order = case % 4;
    let degree = 2 * order + 2;
    let n = degree + 1;
    let count = 2 + case % 2;
    let mut surfaces = Vec::new();
    let mut seams = Vec::new();
    let mut edits = Vec::new();
    let mut x0 = 0.;
    let mut prior_width = 0.;
    let mut prior_reversed = false;
    for panel in 0..count {
        let width = degree as f64 * (8. + panel as f64);
        let reverse = (case + panel) % 3 == 0;
        let axis = |[a, b]: [f64; 2]| Axis::new(degree, [vec![a; n], vec![b; n]].concat()).unwrap();
        let ud = [2. + panel as f64, 7. + panel as f64];
        let vd = [-4. + case as f64 * 0.125, 3. + case as f64 * 0.125];
        let mut poles = Vec::new();
        for j in 0..n {
            for i in 0..n {
                let y = if reverse { degree - j } else { j };
                poles.push([x0 + i as f64 * (8. + panel as f64), y as f64 * 9., 0.]);
            }
        }
        let original = Surface::new(axis(ud), axis(vd), poles.clone(), vec![1.; n * n]).unwrap();
        let center = (degree / 2) * n + degree / 2;
        // This exact native interior change generates independent mirror targets.
        poles[center][2] = if panel % 2 == 0 {
            3. + (case % 5) as f64 * 0.25
        } else {
            -3.25
        };
        let desired = Surface::new(axis(ud), axis(vd), poles, vec![1.; n * n]).unwrap();
        let unit = |p: [f64; 3]| {
            let l = p[0].hypot(p[1]).hypot(p[2]);
            p.map(|x| x / l)
        };
        let targets = [[0.35, 0.4], [0.5, 0.5], [0.68, 0.62], [0.38, 0.7]]
            .into_iter()
            .enumerate()
            .map(|(i, [u, v])| {
                let uv = [ud[0] + (ud[1] - ud[0]) * u, vd[0] + (vd[1] - vd[0]) * v];
                let j = desired.jet_ordered(uv[0], uv[1], 1).unwrap();
                let p = j[0][0];
                let a = j[1][0];
                let b = j[0][1];
                let normal = unit([
                    a[1] * b[2] - a[2] * b[1],
                    a[2] * b[0] - a[0] * b[2],
                    a[0] * b[1] - a[1] * b[0],
                ]);
                let camera = [p[0] + 20., p[1] + 15., p[2] + 100.];
                let view = unit(std::array::from_fn(|k| camera[k] - p[k]));
                let dot = view.iter().zip(normal).map(|(a, b)| a * b).sum::<f64>();
                let light = std::array::from_fn(|k| p[k] - 120. * (view[k] - 2. * dot * normal[k]));
                OpticalTarget::new(uv, light, camera, (i + 1) as f64).unwrap()
            })
            .collect();
        edits.push(PhotonPanelEdit {
            targets,
            edit: MultiPoleEdit {
                variables: vec![PoleVariable {
                    pole_index: center,
                    axis: 2,
                    max_displacement_mm: 10.,
                }],
                boundary_order: order,
                hardpoints: vec![[ud[0], vd[0]], [ud[1], vd[1]]],
            },
        });
        if panel > 0 {
            seams.push(Seam {
                a: EdgeRef {
                    patch: panel - 1,
                    edge: Edge::UMax,
                },
                b: EdgeRef {
                    patch: panel,
                    edge: Edge::UMin,
                },
                reverse: reverse != prior_reversed,
                order,
                widths: [prior_width, width],
            });
        }
        prior_width = width;
        prior_reversed = reverse;
        surfaces.push(original);
        x0 += width;
    }
    (surfaces, seams, edits)
}
