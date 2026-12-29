//! Actual C16 persistent two-hole outside region as a filled open-sheet viewport.
use std::{env, fmt::Write, fs, path::Path};
use witness_x::{
    graph_lens::{
        ClosedImprintDocument, ClosedImprintEdit, ClosedImprintGraph, ClosedImprintRecipe,
        GraphCircleFootprint, GraphTwoCircleSpec, ImprintRegionRole,
    },
    nurbs::{Axis, Surface},
    open_trim_mesh::{mesh_open_imprint_region, OpenTrimDisplayMesh, OpenTrimMeshOptions},
};
const RADIUS: f64 = 15. / 4.;
const SCALE: f64 = 36. / 16777216.;
fn specification(c: f64) -> GraphTwoCircleSpec {
    GraphTwoCircleSpec {
        circles: [
            GraphCircleFootprint {
                center: [-c, 0.],
                radius_mm: RADIUS,
            },
            GraphCircleFootprint {
                center: [c, 0.],
                radius_mm: RADIUS,
            },
        ],
        height_factor_per_mm3: SCALE,
    }
}
fn axis([a, b]: [f64; 2]) -> Axis {
    Axis::new(4, [vec![a; 5], vec![b; 5]].concat()).unwrap()
}
fn pair(center: f64, perturb: f64) -> (Surface, Surface) {
    // Independent explicit power expansion: for symmetric centers,
    // product=(x²+y²+K)² - (2cx)², K=c²-r².
    // Degree-four x² coefficients multiplied by 3, and x⁴ coefficients.
    let square3 = [768., 0., -256., 0., 768.];
    let fourth = [65536., -65536., 65536., -65536., 65536.];
    let k = center * center - RADIUS * RADIUS;
    let make = |second: bool| {
        let mut p = Vec::new();
        for j in 0..5 {
            for i in 0..5 {
                let nine_product = 9. * (fourth[i] + fourth[j])
                    + 2. * square3[i] * square3[j]
                    + 3. * (2. * k - 4. * center * center) * square3[i]
                    + 6. * k * square3[j]
                    + 9. * k * k;
                let diff = nine_product * 4. / 16777216.;
                let base = 0.03125 * (i * j) as f64 + 0.0625 * ((i * 7 + j * 3) % 5) as f64;
                let z = if second {
                    base - diff + if i == 1 && j == 1 { perturb } else { 0. }
                } else {
                    base
                };
                p.push([-16. + 8. * i as f64, -16. + 8. * j as f64, z]);
            }
        }
        let (u, v) = if second {
            (axis([20., 36.]), axis([-8., 0.]))
        } else {
            (axis([-16., 16.]), axis([-16., 16.]))
        };
        Surface::new(u, v, p, vec![1.; 25]).unwrap()
    };
    (make(false), make(true))
}
fn graph() -> ClosedImprintGraph {
    let (a, b) = pair(8., 0.);
    let mut d = ClosedImprintDocument::new([a, b], [321, 654]).unwrap();
    let p = d
        .preview(ClosedImprintEdit {
            target: d.selected(),
            recipe: ClosedImprintRecipe::TwoCircles {
                spec: specification(8.),
                tolerance_mm: 1e-5,
            },
        })
        .unwrap();
    let candidate = p.candidate().clone();
    d.commit(p, &candidate).unwrap();
    d.current().clone()
}
fn options() -> OpenTrimMeshOptions {
    OpenTrimMeshOptions {
        boundary_divisions: 4,
        refinement_levels: 2,
        sampled_deviation_mm: 0.1,
    }
}
fn selected(g: &ClosedImprintGraph, side: usize) -> u64 {
    g.regions
        .values()
        .find(|r| r.source_side == side && r.role == ImprintRegionRole::Outside)
        .unwrap()
        .id
}
fn payload(m: &OpenTrimDisplayMesh) -> String {
    let mut s = String::from("{\"vertices\":[");
    for (i, v) in m.vertices.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        let [x, y, z] = v.position_mm;
        write!(s, "[{x:.17e},{y:.17e},{z:.17e}]").unwrap();
    }
    s.push_str("],\"triangles\":[");
    for (i, t) in m.triangles.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        write!(s, "{:?}", t).unwrap();
    }
    s.push_str("],\"edges\":[");
    for (i, a) in m.arcs.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        write!(
            s,
            "[{}, {:?}]",
            a.native_edge_id.unwrap(),
            a.stations.iter().map(|s| s.vertex).collect::<Vec<_>>()
        )
        .unwrap();
    }
    s.push_str("]}");
    s
}
fn main() {
    let args: Vec<_> = env::args().skip(1).collect();
    if args.len() != 2 || args[0] != "--out" {
        eprintln!("Usage: wx_native_open_trim_mesh --out preview.html");
        std::process::exit(2);
    }
    let g = graph();
    let m = mesh_open_imprint_region(&g, selected(&g, 0), options()).unwrap();
    let html = include_str!("wx_native_open_trim_preview.html")
        .replace("/*NATIVE_MESH*/null", &payload(&m));
    fs::write(Path::new(&args[1]), html).unwrap();
    println!("actual C16 outside mesh vertices={} triangles={} original_arcs={} holes={} Euler={} source_sample_mm={:.12e} chord_sample_mm={:.12e} area_residual={:.12e}",m.vertices.len(),m.triangles.len(),m.arcs.len(),m.evidence.hole_count,m.evidence.mesh_euler,m.evidence.max_triangle_sample_mm,m.evidence.max_boundary_chord_sample_mm,m.evidence.max_normalized_area_residual);
}
#[cfg(test)]
mod tests {
    use super::*;
    use witness_x::{
        open_trim_mesh::{
            export_open_trim_mesh, mesh_open_trim_region, OpenSheetExportFormat, OpenTrimMeshError,
        },
        trim::{FreeTrimRegion, TrimLocation, UvCurve},
    };
    fn line(a: [f64; 2], b: [f64; 2]) -> UvCurve {
        UvCurve::new(
            Axis::new(1, vec![0., 0., 1., 1.]).unwrap(),
            vec![a, b],
            vec![1.; 2],
        )
        .unwrap()
    }
    fn circle(center: [f64; 2], r: f64) -> Vec<UvCurve> {
        let d = [[1., 0.], [0., 1.], [-1., 0.], [0., -1.]];
        let p = |d: [f64; 2]| [center[0] + r * d[0], center[1] + r * d[1]];
        (0..4)
            .map(|i| {
                let a = d[i];
                let b = d[(i + 1) % 4];
                UvCurve::new(
                    Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
                    vec![p(a), p([a[0] + b[0], a[1] + b[1]]), p(b)],
                    vec![1., std::f64::consts::FRAC_1_SQRT_2, 1.],
                )
                .unwrap()
            })
            .collect()
    }
    fn free(rational: bool) -> FreeTrimRegion {
        let axis = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let mut weights = vec![];
        let mut poles = vec![];
        for j in 0..3 {
            for i in 0..3 {
                poles.push([
                    10. * i as f64,
                    10. * j as f64,
                    if rational {
                        0.5 * (i * j) as f64 + 0.125 * (i * i + j * j) as f64
                    } else {
                        0.
                    },
                ]);
                weights.push(if rational {
                    0.7 + 0.05 * (i + j) as f64
                } else {
                    1.
                });
            }
        }
        let surface = Surface::new(axis.clone(), axis, poles, weights).unwrap();
        let p = [
            [0., 0.],
            [1., 0.],
            [1., 1.],
            [0.65, 1.],
            [0.65, 0.65],
            [0.35, 0.65],
            [0.35, 1.],
            [0., 1.],
        ];
        let outer = (0..p.len())
            .map(|i| line(p[i], p[(i + 1) % p.len()]))
            .collect();
        FreeTrimRegion::new(
            surface,
            outer,
            vec![circle([0.25, 0.25], 0.12), circle([0.75, 0.33], 0.10)],
        )
        .unwrap()
    }
    fn verify(m: &OpenTrimDisplayMesh, region: &FreeTrimRegion, centers: [[f64; 2]; 2]) -> f64 {
        assert!(!m.is_closed_manifold_solid());
        assert_eq!((m.evidence.hole_count, m.evidence.mesh_euler), (2, -1));
        assert!(m.triangles.len() > 100);
        let mut gap = 0.0_f64;
        for v in &m.vertices {
            let p = region.surface().jet_ordered(v.uv[0], v.uv[1], 0).unwrap()[0][0];
            gap = gap.max(
                (p[0] - v.position_mm[0])
                    .hypot(p[1] - v.position_mm[1])
                    .hypot(p[2] - v.position_mm[2]),
            );
        }
        for arc in &m.arcs {
            let c = &region.loops()[arc.ring][arc.arc];
            for station in &arc.stations {
                let uv = c.jet(station.parameter).unwrap()[0];
                let v = m.vertices[station.vertex];
                assert!((uv[0] - v.uv[0]).hypot(uv[1] - v.uv[1]) < 1e-10);
            }
        }
        for t in &m.triangles {
            let p = t.map(|i| m.vertices[i].uv);
            let uv = std::array::from_fn(|k| (p[0][k] + p[1][k] + p[2][k]) / 3.);
            assert_eq!(region.classify(uv).unwrap(), TrimLocation::Inside);
            for center in centers {
                let s: Vec<_> = (0..3)
                    .map(|i| {
                        let a = p[i];
                        let b = p[(i + 1) % 3];
                        (b[0] - a[0]) * (center[1] - a[1]) - (b[1] - a[1]) * (center[0] - a[0])
                    })
                    .collect();
                assert!(!s.iter().all(|x| *x >= 0.));
            }
        }
        assert!(gap < 1e-10);
        let obj = export_open_trim_mesh(m, OpenSheetExportFormat::Obj).unwrap();
        let text = std::str::from_utf8(&obj).unwrap();
        assert_eq!(
            text.lines().filter(|l| l.starts_with("f ")).count(),
            m.triangles.len()
        );
        assert_eq!(
            text.lines().filter(|l| l.starts_with("l ")).count(),
            m.arcs.len()
        );
        assert_eq!(
            export_open_trim_mesh(m, OpenSheetExportFormat::StlSolid),
            Err(OpenTrimMeshError::OpenSheetRequiresClosedSolid)
        );
        assert_eq!(
            export_open_trim_mesh(m, OpenSheetExportFormat::ThreeMfModel),
            Err(OpenTrimMeshError::OpenSheetRequiresClosedSolid)
        );
        let mut damaged = m.clone();
        damaged.triangles.pop();
        assert_eq!(
            export_open_trim_mesh(&damaged, OpenSheetExportFormat::Obj),
            Err(OpenTrimMeshError::InvalidIncidence)
        );

        gap
    }
    #[test]
    fn concave_planar_and_true_rational_surface_two_holes() {
        for rational in [false, true] {
            let region = free(rational);
            let m = mesh_open_trim_region(&region, options()).unwrap();
            let gap = verify(&m, &region, [[0.25, 0.25], [0.75, 0.33]]);
            assert_eq!(m.arcs.len(), 16);
            let mut strict = options();
            strict.sampled_deviation_mm = 1e-12;
            assert!(matches!(
                mesh_open_trim_region(&region, strict),
                Err(OpenTrimMeshError::Tolerance { .. })
            ));
            println!("rational={rational} vertices={} triangles={} lift={gap:.12e} source_sample={:.12e} chord_sample={:.12e}",m.vertices.len(),m.triangles.len(),m.evidence.max_triangle_sample_mm,m.evidence.max_boundary_chord_sample_mm);
        }
    }
    #[test]
    fn actual_c16_persistent_outside_both_original_sources() {
        let g = graph();
        assert!(!g.is_closed_manifold_solid());
        for side in 0..2 {
            let id = selected(&g, side);
            let r = &g.regions[&id];
            let m = mesh_open_imprint_region(&g, id, options()).unwrap();
            let centers = if side == 0 {
                [[-8., 0.], [8., 0.]]
            } else {
                [[24., -4.], [32., -4.]]
            };
            let gap = verify(&m, &r.geometry, centers);
            assert_eq!(
                (m.original_face_id, m.original_region_id),
                (Some(r.original_face_id), Some(id))
            );
            assert_eq!(m.arcs.len(), 20);
            for arc in &m.arcs {
                let e = &g.edges[&arc.native_edge_id.unwrap()];
                assert!(e
                    .uses
                    .iter()
                    .any(|u| u.region_id == id && u.ring == arc.ring && u.arc == arc.arc));
                assert_eq!(arc.native_endpoint_ids, Some(e.vertices));
            }
            println!("C16 side={side} vertices={} triangles={} source_arc_count={} independent lift={gap:.12e} source_sample={:.12e} chord_sample={:.12e} Euler={}",m.vertices.len(),m.triangles.len(),m.arcs.len(),m.evidence.max_triangle_sample_mm,m.evidence.max_boundary_chord_sample_mm,m.evidence.mesh_euler);
        }
        let id = selected(&g, 0);
        let mut bad = g.clone();
        let edge = bad
            .edges
            .values_mut()
            .find(|e| e.uses.iter().any(|u| u.region_id == id))
            .unwrap();
        edge.vertices[0] = u64::MAX;
        assert_eq!(
            mesh_open_imprint_region(&bad, id, options()),
            Err(OpenTrimMeshError::InvalidSourceMapping)
        );
    }
}
