//! Same-input native concave two-hole rational sheet tessellation.
use std::{hint::black_box, time::Instant};
use witness_x::{
    nurbs::{Axis, Surface},
    open_trim_mesh::{
        export_open_trim_mesh, mesh_open_trim_region, OpenSheetExportFormat, OpenTrimDisplayMesh,
        OpenTrimMeshOptions, OpenVertexSource,
    },
    trim::{FreeTrimRegion, UvCurve},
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
fn signature(m: &OpenTrimDisplayMesh) -> u64 {
    assert_eq!((m.evidence.hole_count, m.evidence.mesh_euler), (2, -1));
    assert_eq!(m.arcs.len(), 16);
    assert!(m.triangles.len() > 100);
    assert!(m.evidence.max_triangle_sample_mm <= 0.1);
    assert!(m.evidence.max_boundary_chord_sample_mm <= 0.1);
    let mut hash = 0xcbf29ce484222325u64;
    let mut add = |x: u64| {
        hash = (hash ^ x).wrapping_mul(0x100000001b3);
    };
    let opt = |x: Option<u64>| x.unwrap_or(u64::MAX);
    add(opt(m.original_face_id));
    add(opt(m.original_region_id));
    for v in &m.vertices {
        for x in v.uv.into_iter().chain(v.position_mm).chain(v.normal) {
            add(x.to_bits());
        }
        match v.source {
            OpenVertexSource::Boundary {
                ring,
                arc,
                parameter,
                native_edge_id,
                native_vertex_id,
            } => {
                for x in [
                    0,
                    ring as u64,
                    arc as u64,
                    parameter.to_bits(),
                    opt(native_edge_id),
                    opt(native_vertex_id),
                ] {
                    add(x);
                }
            }
            OpenVertexSource::Interior { ordinal } => {
                add(1);
                add(ordinal as u64);
            }
        }
    }
    for t in &m.triangles {
        for &id in t {
            add(id as u64);
        }
    }
    for a in &m.arcs {
        for x in [a.ring as u64, a.arc as u64, opt(a.native_edge_id)] {
            add(x);
        }
        match a.native_endpoint_ids {
            Some(ids) => {
                add(1);
                for x in ids {
                    add(x);
                }
            }
            None => add(0),
        }
        for s in &a.stations {
            add(s.vertex as u64);
            add(s.parameter.to_bits());
        }
    }
    let e = m.evidence;
    for x in [
        e.hole_count as u64,
        e.mesh_euler as u64,
        e.boundary_segments as u64,
        e.max_boundary_chord_sample_mm.to_bits(),
        e.max_boundary_endpoint_uv_gap_normalized.to_bits(),
        e.max_triangle_sample_mm.to_bits(),
        e.normalized_polygon_area.to_bits(),
        e.max_normalized_area_residual.to_bits(),
    ] {
        add(x);
    }
    for x in export_open_trim_mesh(m, OpenSheetExportFormat::Obj).unwrap() {
        add(u64::from(x));
    }
    hash
}
fn main() {
    let quick = std::env::args().any(|s| s == "--quick");
    for (name, rational, levels) in [
        ("planar", false, 2),
        ("rational", true, 2),
        ("dense", true, 3),
    ] {
        let region = free(rational);
        let options = OpenTrimMeshOptions {
            boundary_divisions: 4,
            refinement_levels: levels,
            sampled_deviation_mm: 0.1,
        };
        let baseline = mesh_open_trim_region(&region, options).unwrap();
        let expected = signature(&baseline);
        let (warmups, trials) = if quick { (0, 1) } else { (2, 3) };
        let mut times = Vec::new();
        for trial in 0..warmups + trials {
            let start = Instant::now();
            let mesh = mesh_open_trim_region(black_box(&region), options).unwrap();
            let ms = start.elapsed().as_secs_f64() * 1000.;
            assert_eq!(signature(&mesh), expected);
            if trial >= warmups {
                times.push(ms);
            }
        }
        times.sort_by(f64::total_cmp);
        println!(
            "case={name} median_ms={:.6} p95_ms={:.6} signature={expected:016x}",
            times[times.len() / 2],
            times[times.len() - 1]
        );
    }
}
