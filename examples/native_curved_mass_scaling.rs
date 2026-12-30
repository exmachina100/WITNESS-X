//! Full native curved mass enclosure scaling (not a kernel-wide score).
use std::{hint::black_box, time::Instant};
use witness_x::{
    graph_lens::{
        build_graph_slab, extrude_native_planar_region, EmbeddedGraphSlab,
        NativePlanarExtrusionSpec,
    },
    mass_properties::{
        graph_slab_mass_properties, native_rational_extrusion_mass_properties, MassBounds,
        MassPropertiesOptions, NativeMassProperties, RationalExtrusionMassOptions,
    },
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
};
fn axis(d: usize, lo: f64, hi: f64) -> Axis {
    Axis::new(d, [vec![lo; d + 1], vec![hi; d + 1]].concat()).unwrap()
}
fn spec(axes: [usize; 3], signs: [i8; 2], length: f64) -> NativePlanarExtrusionSpec {
    NativePlanarExtrusionSpec {
        axes,
        uv_signs: signs,
        signed_distance_mm: length,
        interior_witness_uv: [0., 0.],
        position_tolerance_mm: 1e-6,
        jet_tolerance_mm_per_native_parameter: 1e-8,
        volume_relative_tolerance: 1e-3,
        max_area_subdivision_depth: 16,
    }
}
fn plane(s: NativePlanarExtrusionSpec) -> Surface {
    let mut poles = vec![];
    for v in [0., 12.] {
        for u in [0., 12.] {
            let mut p = [2., -3., 5.];
            p[s.axes[0]] += u * f64::from(s.uv_signs[0]);
            p[s.axes[1]] += v * f64::from(s.uv_signs[1]);
            poles.push(p);
        }
    }
    Surface::new(axis(1, -6., 6.), axis(1, -6., 6.), poles, vec![1.; 4]).unwrap()
}
fn arc(p: Vec<[f64; 2]>, w: Vec<f64>, k: usize) -> UvCurve {
    UvCurve::new(axis(p.len() - 1, 2. * k as f64, 2. * k as f64 + 1.5), p, w).unwrap()
}
fn ellipse(s: NativePlanarExtrusionSpec) -> FreeTrimRegion {
    let points = [
        [2., 0.],
        [2., 3.],
        [0., 3.],
        [-2., 3.],
        [-2., 0.],
        [-2., -3.],
        [0., -3.],
        [2., -3.],
        [2., 0.],
    ];
    let w = [0.5, 0.5, 1., 0.5, 0.5, 0.5, 1., 0.5, 0.5];
    let ring = (0..4)
        .map(|i| {
            arc(
                points[2 * i..=2 * i + 2].to_vec(),
                w[2 * i..=2 * i + 2].to_vec(),
                i,
            )
        })
        .collect();
    FreeTrimRegion::new(plane(s), ring, vec![]).unwrap()
}
fn rounded(s: NativePlanarExtrusionSpec) -> FreeTrimRegion {
    let ring = vec![
        arc(vec![[4., -2.], [4., 2.]], vec![1.; 2], 0),
        arc(vec![[4., 2.], [4., 3.], [3., 3.]], vec![0.5, 0.5, 1.], 1),
        arc(vec![[3., 3.], [-3., 3.]], vec![1.; 2], 2),
        arc(vec![[-3., 3.], [-4., 3.], [-4., 2.]], vec![0.5, 0.5, 1.], 3),
        arc(vec![[-4., 2.], [-4., -2.]], vec![1.; 2], 4),
        arc(
            vec![[-4., -2.], [-4., -3.], [-3., -3.]],
            vec![0.5, 0.5, 1.],
            5,
        ),
        arc(vec![[-3., -3.], [3., -3.]], vec![1.; 2], 6),
        arc(vec![[3., -3.], [4., -3.], [4., -2.]], vec![0.5, 0.5, 1.], 7),
    ];
    FreeTrimRegion::new(plane(s), ring, vec![]).unwrap()
}

fn graph(degree: usize) -> EmbeddedGraphSlab {
    let a = axis(degree, 0., 1.);
    let make = |top: bool| {
        let poles = (0..=degree)
            .flat_map(|j| {
                (0..=degree).map(move |i| {
                    let h = if top {
                        if i == 0 || i == degree {
                            3.
                        } else {
                            1.
                        }
                    } else {
                        0.
                    };
                    [
                        2. * i as f64 / degree as f64 - 1.,
                        4. * j as f64 / degree as f64 - 2.,
                        h,
                    ]
                })
            })
            .collect();
        Surface::new(
            a.clone(),
            a.clone(),
            poles,
            vec![1.; (degree + 1) * (degree + 1)],
        )
        .unwrap()
    };
    build_graph_slab(&make(false), &make(true), [0, 1, 2], 1e-8).unwrap()
}
fn signature(m: NativeMassProperties, expected_volume: f64) -> u64 {
    assert!(m.volume_mm3.contains(expected_volume));
    let mut h = 0xcbf29ce484222325u64;
    for bound in [m.volume_mm3, m.area_mm2]
        .into_iter()
        .chain(m.centroid_mm)
        .chain(m.central_inertia_mm5.into_iter().flatten())
    {
        let MassBounds { lower, upper } = bound;
        assert!(lower.is_finite() && upper.is_finite() && lower <= upper);
        for x in [lower, upper] {
            h = (h ^ x.to_bits()).wrapping_mul(0x100000001b3);
        }
    }
    (h ^ m.area_subdivision_depth as u64).wrapping_mul(0x100000001b3)
}
fn measure(
    name: &str,
    expected_volume: f64,
    operation: impl Fn() -> NativeMassProperties,
    quick: bool,
) {
    let expected = signature(operation(), expected_volume);
    let (warmups, trials) = if quick { (0, 1) } else { (3, 5) };
    let mut times = Vec::new();
    for trial in 0..warmups + trials {
        let start = Instant::now();
        let m = black_box(operation());
        let elapsed = start.elapsed().as_secs_f64() * 1000.;
        assert_eq!(signature(m, expected_volume), expected);
        if trial >= warmups {
            times.push(elapsed);
        }
    }
    times.sort_by(f64::total_cmp);
    println!(
        "case={name} median_ms={:.6} p95_ms={:.6} signature={expected:016x}",
        times[times.len() / 2],
        times[times.len() - 1]
    );
}
fn main() {
    let quick = std::env::args().any(|s| s == "--quick");
    for d in [2, 4] {
        let s = graph(d);
        let o = MassPropertiesOptions {
            max_area_subdivision_depth: 6,
            ..MassPropertiesOptions::default()
        };
        let v = 8. * (d + 5) as f64 / (d + 1) as f64;
        measure(
            if d == 2 { "graph2" } else { "graph4" },
            v,
            || graph_slab_mass_properties(black_box(&s), o).unwrap(),
            quick,
        );
    }
    for (s, round) in [
        (spec([0, 1, 2], [1, 1], 5.), false),
        (spec([2, 0, 1], [-1, 1], -3.5), true),
    ] {
        let original = if round { rounded(s) } else { ellipse(s) };
        let solid = extrude_native_planar_region(&original, s).unwrap();
        let o = RationalExtrusionMassOptions::default();
        let area = if round {
            44. + std::f64::consts::PI
        } else {
            6. * std::f64::consts::PI
        };
        measure(
            if round { "rounded" } else { "ellipse" },
            area * s.signed_distance_mm.abs(),
            || native_rational_extrusion_mass_properties(black_box(&solid), o).unwrap(),
            quick,
        );
    }
}
