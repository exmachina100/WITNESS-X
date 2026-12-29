//! B37: frozen synthetic automotive panel fixture matrix, v1.
//! Correctness only: no proprietary inputs, timing or commercial scores.
use witness_x::{
    boundary::{
        coons_patch, fit_network_chart_guides, trim_edge_strip, ChartGuide, GuideOptions,
        NetworkChartGuide,
    },
    network::{Edge, EdgeRef, Seam},
    nurbs::{Axis, IsoCurve, Surface},
    trim::{
        CurvedTrimmedRegion, FreeTrimRegion, RadialTrimDomain, RadialTrimRegion, TrimLocation,
        UvCurve,
    },
    Point,
};
const VERSION: &str = "WXPANEL-V1";
const GAP_MM: f64 = 1e-7;
const ANGLE_DEG: f64 = 1e-7;
const SHAPE_PER_MM: f64 = 1e-7;
const UV_TOL: f64 = 1e-10;
const IDS: [&str; 5] = [
    "WXPANEL-V1-P001",
    "WXPANEL-V1-P002",
    "WXPANEL-V1-P003",
    "WXPANEL-V1-P004",
    "WXPANEL-V1-N001",
];
#[derive(Debug)]
struct Metric {
    name: &'static str,
    unit: &'static str,
    value: f64,
    limit: f64,
}
#[derive(Debug)]
struct Row {
    id: &'static str,
    operation: &'static str,
    expected: &'static str,
    stations: usize,
    valid: bool,
    metrics: Vec<Metric>,
}
impl Row {
    fn pass(&self) -> bool {
        self.valid
            && self.stations > 0
            && !self.metrics.is_empty()
            && self
                .metrics
                .iter()
                .all(|m| m.value.is_finite() && m.value <= m.limit)
    }
}
fn metric(name: &'static str, unit: &'static str, value: f64, limit: f64) -> Metric {
    Metric {
        name,
        unit,
        value,
        limit,
    }
}
fn err(e: impl std::fmt::Debug) -> String {
    format!("{e:?}")
}
fn axis(d: usize, range: [f64; 2]) -> Axis {
    Axis::new(d, [vec![range[0]; d + 1], vec![range[1]; d + 1]].concat()).unwrap()
}
fn gap(a: Point, b: Point) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).powi(2))
        .sum::<f64>()
        .sqrt()
}
fn world(u: f64, v: f64, w: f64, h: f64) -> Point {
    [
        w * u,
        h * v,
        120. * u * (1. - u) + 90. * v * (1. - v) + 18. * u * v,
    ]
}
fn hood_edge(u_fixed: Option<f64>, v_fixed: Option<f64>) -> IsoCurve {
    let mut points = Vec::new();
    for i in 0..3 {
        let f = i as f64 / 2.;
        let u = u_fixed.unwrap_or(f);
        let v = v_fixed.unwrap_or(f);
        let crown_u = if u_fixed.is_some() {
            120. * u * (1. - u)
        } else if i == 1 {
            60.
        } else {
            0.
        };
        let crown_v = if v_fixed.is_some() {
            90. * v * (1. - v)
        } else if i == 1 {
            45.
        } else {
            0.
        };
        points.push([1500. * u, 1050. * v, crown_u + crown_v + 18. * u * v]);
    }
    IsoCurve::new(
        axis(
            2,
            if u_fixed.is_some() {
                [3., 7.]
            } else {
                [-2., 4.]
            },
        ),
        points,
        vec![1.; 3],
    )
    .unwrap()
}
fn crowned_hood() -> Result<Row, String> {
    let e = [
        hood_edge(None, Some(0.)),
        hood_edge(None, Some(1.)),
        hood_edge(Some(0.), None),
        hood_edge(Some(1.), None),
    ];
    let original = e.clone();
    let fit = coons_patch(&e[0], &e[1], &e[2], &e[3], [0., 0., 1.]).map_err(err)?;
    let mut max = 0.0_f64;
    let mut edge = 0.0_f64;
    let mut stations = 0;
    for j in 0..=16 {
        for i in 0..=16 {
            let (u, v) = (i as f64 / 16., j as f64 / 16.);
            let p = fit
                .surface
                .jet_ordered(-2. + 6. * u, 3. + 4. * v, 0)
                .map_err(err)?[0][0];
            let d = gap(p, world(u, v, 1500., 1050.));
            max = max.max(d);
            if i == 0 || i == 16 || j == 0 || j == 16 {
                edge = edge.max(d);
            }
            stations += 1;
        }
    }
    let center = fit.surface.jet_ordered(1., 5., 0).map_err(err)?[0][0][2];
    Ok(Row {
        id: IDS[0],
        operation: "four-boundary crowned hood fill",
        expected: "accept",
        stations,
        valid: e == original && fit.projected_normal_lower_bound > 0. && center > 50.,
        metrics: vec![
            metric("analytic_surface_gap", "mm", max, GAP_MM),
            metric("perimeter_gap", "mm", edge, GAP_MM),
            metric("center_crown_error", "mm", (center - 57.).abs(), GAP_MM),
        ],
    })
}
fn side_support(p: usize) -> Surface {
    let points = (0..4)
        .flat_map(|j| {
            (0..4).map(move |i| {
                [
                    1100. * p as f64 + 1100. * i as f64 / 3.,
                    if p == 0 {
                        900. * j as f64 / 3.
                    } else {
                        900. - 900. * j as f64 / 3.
                    },
                    0.,
                ]
            })
        })
        .collect();
    let (u, v) = if p == 0 {
        (axis(3, [-2., 2.]), axis(3, [10., 30.]))
    } else {
        (axis(3, [4., 8.]), axis(3, [-3., 3.]))
    };
    Surface::new(u, v, points, vec![1.; 16]).unwrap()
}
fn character_guide(x: [f64; 2], y: [f64; 2], ratio: f64) -> IsoCurve {
    let a = x.map(|p| p / 2200.);
    let b = y.map(|p| p / 900.);
    let p = [
        a[0] * (1. - a[0]),
        (a[0] * (1. - a[1]) + a[1] * (1. - a[0])) / 2.,
        a[1] * (1. - a[1]),
    ];
    let q = [
        b[0] * (1. - b[0]),
        (b[0] * (1. - b[1]) + b[1] * (1. - b[0])) / 2.,
        b[1] * (1. - b[1]),
    ];
    let c2 = [1., 2., 1.];
    let c4 = [1., 4., 6., 4., 1.];
    let mut z = [0.; 5];
    for i in 0..3 {
        for j in 0..3 {
            z[i + j] += 480. * p[i] * q[j] * c2[i] * c2[j] / c4[i + j];
        }
    }
    let poles = (0..5)
        .map(|i| {
            let f = i as f64 / 4.;
            [x[0] + (x[1] - x[0]) * f, y[0] + (y[1] - y[0]) * f, z[i]]
        })
        .collect();
    IsoCurve::new(
        axis(4, [2., 7.]),
        poles,
        (0..5).map(|i| ratio.powi(i)).collect(),
    )
    .unwrap()
}
fn character_line() -> Result<Row, String> {
    let seeds = [side_support(0), side_support(1)];
    let immutable = seeds.clone();
    let source = [
        character_guide([100., 1100.], [250., 450.], 1.),
        character_guide([1100., 2100.], [450., 650.], 0.8),
    ];
    let original = source.clone();
    let seam = Seam {
        a: EdgeRef {
            patch: 0,
            edge: Edge::UMax,
        },
        b: EdgeRef {
            patch: 1,
            edge: Edge::UMin,
        },
        reverse: true,
        order: 2,
        // Equal extents in a shared transverse coordinate scaled 1:2.
        widths: [550., 550.],
    };
    let guides = [
        NetworkChartGuide {
            patch: 0,
            guide: ChartGuide::Projected(&source[0]),
        },
        NetworkChartGuide {
            patch: 1,
            guide: ChartGuide::Projected(&source[1]),
        },
    ];
    let fit = fit_network_chart_guides(
        &seeds,
        &[seam],
        &guides,
        &[[0., 0., 1.], [0., 0., -1.]],
        GuideOptions::default(),
    )
    .map_err(err)?;
    let mut max = 0.0_f64;
    let mut stations = 0;
    for (i, c) in source.iter().enumerate() {
        for j in 0..=32 {
            let f = j as f64 / 32.;
            let p = c.jet_ordered(2. + 5. * f, 0).map_err(err)?[0];
            let (u, v) = if i == 0 {
                (-2. + 4. * p[0] / 1100., 10. + 20. * p[1] / 900.)
            } else {
                (4. + 4. * (p[0] - 1100.) / 1100., 3. - 6. * p[1] / 900.)
            };
            let actual = fit.patches[i].surface.jet_ordered(u, v, 0).map_err(err)?[0][0];
            max = max.max(gap(p, actual));
            stations += 1;
        }
    }
    let s = &fit.seams[0];
    let ridge = fit.patches[0]
        .surface
        .jet_ordered(2., 20., 0)
        .map_err(err)?[0][0][2];
    let bound = fit
        .guides
        .iter()
        .map(|g| g.path.max_distance_bound_mm)
        .fold(0., f64::max);
    let tangent = fit
        .guides
        .iter()
        .map(|g| g.path.max_sample_tangent_angle_deg)
        .fold(0., f64::max);
    Ok(Row {
        id: IDS[1],
        operation: "joint rational character-line guide and adjacent C2 panel seam",
        expected: "accept",
        stations,
        valid: seeds == immutable
            && source == original
            && fit
                .patches
                .iter()
                .all(|p| p.projected_normal_lower_bound > 0.)
            && ridge > 25.,
        metrics: vec![
            metric("original_guide_sample_gap", "mm", max, GAP_MM),
            metric("whole_guide_bound", "mm", bound, GAP_MM),
            metric("guide_tangent", "deg", tangent, ANGLE_DEG),
            metric("seam_gap", "mm", s.max_gap_mm, GAP_MM),
            metric(
                "seam_normal",
                "deg",
                s.max_normal_angle_deg.unwrap_or(f64::INFINITY),
                ANGLE_DEG,
            ),
            metric(
                "seam_shape",
                "1/mm",
                s.max_shape_operator_gap.unwrap_or(f64::INFINITY),
                SHAPE_PER_MM,
            ),
            metric("exterior_gap", "mm", fit.max_outer_gap_mm, GAP_MM),
            metric(
                "chart_drift",
                "mm",
                fit.max_projected_chart_pole_gap_mm,
                GAP_MM,
            ),
        ],
    })
}
fn fender_world(u: f64, v: f64) -> Point {
    [1200. * u, 700. * v, 60. * u * u + 40. * v * v + 30. * u * v]
}
fn fender_support() -> Surface {
    let poles = (0..3)
        .flat_map(|j| {
            (0..3).map(move |i| {
                let (u, v) = (i as f64 / 2., j as f64 / 2.);
                [
                    1200. * u,
                    700. * v,
                    (if i == 2 { 60. } else { 0. }) + (if j == 2 { 40. } else { 0. }) + 30. * u * v,
                ]
            })
        })
        .collect();
    Surface::new(axis(2, [0., 1.]), axis(2, [0., 1.]), poles, vec![1.; 9]).unwrap()
}
fn ellipse(center: [f64; 2], r: [f64; 2]) -> RadialTrimDomain {
    let pts = [[1., 0.], [0., 1.], [-1., 0.], [0., -1.]]
        .map(|p| [center[0] + r[0] * p[0], center[1] + r[1] * p[1]]);
    let curves = (0..4)
        .map(|i| {
            let a = pts[i];
            let b = pts[(i + 1) % 4];
            UvCurve::new(
                axis(2, [2., 5.]),
                vec![a, [a[0] + b[0] - center[0], a[1] + b[1] - center[1]], b],
                vec![1., 0.5_f64.sqrt(), 1.],
            )
            .unwrap()
        })
        .collect();
    RadialTrimDomain::new([[0., 1.]; 2], center, curves).unwrap()
}
fn wheel_aperture() -> Result<Row, String> {
    let outer = ellipse([0.5, 0.5], [0.46, 0.45]);
    let center = [0.5, 0.42];
    let radii = [0.19, 0.25];
    let hole = ellipse(center, radii);
    let region = RadialTrimRegion::new_topological(outer, vec![hole.clone()]).map_err(err)?;
    let source = fender_support();
    let immutable = source.clone();
    let face = CurvedTrimmedRegion::new(source.clone(), region.clone()).map_err(err)?;
    let mut max = 0.0_f64;
    let mut ellipse_error = 0.0_f64;
    let mut stations = 0;
    for (j, arc) in hole.curves().iter().enumerate() {
        for i in 0..=24 {
            let t = 2. + 3. * i as f64 / 24.;
            let uv = arc.jet(t).map_err(err)?[0];
            let exact = fender_world(uv[0], uv[1]);
            let actual = face.boundary_jet(1, j, t).map_err(err)?[0];
            max = max.max(gap(exact, actual));
            ellipse_error = ellipse_error.max(
                (((uv[0] - center[0]) / radii[0]).powi(2)
                    + ((uv[1] - center[1]) / radii[1]).powi(2)
                    - 1.)
                    .abs(),
            );
            stations += 1;
        }
    }
    let valid = source == immutable
        && region.classify(center).map_err(err)? == TrimLocation::Outside
        && region.classify([0.75, 0.5]).map_err(err)? == TrimLocation::Inside
        && region.classify([0.99, 0.99]).map_err(err)? == TrimLocation::Outside
        && face.jet(center[0], center[1]).is_err()
        && face.jet(0.75, 0.5).is_ok();
    Ok(Row {
        id: IDS[2],
        operation: "exact elliptical wheel-aperture trim on rolled fender",
        expected: "accept",
        stations,
        valid,
        metrics: vec![
            metric("lifted_trim_gap", "mm", max, GAP_MM),
            metric(
                "ellipse_equation_residual",
                "dimensionless",
                ellipse_error,
                UV_TOL,
            ),
        ],
    })
}
fn uv_curve(p: Vec<[f64; 2]>, weight: f64) -> UvCurve {
    let mut weights = vec![1.; p.len()];
    if p.len() == 3 {
        weights[1] = weight;
    }
    UvCurve::new(axis(p.len() - 1, [-2., 4.]), p, weights).unwrap()
}
fn side_world(u: f64, v: f64) -> Point {
    let (a, b) = ((u - 2.) / 6., (v - 10.) / 10.);
    [1500. * a, 650. * b, 50. * a * a + 20. * b * b + 15. * a * b]
}
fn trim_ribbon() -> Result<Row, String> {
    let poles = (0..3)
        .flat_map(|j| {
            (0..3).map(move |i| {
                let (a, b) = (i as f64 / 2., j as f64 / 2.);
                [
                    1500. * a,
                    650. * b,
                    (if i == 2 { 50. } else { 0. }) + (if j == 2 { 20. } else { 0. }) + 15. * a * b,
                ]
            })
        })
        .collect();
    let source =
        Surface::new(axis(2, [2., 8.]), axis(2, [10., 20.]), poles, vec![1.; 9]).map_err(err)?;
    let corner = [[3., 13.], [7., 13.], [7., 18.], [3., 18.]];
    let mut outer: Vec<_> = (0..4)
        .map(|i| uv_curve(vec![corner[i], corner[(i + 1) % 4]], 1.))
        .collect();
    outer[0] = uv_curve(vec![[3., 13.], [5., 12.], [7., 13.]], 0.7);
    let face = FreeTrimRegion::new(source.clone(), outer, vec![]).map_err(err)?;
    let immutable = face.clone();
    let span = [-1.5, 3.5];
    let strip = trim_edge_strip(&face, 0, 0, span, [0., 0.5]).map_err(err)?;
    let mut position = 0.0_f64;
    let mut tangent = 0.0_f64;
    let mut second = 0.0_f64;
    let mut stations = 0;
    for i in 0..=16 {
        let t = span[0] + (span[1] - span[0]) * i as f64 / 16.;
        let g = face.loops()[0][0].jet(t).map_err(err)?;
        for j in 0..=8 {
            let s = j as f64 / 8.;
            let u = g[0][0];
            let v = g[0][1] + 0.5 * s;
            let a = (u - 2.) / 6.;
            let b = (v - 10.) / 10.;
            let jet = strip.jet_ordered(t, s, 2).map_err(err)?;
            position = position.max(gap(jet[0][0], side_world(u, v)));
            let du = [250., 0., (100. * a + 15. * b) / 6.];
            let dv = [0., 65., (40. * b + 15. * a) / 10.];
            let tg = std::array::from_fn(|d| du[d] * g[1][0] + dv[d] * g[1][1]);
            tangent = tangent
                .max(gap(jet[1][0], tg))
                .max(gap(jet[0][1], dv.map(|x| x * 0.5)));
            second = second.max(gap(jet[0][2], [0., 0., 0.1]));
            stations += 1;
        }
    }
    Ok(Row {
        id: IDS[3],
        operation: "rational body-side trim ribbon native pullback",
        expected: "accept",
        stations,
        valid: face == immutable
            && strip.axes().0.domain() == span
            && strip.axes().1.domain() == [0., 1.],
        metrics: vec![
            metric("source_position_gap", "mm", position, GAP_MM),
            metric("first_jet_gap", "mm/native_parameter", tangent, GAP_MM),
            metric(
                "second_transverse_jet_gap",
                "mm/native_parameter_squared",
                second,
                GAP_MM,
            ),
        ],
    })
}
fn invalid_aperture() -> Result<Row, String> {
    let outer = ellipse([0.5, 0.5], [0.46, 0.45]);
    let bad = ellipse([0.8, 0.5], [0.19, 0.25]);
    let result = RadialTrimRegion::new_topological(outer, vec![bad]);
    let refused = matches!(result, Err(witness_x::Error::InvalidInput));
    Ok(Row {
        id: IDS[4],
        operation: "wheel opening crosses retained outer trim",
        expected: "refuse",
        stations: 1,
        valid: refused,
        metrics: vec![metric(
            "invalid_geometry_accepted",
            "boolean",
            if refused { 0. } else { 1. },
            0.,
        )],
    })
}
type FixtureFn = fn() -> Result<Row, String>;
fn matrix() -> [FixtureFn; 5] {
    [
        crowned_hood,
        character_line,
        wheel_aperture,
        trim_ribbon,
        invalid_aperture,
    ]
}
fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let selected = match args.as_slice() {
        [] => None,
        [flag, id] if flag == "--fixture" && IDS.contains(&id.as_str()) => Some(id.as_str()),
        _ => {
            eprintln!("usage: wx_k100_panel_fixture_matrix [--fixture ID]");
            std::process::exit(2);
        }
    };
    let total = if selected.is_some() { 1 } else { IDS.len() };
    println!("fixture_matrix={VERSION} geometry=synthetic_mm score_claim=none mode=correctness");
    let mut passed = 0;
    for (i, run) in matrix().into_iter().enumerate() {
        if selected.is_some_and(|id| id != IDS[i]) {
            continue;
        }
        match run() {
            Ok(row) => {
                let pass = row.pass();
                println!(
                    "fixture={} operation={:?} expected={} stations={} valid={} status={}",
                    row.id,
                    row.operation,
                    row.expected,
                    row.stations,
                    row.valid,
                    if pass { "PASS" } else { "FAIL" }
                );
                for m in row.metrics {
                    println!(
                        "metric fixture={} name={} unit={} value={:.12e} limit={:.12e}",
                        row.id, m.name, m.unit, m.value, m.limit
                    );
                }
                if pass {
                    passed += 1;
                }
            }
            Err(e) => println!("fixture={} status=FAIL error={e:?}", IDS[i]),
        }
    }
    println!("fixture_matrix={VERSION} passed={passed} total={}", total);
    if passed != total {
        std::process::exit(1);
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn frozen_matrix_passes_and_ids_do_not_drift() {
        let manifest: Vec<_> = include_str!("../docs/fixtures/wxpanel-v1.csv")
            .lines()
            .skip(1)
            .map(|line| line.split(',').collect::<Vec<_>>())
            .collect();
        assert_eq!(manifest.len(), IDS.len());
        for (i, run) in matrix().into_iter().enumerate() {
            let row = run().unwrap();
            assert_eq!(row.id, IDS[i]);
            assert_eq!(manifest[i][0], row.id);
            assert_eq!(manifest[i][3], row.expected);
            assert!(row.pass(), "{row:?}");
        }
    }
}
