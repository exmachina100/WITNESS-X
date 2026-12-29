//! C39 native scaling runner. Bounded profiles only; no comparative score.
use std::{
    env,
    process::{Command, ExitCode},
    time::{Duration, Instant},
};
use witness_x::{
    nurbs::{Axis, Surface},
    orthogonal::{BooleanOp, Box3, OrthogonalSolid, PointLocation},
    refine::{insert_knot, Direction},
    step::{export_orthogonal, StepError, StepFile},
};

const SIZES: [usize; 4] = [1, 2, 4, 8];
const WARMUPS: usize = 3;
const TRIALS: usize = 10;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Operation {
    RationalRefinement,
    BooleanDifference,
    StepRoundtrip,
}
impl Operation {
    const ALL: [Self; 3] = [
        Self::RationalRefinement,
        Self::BooleanDifference,
        Self::StepRoundtrip,
    ];
    fn name(self) -> &'static str {
        match self {
            Self::RationalRefinement => "rational_refinement",
            Self::BooleanDifference => "boolean_difference",
            Self::StepRoundtrip => "step_roundtrip",
        }
    }
    fn parse(name: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|op| op.name() == name)
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Evidence {
    input_poles: usize,
    output_poles: usize,
    faces: usize,
    edges: usize,
    vertices: usize,
    genus: usize,
    step_bytes: usize,
    max_position_mm: f64,
    max_first_jet: f64,
    max_volume_error_mm3: f64,
    max_area_error_mm2: f64,
}
enum Fixture {
    Refine {
        original: Surface,
        support: Surface,
        knot: f64,
    },
    Boolean {
        blank: OrthogonalSolid,
        tools: OrthogonalSolid,
        holes: usize,
    },
    Step {
        original: OrthogonalSolid,
        holes: usize,
    },
}
fn quarter_cylinder() -> Surface {
    let u = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let v = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for z in [0., 200.] {
        poles.extend([[100., 0., z], [100., 100., z], [0., 100., z]]);
        weights.extend([1., std::f64::consts::FRAC_1_SQRT_2, 1.]);
    }
    Surface::new(u, v, poles, weights).unwrap()
}
fn operands(holes: usize) -> (OrthogonalSolid, OrthogonalSolid) {
    let length = 4. * holes as f64 + 1.;
    let blank =
        OrthogonalSolid::from_boxes(&[Box3::new([0., 0., 0.], [length, 4., 4.]).unwrap()]).unwrap();
    let tools: Vec<_> = (0..holes)
        .map(|i| {
            let x = 4. * i as f64 + 1.;
            Box3::new([x, 1., -1.], [x + 2., 3., 5.]).unwrap()
        })
        .collect();
    (blank, OrthogonalSolid::from_boxes(&tools).unwrap())
}
fn fixture(op: Operation, size: usize) -> Fixture {
    assert!(SIZES.contains(&size));
    match op {
        Operation::RationalRefinement => {
            let original = quarter_cylinder();
            let mut support = original.clone();
            for i in 1..size {
                let t = i as f64 / size as f64;
                support = insert_knot(&support, Direction::U, t).unwrap();
                support = insert_knot(&support, Direction::V, t).unwrap();
            }
            let (u, v) = support.axes();
            assert_eq!((u.pole_count(), v.pole_count()), (size + 2, size + 1));
            Fixture::Refine {
                original,
                support,
                knot: 0.5 / size as f64,
            }
        }
        Operation::BooleanDifference => {
            let (blank, tools) = operands(size);
            assert_eq!(tools.body_count(), size);
            Fixture::Boolean {
                blank,
                tools,
                holes: size,
            }
        }
        Operation::StepRoundtrip => {
            let (blank, tools) = operands(size);
            let original = blank.boolean(&tools, BooleanOp::Difference).unwrap();
            assert_solid(&original, size);
            Fixture::Step {
                original,
                holes: size,
            }
        }
    }
}
fn assert_solid(solid: &OrthogonalSolid, holes: usize) -> Evidence {
    let length = 4. * holes as f64 + 1.;
    // Through bores remove 2*2*4 mm³ each, subtract top/bottom 2*2*2
    // mm², and add four inward wall faces of 2*4 mm² each.
    let volume_error = (solid.volume_mm3() - (16. * length - 16. * holes as f64)).abs();
    let area_error = (solid.area_mm2() - (16. * length + 32. + 24. * holes as f64)).abs();
    assert!(volume_error <= 1e-8 && area_error <= 1e-8);
    assert_eq!((solid.body_count(), solid.shell_count()), (1, 1));
    let topology = solid.topology().unwrap();
    assert_eq!(topology.shells.len(), 1);
    assert_eq!(topology.shells[0].genus, holes);
    assert_eq!(
        topology.shells[0].euler_characteristic,
        2 - 2 * holes as isize
    );
    for i in 0..holes {
        let x = 4. * i as f64;
        for (p, expected) in [
            ([x + 2., 2., 2.], PointLocation::Outside),
            ([x + 0.5, 2., 2.], PointLocation::Inside),
            ([x + 2., 0.5, 2.], PointLocation::Inside),
            ([x + 1., 2., 2.], PointLocation::Boundary),
        ] {
            assert_eq!(solid.classify(p).unwrap(), expected);
        }
    }
    assert_eq!(
        solid.classify([-0.5, 2., 2.]).unwrap(),
        PointLocation::Outside
    );
    Evidence {
        faces: topology.faces.len(),
        edges: topology.edges.len(),
        vertices: topology.vertices.len(),
        genus: holes,
        max_volume_error_mm3: volume_error,
        max_area_error_mm2: area_error,
        ..Evidence::default()
    }
}
fn assert_refined(original: &Surface, input: &Surface, output: &Surface) -> Evidence {
    assert!(output.poles().len() > input.poles().len());
    assert_eq!(
        output.axes().0.pole_count(),
        input.axes().0.pole_count() + 1
    );
    assert_eq!(output.axes().1.pole_count(), input.axes().1.pole_count());
    let mut evidence = Evidence {
        input_poles: input.poles().len(),
        output_poles: output.poles().len(),
        ..Evidence::default()
    };
    // Fixed analytic validation density across all complexity tiers.
    for j in 0..=16 {
        for i in 0..=16 {
            let u = i as f64 / 16.;
            let v = j as f64 / 16.;
            let source = original.jet_ordered(u, v, 1).unwrap();
            let actual = output.jet_ordered(u, v, 1).unwrap();
            let p = actual[0][0];
            let radius_error = (p[0].hypot(p[1]) - 100.).abs();
            let axial_error = (p[2] - 200. * v).abs();
            let position_error = ((p[0] - source[0][0][0]).hypot(p[1] - source[0][0][1]))
                .hypot(p[2] - source[0][0][2]);
            evidence.max_position_mm = evidence
                .max_position_mm
                .max(radius_error)
                .max(axial_error)
                .max(position_error);
            for (du, dv) in [(1, 0), (0, 1)] {
                let a = actual[du][dv];
                let b = source[du][dv];
                evidence.max_first_jet = evidence
                    .max_first_jet
                    .max((a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]));
            }
        }
    }
    assert!(evidence.max_position_mm <= 1e-8 && evidence.max_first_jet <= 1e-8);
    evidence
}
#[derive(Clone, Copy, Debug, PartialEq)]
enum Outcome {
    Measured(Evidence),
    UnsupportedStepShellLimit(Evidence),
}
fn execute(fixture: &Fixture) -> Outcome {
    match fixture {
        Fixture::Refine {
            original,
            support,
            knot,
        } => {
            let output = insert_knot(support, Direction::U, *knot).unwrap();
            Outcome::Measured(assert_refined(original, support, &output))
        }
        Fixture::Boolean {
            blank,
            tools,
            holes,
        } => Outcome::Measured(assert_solid(
            &blank.boolean(tools, BooleanOp::Difference).unwrap(),
            *holes,
        )),
        Fixture::Step { original, holes } => {
            let data = match export_orthogonal(original) {
                Ok(data) => data,
                Err(StepError::Limit) => {
                    // Keep the larger source fixture and record a real native refusal.
                    // A limit unrelated to the explicit per-shell face cap is a failure.
                    let compact = original.compact().unwrap();
                    let evidence = assert_solid(&compact, *holes);
                    assert!(compact
                        .topology()
                        .unwrap()
                        .shells
                        .iter()
                        .any(|s| s.faces.len() > 128));
                    return Outcome::UnsupportedStepShellLimit(evidence);
                }
                Err(error) => panic!("unexpected STEP export error: {error:?}"),
            };
            let parsed = StepFile::parse(&data).unwrap();
            assert_eq!(parsed.solid_ids().len(), 1);
            let rebuilt = parsed.solid(parsed.solid_ids()[0]).unwrap();
            assert_eq!(rebuilt, original.compact().unwrap());
            assert_eq!(export_orthogonal(&rebuilt).unwrap(), data);
            let mut evidence = assert_solid(&rebuilt, *holes);
            evidence.step_bytes = data.len();
            Outcome::Measured(evidence)
        }
    }
}
fn millis(d: Duration) -> f64 {
    d.as_secs_f64() * 1000.
}
fn percentile_summary(times: &mut [Duration]) -> (f64, f64, f64, f64) {
    assert!(!times.is_empty());
    times.sort_unstable();
    let n = times.len();
    (
        millis(times[0]),
        (millis(times[(n - 1) / 2]) + millis(times[n / 2])) * 0.5,
        millis(times[(95 * n).div_ceil(100) - 1]),
        millis(times[n - 1]),
    )
}
fn peak_rss_kib() -> Option<u64> {
    if cfg!(target_os = "linux") {
        let status = std::fs::read_to_string("/proc/self/status").ok()?;
        let value = status
            .lines()
            .find_map(|line| line.strip_prefix("VmHWM:"))?;
        let mut fields = value.split_whitespace();
        let kib = fields.next()?.parse().ok()?;
        if fields.next()? == "kB" {
            Some(kib)
        } else {
            None
        }
    } else {
        None
    }
}
fn run_case(op: Operation, size: usize) {
    let start = Instant::now();
    let fixture = fixture(op, size);
    let setup_ms = millis(start.elapsed());
    // An incorrect case aborts without a passing evidence row, before timing.
    let reference = match execute(&fixture) {
        Outcome::Measured(evidence) => evidence,
        Outcome::UnsupportedStepShellLimit(evidence) => {
            println!(
                concat!(
                    "{{\"schema\":\"wx-k100-c39-v1\",\"status\":\"unsupported\",",
                    "\"operation\":\"{}\",\"size\":{},\"reason\":\"step_shell_face_limit\",",
                    "\"face_limit\":128,\"faces\":{},\"edges\":{},\"vertices\":{},\"genus\":{},",
                    "\"max_volume_error_mm3\":{:.12e},\"max_area_error_mm2\":{:.12e},",
                    "\"warmups\":0,\"trials\":0,\"median_ms\":null,\"p95_ms\":null,",
                    "\"peak_process_rss_kib\":null,\"comparison\":\"untested\"}}"
                ),
                op.name(),
                size,
                evidence.faces,
                evidence.edges,
                evidence.vertices,
                evidence.genus,
                evidence.max_volume_error_mm3,
                evidence.max_area_error_mm2
            );
            return;
        }
    };
    let mut times = Vec::with_capacity(TRIALS);
    for trial in 0..WARMUPS + TRIALS {
        let start = Instant::now();
        let actual = execute(&fixture);
        assert_eq!(
            actual,
            Outcome::Measured(reference),
            "repeated native evidence changed"
        );
        let elapsed = start.elapsed();
        if trial >= WARMUPS {
            times.push(elapsed);
        }
    }
    let (min, median, p95, max) = percentile_summary(&mut times);
    let rss = peak_rss_kib().map_or_else(|| "null".to_owned(), |value| value.to_string());
    println!(
        concat!(
            "{{\"schema\":\"wx-k100-c39-v1\",\"status\":\"pass\",",
            "\"operation\":\"{}\",\"size\":{},\"warmups\":{},\"trials\":{},",
            "\"os\":\"{}\",\"arch\":\"{}\",\"profile\":\"{}\",",
            "\"setup_ms\":{:.9},\"min_ms\":{:.9},\"median_ms\":{:.9},",
            "\"p95_ms\":{:.9},\"max_ms\":{:.9},\"peak_process_rss_kib\":{},",
            "\"input_poles\":{},\"output_poles\":{},\"faces\":{},\"edges\":{},",
            "\"vertices\":{},\"genus\":{},\"step_bytes\":{},",
            "\"max_position_mm\":{:.12e},\"max_first_jet_mm_per_parameter\":{:.12e},",
            "\"max_volume_error_mm3\":{:.12e},\"max_area_error_mm2\":{:.12e},",
            "\"comparison\":\"untested\"}}"
        ),
        op.name(),
        size,
        WARMUPS,
        TRIALS,
        env::consts::OS,
        env::consts::ARCH,
        if cfg!(debug_assertions) {
            "debug"
        } else {
            "release"
        },
        setup_ms,
        min,
        median,
        p95,
        max,
        rss,
        reference.input_poles,
        reference.output_poles,
        reference.faces,
        reference.edges,
        reference.vertices,
        reference.genus,
        reference.step_bytes,
        reference.max_position_mm,
        reference.max_first_jet,
        reference.max_volume_error_mm3,
        reference.max_area_error_mm2
    );
}
fn parse_case(args: &[String]) -> Option<(Operation, usize)> {
    if args.len() != 3 || args[0] != "--case" {
        return None;
    }
    let op = Operation::parse(&args[1])?;
    let size: usize = args[2].parse().ok()?;
    SIZES.contains(&size).then_some((op, size))
}
fn main() -> ExitCode {
    let args: Vec<_> = env::args().skip(1).collect();
    if let Some((op, size)) = parse_case(&args) {
        run_case(op, size);
        return ExitCode::SUCCESS;
    }
    if !args.is_empty() {
        eprintln!("Usage: wx_k100_scaling [--case rational_refinement|boolean_difference|step_roundtrip 1|2|4|8]");
        return ExitCode::FAILURE;
    }
    // Isolate each operation/size so the RSS high-water cannot inherit earlier
    // larger cases. Preserve deterministic order; no row for a failed case.
    let executable = env::current_exe().expect("current executable path");
    for op in Operation::ALL {
        for size in SIZES {
            let child = Command::new(&executable)
                .args(["--case", op.name(), &size.to_string()])
                .status()
                .expect("spawn isolated scaling case");
            if !child.success() {
                eprintln!("Failed native case: {} {}", op.name(), size);
                return ExitCode::FAILURE;
            }
        }
    }
    ExitCode::SUCCESS
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn incorrect_cli_cases_are_refused() {
        let parse =
            |args: &[&str]| parse_case(&args.iter().map(|s| (*s).to_owned()).collect::<Vec<_>>());
        assert_eq!(
            parse(&["--case", "boolean_difference", "4"]),
            Some((Operation::BooleanDifference, 4))
        );
        assert_eq!(parse(&["--case", "boolean_difference", "0"]), None);
        assert_eq!(parse(&["--case", "boolean_difference", "16"]), None);
        assert_eq!(parse(&["--case", "unknown", "4"]), None);
        assert_eq!(parse(&["--case", "step_roundtrip"]), None);
    }
    #[test]
    fn all_native_profiles_preserve_geometry_and_increase_complexity() {
        for op in Operation::ALL {
            let mut last = 0;
            for size in SIZES {
                let evidence = match execute(&fixture(op, size)) {
                    Outcome::Measured(evidence) => evidence,
                    Outcome::UnsupportedStepShellLimit(evidence) => {
                        assert_eq!((op, size), (Operation::StepRoundtrip, 8));
                        assert!(evidence.faces > 128 && evidence.genus == size);
                        continue;
                    }
                };
                let complexity = match op {
                    Operation::RationalRefinement => evidence.output_poles,
                    Operation::BooleanDifference => evidence.genus,
                    Operation::StepRoundtrip => evidence.step_bytes,
                };
                assert!(complexity > last);
                last = complexity;
            }
        }
    }
    #[test]
    fn nearest_rank_p95_and_median() {
        let mut times: Vec<_> = (1..=10).rev().map(Duration::from_millis).collect();
        assert_eq!(percentile_summary(&mut times), (1., 5.5, 10., 10.));
    }
}
