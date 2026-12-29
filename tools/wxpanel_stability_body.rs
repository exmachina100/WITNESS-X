// B39 harness body compiled after the byte-exact frozen fixture prefix.
#[derive(Clone, Copy)]
struct Variant {
    id: &'static str,
    perm: [usize; 3],
    shift: Point,
    scale: f64,
    uv_delta: f64,
    weight_scale: f64,
}
const VARIANTS: [Variant; 4] = [
    Variant {
        id: "identity",
        perm: [0, 1, 2],
        shift: [0.; 3],
        scale: 1.,
        uv_delta: 0.,
        weight_scale: 1.,
    },
    Variant {
        id: "repeat",
        perm: [0, 1, 2],
        shift: [0.; 3],
        scale: 1.,
        uv_delta: 0.,
        weight_scale: 1.,
    },
    Variant {
        id: "rigid",
        perm: [2, 0, 1],
        shift: [64., -128., 256.],
        scale: 1.,
        uv_delta: 0.,
        weight_scale: 1.,
    },
    Variant {
        id: "perturb",
        perm: [2, 0, 1],
        shift: [64.00390625, -128.0078125, 256.001953125],
        scale: 1.000244140625,
        uv_delta: 0.000030517578125,
        weight_scale: 1.000244140625,
    },
];
impl Variant {
    fn rot(self, p: Point) -> Point {
        self.perm.map(|k| p[k])
    }
    fn vector(self, mut p: Point) -> Point {
        p[2] *= self.scale;
        self.rot(p)
    }
    fn point(self, p: Point) -> Point {
        let q = self.vector(p);
        std::array::from_fn(|i| q[i] + self.shift[i])
    }
    fn unrigid(self, p: Point) -> Point {
        let mut q = [0.; 3];
        for (i, &k) in self.perm.iter().enumerate() {
            q[k] = p[i] - self.shift[i];
        }
        q
    }
    fn original_height(self, p: Point) -> f64 {
        self.unrigid(p)[2] / self.scale
    }
    fn surface(self, s: &Surface) -> Result<Surface, String> {
        Surface::new(
            s.axes().0.clone(),
            s.axes().1.clone(),
            s.poles().iter().map(|&p| self.point(p)).collect(),
            s.weights().to_vec(),
        )
        .map_err(err)
    }
    fn curve(self, c: &IsoCurve) -> Result<IsoCurve, String> {
        IsoCurve::new(
            c.axis().clone(),
            c.poles().iter().map(|&p| self.point(p)).collect(),
            c.weights().to_vec(),
        )
        .map_err(err)
    }
}
#[derive(Default)]
struct Fingerprint(Vec<u64>);
impl Fingerprint {
    fn add(&mut self, x: f64) {
        self.0.push(x.to_bits());
    }
    fn len(&mut self, n: usize) {
        self.0.push(n as u64);
    }
    fn array<const N: usize>(&mut self, a: [f64; N]) {
        for x in a {
            self.add(x);
        }
    }
    fn axis(&mut self, a: &Axis) {
        self.len(a.degree());
        self.len(a.knots().len());
        for &x in a.knots() {
            self.add(x);
        }
    }
    fn surface(&mut self, s: &Surface) {
        self.axis(s.axes().0);
        self.axis(s.axes().1);
        self.len(s.poles().len());
        for (&p, &w) in s.poles().iter().zip(s.weights()) {
            self.array(p);
            self.add(w);
        }
    }
    fn iso(&mut self, c: &IsoCurve) {
        self.axis(c.axis());
        self.len(c.poles().len());
        for (&p, &w) in c.poles().iter().zip(c.weights()) {
            self.array(p);
            self.add(w);
        }
    }
    fn uv(&mut self, c: &UvCurve) {
        self.axis(c.axis());
        self.len(c.poles().len());
        for (&p, &w) in c.poles().iter().zip(c.weights()) {
            self.array(p);
            self.add(w);
        }
    }
    fn radial(&mut self, center: [f64; 2], d: &RadialTrimDomain) {
        self.array(center);
        self.len(d.curves().len());
        for c in d.curves() {
            self.uv(c);
        }
    }
    fn hex(&self) -> String {
        use std::fmt::Write;
        let mut s = String::with_capacity(16 * self.0.len());
        for x in &self.0 {
            write!(&mut s, "{x:016x}").unwrap();
        }
        s
    }
}
struct Stability {
    row: Row,
    input: Fingerprint,
    positions: Vec<Point>,
    jets: Vec<(usize, Point)>,
    observed: &'static str,
    refusal_kind: Option<String>,
}
fn sampled(
    s: &Surface,
    points: &mut Vec<Point>,
    jets: &mut Vec<(usize, Point)>,
) -> Result<(), String> {
    let (u, v) = s.axes();
    let [a, b] = u.domain();
    let [c, d] = v.domain();
    for j in 0..=8 {
        for i in 0..=8 {
            let p = s
                .jet_ordered(a + (b - a) * i as f64 / 8., c + (d - c) * j as f64 / 8., 2)
                .map_err(err)?;
            points.push(p[0][0]);
            jets.extend([
                (1, p[1][0]),
                (1, p[0][1]),
                (2, p[2][0]),
                (2, p[1][1]),
                (2, p[0][2]),
            ]);
        }
    }
    Ok(())
}
fn st_hood(v: Variant) -> Result<Stability, String> {
    let original = [
        hood_edge(None, Some(0.)),
        hood_edge(None, Some(1.)),
        hood_edge(Some(0.), None),
        hood_edge(Some(1.), None),
    ];
    let edges = original
        .iter()
        .map(|c| v.curve(c))
        .collect::<Result<Vec<_>, _>>()?;
    let immutable = edges.clone();
    let normal = v.rot([0., 0., 1.]);
    let mut input = Fingerprint::default();
    for e in &edges {
        input.iso(e);
    }
    input.array(normal);
    let fit = coons_patch(&edges[0], &edges[1], &edges[2], &edges[3], normal).map_err(err)?;
    let mut max = 0.0_f64;
    let mut edge = 0.0_f64;
    let mut n = 0;
    for j in 0..=16 {
        for i in 0..=16 {
            let (u, w) = (i as f64 / 16., j as f64 / 16.);
            let p = fit
                .surface
                .jet_ordered(-2. + 6. * u, 3. + 4. * w, 0)
                .map_err(err)?[0][0];
            let d = gap(p, v.point(world(u, w, 1500., 1050.)));
            max = max.max(d);
            if i == 0 || j == 0 || i == 16 || j == 16 {
                edge = edge.max(d);
            }
            n += 1;
        }
    }
    let center = v.original_height(fit.surface.jet_ordered(1., 5., 0).map_err(err)?[0][0]);
    let mut positions = vec![];
    let mut jets = vec![];
    sampled(&fit.surface, &mut positions, &mut jets)?;
    Ok(Stability {
        row: Row {
            id: IDS[0],
            operation: "hood",
            expected: "accept",
            stations: n,
            valid: edges == immutable && fit.projected_normal_lower_bound > 0. && center > 50.,
            metrics: vec![
                metric("analytic_surface_gap", "mm", max, GAP_MM),
                metric("perimeter_gap", "mm", edge, GAP_MM),
                metric("center_crown_error", "mm", (center - 57.).abs(), GAP_MM),
            ],
        },
        input,
        positions,
        jets,
        observed: "accept",
        refusal_kind: None,
    })
}
fn st_character(v: Variant) -> Result<Stability, String> {
    let frozen = [side_support(0), side_support(1)];
    let seeds = frozen
        .iter()
        .map(|s| v.surface(s))
        .collect::<Result<Vec<_>, _>>()?;
    let immutable = seeds.clone();
    let original = [
        character_guide([100., 1100.], [250., 450.], 1.),
        character_guide([1100., 2100.], [450., 650.], 0.8),
    ];
    let source = original
        .iter()
        .map(|c| v.curve(c))
        .collect::<Result<Vec<_>, _>>()?;
    let immutable_source = source.clone();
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
    let normals = [v.rot([0., 0., 1.]), v.rot([0., 0., -1.])];
    let mut input = Fingerprint::default();
    for s in &seeds {
        input.surface(s);
    }
    for c in &source {
        input.iso(c);
    }
    for p in normals {
        input.array(p);
    }
    input.array(seam.widths);
    input.len(2);
    input.len(1);
    let fit = fit_network_chart_guides(&seeds, &[seam], &guides, &normals, GuideOptions::default())
        .map_err(err)?;
    let mut max = 0.0_f64;
    let mut n = 0;
    for (i, c) in source.iter().enumerate() {
        for j in 0..=32 {
            let t = 2. + 5. * j as f64 / 32.;
            let p = c.jet_ordered(t, 0).map_err(err)?[0];
            let q = original[i].jet_ordered(t, 0).map_err(err)?[0];
            let (u, w) = if i == 0 {
                (-2. + 4. * q[0] / 1100., 10. + 20. * q[1] / 900.)
            } else {
                (4. + 4. * (q[0] - 1100.) / 1100., 3. - 6. * q[1] / 900.)
            };
            max = max.max(gap(
                p,
                fit.patches[i].surface.jet_ordered(u, w, 0).map_err(err)?[0][0],
            ));
            n += 1;
        }
    }
    let s = &fit.seams[0];
    let ridge = v.original_height(
        fit.patches[0]
            .surface
            .jet_ordered(2., 20., 0)
            .map_err(err)?[0][0],
    );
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
    let mut positions = vec![];
    let mut jets = vec![];
    for p in &fit.patches {
        sampled(&p.surface, &mut positions, &mut jets)?;
    }
    Ok(Stability {
        row: Row {
            id: IDS[1],
            operation: "character",
            expected: "accept",
            stations: n,
            valid: seeds == immutable
                && source == immutable_source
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
        },
        input,
        positions,
        jets,
        observed: "accept",
        refusal_kind: None,
    })
}
fn st_aperture(v: Variant, bad: bool) -> Result<Stability, String> {
    let outer_center = [0.5, 0.5];
    let center = if bad {
        [0.8 + v.uv_delta, 0.5 - v.uv_delta]
    } else {
        [0.5 + v.uv_delta, 0.42 - v.uv_delta]
    };
    let radii = [0.19, 0.25];
    let outer = ellipse(outer_center, [0.46, 0.45]);
    let hole = ellipse(center, radii);
    let mut input = Fingerprint::default();
    input.radial(outer_center, &outer);
    input.radial(center, &hole);
    if bad {
        let result = RadialTrimRegion::new_topological(outer, vec![hole]);
        let refused = matches!(&result, Err(witness_x::Error::InvalidInput));
        let observed = if result.is_ok() { "accept" } else { "refuse" };
        let refusal_kind = result.as_ref().err().map(|e| format!("{e:?}"));
        return Ok(Stability {
            row: Row {
                id: IDS[4],
                operation: "negative aperture",
                expected: "refuse",
                stations: 1,
                valid: refused,
                metrics: vec![metric(
                    "invalid_geometry_accepted",
                    "boolean",
                    if result.is_ok() { 1. } else { 0. },
                    0.,
                )],
            },
            input,
            positions: vec![],
            jets: vec![],
            observed,
            refusal_kind,
        });
    }
    let region = RadialTrimRegion::new_topological(outer, vec![hole.clone()]).map_err(err)?;
    let source = v.surface(&fender_support())?;
    let immutable = source.clone();
    input.surface(&source);
    let face = CurvedTrimmedRegion::new(source.clone(), region.clone()).map_err(err)?;
    let mut max = 0.0_f64;
    let mut residual = 0.0_f64;
    let mut n = 0;
    let mut positions = vec![];
    let mut jets = vec![];
    for (j, arc) in hole.curves().iter().enumerate() {
        for i in 0..=24 {
            let t = 2. + 3. * i as f64 / 24.;
            let uv = arc.jet(t).map_err(err)?[0];
            let actual = face.boundary_jet(1, j, t).map_err(err)?;
            max = max.max(gap(v.point(fender_world(uv[0], uv[1])), actual[0]));
            residual = residual.max(
                (((uv[0] - center[0]) / radii[0]).powi(2)
                    + ((uv[1] - center[1]) / radii[1]).powi(2)
                    - 1.)
                    .abs(),
            );
            positions.push(actual[0]);
            jets.extend([(1, actual[1]), (2, actual[2])]);
            n += 1;
        }
    }
    let valid = source == immutable
        && region.classify(center).map_err(err)? == TrimLocation::Outside
        && region.classify([0.75, 0.5]).map_err(err)? == TrimLocation::Inside
        && region.classify([0.99, 0.99]).map_err(err)? == TrimLocation::Outside
        && face.jet(center[0], center[1]).is_err()
        && face.jet(0.75, 0.5).is_ok();
    Ok(Stability {
        row: Row {
            id: IDS[2],
            operation: "aperture",
            expected: "accept",
            stations: n,
            valid,
            metrics: vec![
                metric("lifted_trim_gap", "mm", max, GAP_MM),
                metric(
                    "ellipse_equation_residual",
                    "dimensionless",
                    residual,
                    UV_TOL,
                ),
            ],
        },
        input,
        positions,
        jets,
        observed: "accept",
        refusal_kind: None,
    })
}
fn st_ribbon(v: Variant) -> Result<Stability, String> {
    let frozen = stability_frozen_ribbon_face()?;
    let source = v.surface(frozen.surface())?;
    let mut outer = frozen.loops()[0].clone();
    if v.weight_scale != 1. {
        let c = &outer[0];
        let mut w = c.weights().to_vec();
        w[1] *= v.weight_scale;
        outer[0] = UvCurve::new(c.axis().clone(), c.poles().to_vec(), w).map_err(err)?;
    }
    let face = FreeTrimRegion::new(source.clone(), outer, vec![]).map_err(err)?;
    let immutable = face.clone();
    let span = [-1.5, 3.5];
    let offset = [0., 0.5];
    let mut input = Fingerprint::default();
    input.surface(&source);
    for c in &face.loops()[0] {
        input.uv(c);
    }
    input.array(span);
    input.array(offset);
    let strip = trim_edge_strip(&face, 0, 0, span, offset).map_err(err)?;
    let mut position = 0.0_f64;
    let mut tangent = 0.0_f64;
    let mut second = 0.0_f64;
    let mut n = 0;
    let mut positions = vec![];
    let mut jets = vec![];
    for i in 0..=16 {
        let t = span[0] + (span[1] - span[0]) * i as f64 / 16.;
        let g = face.loops()[0][0].jet(t).map_err(err)?;
        for j in 0..=8 {
            let s = j as f64 / 8.;
            let u = g[0][0];
            let w = g[0][1] + 0.5 * s;
            let a = (u - 2.) / 6.;
            let b = (w - 10.) / 10.;
            let p = strip.jet_ordered(t, s, 2).map_err(err)?;
            position = position.max(gap(p[0][0], v.point(side_world(u, w))));
            let du = [250., 0., (100. * a + 15. * b) / 6.];
            let dv = [0., 65., (40. * b + 15. * a) / 10.];
            let tg = std::array::from_fn(|k| du[k] * g[1][0] + dv[k] * g[1][1]);
            tangent = tangent
                .max(gap(p[1][0], v.vector(tg)))
                .max(gap(p[0][1], v.vector(dv.map(|x| x * 0.5))));
            second = second.max(gap(p[0][2], v.vector([0., 0., 0.1])));
            positions.push(p[0][0]);
            jets.extend([(1, p[1][0]), (1, p[0][1]), (2, p[0][2])]);
            n += 1;
        }
    }
    Ok(Stability {
        row: Row {
            id: IDS[3],
            operation: "ribbon",
            expected: "accept",
            stations: n,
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
        },
        input,
        positions,
        jets,
        observed: "accept",
        refusal_kind: None,
    })
}
fn st_run(i: usize, v: Variant) -> Result<Stability, String> {
    match i {
        0 => st_hood(v),
        1 => st_character(v),
        2 => st_aperture(v, false),
        3 => st_ribbon(v),
        4 => st_aperture(v, true),
        _ => unreachable!(),
    }
}
fn same_row(a: &Row, b: &Row) -> bool {
    a.id == b.id
        && a.operation == b.operation
        && a.expected == b.expected
        && a.stations == b.stations
        && a.valid == b.valid
        && a.metrics.len() == b.metrics.len()
        && a.metrics.iter().zip(&b.metrics).all(|(x, y)| {
            x.name == y.name
                && x.unit == y.unit
                && x.value.to_bits() == y.value.to_bits()
                && x.limit.to_bits() == y.limit.to_bits()
        })
}
fn same_points(a: &[Point], b: &[Point]) -> bool {
    a.len() == b.len()
        && a.iter()
            .zip(b)
            .all(|(x, y)| x.iter().zip(y).all(|(u, v)| u.to_bits() == v.to_bits()))
}
fn emit_metrics(kind: &str, id: &str, variant: &str, metrics: &[Metric]) {
    for m in metrics {
        println!(
            "{kind}\t{id}\t{variant}\t{}\t{}\t{:.17e}\t{:.17e}",
            m.name, m.unit, m.value, m.limit
        );
    }
}
fn compare(base: &Stability, s: &Stability, v: Variant) -> (bool, Vec<Metric>) {
    let finite = base
        .positions
        .iter()
        .chain(&s.positions)
        .flatten()
        .all(|x| x.is_finite())
        && base
            .jets
            .iter()
            .chain(&s.jets)
            .flat_map(|(_, p)| p)
            .all(|x| x.is_finite());
    let mut ok =
        finite && base.positions.len() == s.positions.len() && base.jets.len() == s.jets.len();
    let mut out = vec![];
    if v.id == "identity" || v.id == "repeat" {
        ok &= base.input.0 == s.input.0
            && same_row(&base.row, &s.row)
            && same_points(&base.positions, &s.positions)
            && base
                .jets
                .iter()
                .zip(&s.jets)
                .all(|((oa, a), (ob, b))| oa == ob && same_points(&[*a], &[*b]));
        out.push(metric(
            "bitwise_repeat_mismatch",
            "boolean",
            if ok { 0. } else { 1. },
            0.,
        ));
    }
    if !base.positions.is_empty() {
        let drift = base
            .positions
            .iter()
            .zip(&s.positions)
            .map(|(&a, &b)| gap(a, v.unrigid(b)))
            .fold(0., f64::max);
        out.push(metric(
            "physical_position_drift",
            "mm",
            if finite { drift } else { f64::NAN },
            if v.id == "perturb" { 0.2 } else { GAP_MM },
        ));
        // A perturbed aperture/ribbon changes native UV correspondence;
        // only independent analytic metric and actual physical drift apply.
        if v.id != "perturb" || !matches!(base.row.id, "WXPANEL-V1-P003" | "WXPANEL-V1-P004") {
            let p = base
                .positions
                .iter()
                .zip(&s.positions)
                .map(|(&a, &b)| gap(v.point(a), b))
                .fold(0., f64::max);
            let mut first: f64 = 0.;
            let mut second: f64 = 0.;
            let mut counts = [0; 2];
            for (&(oa, a), &(ob, b)) in base.jets.iter().zip(&s.jets) {
                if oa != ob || !(1..=2).contains(&oa) {
                    ok = false;
                    continue;
                }
                let j = gap(v.vector(a), b);
                if !j.is_finite() {
                    ok = false;
                    continue;
                }
                counts[oa - 1] += 1;
                if oa == 1 {
                    first = first.max(j);
                } else {
                    second = second.max(j);
                }
            }
            ok &= counts.iter().all(|&n| n > 0);
            out.push(metric(
                "invariant_position_gap",
                "mm",
                if finite { p } else { f64::NAN },
                GAP_MM,
            ));
            out.push(metric(
                "invariant_first_jet_gap",
                "mm/native_parameter",
                if finite { first } else { f64::NAN },
                GAP_MM,
            ));
            out.push(metric(
                "invariant_second_jet_gap",
                "mm/native_parameter_squared",
                if finite { second } else { f64::NAN },
                GAP_MM,
            ));
        }
    }
    ok &= out
        .iter()
        .all(|m| m.value.is_finite() && m.value <= m.limit);
    (ok, out)
}
fn main() {
    assert_eq!(VERSION, "WXPANEL-V1");
    let mut all = true;
    for (i, f) in matrix().into_iter().enumerate() {
        match (f(), f()) {
            (Ok(a), Ok(b)) => {
                let ok = a.pass() && b.pass() && same_row(&a, &b);
                all &= ok;
                println!("FROZEN\t{}\t{}\t{}\t{}", a.id, a.expected, a.stations, ok);
                emit_metrics("BASEMETRIC", a.id, "first", &a.metrics);
                emit_metrics("BASEMETRIC", a.id, "second", &b.metrics);
            }
            (a, b) => {
                all = false;
                println!("ERROR\t{}\tfrozen\t{:?} / {:?}", IDS[i], a, b);
            }
        }
    }
    for (i, id) in IDS.iter().enumerate() {
        let base = match st_run(i, VARIANTS[0]) {
            Ok(s) => s,
            Err(e) => {
                all = false;
                println!("ERROR\t{id}\tidentity\t{e:?}");
                continue;
            }
        };
        for v in VARIANTS {
            let s = match st_run(i, v) {
                Ok(s) => s,
                Err(e) => {
                    all = false;
                    println!("ERROR\t{id}\t{}\t{e:?}", v.id);
                    continue;
                }
            };
            let (stable, metrics) = compare(&base, &s, v);
            let valid = s.row.pass() && s.observed == s.row.expected && stable;
            all &= valid;
            println!(
                "ROW\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                s.row.id,
                v.id,
                s.row.expected,
                s.observed,
                valid,
                s.row.stations,
                s.positions.len(),
                s.jets.len()
            );
            println!("INPUT\t{}\t{}\t{}", s.row.id, v.id, s.input.hex());
            if let Some(kind) = &s.refusal_kind {
                println!("REFUSAL\t{}\t{}\t{}", s.row.id, v.id, kind);
            }
            emit_metrics("METRIC", s.row.id, v.id, &s.row.metrics);
            emit_metrics("STABILITY", s.row.id, v.id, &metrics);
        }
    }
    if !all {
        std::process::exit(1);
    }
}
