//! Additive WK99-05 C27 actual native source/evidence exporter.
//! Original source data is separately encoded; independent reference
//! constructs its own loft from that source alone, never the native output.
#[path = "support/c27_same_law_fixture.rs"]
mod fixture;
use witness_x::{
    graph_lens::{
        loft_native_rational_sections, NativeLoftSection, NativeRationalLoftError,
        NativeRationalLoftSpec,
    },
    nurbs::{Axis, IsoCurve},
    trim::TrimLocation,
};

fn bits(x: f64) -> String {
    format!("{:016x}", x.to_bits())
}
fn values(p: impl IntoIterator<Item = f64>) -> String {
    p.into_iter().map(bits).collect::<Vec<_>>().join(",")
}
fn axis(id: &str, owner: &str, a: &Axis) {
    println!(
        "axis,{id},{owner},{},{}",
        a.degree(),
        values(a.knots().iter().copied())
    );
}
fn inputs(id: &str, sections: &[NativeLoftSection], spec: NativeRationalLoftSpec) {
    println!(
        "case,{id},{},{},{},{},{},{},{},{}",
        spec.axial_gauge_axis,
        spec.axial_gauge_sign,
        spec.section_projection[0],
        spec.section_projection[1],
        spec.section_projection[2],
        bits(spec.position_tolerance_mm),
        bits(spec.first_jet_tolerance_mm_per_native_parameter),
        bits(spec.second_jet_tolerance_mm_per_native_parameter_squared)
    );
    for (section, s) in sections.iter().enumerate() {
        println!("section,{id},{section},{}", bits(s.station));
        axis(id, &format!("source-{section}"), s.curve.axis());
        for (i, (&p, &w)) in s.curve.poles().iter().zip(s.curve.weights()).enumerate() {
            println!(
                "source_pole,{id},{section},{i},{}",
                values(p.into_iter().chain([w]))
            );
        }
    }
}
fn boundary(id: &str, name: &str, c: &IsoCurve) {
    let [lo, hi] = c.axis().domain();
    axis(id, name, c.axis());
    for (i, (&p, &w)) in c.poles().iter().zip(c.weights()).enumerate() {
        println!(
            "boundary_pole,{id},{name},{i},{}",
            values(p.into_iter().chain([w]))
        );
    }
    for i in 0..=32 {
        let t = lo + (hi - lo) * i as f64 / 32.;
        let p = c.jet_ordered(t, 0).unwrap()[0];
        println!("boundary_sample,{id},{name},{},{}", bits(t), values(p));
    }
}
fn positive(id: &str, input: Vec<NativeLoftSection>, spec: NativeRationalLoftSpec) {
    inputs(id, &input, spec);
    let q = loft_native_rational_sections(&input, spec).unwrap();
    assert_eq!(q.original_sections, input);
    let s = q.region.surface();
    axis(id, "native-u", s.axes().0);
    axis(id, "native-v", s.axes().1);
    for (i, (&p, &w)) in s.poles().iter().zip(s.weights()).enumerate() {
        println!("native_pole,{id},{i},{}", values(p.into_iter().chain([w])));
    }
    let c = q.certificate;
    assert!(c.injective_axial_gauge && c.nontranslational_source_shapes);
    println!(
        "certificate,{id},{},{},{},{},{},{}",
        c.section_count,
        c.native_v_cells,
        c.exact_interior_c2_joins,
        c.exact_station_rows,
        bits(c.section_projection_derivative_lower_mm_per_native_u),
        bits(c.jacobian_area_lower_mm2_per_native_uv)
    );
    let [ulo, uhi] = s.axes().0.domain();
    let [vlo, vhi] = s.axes().1.domain();
    let mut samples = vec![ulo, uhi];
    for i in 0..21 {
        samples.push(ulo + (uhi - ulo) * (i as f64 + 0.319) / 21.);
    }
    for u in samples {
        for (i, section) in input.iter().enumerate() {
            let j = section.curve.jet_ordered(u, 2).unwrap();
            println!(
                "source_sample,{id},{i},{},{}",
                bits(u),
                values(j[..3].iter().flatten().copied())
            );
        }
        for (cell, pair) in input.windows(2).enumerate() {
            for k in 0..=8 {
                let v = if k == 8 {
                    pair[1].station
                } else {
                    pair[0].station + (pair[1].station - pair[0].station) * k as f64 / 8.
                };
                let j = s.jet_ordered(u, v, 2).unwrap();
                let jets = j[0][0]
                    .into_iter()
                    .chain(j[1][0])
                    .chain(j[0][1])
                    .chain(j[2][0])
                    .chain(j[0][2])
                    .chain(j[1][1]);
                // cell index explicitly selects the independent one-sided
                // OCCT derivative. The native exact joined derivative is
                // compared on both adjacent sides of every original station.
                println!(
                    "surface_sample,{id},{cell},{},{},{}",
                    bits(u),
                    bits(v),
                    values(jets)
                );
            }
        }
    }
    boundary(id, "initial", &q.boundaries.initial_section);
    boundary(id, "terminal", &q.boundaries.terminal_section);
    boundary(id, "rail-u0", &q.boundaries.section_start_rail);
    boundary(id, "rail-u1", &q.boundaries.section_end_rail);
    assert_eq!(q.boundaries.ring_forward, [true, true, false, false]);
    for u in [ulo - 1., ulo, ulo + (uhi - ulo) / 2., uhi, uhi + 1.] {
        for v in [vlo - 1., vlo, vlo + (vhi - vlo) / 2., vhi, vhi + 1.] {
            let state = match q.region.classify([u, v]).unwrap() {
                TrimLocation::Inside => "inside",
                TrimLocation::Outside => "outside",
                TrimLocation::Boundary => "boundary",
            };
            println!("member,{id},{},{},{state}", bits(u), bits(v));
        }
    }
}
fn negative(id: &str, input: Vec<NativeLoftSection>, expect: NativeRationalLoftError) {
    let spec = fixture::spec(1);
    inputs(id, &input, spec);
    let actual = loft_native_rational_sections(&input, spec).unwrap_err();
    assert_eq!(actual, expect);
    println!("negative,{id}");
}
fn main() {
    positive("three-forward", fixture::sections(), fixture::spec(1));
    let mut reversed = fixture::sections();
    reversed.reverse();
    for (s, v) in reversed.iter_mut().zip([-2., 8., 13.]) {
        s.station = v;
    }
    positive("three-reversed", reversed, fixture::spec(-1));
    let mut four = fixture::sections();
    four.push(NativeLoftSection {
        station: 18.,
        curve: fixture::curve(vec![[3., -2., 21.], [4., 2., 21.], [-2., 4., 21.]]),
    });
    positive("four-forward", four, fixture::spec(1));

    use NativeRationalLoftError::*;
    let base = fixture::sections();
    let mut bad = base.clone();
    bad[1].curve = IsoCurve::new(
        base[1].curve.axis().clone(),
        base[1].curve.poles().to_vec(),
        vec![0.5, 0.75, 1.],
    )
    .unwrap();
    negative(
        "incompatible-weights",
        bad,
        IncompatibleSectionWeights { index: 1 },
    );
    let mut bad = base.clone();
    bad[1].station = 4.;
    negative("gauge-mismatch", bad, IncompatibleGaugeStation { index: 1 });
    let mut bad = base.clone();
    bad[1].curve = fixture::curve(vec![[4., -1., 6.], [5., 3., 6.25], [1., 4., 6.]]);
    negative("nonplanar-source", bad, NonplanarSection { index: 1 });
    let mut bad = base.clone();
    bad[1].curve = fixture::curve(vec![[4., -1., 6.], [0., 3., 6.], [4., -1., 6.]]);
    negative(
        "folded-section",
        bad,
        UnprovedSectionMonotonicity { index: 1 },
    );
    let mut bad = base.clone();
    for (i, s) in bad.iter_mut().enumerate() {
        let z = s.station + 3.;
        let x = i as f64;
        s.curve = fixture::curve(vec![[3. + x, 0., z], [3. + x, 3., z], [x, 3., z]]);
    }
    negative("translation-only", bad, TranslateOnly);
    let mut bad = base;
    bad[1].station = 4.;
    bad[1].curve = fixture::curve(vec![[4., -1., 7.], [5., 3., 7.], [1., 4., 7.]]);
    negative("inexact-station-fifth", bad, InexactArithmetic);
}
