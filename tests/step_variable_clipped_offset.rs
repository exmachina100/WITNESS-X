use witness_x::{
    graph_lens::{
        build_variable_clipped_offset_shell, VariableClippedOffsetShell, VariableClippedOffsetSpec,
    },
    nurbs::{Axis, Surface},
    step::{export_variable_clipped_offset, Schema, StepFile, VariableClippedStepProvenance},
};
fn fixture(c: f64, sign: f64) -> (Surface, Surface, VariableClippedOffsetShell) {
    let q = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let p = [0., 0.5, 1.];
    let sq = [0., 0., 1.];
    let g = Surface::new(
        q.clone(),
        q,
        (0..3)
            .flat_map(|j| (0..3).map(move |i| [p[i], p[j], 0.25 * sq[i] + 0.125 * sq[j]]))
            .collect(),
        vec![1.; 9],
    )
    .unwrap();
    let s = Surface::new(
        Axis::new(1, vec![0., 0., 1., 1.]).unwrap(),
        Axis::new(1, vec![-1., -1., 2., 2.]).unwrap(),
        vec![[1., c, -1.], [c, 1., -1.], [1., c, 2.], [c, 1., 2.]],
        vec![1.; 4],
    )
    .unwrap();
    let r = build_variable_clipped_offset_shell(
        &g,
        &s,
        VariableClippedOffsetSpec {
            cut: c,
            displacement_u_mm: [0.0625, 0.09375, 0.1875].map(|x| x * sign),
            displacement_v_mm: [0.0625, 0.0625, 0.1875].map(|x| x * sign),
            tolerance_mm: 1e-8,
        },
    )
    .unwrap();
    (g, s, r)
}
#[test]
fn exact_seven_face_signed_variable_offset_roundtrip() {
    for (c, sign, volume) in [(0.5, 1., 553. / 3072.), (0.75, -1., 10229. / 49152.)] {
        let (g, s, x) = fixture(c, sign);
        let out = export_variable_clipped_offset(&x).unwrap();
        let e = &out.exchange;
        let p = StepFile::parse(&e.text).unwrap();
        assert_eq!(p.schema(), Schema::Ap242);
        assert_eq!(p.length_scale_mm().unwrap(), 1.);
        let r = p
            .variable_clipped_offset_solid(e.solid_id, out.provenance)
            .unwrap();
        assert!(r.solid.enclosure_verified());
        assert_eq!(
            r.solid.signed_displacement_coefficients_mm(),
            x.signed_displacement_coefficients_mm()
        );
        assert_eq!(r.solid.thickness_bounds_mm(), x.thickness_bounds_mm());
        assert_eq!(r.solid.volume_bounds_mm3(), x.volume_bounds_mm3());
        let [lo, hi] = r.solid.volume_bounds_mm3();
        assert!(lo <= volume && volume <= hi);
        assert_eq!(
            (
                r.faces.len(),
                r.edges.len(),
                r.vertices.len(),
                r.pcurves.len()
            ),
            (7, 15, 10, 30)
        );
        assert_eq!(r.faces, e.faces);
        assert_eq!(r.edges, e.edges);
        assert_eq!(r.vertices, e.vertices);
        assert_eq!(r.pcurves, e.pcurves);
        assert_eq!(
            p.nurbs_face(out.provenance.original_graph_face)
                .unwrap()
                .surface(),
            &g
        );
        assert_eq!(
            p.nurbs_face(out.provenance.original_cut_side_face)
                .unwrap()
                .surface(),
            &s
        );
        let original_cut = p.nurbs_face(out.provenance.original_cut_side_face).unwrap();
        // The real positive field has a turning-height upper trim. It is
        // monotone in native U, not V. Preserve its exact one-arc pcurve
        // and classify the actual interior using the alternate ray.
        if sign > 0. {
            let z = x.cut_seams[1].b.poles();
            assert!(z[1][1] < z[0][1] && z[1][1] < z[2][1]);
            let cut_native = x
                .shell()
                .faces()
                .iter()
                .find(|f| f.id == x.original_cut_side_face_id())
                .unwrap();
            assert!(witness_x::trim::MonotoneTrimLoop::new(
                [[0., 1.], [-1., 2.]],
                cut_native.region.loops()[0].clone()
            )
            .is_err());
        }
        assert_eq!(original_cut.domain().outer().curves().len(), 4);
        for k in 0..9 {
            let t = (k as f64 + 0.31) / 9.;
            let l = x.cut_seams[0].b.jet(t).unwrap()[0][1];
            let u = x.cut_seams[1].b.jet(t).unwrap()[0][1];
            assert_eq!(
                original_cut.classify([t, (l + u) * 0.5]).unwrap(),
                witness_x::trim::TrimLocation::Inside
            );
            assert_eq!(
                original_cut.classify([t, -0.9]).unwrap(),
                witness_x::trim::TrimLocation::Outside
            );
        }
        let mut source_gap = 0.0_f64;
        let mut stations = 0;
        for f in x.shell().faces() {
            let target = p.nurbs_face(e.faces[&f.id]).unwrap();
            let native = r
                .solid
                .shell()
                .faces()
                .iter()
                .find(|q| q.id == f.id)
                .unwrap();
            assert_eq!(native.region, f.region);
            assert_eq!(native.reversed, f.reversed);
            assert_eq!(target.surface(), f.region.surface());
            for (j, c) in f.region.loops()[0].iter().enumerate() {
                let [lo, hi] = c.axis().domain();
                for k in 0..9 {
                    let t = lo + (hi - lo) * (k as f64 + 0.37) / 9.;
                    let uv = c.jet(t).unwrap()[0];
                    let a = f.region.boundary_jet(0, j, t).unwrap()[0];
                    let b = target.surface().jet_ordered(uv[0], uv[1], 0).unwrap()[0][0];
                    source_gap = source_gap.max(
                        a.into_iter()
                            .zip(b)
                            .fold(0.0_f64, |m, (a, b)| m.hypot(a - b)),
                    );
                    stations += 1;
                }
            }
        }
        let shell = p.topological_shell(e.shell_id).unwrap();
        let mut seam = 0.0_f64;
        for edge in shell.edges() {
            for k in 0..9 {
                seam = seam.max(
                    shell
                        .seam_report(edge.id(), (k as f64 + 0.31) / 9., 0)
                        .unwrap()
                        .jet_gaps()[0],
                );
            }
        }
        assert!(source_gap < 1e-12 && seam < 1e-8);
        assert_eq!(stations, 270);
        eprintln!("C06 cut={c} sign={sign} xyz_edges=15 pcurves=30 source_stations={stations} source_gap={source_gap:.6e}mm seam_stations=135 seam_gap={seam:.6e}mm volume=[{lo:.16},{hi:.16}]");
    }
}
fn line_of(text: &str, id: u64) -> &str {
    text.lines()
        .find(|l| l.starts_with(&format!("#{id}=")))
        .unwrap()
}
fn refs(line: &str) -> Vec<u64> {
    line.split_once('=')
        .unwrap()
        .1
        .split('#')
        .skip(1)
        .map(|s| {
            s.chars()
                .take_while(|c| c.is_ascii_digit())
                .collect::<String>()
                .parse()
                .unwrap()
        })
        .collect()
}
fn damage_point(text: &str, id: u64, component: usize) -> String {
    let line = line_of(text, id);
    let coords = line
        .split_once("('',(")
        .unwrap()
        .1
        .split(')')
        .next()
        .unwrap();
    let mut xyz = coords.split(',').map(str::to_owned).collect::<Vec<_>>();
    let val = xyz[component].replace('E', "e").parse::<f64>().unwrap() + 1e-10;
    xyz[component] = format!("{val:.17e}").replace('e', "E");
    text.replace(line, &line.replace(coords, &xyz.join(",")))
}
#[test]
fn exact_import_refuses_damaged_xyz_pcurve_orientation_and_provenance() {
    let (_, _, x) = fixture(0.5, 1.);
    let out = export_variable_clipped_offset(&x).unwrap();
    let e = &out.exchange;
    let p = StepFile::parse(&e.text).unwrap();
    let bad = VariableClippedStepProvenance {
        original_cut_side_face: e.faces[&4],
        ..out.provenance
    };
    assert!(p.variable_clipped_offset_solid(e.solid_id, bad).is_err());
    let f = line_of(&e.text, out.provenance.original_cut_side_face);
    let flip = if f.ends_with(".T.);") {
        f.replace(".T.);", ".F.);")
    } else {
        f.replace(".F.);", ".T.);")
    };
    let damaged = StepFile::parse(&e.text.replace(f, &flip)).unwrap();
    assert!(damaged
        .variable_clipped_offset_solid(e.solid_id, out.provenance)
        .is_err());
    let edge = e.edges[&12];
    let wrapper = p.edge(edge).unwrap().curve_id();
    let geometry = refs(line_of(&e.text, wrapper))[0];
    let middle = refs(line_of(&e.text, geometry))[1];
    let changed = damage_point(&e.text, middle, 2);
    let damaged = StepFile::parse(&changed).unwrap();
    assert!(damaged.topological_shell(e.shell_id).is_ok());
    assert!(damaged
        .variable_clipped_offset_solid(e.solid_id, out.provenance)
        .is_err());
    let pc = e.pcurves[&(5, 12)];
    let rep = refs(line_of(&e.text, pc))[1];
    let curve = refs(line_of(&e.text, rep))[0];
    let control = refs(line_of(&e.text, curve))[1];
    let changed = damage_point(&e.text, control, 1);
    let damaged = StepFile::parse(&changed).unwrap();
    assert!(damaged.topological_shell(e.shell_id).is_ok());
    assert!(damaged
        .variable_clipped_offset_solid(e.solid_id, out.provenance)
        .is_err());
}
