//! Native two-panel constrained alternatives; actual surface artifact.
#[path = "../tests/support/multiverse_fixture.rs"]
mod fixture;
use std::{env, fmt::Write, fs, path::Path};
use witness_x::{
    exchange,
    multiverse::{generate_variants, VariantState},
    nurbs::Surface,
    step::export_surface,
};

fn export_set(out: &Path, label: &str, surfaces: &[Surface], section: &mut String) {
    for (panel, s) in surfaces.iter().enumerate() {
        let bytes = exchange::encode(s);
        assert_eq!(exchange::decode(&bytes).unwrap(), *s);
        fs::write(out.join(format!("{label}-panel{panel}.wxn")), bytes).unwrap();
        fs::write(
            out.join(format!("{label}-panel{panel}.step")),
            export_surface(s),
        )
        .unwrap();
        for i in 0..=80 {
            let u = i as f64 / 80.;
            let p = s.jet_ordered(u, 0.5, 0).unwrap()[0][0];
            writeln!(
                section,
                "{label},{panel},{u:.17e},{:.17e},{:.17e},{:.17e}",
                p[0], p[1], p[2]
            )
            .unwrap();
        }
    }
}
fn main() {
    let args: Vec<_> = env::args().skip(1).collect();
    assert_eq!(args.len(), 2, "Usage: native_multiverse --out <directory>");
    assert_eq!(args[0], "--out");
    let out = Path::new(&args[1]);
    fs::create_dir_all(out).unwrap();
    let (mut document, request) = fixture::fixture();
    let source = document.network().surfaces().to_vec();
    let set = generate_variants(&document, &request).unwrap();
    assert_eq!(set.ranked_ids().len(), 3);
    let mut section = String::from("variant,panel,native_u,x_mm,y_mm,z_mm\n");
    export_set(out, "source", &source, &mut section);
    let mut report = String::from("Witness X Multiverse native constrained variant research\n");
    writeln!(
        report,
        "source_revision={} ranked_ids={:?} minimum_pairwise_rms_mm={:.17e}",
        set.source_revision(),
        set.ranked_ids(),
        set.minimum_pairwise_rms_mm().unwrap()
    )
    .unwrap();
    for r in set.reports() {
        writeln!(
            report,
            "id={} offsets_mm={:?} state={:?}",
            r.id, r.offsets_mm, r.state
        )
        .unwrap();
        if let VariantState::Feasible { .. } = r.state {
            let candidate = set.candidate(r.id).unwrap();
            export_set(
                out,
                &format!("variant{:02}", r.id),
                &candidate.surfaces,
                &mut section,
            );
        }
    }
    let winner = set.ranked_ids()[0];
    let selected = set.candidate(winner).unwrap().surfaces.clone();
    set.commit(&mut document, winner).unwrap();
    assert_eq!(document.network().surfaces(), selected);
    document.undo().unwrap();
    assert_eq!(document.network().surfaces(), source);
    writeln!(
        report,
        "selected_id={winner} revision_after_commit_and_undo={} exact_rollback=true",
        document.revision()
    )
    .unwrap();
    fs::write(out.join("manifest.txt"), &report).unwrap();
    fs::write(out.join("section.csv"), section).unwrap();
    print!("{report}");
}
