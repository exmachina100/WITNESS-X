//! Native two-panel multiobjective alternatives; actual surface artifacts.
#[path = "../tests/support/multiverse_tradeoff_fixture.rs"]
mod fixture;
use std::{env, fmt::Write, fs, path::Path};
use witness_x::{
    exchange,
    multiverse::{generate_variants, generate_variants_with_preferences, VariantState},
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
    assert_eq!(
        args.len(),
        2,
        "Usage: native_multiverse_tradeoffs --out <directory>"
    );
    assert_eq!(args[0], "--out");
    let out = Path::new(&args[1]);
    fs::create_dir_all(out).unwrap();
    let (mut document, request, preferences) = fixture::tradeoff_fixture();
    let source = document.network().surfaces().to_vec();
    let set = generate_variants_with_preferences(&document, &request, &preferences).unwrap();
    let physical_only = generate_variants(&document, &request).unwrap();
    assert_eq!(set.ranked_ids().len(), 8);
    for &id in set.ranked_ids() {
        assert_eq!(set.candidate(id), physical_only.candidate(id));
    }
    assert_ne!(set.ranked_ids()[0], physical_only.ranked_ids()[0]);
    let mut section = String::from("variant,panel,native_u,x_mm,y_mm,z_mm\n");
    export_set(out, "source", &source, &mut section);
    let mut report = String::from("Witness X Multiverse native multiobjective tradeoff research\n");
    writeln!(
        report,
        "source_revision={} ranked_ids={:?} minimum_pairwise_rms_mm={:.17e}",
        set.source_revision(),
        set.ranked_ids(),
        set.minimum_pairwise_rms_mm().unwrap()
    )
    .unwrap();
    let mut table=String::from("id,rank,pareto_front,handle0_mm,handle1_mm,lock_conflict_mm,fairness,rms_displacement_mm,preference_rms_mm,max_lock_mm,max_target_mm,max_seam\n");
    let mut pref_table=String::from("id,preference_index,actual_x_mm,actual_y_mm,actual_z_mm,target_x_mm,target_y_mm,target_z_mm,error_mm,weight\n");
    writeln!(
        report,
        "physical_only_ranked_ids={:?} identical_native_candidates=true",
        physical_only.ranked_ids()
    )
    .unwrap();
    for r in set.reports() {
        writeln!(
            report,
            "id={} offsets_mm={:?} state={:?}",
            r.id, r.offsets_mm, r.state
        )
        .unwrap();
        if let VariantState::Feasible {
            metrics,
            rank,
            pareto_front,
        } = r.state
        {
            writeln!(
                table,
                "{},{},{},{},{},{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
                r.id,
                rank,
                pareto_front,
                r.offsets_mm[0],
                r.offsets_mm[1],
                r.offsets_mm[2],
                metrics.fairness,
                metrics.rms_displacement_mm,
                metrics.weighted_preference_rms_mm,
                metrics.max_lock_residual_mm,
                metrics.max_handle_residual_mm,
                metrics.max_seam_residual
            )
            .unwrap();
            for (i, p) in r.preference_residuals.iter().enumerate() {
                writeln!(
                    pref_table,
                    "{},{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
                    r.id,
                    i,
                    p.actual_mm[0],
                    p.actual_mm[1],
                    p.actual_mm[2],
                    p.target_mm[0],
                    p.target_mm[1],
                    p.target_mm[2],
                    p.error_mm,
                    p.weight
                )
                .unwrap();
            }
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
    fs::write(out.join("pareto.csv"), table).unwrap();
    fs::write(out.join("preferences.csv"), pref_table).unwrap();
    print!("{report}");
}
