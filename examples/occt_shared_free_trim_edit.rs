//! Export the actual original and edited support/trim bit records for an
//! independent rational surface and pcurve reconstruction. No geometry is fitted.
#[path = "../tests/support/c07_free_trim_fixture.rs"]
mod fixture;
use witness_x::trim::{
    partition_free_region_by_closed_pcurves, partition_free_region_by_open_pcurves, FreeTrimRegion,
    SharedFreeTrimDocument, SharedFreeTrimEdit, SharedRegionId, SharedSupportId, TrimLocation,
};
fn bits(x: f64) -> String {
    format!("{:016x}", x.to_bits())
}
fn values(values: impl IntoIterator<Item = f64>) -> String {
    values.into_iter().map(bits).collect::<Vec<_>>().join(",")
}
fn emit(case: &str, phase: &str, region: &str, f: &FreeTrimRegion) {
    let s = f.surface();
    let (u, v) = s.axes();
    println!(
        "axis,{case},{phase},{region},u,{},{}",
        u.degree(),
        values(u.knots().iter().copied())
    );
    println!(
        "axis,{case},{phase},{region},v,{},{}",
        v.degree(),
        values(v.knots().iter().copied())
    );
    for (i, (&p, &w)) in s.poles().iter().zip(s.weights()).enumerate() {
        println!(
            "pole,{case},{phase},{region},{i},{}",
            values(p.into_iter().chain([w]))
        );
    }
    for (i, ring) in f.loops().iter().enumerate() {
        for (j, arc) in ring.iter().enumerate() {
            println!(
                "arcaxis,{case},{phase},{region},{i},{j},{},{}",
                arc.axis().degree(),
                values(arc.axis().knots().iter().copied())
            );
            for (k, (&p, &w)) in arc.poles().iter().zip(arc.weights()).enumerate() {
                println!(
                    "arcpole,{case},{phase},{region},{i},{j},{k},{}",
                    values(p.into_iter().chain([w]))
                );
            }
            let [lo, hi] = arc.axis().domain();
            for k in 0..=32 {
                let t = lo + (hi - lo) * k as f64 / 32.;
                let p = arc.jet(t).unwrap();
                let xyz = arc.lifted_jet(s, t).unwrap();
                println!(
                    "station,{case},{phase},{region},{i},{j},{},{},{}",
                    bits(t),
                    values(p[0].into_iter().chain(p[1])),
                    values(xyz[0].into_iter().chain(xyz[1]))
                );
            }
        }
    }
    for i in 0..31 {
        for j in 0..31 {
            let uv = [(i as f64 + 0.33) * 10. / 31., (j as f64 + 0.41) * 10. / 31.];
            let state = match f.classify(uv).unwrap() {
                TrimLocation::Inside => "inside",
                TrimLocation::Outside => "outside",
                TrimLocation::Boundary => "boundary",
            };
            println!("member,{case},{phase},{region},{},{state}", values(uv));
        }
    }
}
fn main() {
    let ids = [SharedRegionId(705), SharedRegionId(709)];
    let support = SharedSupportId(701);
    for (case, closed) in [("open", false), ("closed", true)] {
        let source = fixture::source();
        let partition = if closed {
            partition_free_region_by_closed_pcurves(&source, &fixture::closed_path()).unwrap()
        } else {
            let (cut, picks) = fixture::open_path(&source);
            partition_free_region_by_open_pcurves(&source, &cut, picks).unwrap()
        };
        let mut doc = SharedFreeTrimDocument::new(
            support,
            ids,
            source.clone(),
            partition,
            [0., 0., 1.],
            &[[0, 0], [2, 2]],
        )
        .unwrap();
        let mut p = source.surface().poles()[4];
        p[2] += 0.3;
        emit(case, "original", "whole", &source);
        for (id, label) in ids.into_iter().zip(["first", "second"]) {
            emit(case, "original", label, doc.region(id).unwrap().region());
        }
        let proposal = doc
            .preview(&[SharedFreeTrimEdit::SupportPole {
                support,
                u: 1,
                v: 1,
                target: p,
            }])
            .unwrap();
        println!("target,{case},{}", values(p));
        doc.commit(proposal).unwrap();
        let edited = FreeTrimRegion::new(
            doc.support().clone(),
            source.loops()[0].clone(),
            source.loops()[1..].to_vec(),
        )
        .unwrap();
        emit(case, "edited", "whole", &edited);
        for (id, label) in ids.into_iter().zip(["first", "second"]) {
            emit(case, "edited", label, doc.region(id).unwrap().region());
        }
    }
}
