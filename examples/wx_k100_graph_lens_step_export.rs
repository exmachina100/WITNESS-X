#[path = "../tests/support/graph_lens_step.rs"]
mod fixture;
use fixture::{curved_lens, layers};
use witness_x::{
    graph_lens::{graph_lens_boolean, GraphLensBooleanOp},
    step::export_graph_lens,
};
fn main() {
    let dir = std::env::args().nth(1).unwrap();
    std::fs::create_dir_all(&dir).unwrap();
    let mut samples = String::from("file,face,u,v,x,y,z\n");
    let mut manifest =
        String::from("case,operation,component,file,volume_min_mm3,volume_max_mm3\n");
    for i in 0..40 {
        let (la, lb) = layers(i);
        let a = curved_lens(i, la);
        let b = curved_lens(i, lb);
        for (op, label) in [
            (GraphLensBooleanOp::Union, "union"),
            (GraphLensBooleanOp::Intersection, "intersection"),
            (GraphLensBooleanOp::Difference, "difference"),
        ] {
            let r = graph_lens_boolean(&a, &b, op, 0.001).unwrap();
            for (j, c) in r.components.iter().enumerate() {
                let out = export_graph_lens(&c.solid).unwrap();
                let filename = format!("{i:02}-{label}-{j}.stp");
                std::fs::write(format!("{dir}/{filename}"), out.text).unwrap();
                let [lo, hi] = c.solid.volume_bounds_mm3();
                manifest += &format!("{i},{label},{j},{filename},{lo:.17e},{hi:.17e}\n");
                for face in c.solid.shell().faces() {
                    let s = face.region.surface();
                    let u = s.axes().0.domain();
                    let v = s.axes().1.domain();
                    for l in 0..=6 {
                        for k in 0..=6 {
                            let u = if k == 6 {
                                u[1]
                            } else {
                                u[0] + (u[1] - u[0]) * k as f64 / 6.
                            };
                            let v = if l == 6 {
                                v[1]
                            } else {
                                v[0] + (v[1] - v[0]) * l as f64 / 6.
                            };
                            let [x, y, z] = s.jet_ordered(u, v, 0).unwrap()[0][0];
                            samples += &format!(
                                "{filename},{},{u:.17e},{v:.17e},{x:.17e},{y:.17e},{z:.17e}\n",
                                face.id
                            );
                        }
                    }
                }
            }
        }
    }
    std::fs::write(format!("{dir}/manifest.csv"), manifest).unwrap();
    std::fs::write(format!("{dir}/samples.csv"), samples).unwrap();
}
