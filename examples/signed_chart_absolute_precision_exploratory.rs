//! Explicit exploratory stronger analytic absolute 1e-8 precision probe.
//! Run separately: cargo run --release --example signed_chart_absolute_precision_exploratory
//! Known RED on prior approximate bore cap trims. This is not a passing
//! acceptance claim or a replacement for the frozen physical comparator.
#[path = "../tests/fixtures/shell_solids.rs"]
mod shell_solids;
#[path = "../tests/fixtures/signed_app_bar.rs"]
mod signed_app_bar;
use signed_app_bar::app_bar;
use witness_x::{
    brep_boolean::NativeBooleanOperation::Difference,
    shell_boolean::{boolean_shells_flush, ShellBooleanOptions},
};

fn main() {
    let pi = std::f64::consts::PI;
    let a = app_bar([0., 0., 0.], 1., 1., false);
    let tool = app_bar([0., 0., -0.5], 0.4, 2., false);
    let b = app_bar([0., 0., 1.], 1., 1., true);
    let o = ShellBooleanOptions::default();
    let bore = boolean_shells_flush(&a, &tool, Difference, o).unwrap();
    let result = boolean_shells_flush(&b, &bore.shells()[0], Difference, o).unwrap();
    let m = result.measure();
    let v = (m.volume_mm3 - pi * 0.16).abs();
    let area = (m.area_mm2 - 2. * pi * 0.4 * 1.4).abs();
    let c =
        (m.centroid_mm[0].powi(2) + m.centroid_mm[1].powi(2) + (m.centroid_mm[2] - 0.5).powi(2))
            .sqrt();
    println!("EXPLORATORY absolute 1e-8 analytic precision: volume_gap={v:e} area_gap={area:e} centroid_gap={c:e}");
    assert!(v < 1e-8, "exploratory analytic volume gap {v:e}");
    assert!(area < 1e-8, "exploratory analytic area gap {area:e}");
    assert!(c < 1e-8, "exploratory analytic centroid gap {c:e}");
}
