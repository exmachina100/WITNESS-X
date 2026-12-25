use witness_x::energy::{patch_energy, surface_energy};
use witness_x::nurbs::{Axis, Surface};
use witness_x::{Error, Patch};

fn close(a: f64, b: f64, tolerance: f64) {
    assert!((a - b).abs() < tolerance, "{a} != {b}");
}

#[test]
fn planar_area_and_zero_bending_energy() {
    let poles = std::array::from_fn(|v| {
        std::array::from_fn(|u| [100.0 * u as f64 / 3.0, 120.0 * v as f64 / 3.0, 0.0])
    });
    let p = Patch::new(poles, [[1.0; 4]; 4]).unwrap();
    let e = patch_energy(&p, 1).unwrap();
    close(e.area_mm2, 12000.0, 1e-8);
    close(e.bending, 0.0, 1e-12);
    close(e.variation, 0.0, 1e-12);
    assert_eq!(e.samples, 25);
}

fn cylinder(radius: f64, height: f64, domain: [f64; 2]) -> Surface {
    let [a, b] = domain;
    let u = Axis::new(2, vec![a, a, a, b, b, b]).unwrap();
    let v = Axis::new(1, vec![-2.0, -2.0, 5.0, 5.0]).unwrap();
    let poles = [0.0, height]
        .into_iter()
        .flat_map(|z| [[radius, 0.0, z], [radius, radius, z], [0.0, radius, z]])
        .collect();
    let w = std::f64::consts::FRAC_1_SQRT_2;
    Surface::new(u, v, poles, vec![1.0, w, 1.0, 1.0, w, 1.0]).unwrap()
}

#[test]
fn exact_cylinder_reference_and_parameter_domain_invariance() {
    let a = surface_energy(&cylinder(50.0, 120.0, [0.0, 1.0]), 4).unwrap();
    let b = surface_energy(&cylinder(50.0, 120.0, [2.0, 7.0]), 4).unwrap();
    let area = std::f64::consts::FRAC_PI_2 * 50.0 * 120.0;
    close(a.area_mm2, area, 1e-7);
    close(a.bending, area / 2500.0, 1e-9);
    close(a.variation, 0.0, 1e-12);
    close(a.area_mm2, b.area_mm2, 1e-8);
    close(a.bending, b.bending, 1e-9);
    let bigger = surface_energy(&cylinder(100.0, 240.0, [0.0, 1.0]), 4).unwrap();
    close(bigger.area_mm2, 4.0 * a.area_mm2, 1e-7);
    close(bigger.bending, a.bending, 1e-9);
}

#[test]
fn integrates_nonuniform_spans_separately_and_rejects_singular_geometry() {
    let u = Axis::new(1, vec![0.0, 0.0, 0.2, 1.0, 1.0]).unwrap();
    let v = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let poles = [0.0, 40.0]
        .into_iter()
        .flat_map(|y| [[0.0, y, 0.0], [20.0, y, 0.0], [100.0, y, 0.0]])
        .collect();
    let s = Surface::new(u, v, poles, vec![1.0; 6]).unwrap();
    let e = surface_energy(&s, 2).unwrap();
    close(e.area_mm2, 4000.0, 1e-8);
    close(e.bending, 0.0, 1e-12);
    assert_eq!(e.samples, 200);
    assert_eq!(surface_energy(&s, 0), Err(Error::InvalidInput));
    let bad = Patch::new([[[0.0; 3]; 4]; 4], [[1.0; 4]; 4]).unwrap();
    assert_eq!(patch_energy(&bad, 1), Err(Error::Singular));
    assert_eq!(patch_energy(&bad, 17), Err(Error::InvalidInput));
}
