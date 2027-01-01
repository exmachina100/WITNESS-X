use witness_x::{
    graph_lens::{NativeLoftSection, NativeRationalLoftSpec},
    nurbs::{Axis, IsoCurve},
    Point,
};
pub fn curve(p: Vec<Point>) -> IsoCurve {
    IsoCurve::new(
        Axis::new(2, vec![-3., -3., -3., 7., 7., 7.]).unwrap(),
        p,
        vec![0.5, 0.5, 1.],
    )
    .unwrap()
}
pub fn sections() -> Vec<NativeLoftSection> {
    vec![
        NativeLoftSection {
            station: -2.,
            curve: curve(vec![[3., 0., 1.], [3., 3., 1.], [0., 3., 1.]]),
        },
        NativeLoftSection {
            station: 3.,
            curve: curve(vec![[4., -1., 6.], [5., 3., 6.], [1., 4., 6.]]),
        },
        NativeLoftSection {
            station: 13.,
            curve: curve(vec![[2., 2., 16.], [3., 5., 16.], [-1., 5., 16.]]),
        },
    ]
}
pub fn spec(sign: i8) -> NativeRationalLoftSpec {
    NativeRationalLoftSpec {
        axial_gauge_axis: 2,
        axial_gauge_sign: sign,
        section_projection: [-1, 1, 0],
        position_tolerance_mm: 1e-8,
        first_jet_tolerance_mm_per_native_parameter: 1e-8,
        second_jet_tolerance_mm_per_native_parameter_squared: 1e-8,
    }
}
