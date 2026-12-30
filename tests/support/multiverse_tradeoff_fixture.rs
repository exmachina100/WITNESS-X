#[path = "multiverse_fixture.rs"]
mod initial;
use witness_x::{
    multiverse::{HandleSweep, MultiverseRequest, PreferenceTarget},
    spline_network::SplineDocument,
};
pub fn tradeoff_fixture() -> (SplineDocument, MultiverseRequest, Vec<PreferenceTarget>) {
    let (doc, mut request) = initial::fixture();
    request.handles = vec![
        HandleSweep {
            patch: 0,
            uv: [1., 0.5],
            direction: [0., 0., 1.],
            levels_mm: vec![-3., 0., 3., 3., 60.],
        },
        HandleSweep {
            patch: 1,
            uv: [0.5, 0.5],
            direction: [0., 0., 1.],
            levels_mm: vec![-3., 0., 3.],
        },
        HandleSweep {
            patch: 0,
            uv: [0., 0.5],
            direction: [0., 0., 1.],
            levels_mm: vec![0., 1.],
        },
    ];
    let preferences = vec![
        PreferenceTarget {
            patch: 0,
            uv: [1., 0.5],
            preferred_offset_mm: [0., 0., 3.],
            weight: 2.,
        },
        PreferenceTarget {
            patch: 1,
            uv: [0.5, 0.5],
            preferred_offset_mm: [0., 0., -3.],
            weight: 1.,
        },
        // Unswept native point evaluates coupled shape away from either handle.
        PreferenceTarget {
            patch: 0,
            uv: [0.5, 0.5],
            preferred_offset_mm: [0., 0., 1.5],
            weight: 0.5,
        },
        // Deliberately unachievable preference at protected point: report its
        // error, never relax the protected source row.
        PreferenceTarget {
            patch: 0,
            uv: [0., 0.5],
            preferred_offset_mm: [0., 0., 1.],
            weight: 0.25,
        },
    ];
    (doc, request, preferences)
}
