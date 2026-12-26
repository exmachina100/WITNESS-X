use witness_x::network::{Edit, NetworkError};
use witness_x::nurbs::{Axis, Surface};
use witness_x::spline_network::{SplineDocument, SplineNetwork};
use witness_x::trim::{
    CurvedTrimDocument, CurvedTrimNetwork, CurvedTrimmedRegion, RadialTrimDomain, RadialTrimRegion,
    UvCurve,
};

fn surface() -> Surface {
    let axis = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    Surface::new(
        axis.clone(),
        axis,
        vec![
            [0.0; 3],
            [10.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
            [10.0, 10.0, 0.0],
        ],
        vec![1.0, 0.75, 0.75, 1.0],
    )
    .unwrap()
}

fn region() -> CurvedTrimmedRegion {
    let axis = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = [[0.25, 0.25], [0.75, 0.25], [0.75, 0.75], [0.25, 0.75]];
    let curves = (0..4)
        .map(|i| {
            UvCurve::new(
                axis.clone(),
                vec![points[i], points[(i + 1) % 4]],
                vec![1.0; 2],
            )
            .unwrap()
        })
        .collect();
    let outer = RadialTrimDomain::new([[0.0, 1.0]; 2], [0.5; 2], curves).unwrap();
    CurvedTrimmedRegion::new(surface(), RadialTrimRegion::new(outer, vec![]).unwrap()).unwrap()
}

fn poles(reverse: bool, lift: f64) -> Vec<Edit> {
    surface()
        .poles()
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let mut target = *p;
            if reverse {
                target[0] = 10.0 - target[0];
            }
            target[2] += lift;
            Edit::Pole {
                patch: 0,
                u: i % 2,
                v: i / 2,
                target,
            }
        })
        .collect()
}

#[test]
fn spline_normal_guard_survives_commit_undo_and_drag() {
    let network = SplineNetwork::new_sparse(vec![surface()], vec![]).unwrap();
    assert!(network.clone().with_projected_normals(vec![]).is_err());
    assert!(network
        .clone()
        .with_projected_normals(vec![[0.0; 3]])
        .is_err());
    assert!(network
        .clone()
        .with_projected_normals(vec![[0.0, 0.0, -1.0]])
        .is_err());
    let network = network
        .with_projected_normals(vec![[0.0, 0.0, 1.0]])
        .unwrap();
    let mut doc = SplineDocument::new(network).unwrap();
    let original = doc.network().surfaces().to_vec();
    assert!(matches!(
        doc.preview(&poles(true, 0.0)),
        Err(NetworkError::Geometry(_))
    ));
    let p = doc.preview(&poles(false, 2.0)).unwrap();
    doc.commit(p).unwrap();
    assert!(doc.preview(&poles(true, 0.0)).is_err());
    let drag = doc.prepare_drag(&poles(false, 2.0)).unwrap();
    let targets: Vec<_> = poles(true, 2.0)
        .iter()
        .map(|e| match e {
            Edit::Pole { target, .. } => *target,
            _ => unreachable!(),
        })
        .collect();
    assert!(drag.preview(&targets).is_err());
    drop(drag);
    doc.undo().unwrap();
    assert_eq!(doc.network().surfaces(), original);
    assert!(doc.preview(&poles(true, 0.0)).is_err());
}

#[test]
fn curved_trim_guard_survives_revision_and_rejects_orientation_flip() {
    let network = CurvedTrimNetwork::new(vec![region()], vec![], 0).unwrap();
    let network = network
        .with_projected_normals(vec![[0.0, 0.0, 1.0]])
        .unwrap();
    let mut doc = CurvedTrimDocument::new(network).unwrap();
    let original = doc.network().faces().to_vec();
    assert!(doc.preview(&poles(true, 0.0)).is_err());
    let p = doc.preview(&poles(false, 2.0)).unwrap();
    doc.commit(p).unwrap();
    assert!(doc.preview(&poles(true, 0.0)).is_err());
    doc.undo().unwrap();
    assert_eq!(doc.network().faces(), original);
    assert!(doc.preview(&poles(true, 0.0)).is_err());
}

#[test]
fn straight_trim_guard_survives_commit_and_undo() {
    use witness_x::trim::{TrimDocument, TrimDomain, TrimNetwork, TrimmedSurface};
    let domain = TrimDomain::new(
        [[0.0, 1.0]; 2],
        vec![[0.25, 0.25], [0.75, 0.25], [0.75, 0.75], [0.25, 0.75]],
        vec![],
    )
    .unwrap();
    let face = TrimmedSurface::new(surface(), domain).unwrap();
    let network = TrimNetwork::new(vec![face], vec![]).unwrap();
    let network = network
        .with_projected_normals(vec![[0.0, 0.0, 1.0]])
        .unwrap();
    let mut doc = TrimDocument::new(network).unwrap();
    let original = doc.network().faces().to_vec();
    assert!(doc.preview(&poles(true, 0.0)).is_err());
    let proposal = doc.preview(&poles(false, 2.0)).unwrap();
    doc.commit(proposal).unwrap();
    assert!(doc.preview(&poles(true, 0.0)).is_err());
    doc.undo().unwrap();
    assert_eq!(doc.network().faces(), original);
}
