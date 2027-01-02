use witness_x::{
    sewing::{NativeHoledTrimShell, NativeSewUse},
    shell_boolean::measure_shell,
    solid_fillet::{OrthogonalBoxSolid, SolidFilletError},
    trim::TrimLocation,
};
type P = [f64; 3];
fn sub(a: P, b: P) -> P {
    std::array::from_fn(|i| a[i] - b[i])
}
fn norm(a: P) -> f64 {
    a.into_iter().fold(0., f64::hypot)
}
fn dot(a: P, b: P) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn cross(a: P, b: P) -> P {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn coord(c: usize, n: usize) -> usize {
    (c >> n) & 1
}
fn sign(c: usize, n: usize) -> f64 {
    if coord(c, n) == 0 {
        -1.
    } else {
        1.
    }
}
fn signed_sample(shell: &NativeHoledTrimShell, e: NativeSewUse, t: f64) -> (P, P) {
    let face = shell.faces().iter().find(|x| x.id == e.face_id).unwrap();
    let (ring, i) = shell.ring_arc(e.face_id, e.arc_index).unwrap();
    let c = &face.region.loops()[ring][i];
    let [lo, hi] = c.axis().domain();
    let t = if face.arcs[e.arc_index].vertices == e.vertices {
        t
    } else {
        1. - t
    };
    let uv = c.jet(lo + (hi - lo) * t).unwrap()[0];
    let j = face.region.surface().jet_ordered(uv[0], uv[1], 1).unwrap();
    let n = cross(j[1][0], j[0][1]).map(|x| if face.reversed { -x } else { x });
    (j[0][0], n)
}
fn mass(size: P, r: f64) -> [f64; 2] {
    let [a, b, c] = size;
    let pi = std::f64::consts::PI;
    let l = a + b + c - 3. * r;
    let v = a * b * c - (1. - pi / 4.) * r * r * l - (1. - pi / 6.) * r.powi(3);
    let area = (a - r) * (b - r) + (a - r) * (c - r) + (b - r) * (c - r) + a * b + a * c + b * c
        - 3. * r * r * (1. - pi / 4.)
        + pi * r * l / 2.
        + pi * r * r / 2.;
    [v, area]
}
#[test]
fn selected_three_edges_one_true_g1_corner_all_orientations() {
    for (case, corner) in (0..8_usize).enumerate() {
        let lo = if corner % 2 == 0 {
            [17.25, -11.5, 5.75]
        } else {
            [0.; 3]
        };
        let size = [40., 30., 20.];
        let hi = std::array::from_fn(|i| lo[i] + size[i]);
        let r = 3.;
        let source = OrthogonalBoxSolid::new(lo, hi).unwrap();
        let saved = source.shell().faces().to_vec();
        let result = source.fillet_corner_edges(corner, r).unwrap();
        assert!(result.matches_source(&source));
        assert_eq!(source.shell().faces(), saved);
        let shell = result.shell();
        assert_eq!(
            (
                shell.faces().len(),
                shell.edges().len(),
                shell.vertex_count(),
                shell.euler_characteristic(),
                shell.genus()
            ),
            (10, 23, 15, 2, 0)
        );
        for old in &saved {
            let f = shell.faces().iter().find(|f| f.id == old.id).unwrap();
            assert_eq!(f.region.surface(), old.region.surface());
            assert_eq!(f.reversed, old.reversed);
            let n = ((f.id - 1) / 2) as usize;
            let u = (n + 1) % 3;
            let v = (n + 2) % 3;
            let near = [
                if coord(corner, u) == 1 {
                    1. - r / (2. * size[u])
                } else {
                    r / (2. * size[u])
                },
                if coord(corner, v) == 1 {
                    1. - r / (2. * size[v])
                } else {
                    r / (2. * size[v])
                },
            ];
            assert_eq!(f.region.classify([0.5, 0.5]).unwrap(), TrimLocation::Inside);
            // At selected-side planes this point is outside the inset
            // rectangle; at opposite end planes it lies in the retained
            // quarter disk. Test a point strictly outside the disk too.
            let selected_side = ((f.id - 1) % 2) as usize == coord(corner, n);
            assert_eq!(
                f.region.classify(near).unwrap(),
                if selected_side {
                    TrimLocation::Outside
                } else {
                    TrimLocation::Inside
                }
            );
            let p = [
                if coord(corner, u) == 1 {
                    1. - r / (10. * size[u])
                } else {
                    r / (10. * size[u])
                },
                if coord(corner, v) == 1 {
                    1. - r / (10. * size[v])
                } else {
                    r / (10. * size[v])
                },
            ];
            assert_eq!(f.region.classify(p).unwrap(), TrimLocation::Outside);
        }
        // Original unselected corner vertices and completely unaffected
        // original edges retain identity.
        for e in source.shell().edges() {
            if e.uses[0]
                .vertices
                .iter()
                .all(|&id| ((id as usize - 1) ^ corner).count_ones() >= 2)
            {
                assert!(shell.edges().iter().any(|x| x.id == e.id));
            }
        }
        for bit in 0..8 {
            let present = shell
                .edges()
                .iter()
                .any(|e| e.uses[0].vertices.contains(&(bit as u64 + 1)));
            assert_eq!(present, (bit ^ corner).count_ones() >= 2);
        }
        let m = measure_shell(shell).unwrap();
        let [v, a] = mass(size, r);
        assert!((m.volume_mm3 - v).abs() < 1e-6);
        assert!((m.area_mm2 - a).abs() < 1e-6);
        let high = |n: usize| 2 * n as u64 + coord(corner, n) as u64 + 1;
        let mut tangencies = 0;
        let mut sphere_pairs = std::collections::BTreeSet::new();
        let mut band_plane_pairs = std::collections::BTreeSet::new();
        let mut worst_gap = 0.0_f64;
        let mut worst_angle = 0.0_f64;
        let mut worst_lift = 0.0_f64;
        for e in shell.edges() {
            assert_eq!(
                e.uses[0].vertices,
                [e.uses[1].vertices[1], e.uses[1].vertices[0]]
            );
            assert!(e.evidence.lift_gap_bound_mm <= 1e-7);
            worst_lift = worst_lift.max(e.evidence.lift_gap_bound_mm);
            let [a, b] = e.uses.map(|x| x.face_id);
            let (f, g) = (a.min(b), a.max(b));
            let is_tangent = if (7..=9).contains(&f) && g == 10 {
                sphere_pairs.insert(f);
                true
            } else if f <= 6 && (7..=9).contains(&g) {
                let axial = (g - 7) as usize;
                let normal = ((f - 1) / 2) as usize;
                if normal != axial && f == high(normal) {
                    band_plane_pairs.insert((f, g));
                    true
                } else {
                    false
                }
            } else {
                false
            };
            if is_tangent {
                tangencies += 1;
            }
            for k in 0..=32 {
                let t = k as f64 / 32.;
                let (p, n) = signed_sample(shell, e.uses[0], t);
                let (q, o) = signed_sample(shell, e.uses[1], 1. - t);
                let gap = norm(sub(p, q));
                assert!(gap <= 1e-7);
                worst_gap = worst_gap.max(gap);
                if is_tangent {
                    let angle = norm(cross(n, o)).atan2(dot(n, o)).to_degrees();
                    assert!(angle <= 0.1, "face pair {f},{g}: {angle}");
                    worst_angle = worst_angle.max(angle);
                }
            }
        }
        assert_eq!(tangencies, 10);
        assert_eq!(sphere_pairs.len(), 3);
        assert_eq!(band_plane_pairs.len(), 6);
        let center = std::array::from_fn(|n| {
            if coord(corner, n) == 1 {
                hi[n] - r
            } else {
                lo[n] + r
            }
        });
        let mut radius_gap = 0.0_f64;
        let mut normal_gap = 0.0_f64;
        for f in shell.faces().iter().filter(|f| f.id >= 7) {
            for iu in 0..=8 {
                for iv in 0..=8 {
                    let u = iu as f64 / 8.;
                    let v = iv as f64 / 8.;
                    if f.id == 10 && u * u + v * v > 1. {
                        continue;
                    }
                    let j = f.region.surface().jet_ordered(u, v, 1).unwrap();
                    let p = j[0][0];
                    let mut d = sub(p, center);
                    if f.id < 10 {
                        d[(f.id - 7) as usize] = 0.;
                    }
                    for (k, d) in d.into_iter().enumerate() {
                        if f.id == 10 || k != (f.id - 7) as usize {
                            assert!(d * sign(corner, k) >= -1e-10);
                        }
                    }
                    let residual = (norm(d) - r).abs();
                    assert!(residual < 1e-10);
                    radius_gap = radius_gap.max(residual);
                    let n = cross(j[1][0], j[0][1]).map(|x| if f.reversed { -x } else { x });
                    let angle = norm(cross(n, d)).atan2(dot(n, d)).to_degrees();
                    assert!(angle <= 0.1);
                    normal_gap = normal_gap.max(angle);
                    println!(
                        "TRI_POINT {case} {} {iu} {iv} {:.17e} {:.17e} {:.17e}",
                        f.id, p[0], p[1], p[2]
                    );
                }
            }
        }
        println!("TRI_CASE {case} {corner} {lo:?} {hi:?} {r:.17e} {:.17e} {:.17e} {} {} {} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e}",m.volume_mm3,m.area_mm2,shell.faces().len(),shell.edges().len(),shell.vertex_count(),worst_lift,worst_gap,worst_angle,radius_gap,normal_gap);
    }
}
#[test]
fn selected_corner_invalid_requests_refuse_atomically() {
    let source = OrthogonalBoxSolid::new([0.; 3], [40., 30., 20.]).unwrap();
    let saved = source.shell().faces().to_vec();
    for (c, r) in [
        (8, 3.),
        (7, 0.),
        (3, -1.),
        (0, f64::NAN),
        (0, f64::INFINITY),
        (2, 20.),
        (7, 21.),
    ] {
        assert!(matches!(
            source.fillet_corner_edges(c, r),
            Err(SolidFilletError::InvalidInput)
        ));
    }
    assert_eq!(source.shell().faces(), saved);
}
