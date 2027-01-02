//! Explains, apart from the solver, why corner data may contradict each other.
//!
//! Nothing here is called by a solve. The solver keeps its own typed error,
//! and no value measured here can admit or refuse a patch.
use super::*;

/// The first prescribed derivative at a patch corner on which two sources
/// differ. `derivative` counts inward derivatives in U and V per unit edge
/// fraction, so the numbers do not depend on the parameter domains.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct CornerConflict {
    /// The U edge and the V edge that meet there.
    pub corner: [Edge; 2],
    pub side: usize,
    /// The other side, or `None` for the locked candidate boundary.
    pub against: Option<usize>,
    pub derivative: [usize; 2],
    pub gap_mm: f64,
    /// Between both faces, or between the boundary and the face. `None` if a
    /// direction is undefined.
    pub angle_deg: Option<f64>,
}

/// Derivatives at one corner as `[inward in U][inward in V]`, per unit edge
/// fraction, through total order three.
type CornerJet = [[Point; 4]; 4];

/// Rescale a jet of a surface by the signed widths of its two parameters.
fn scaled(j: &crate::Jet, x: f64, y: f64) -> CornerJet {
    std::array::from_fn(|a| {
        std::array::from_fn(|b| {
            if a + b > 3 {
                return [0.; 3];
            }
            let f = x.powi(a as i32) * y.powi(b as i32);
            j[a][b].map(|c| c * f)
        })
    })
}

/// Difference of two derivatives if it rules out an exact join. Fails if it
/// cannot be represented, instead of reporting an unusable number.
fn gap(x: Point, y: Point) -> Result<Option<f64>, Error> {
    let size = crate::norm(x).max(crate::norm(y)).max(1.);
    let gap = crate::distance(x, y);
    if !(size.is_finite() && gap.is_finite()) || x.iter().chain(&y).any(|c| !c.is_finite()) {
        return Err(Error::InvalidInput);
    }
    Ok((gap > ROW_JUMP * size).then_some(gap))
}

/// Unit vector, scaled first so that no square overflows or vanishes.
pub(super) fn unit(x: Point) -> Option<Point> {
    let m = x.iter().fold(0_f64, |m, c| m.max(c.abs()));
    if m == 0. || x.iter().any(|c| !c.is_finite()) {
        return None;
    }
    let y = x.map(|c| c / m);
    let n = crate::norm(y);
    Some(y.map(|c| c / n))
}
fn normal(j: &CornerJet) -> Option<Point> {
    unit(crate::cross(unit(j[1][0])?, unit(j[0][1])?))
}

/// Compare the data that the candidate boundaries and the faces prescribe at
/// the four corners, through total order three.
///
/// `Ok(None)` means that no contradiction was found there. It does not mean
/// that a patch exists: total order four, where two G2 sides also meet, is
/// not compared. Inputs are checked as in `match_certified_knotted_sides`. An
/// error means that the data could not be measured with finite numbers.
pub fn measure_corner_conflict(
    candidate: &Surface,
    matches: &[NeighborSideMatch<'_>],
    normal_direction: Point,
) -> Result<Option<CornerConflict>, KnottedSideError> {
    let prepared = prepare_all(candidate, matches, normal_direction)?;
    let domains = [candidate.axes().0.domain(), candidate.axes().1.domain()];
    for corner in [
        [Edge::UMin, Edge::VMin],
        [Edge::UMax, Edge::VMin],
        [Edge::UMin, Edge::VMax],
        [Edge::UMax, Edge::VMax],
    ] {
        let last = [corner[0] == Edge::UMax, corner[1] == Edge::VMax];
        let inward = last.map(|l| if l { -1. } else { 1. });
        let at: [f64; 2] = std::array::from_fn(|i| domains[i][usize::from(last[i])]);
        let width: [f64; 2] = std::array::from_fn(|i| inward[i] * (domains[i][1] - domains[i][0]));
        let rail = scaled(&candidate.jet(at[0], at[1])?, width[0], width[1]);

        // What each side prescribes here: its order and its inward jet.
        let mut faces = [None, None];
        for (side, (m, p)) in matches.iter().zip(&prepared).enumerate() {
            let Some(across) = corner.iter().position(|e| *e == m.candidate_edge) else {
                continue;
            };
            let along = 1 - across;
            let k = if last[along] { m.segments.len() - 1 } else { 0 };
            let axis = p.strips[k].axes().0;
            let j = p.strips[k].jet(axis.domain()[usize::from(last[along])], 0.)?;
            // The strip runs along the edge and away from the patch.
            let own = scaled(&j, inward[along], -m.greatest());
            let jet: CornerJet = if across == 1 {
                own
            } else {
                std::array::from_fn(|a| std::array::from_fn(|b| own[b][a]))
            };
            faces[across] = Some((side, m.segments[k].segment.order, jet));
        }
        for total in 1..=3 {
            for a in 0..=total {
                let b = total - a;
                // A U side prescribes [1..=order][any], a V side [any][1..=order].
                let given = |across: usize| {
                    faces[across]
                        .as_ref()
                        .filter(|f| (1..=f.1).contains(&[a, b][across]))
                };
                let (side, x, against, y) = match (given(0), given(1)) {
                    (Some(f), Some(g)) => (f.0, &f.2, Some(g.0), &g.2),
                    (Some(f), None) if b == 0 => (f.0, &f.2, None, &rail),
                    (None, Some(g)) if a == 0 => (g.0, &g.2, None, &rail),
                    _ => continue,
                };
                let Some(gap_mm) = gap(x[a][b], y[a][b])? else {
                    continue;
                };
                let angle = normal(x).and_then(|n| {
                    Some(if against.is_some() {
                        let m = normal(y)?;
                        crate::norm(crate::cross(n, m)).atan2(dot(n, m))
                    } else {
                        let t = unit(if a > 0 { rail[1][0] } else { rail[0][1] })?;
                        dot(n, t).abs().atan2(crate::norm(crate::cross(n, t)))
                    })
                });
                return Ok(Some(CornerConflict {
                    corner,
                    side,
                    against,
                    derivative: [a, b],
                    gap_mm,
                    angle_deg: angle.map(f64::to_degrees),
                }));
            }
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unusable_numbers_are_errors_and_never_a_measurement() {
        let one = [1., 0., 0.];
        for bad in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN, f64::MAX] {
            assert_eq!(gap([bad, bad, 0.], one), Err(Error::InvalidInput));
            assert_eq!(gap(one, [0., bad, bad]), Err(Error::InvalidInput));
        }
        // Each side is finite, their difference is not.
        assert_eq!(
            gap([1e308, 0., 0.], [-1e308, 0., 0.]),
            Err(Error::InvalidInput)
        );
        assert_eq!(gap(one, one), Ok(None));
        assert_eq!(gap(one, [1., 1e-3, 0.]), Ok(Some(1e-3)));
        // An overflowing rescale reaches the same guard.
        let mut j = crate::Jet::default();
        j[3][0] = [1e300, 0., 0.];
        let s = scaled(&j, 1e9, 1.);
        assert_eq!(gap(s[3][0], one), Err(Error::InvalidInput));
    }

    #[test]
    fn directions_survive_extreme_sizes_and_vanish_honestly() {
        for m in [1e-300, 1., 1e300] {
            let u = unit([3. * m, 4. * m, 0.]).unwrap();
            assert!((u[0] - 0.6).abs() < 1e-15 && (u[1] - 0.8).abs() < 1e-15);
        }
        assert_eq!(unit([0.; 3]), None);
        assert_eq!(unit([f64::NAN, 1., 0.]), None);
        // Parallel derivatives have no normal.
        let mut j: CornerJet = [[[0.; 3]; 4]; 4];
        j[1][0] = [1., 0., 0.];
        j[0][1] = [2., 0., 0.];
        assert_eq!(normal(&j), None);
    }
}
