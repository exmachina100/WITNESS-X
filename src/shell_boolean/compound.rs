//! Boolean of compounds with closed inward cavity boundaries.
//!
//! Each connected shell is an embedded oriented boundary, as in the
//! single-shell operator. Different shells of one operand must be disjoint
//! or strictly nested. Their containment depth alternates positive/negative
//! orientation. Across operands the certified intersection graph may contain
//! at most one opposing shell per boundary. A crossing pair is reduced to
//! the existing strict two-shell solver by a local Boolean truth table.
//! Other boundaries are retained or reversed by their material occupancy.
use super::*;
use std::borrow::Cow;
use NativeBooleanOperation::{Difference, Intersection, Union};

/// A bounded pairwise workload, independent of the face-pair coverage budget.
const MAX_SHELLS: usize = 32;
const MAX_FACE_PAIRS: usize = 262_144;

/// Additional compound-specific failures. The original single-shell
/// operator's public error enum and its exhaustive match contract are unchanged.
#[derive(Clone, Debug, PartialEq)]
pub enum CompoundBooleanError {
    Shell(ShellBooleanError),
    /// A signed shell does not alternate orientation with containment depth.
    InvalidShellNesting {
        operand: usize,
        shell: usize,
        depth: usize,
    },
    /// Two shells of one operand cross, or one shell crosses several
    /// boundaries of the other operand; the compound lane cannot isolate it.
    CompoundBoundaryInteraction {
        operand: usize,
        shell: usize,
        opposite_shells: Vec<usize>,
    },
}
impl std::fmt::Display for CompoundBooleanError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "compound shell boolean: {self:?}")
    }
}
impl std::error::Error for CompoundBooleanError {}
impl From<ShellBooleanError> for CompoundBooleanError {
    fn from(e: ShellBooleanError) -> Self {
        Self::Shell(e)
    }
}
impl From<Error> for CompoundBooleanError {
    fn from(e: Error) -> Self {
        Self::Shell(ShellBooleanError::Geometry(e))
    }
}
type CR<T> = Result<T, CompoundBooleanError>;

struct Boundary<'a> {
    positive: Cow<'a, NativeHoledTrimShell>,
    sign: i32,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Relation {
    Separate,
    FirstInsideSecond,
    SecondInsideFirst,
    Cross,
}

fn validate_options(o: &ShellBooleanOptions) -> CR<()> {
    if !o.tolerance_mm.is_finite()
        || !(o.intersection.trace.curves.tolerance_mm..=0.01).contains(&o.tolerance_mm)
        || !(1..=1 << 24).contains(&o.coverage_budget)
    {
        return Err(ShellBooleanError::InvalidInput.into());
    }
    Ok(())
}

fn boundaries<'a>(
    shells: &'a [NativeHoledTrimShell],
    operand: usize,
    o: &ShellBooleanOptions,
) -> CR<Vec<Boundary<'a>>> {
    if shells.len() > MAX_SHELLS {
        return Err(ShellBooleanError::InvalidInput.into());
    }
    shells
        .iter()
        .map(|shell| {
            let m = measure_shell(shell)?;
            if !m.volume_mm3.is_finite()
                || !m.volume_estimated_error_mm3.is_finite()
                || m.volume_mm3.abs() <= m.volume_estimated_error_mm3
            {
                return Err(ShellBooleanError::InvalidOperand {
                    operand,
                    volume_mm3: m.volume_mm3,
                }
                .into());
            }
            Ok(if m.volume_mm3 > 0. {
                Boundary {
                    positive: Cow::Borrowed(shell),
                    sign: 1,
                }
            } else {
                Boundary {
                    positive: Cow::Owned(flipped(shell, o.tolerance_mm)?),
                    sign: -1,
                }
            })
        })
        .collect()
}

/// Every support/trim pair is checked with the unchanged strict branch
/// discovery and coverage check. A possible nontransverse contact is not
/// evidence of separation and propagates its existing typed refusal.
fn relation(
    a: &Boundary<'_>,
    b: &Boundary<'_>,
    o: &ShellBooleanOptions,
    budget: &mut usize,
) -> CR<Relation> {
    let a = &*a.positive;
    let b = &*b.positive;
    let cost = a
        .faces()
        .len()
        .checked_mul(b.faces().len())
        .ok_or(ShellBooleanError::InvalidInput)?;
    *budget = budget
        .checked_sub(cost)
        .ok_or(ShellBooleanError::InvalidInput)?;
    // Whole-shell outward support bounds cheaply distinguish disconnected
    // components. Every embedded interior lies in the boundary's AABB.
    let bounds = |shell: &NativeHoledTrimShell| -> CR<[Point; 2]> {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for face in shell.faces() {
            let q = SurfaceBounds::from_surface(face.region.surface())?;
            for k in 0..3 {
                lo[k] = lo[k].min(q.min()[k]);
                hi[k] = hi[k].max(q.max()[k]);
            }
        }
        Ok([lo, hi])
    };
    let [al, ah] = bounds(a)?;
    let [bl, bh] = bounds(b)?;
    if (0..3).any(|k| (al[k] - bh[k]).max(bl[k] - ah[k]).next_down() > o.tolerance_mm) {
        return Ok(Relation::Separate);
    }
    let ops = [Operand::new(a)?, Operand::new(b)?];
    for i in 0..a.faces().len() {
        for j in 0..b.faces().len() {
            if !face_pair(&ops[0], &ops[1], i, j, o)?.is_empty() {
                // Only detection is needed here. The crossing solver will
                // check all pairs, arrange, classify and sew the actual cut.
                return Ok(Relation::Cross);
            }
        }
    }
    let within = |x: usize| -> CR<bool> {
        for f in ops[x].shell.faces() {
            for c in f.region.loops().iter().flatten() {
                let uv = c.poles()[0];
                let q = f.region.surface().jet_ordered(uv[0], uv[1], 0)?[0][0];
                if let Some(answer) = measure::contains(ops[1 - x].shell, q, o.tolerance_mm)? {
                    return Ok(answer);
                }
            }
        }
        Err(ShellBooleanError::ContainmentUnresolved.into())
    };
    match (within(0)?, within(1)?) {
        (false, false) => Ok(Relation::Separate),
        (true, false) => Ok(Relation::FirstInsideSecond),
        (false, true) => Ok(Relation::SecondInsideFirst),
        (true, true) => Err(ShellBooleanError::ContainmentUnresolved.into()),
    }
}

/// Validate the signed containment forest, including deeper positive
/// islands. Shell embedding itself remains the same caller precondition
/// as `boolean_shells`; this does not certify a self-crossing support.
fn forest(
    boundaries: &[Boundary<'_>],
    operand: usize,
    o: &ShellBooleanOptions,
    budget: &mut usize,
) -> CR<()> {
    let n = boundaries.len();
    let mut contained = vec![vec![false; n]; n];
    for i in 0..n {
        for j in i + 1..n {
            match relation(&boundaries[i], &boundaries[j], o, budget)? {
                Relation::Separate => (),
                Relation::FirstInsideSecond => contained[i][j] = true,
                Relation::SecondInsideFirst => contained[j][i] = true,
                Relation::Cross => {
                    return Err(CompoundBooleanError::CompoundBoundaryInteraction {
                        operand,
                        shell: i,
                        opposite_shells: vec![j],
                    })
                }
            }
        }
    }
    for i in 0..n {
        let ancestors: Vec<_> = (0..n).filter(|&j| contained[i][j]).collect();
        let depth = ancestors.len();
        let error = || CompoundBooleanError::InvalidShellNesting {
            operand,
            shell: i,
            depth,
        };
        if boundaries[i].sign != if depth % 2 == 0 { 1 } else { -1 } {
            return Err(error());
        }
        // All ancestors must be linearly ordered; verify transitivity too.
        for &j in &ancestors {
            for &k in &ancestors {
                if j != k && !contained[j][k] && !contained[k][j] {
                    return Err(error());
                }
            }
            for k in 0..n {
                if contained[j][k] && !contained[i][k] {
                    return Err(error());
                }
            }
        }
    }
    Ok(())
}

impl NativeSolid {
    /// Construct a one-shell material solid. The shell must be outward
    /// oriented and embedded under the existing native operand contract.
    pub fn from_shell(shell: NativeHoledTrimShell) -> R<Self> {
        let solid = Self::single(shell, 0)?;
        let volume_mm3 = solid.measure().volume_mm3;
        if !volume_mm3.is_finite() || volume_mm3 <= 0. {
            return Err(ShellBooleanError::InvalidOperand {
                operand: 0,
                volume_mm3,
            });
        }
        Ok(solid)
    }

    /// Construct a solid from signed closed boundaries, preserving every
    /// original support, trim, orientation and identifier. Even containment
    /// depth is material boundary, odd depth inward void; disconnected
    /// components and nested islands are allowed. Empty input is empty solid.
    pub fn from_signed_shells(
        shells: Vec<NativeHoledTrimShell>,
        options: ShellBooleanOptions,
    ) -> CR<Self> {
        validate_options(&options)?;
        let boundaries = boundaries(&shells, 0, &options)?;
        let mut budget = MAX_FACE_PAIRS;
        forest(&boundaries, 0, &options, &mut budget)?;
        let mut indices = Vec::new();
        let parts = shells
            .into_iter()
            .enumerate()
            .map(|(i, s)| {
                let sources = own_sources(&s, 0);
                indices.push(sources.keys().map(|&id| (id, i)).collect());
                (s, sources)
            })
            .collect();
        let mut result = Self::new(parts)?;
        result.source_shells = indices;
        let m = result.measure();
        if !m.volume_mm3.is_finite()
            || (!result.shells().is_empty() && m.volume_mm3 <= 0.)
            || !m.area_mm2.is_finite()
            || m.area_mm2 < 0.
            || m.centroid_mm.iter().any(|x| !x.is_finite())
        {
            return Err(ShellBooleanError::InconsistentVolume {
                volume_mm3: m.volume_mm3,
            }
            .into());
        }
        Ok(result)
    }
}

fn apply(op: NativeBooleanOperation, a: bool, b: bool) -> bool {
    match op {
        Union => a || b,
        Intersection => a && b,
        Difference => a && !b,
    }
}

/// Crossing boundaries switch their own material on/off. On their two
/// geometric interiors, signed material bits are x or !x and y or !y.
/// The result is one of four primitive shell operations or its complement.
/// Complement reverses every result shell, not its charts or trim curves.
fn pair_operation(
    op: NativeBooleanOperation,
    signs: [i32; 2],
) -> (NativeBooleanOperation, bool, bool) {
    let mut values = [(false, false), (false, true), (true, false), (true, true)]
        .map(|(x, y)| apply(op, x == (signs[0] > 0), y == (signs[1] > 0)));
    let complement = values[0];
    if complement {
        values = values.map(|x| !x);
    }
    match values {
        [false, true, true, true] => (Union, false, complement),
        [false, false, false, true] => (Intersection, false, complement),
        [false, false, true, false] => (Difference, false, complement),
        [false, true, false, false] => (Difference, true, complement),
        _ => unreachable!("each Boolean depends on both independent material bits"),
    }
}

type Part = (
    NativeHoledTrimShell,
    BTreeMap<u64, NativeBooleanSourceFace>,
    BTreeMap<u64, usize>,
);

fn retained(
    s: &NativeHoledTrimShell,
    operand: usize,
    index: usize,
    reverse: bool,
    o: &ShellBooleanOptions,
) -> CR<Part> {
    let sources = own_sources(s, operand);
    let shell_indices = sources.keys().map(|&id| (id, index)).collect();
    let result = if reverse {
        flipped(s, o.tolerance_mm)?
    } else {
        s.clone()
    };
    Ok((result, sources, shell_indices))
}

fn pair_result(
    a: &Boundary<'_>,
    b: &Boundary<'_>,
    indices: [usize; 2],
    operation: NativeBooleanOperation,
    o: &ShellBooleanOptions,
) -> CR<Vec<Part>> {
    let (op, swap, reverse) = pair_operation(operation, [a.sign, b.sign]);
    let mut inputs = [&*a.positive, &*b.positive];
    if swap {
        inputs.swap(0, 1);
    }
    let result = boolean_shells(inputs[0], inputs[1], op, *o)?;
    let mut out = Vec::new();
    for (s, sources) in result.shells.into_iter().zip(result.sources) {
        let mut remapped = BTreeMap::new();
        let mut shell_indices = BTreeMap::new();
        for (id, mut source) in sources {
            if swap {
                source.operand = 1 - source.operand;
            }
            shell_indices.insert(id, indices[source.operand]);
            remapped.insert(id, source);
        }
        let s = if reverse {
            flipped(&s, o.tolerance_mm)?
        } else {
            s
        };
        out.push((s, remapped, shell_indices));
    }
    Ok(out)
}

/// Compound Boolean of signed native solids. Both single positive-shell
/// operands delegate unchanged to the explicit flush/contact path. For
/// multiple boundaries, each operand must be a strictly separated signed
/// containment forest and each boundary can cross at most one opposing
/// shell. Crossed pairs use the strict transverse solver; nontransverse
/// contact or unresolved nesting is refused. Multiple disjoint crossing
/// pairs, contained cavities, nested islands and empty solids are admitted.
/// This is not general simultaneous multi-boundary intersection or healing.
pub fn boolean_solids_flush(
    a: &NativeSolid,
    b: &NativeSolid,
    operation: NativeBooleanOperation,
    options: ShellBooleanOptions,
) -> CR<NativeSolid> {
    validate_options(&options)?;
    if let ([sa], [sb]) = (a.shells(), b.shells()) {
        return Ok(boolean_shells_flush(sa, sb, operation, options)?);
    }
    let input = [a, b];
    let bs = [
        boundaries(a.shells(), 0, &options)?,
        boundaries(b.shells(), 1, &options)?,
    ];
    let mut budget = MAX_FACE_PAIRS;
    for (i, boundaries) in bs.iter().enumerate() {
        forest(boundaries, i, &options, &mut budget)?;
    }
    let mut hits = [vec![vec![]; bs[0].len()], vec![vec![]; bs[1].len()]];
    let mut occupancy = [vec![0; bs[0].len()], vec![0; bs[1].len()]];
    for (i, x) in bs[0].iter().enumerate() {
        for (j, y) in bs[1].iter().enumerate() {
            match relation(x, y, &options, &mut budget)? {
                Relation::Separate => (),
                Relation::FirstInsideSecond => occupancy[0][i] += y.sign,
                Relation::SecondInsideFirst => occupancy[1][j] += x.sign,
                Relation::Cross => {
                    hits[0][i].push(j);
                    hits[1][j].push(i);
                }
            }
        }
    }
    for (operand, shell_hits) in hits.iter().enumerate() {
        for (shell, opposite_shells) in shell_hits.iter().enumerate() {
            if opposite_shells.len() > 1 {
                return Err(CompoundBooleanError::CompoundBoundaryInteraction {
                    operand,
                    shell,
                    opposite_shells: opposite_shells.clone(),
                });
            }
        }
    }
    let mut parts = Vec::new();
    for (operand, solid) in input.iter().enumerate() {
        for (i, shell) in solid.shells().iter().enumerate() {
            if let Some(&j) = hits[operand][i].first() {
                if operand == 0 {
                    parts.extend(pair_result(
                        &bs[0][i],
                        &bs[1][j],
                        [i, j],
                        operation,
                        &options,
                    )?);
                }
                continue;
            }
            let inside = match occupancy[operand][i] {
                0 => false,
                1 => true,
                _ => return Err(ShellBooleanError::ContainmentUnresolved.into()),
            };
            // Determine whether the original boundary still separates
            // result material, and whether its material-side reverses.
            let (outside, material) = if operand == 0 {
                (
                    apply(operation, false, inside),
                    apply(operation, true, inside),
                )
            } else {
                (
                    apply(operation, inside, false),
                    apply(operation, inside, true),
                )
            };
            if outside != material {
                parts.push(retained(shell, operand, i, outside, &options)?);
            }
        }
    }
    let mut shell_indices = Vec::new();
    let result_parts = parts
        .into_iter()
        .map(|(s, m, i)| {
            shell_indices.push(i);
            (s, m)
        })
        .collect();
    let mut result = NativeSolid::new(result_parts)?;
    result.source_shells = shell_indices;
    let result_boundaries = boundaries(result.shells(), 0, &options)?;
    forest(&result_boundaries, 0, &options, &mut budget)?;
    // Empty/empty Union is the only valid exception to the old positive
    // single-shell volume guard's nonempty-Union requirement.
    if a.shells().is_empty() && b.shells().is_empty() {
        return Ok(result);
    }
    Ok(flush_sane(
        result,
        [a.measure().volume_mm3, b.measure().volume_mm3],
        operation,
    )?)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn every_signed_pair_truth_table_matches_material_logic() {
        for op in [Union, Intersection, Difference] {
            for a in [-1, 1] {
                for b in [-1, 1] {
                    let (primitive, swap, reverse) = pair_operation(op, [a, b]);
                    for x in [false, true] {
                        for y in [false, true] {
                            let expected = apply(op, x == (a > 0), y == (b > 0));
                            let got = if swap {
                                apply(primitive, y, x)
                            } else {
                                apply(primitive, x, y)
                            };
                            assert_eq!(got != reverse, expected);
                        }
                    }
                }
            }
        }
    }
}
