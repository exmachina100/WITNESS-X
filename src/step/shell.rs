//! Bounded, orientable curved shell incidence. No volume or intersection claims.
use super::{curved::compare_edge, list, reference, StepError, StepFile, R};
use std::collections::{BTreeMap, BTreeSet};

/// Sorted source identities, with directed boundary cycles starting at their least edge ID.
#[derive(Clone, Debug, PartialEq)]
pub struct CurvedShellReport {
    pub shell_id: u64,
    pub closed: bool,
    pub face_ids: Vec<u64>,
    pub vertex_count: usize,
    pub edge_count: usize,
    pub shared_edges: Vec<u64>,
    pub boundary_edges: Vec<u64>,
    pub boundary_loops: Vec<Vec<u64>>,
    /// Largest 21-point diagnostic over paired edges, absent for an isolated face.
    pub max_sample_gap_mm: Option<f64>,
}

// A corner connects its incoming edge to its outgoing edge. Opposite traversal
// makes a manifold link a single directed path (rim) or cycle (interior).
fn validate_link(corners: &[(u64, u64)]) -> R<()> {
    let mut next = BTreeMap::new();
    let mut targets = BTreeSet::new();
    for &(a, b) in corners {
        if a == b || next.insert(a, b).is_some() || !targets.insert(b) {
            return Err(StepError::Malformed);
        }
    }
    let mut current = *next
        .keys()
        .find(|k| !targets.contains(k))
        .or_else(|| next.keys().next())
        .ok_or(StepError::Malformed)?;
    while let Some(to) = next.remove(&current) {
        current = to;
    }
    if next.is_empty() {
        Ok(())
    } else {
        Err(StepError::Malformed)
    }
}

fn cycles(mut free: BTreeMap<u64, (u64, u64)>) -> R<Vec<Vec<u64>>> {
    let mut outgoing = BTreeMap::new();
    for (&edge, &(start, _)) in &free {
        if outgoing.insert(start, edge).is_some() {
            return Err(StepError::Malformed);
        }
    }
    let mut loops = Vec::new();
    while let Some(&first) = free.keys().next() {
        let mut edge = first;
        let mut path = Vec::new();
        loop {
            let (_, end) = free.remove(&edge).ok_or(StepError::Malformed)?;
            path.push(edge);
            edge = *outgoing.get(&end).ok_or(StepError::Malformed)?;
            if edge == first {
                break;
            }
        }
        loops.push(path);
    }
    Ok(loops)
}

impl StepFile {
    /// Validate a connected OPEN_SHELL or CLOSED_SHELL of trimmed NURBS faces.
    /// Does not establish non-intersection, outward normals, or solid validity.
    pub fn curved_shell(&self, id: u64) -> R<CurvedShellReport> {
        let closed = self.get(id)?.args("CLOSED_SHELL").is_some();
        let kind = if closed { "CLOSED_SHELL" } else { "OPEN_SHELL" };
        let members = list(&self.simple(id, kind, 2)?[1])?;
        if !(1..=256).contains(&members.len()) {
            return Err(StepError::Limit);
        }
        let mut faces = BTreeMap::new();
        let mut uses: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        let mut links: BTreeMap<u64, Vec<(u64, u64)>> = BTreeMap::new();
        let mut total = 0;
        for member in members {
            let f = reference(member)?;
            if faces.contains_key(&f) {
                return Err(StepError::Malformed);
            }
            let face = self.curved_nurbs_face(f)?;
            total += face.endpoints.len();
            if total > 4096 {
                return Err(StepError::Limit);
            }
            let mut outgoing = BTreeMap::new();
            for (&edge, &(start, _)) in &face.endpoints {
                let owners = uses.entry(edge).or_default();
                if owners.len() >= 2 || outgoing.insert(start, edge).is_some() {
                    return Err(StepError::Malformed);
                }
                owners.push(f);
            }
            for (&edge, &(_, end)) in &face.endpoints {
                let next = *outgoing.get(&end).ok_or(StepError::Malformed)?;
                links.entry(end).or_default().push((edge, next));
            }
            faces.insert(f, face);
        }
        let mut graph: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        let mut free = BTreeMap::new();
        let mut shared_edges = Vec::new();
        let mut max_sample_gap_mm: Option<f64> = None;
        for (&edge, owners) in &mut uses {
            owners.sort_unstable();
            match owners.as_slice() {
                [f] => {
                    free.insert(edge, faces[f].endpoints[&edge]);
                }
                [a, b] => {
                    let (_, _, gap) = compare_edge(&faces[a], &faces[b], edge)?;
                    max_sample_gap_mm = Some(max_sample_gap_mm.map_or(gap, |m| m.max(gap)));
                    shared_edges.push(edge);
                    graph.entry(*a).or_default().push(*b);
                    graph.entry(*b).or_default().push(*a);
                }
                _ => return Err(StepError::Malformed),
            }
        }
        if closed != free.is_empty() {
            return Err(StepError::Malformed);
        }
        for corners in links.values() {
            validate_link(corners)?;
        }
        let face_ids: Vec<_> = faces.keys().copied().collect();
        let mut work = vec![face_ids[0]];
        let mut seen = BTreeSet::new();
        while let Some(f) = work.pop() {
            if seen.insert(f) {
                if let Some(adj) = graph.get(&f) {
                    work.extend(adj);
                }
            }
        }
        if seen.len() != faces.len() {
            return Err(StepError::Malformed);
        }
        Ok(CurvedShellReport {
            shell_id: id,
            closed,
            face_ids,
            vertex_count: links.len(),
            edge_count: uses.len(),
            shared_edges,
            boundary_edges: free.keys().copied().collect(),
            boundary_loops: cycles(free)?,
            max_sample_gap_mm,
        })
    }
}
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interior_cycle() {
        assert!(validate_link(&[(1, 2), (2, 3), (3, 1)]).is_ok());
    }
    #[test]
    fn boundary_fan() {
        assert!(validate_link(&[(1, 2), (2, 3), (3, 4)]).is_ok());
    }
    #[test]
    fn pinched_interior() {
        assert!(validate_link(&[(1, 2), (2, 3), (3, 1), (4, 5), (5, 6), (6, 4)]).is_err());
    }
    #[test]
    fn pinched_boundary() {
        assert!(validate_link(&[(1, 2), (2, 3), (3, 1), (4, 5)]).is_err());
    }
}
