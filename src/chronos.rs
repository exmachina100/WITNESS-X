//! CHRONOS: bounded immutable native geometry revision DAG with semantic intent merge.
use crate::{
    distance,
    network::{Edit, NetworkError, Seam},
    nurbs::Surface,
    spline_network::SplineNetwork,
    Point, NEXT_DOCUMENT,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::atomic::Ordering,
};

mod archive;
pub use archive::ChronosArchiveError;

const MAX_REVISIONS: usize = 128;
const MAX_BRANCHES: usize = 32;
const TOL: f64 = 1e-8;
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IntentHandle {
    pub id: u64,
    pub patch: usize,
    pub uv: [f64; 2],
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IntentChange {
    pub id: u64,
    /// Absolute world target, or None to remove this handle intent.
    pub target: Option<Point>,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ChronosError {
    InvalidInput,
    UnknownBranch,
    UnknownRevision,
    UnknownIntent,
    DuplicateBranch,
    DuplicateEdit,
    IntentConflict(u64),
    AmbiguousMergeBase,
    NoChange,
    NotAncestor,
    NoUndo,
    StaleProposal,
    Capacity,
    RevisionExhausted,
    Geometry(NetworkError),
}
impl From<NetworkError> for ChronosError {
    fn from(e: NetworkError) -> Self {
        Self::Geometry(e)
    }
}
impl From<crate::Error> for ChronosError {
    fn from(e: crate::Error) -> Self {
        Self::Geometry(NetworkError::Geometry(e))
    }
}
type Result<T> = std::result::Result<T, ChronosError>;
type Intents = BTreeMap<u64, Point>;
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Branch {
    head: u64,
    epoch: u64,
}
struct Revision {
    parents: Vec<u64>,
    intents: Intents,
    surfaces: Vec<Surface>,
}
pub struct ChronosDocument {
    id: u64,
    original: SplineNetwork,
    archive_seams: Vec<Seam>,
    handles: BTreeMap<u64, IntentHandle>,
    protected: Vec<Edit>,
    revisions: BTreeMap<u64, Revision>,
    branches: BTreeMap<String, Branch>,
    next_revision: u64,
}
pub struct ChronosProposal {
    document_id: u64,
    target: String,
    target_state: Branch,
    source: Option<(String, Branch)>,
    base: Option<u64>,
    parents: Vec<u64>,
    intents: Intents,
    surfaces: Vec<Surface>,
}
impl ChronosProposal {
    pub fn parents(&self) -> &[u64] {
        &self.parents
    }
    pub fn surfaces(&self) -> &[Surface] {
        &self.surfaces
    }
    pub fn merge_base(&self) -> Option<u64> {
        self.base
    }
}
fn at(s: &Surface, uv: [f64; 2]) -> Result<Point> {
    Ok(s.jet_ordered(uv[0], uv[1], 0)?[0][0])
}
fn valid_name(s: &str) -> bool {
    !s.is_empty()
        && s.len() <= 48
        && s.bytes()
            .all(|b| b.is_ascii_alphanumeric() || b == b'-' || b == b'_')
}

impl ChronosDocument {
    /// Create a bounded DAG from exact original native support geometry,
    /// fixed seam graph, protected original pole/world targets, named native
    /// handle identities, and conservative projected-normal directions.
    /// Each revision re-solves the entire sorted semantic intent map against
    /// this immutable base, not the parent branch's already-deformed poles.
    pub fn new(
        surfaces: Vec<Surface>,
        seams: Vec<Seam>,
        handles: Vec<IntentHandle>,
        protected: Vec<Edit>,
        directions: Vec<Point>,
    ) -> Result<Self> {
        if handles.is_empty() || handles.len() > 128 {
            return Err(ChronosError::InvalidInput);
        }
        for edit in &protected {
            let (actual, expected) = match *edit {
                Edit::Point { patch, uv, target } => (
                    at(surfaces.get(patch).ok_or(ChronosError::InvalidInput)?, uv)?,
                    target,
                ),
                Edit::Pole {
                    patch,
                    u,
                    v,
                    target,
                } => {
                    let s = surfaces.get(patch).ok_or(ChronosError::InvalidInput)?;
                    let nu = s.axes().0.pole_count();
                    let nv = s.axes().1.pole_count();
                    if u >= nu || v >= nv {
                        return Err(ChronosError::InvalidInput);
                    }
                    (s.poles()[v * nu + u], target)
                }
            };
            if !expected.iter().all(|x| x.is_finite()) || distance(actual, expected) > TOL {
                return Err(ChronosError::InvalidInput);
            }
        }
        let mut ids = BTreeMap::new();
        for h in handles {
            if h.id == 0 || ids.contains_key(&h.id) {
                return Err(ChronosError::InvalidInput);
            }
            at(
                surfaces.get(h.patch).ok_or(ChronosError::InvalidInput)?,
                h.uv,
            )?;
            ids.insert(h.id, h);
        }
        let original = SplineNetwork::new_sparse(surfaces.clone(), seams.clone())?
            .with_projected_normals(directions)?;
        let check = original.propose(&protected)?;
        if check.surfaces.iter().zip(&surfaces).any(|(a, b)| {
            a.poles()
                .iter()
                .zip(b.poles())
                .any(|(&p, &q)| distance(p, q) > TOL)
        }) {
            return Err(ChronosError::InvalidInput);
        }
        let id = NEXT_DOCUMENT
            .try_update(Ordering::Relaxed, Ordering::Relaxed, |i| i.checked_add(1))
            .map_err(|_| ChronosError::RevisionExhausted)?;
        Ok(Self {
            id,
            original,
            archive_seams: seams,
            handles: ids,
            protected,
            revisions: BTreeMap::from([(
                0,
                Revision {
                    parents: vec![],
                    intents: Intents::new(),
                    surfaces,
                },
            )]),
            branches: BTreeMap::from([("trunk".to_string(), Branch { head: 0, epoch: 0 })]),
            next_revision: 1,
        })
    }
    fn branch(&self, name: &str) -> Result<Branch> {
        self.branches
            .get(name)
            .copied()
            .ok_or(ChronosError::UnknownBranch)
    }
    fn revision(&self, id: u64) -> Result<&Revision> {
        self.revisions.get(&id).ok_or(ChronosError::UnknownRevision)
    }
    pub fn head(&self, branch: &str) -> Result<u64> {
        Ok(self.branch(branch)?.head)
    }
    pub fn surfaces(&self, branch: &str) -> Result<&[Surface]> {
        self.revision_surfaces(self.head(branch)?)
    }
    pub fn revision_surfaces(&self, id: u64) -> Result<&[Surface]> {
        Ok(&self.revision(id)?.surfaces)
    }
    pub fn revision_parents(&self, id: u64) -> Result<&[u64]> {
        Ok(&self.revision(id)?.parents)
    }
    pub fn original_handle_position(&self, id: u64) -> Result<Point> {
        let h = self.handles.get(&id).ok_or(ChronosError::UnknownIntent)?;
        at(&self.original.surfaces()[h.patch], h.uv)
    }
    pub fn handle_position(&self, branch: &str, id: u64) -> Result<Point> {
        let h = self.handles.get(&id).ok_or(ChronosError::UnknownIntent)?;
        at(&self.surfaces(branch)?[h.patch], h.uv)
    }
    pub fn fork(&mut self, name: &str, from: &str) -> Result<()> {
        if !valid_name(name) {
            return Err(ChronosError::InvalidInput);
        }
        if self.branches.contains_key(name) {
            return Err(ChronosError::DuplicateBranch);
        }
        if self.branches.len() >= MAX_BRANCHES {
            return Err(ChronosError::Capacity);
        }
        let head = self.head(from)?;
        self.branches
            .insert(name.to_string(), Branch { head, epoch: 0 });
        Ok(())
    }
    fn replay(&self, intents: &Intents) -> Result<Vec<Surface>> {
        if intents.is_empty() {
            return Ok(self.original.surfaces().to_vec());
        }
        let mut edits = self.protected.clone();
        for (&id, &target) in intents {
            let h = self.handles.get(&id).ok_or(ChronosError::UnknownIntent)?;
            edits.push(Edit::Point {
                patch: h.patch,
                uv: h.uv,
                target,
            });
        }
        let candidate = self.original.propose(&edits)?;
        Ok(candidate.surfaces)
    }
    pub fn preview_edit(&self, branch: &str, changes: &[IntentChange]) -> Result<ChronosProposal> {
        if changes.is_empty() {
            return Err(ChronosError::InvalidInput);
        }
        let state = self.branch(branch)?;
        let before = &self.revision(state.head)?.intents;
        let mut intents = before.clone();
        let mut seen = BTreeSet::new();
        for c in changes {
            if !self.handles.contains_key(&c.id) {
                return Err(ChronosError::UnknownIntent);
            }
            if !seen.insert(c.id) {
                return Err(ChronosError::DuplicateEdit);
            }
            match c.target {
                Some(p) => {
                    if !p.iter().all(|x| x.is_finite()) {
                        return Err(ChronosError::InvalidInput);
                    }
                    intents.insert(c.id, p);
                }
                None => {
                    intents.remove(&c.id);
                }
            }
        }
        if &intents == before {
            return Err(ChronosError::NoChange);
        }
        let surfaces = self.replay(&intents)?;
        Ok(ChronosProposal {
            document_id: self.id,
            target: branch.to_string(),
            target_state: state,
            source: None,
            base: None,
            parents: vec![state.head],
            intents,
            surfaces,
        })
    }

    fn ancestors(&self, id: u64) -> Result<BTreeSet<u64>> {
        let mut seen = BTreeSet::new();
        let mut stack = vec![id];
        while let Some(next) = stack.pop() {
            if seen.insert(next) {
                stack.extend_from_slice(&self.revision(next)?.parents);
            }
        }
        Ok(seen)
    }
    // Determine unique maximal common ancestor, rejecting criss-cross
    // merges rather than pretending the numerically latest ID is a base.
    fn merge_base(&self, a: u64, b: u64) -> Result<u64> {
        let aa = self.ancestors(a)?;
        let bb = self.ancestors(b)?;
        let common = aa.intersection(&bb).copied().collect::<BTreeSet<_>>();
        let mut maximal = common.clone();
        for &id in &common {
            for other in self.ancestors(id)? {
                if other != id {
                    maximal.remove(&other);
                }
            }
        }
        if maximal.len() != 1 {
            return Err(ChronosError::AmbiguousMergeBase);
        }
        maximal
            .first()
            .copied()
            .ok_or(ChronosError::AmbiguousMergeBase)
    }
    fn merge_intents(&self, a: u64, b: u64) -> Result<(u64, Intents)> {
        let base = self.merge_base(a, b)?;
        let root = &self.revision(base)?.intents;
        let left = &self.revision(a)?.intents;
        let right = &self.revision(b)?.intents;
        let mut intents = Intents::new();
        // Compare optional targets: removing an intent is a real semantic edit.
        for &key in self.handles.keys() {
            let original = root.get(&key);
            let x = left.get(&key);
            let y = right.get(&key);
            let value = if x == y {
                x
            } else if x == original {
                y
            } else if y == original {
                x
            } else {
                return Err(ChronosError::IntentConflict(key));
            };
            if let Some(&p) = value {
                intents.insert(key, p);
            }
        }
        Ok((base, intents))
    }
    pub fn preview_merge(&self, target: &str, source: &str) -> Result<ChronosProposal> {
        if target == source {
            return Err(ChronosError::NoChange);
        }
        let a = self.branch(target)?;
        let b = self.branch(source)?;
        if a.head == b.head {
            return Err(ChronosError::NoChange);
        }
        let (base, intents) = self.merge_intents(a.head, b.head)?;
        // Independent semantic edits may still conflict in the actual geometry.
        // Native solve must succeed with all exact hard constraints; no last-wins.
        let surfaces = self.replay(&intents)?;
        Ok(ChronosProposal {
            document_id: self.id,
            target: target.to_string(),
            target_state: a,
            source: Some((source.to_string(), b)),
            base: Some(base),
            parents: vec![a.head, b.head],
            intents,
            surfaces,
        })
    }
    pub fn commit(&mut self, p: ChronosProposal) -> Result<u64> {
        if p.document_id != self.id
            || self.branch(&p.target)? != p.target_state
            || p.source
                .as_ref()
                .is_some_and(|(name, state)| self.branches.get(name) != Some(state))
        {
            return Err(ChronosError::StaleProposal);
        }
        if self.revisions.len() >= MAX_REVISIONS {
            return Err(ChronosError::Capacity);
        }
        let epoch = p
            .target_state
            .epoch
            .checked_add(1)
            .ok_or(ChronosError::RevisionExhausted)?;
        let next = self
            .next_revision
            .checked_add(1)
            .ok_or(ChronosError::RevisionExhausted)?;
        let verified = self.replay(&p.intents)?;
        if verified != p.surfaces {
            return Err(ChronosError::Geometry(NetworkError::Validation));
        }
        let id = self.next_revision;
        self.revisions.insert(
            id,
            Revision {
                parents: p.parents,
                intents: p.intents,
                surfaces: verified,
            },
        );
        self.branches.insert(p.target, Branch { head: id, epoch });
        self.next_revision = next;
        Ok(id)
    }
    /// Roll back the branch pointer to an ancestor, keeping all records
    /// immutable and accessible and advancing the branch epoch (ABA-safe).
    pub fn rollback(&mut self, branch: &str, id: u64) -> Result<()> {
        let state = self.branch(branch)?;
        if id == state.head {
            return Err(ChronosError::NoChange);
        }
        if !self.ancestors(state.head)?.contains(&id) {
            return Err(ChronosError::NotAncestor);
        }
        let epoch = state
            .epoch
            .checked_add(1)
            .ok_or(ChronosError::RevisionExhausted)?;
        self.branches
            .insert(branch.to_string(), Branch { head: id, epoch });
        Ok(())
    }
    /// Undo goes to the first parent, which is the previous target branch
    /// head even for a merge. The other parent and merged result remain.
    pub fn undo(&mut self, branch: &str) -> Result<()> {
        let head = self.head(branch)?;
        let parent = *self
            .revision(head)?
            .parents
            .first()
            .ok_or(ChronosError::NoUndo)?;
        self.rollback(branch, parent)
    }
}
