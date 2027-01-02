//! Canonical bounded CHRONOS archive. Integrity checksum is not authentication.
use super::*;
use crate::{
    network::{Edge, EdgeRef},
    nurbs::Axis,
};

const MAGIC: &[u8; 8] = b"WXCHRON\0";
const VERSION: u32 = 1;
const MAX_BYTES: usize = 32 * 1024 * 1024;
const HEADER_BYTES: usize = 20;
const TRAILER_BYTES: usize = 8;
const MAX_PATCHES: usize = 32;
const MAX_POLES: usize = 2048;
const MAX_SEAMS: usize = 64;
const MAX_PROTECTED: usize = 4096;
const MAX_HANDLES: usize = 128;
const MAX_KNOTS: usize = 269;

/// Separate archive errors; no new variant in the legacy ChronosError.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ChronosArchiveError {
    Malformed,
    UnsupportedVersion,
    Integrity,
    Capacity,
    Semantic,
    ReplayMismatch,
    Geometry(ChronosError),
}
impl From<ChronosError> for ChronosArchiveError {
    fn from(value: ChronosError) -> Self {
        Self::Geometry(value)
    }
}
type ArchiveResult<T> = std::result::Result<T, ChronosArchiveError>;

fn checksum(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf29ce484222325, |h, b| {
        (h ^ u64::from(*b)).wrapping_mul(0x100000001b3)
    })
}

struct Writer {
    bytes: Vec<u8>,
}
impl Writer {
    fn raw(&mut self, bytes: &[u8]) -> ArchiveResult<()> {
        if self
            .bytes
            .len()
            .checked_add(bytes.len())
            .filter(|&n| n <= MAX_BYTES)
            .is_none()
        {
            return Err(ChronosArchiveError::Capacity);
        }
        self.bytes
            .try_reserve(bytes.len())
            .map_err(|_| ChronosArchiveError::Capacity)?;
        self.bytes.extend_from_slice(bytes);
        Ok(())
    }
    fn u8(&mut self, val: u8) -> ArchiveResult<()> {
        self.raw(&[val])
    }
    fn u32(&mut self, val: usize) -> ArchiveResult<()> {
        self.raw(
            &u32::try_from(val)
                .map_err(|_| ChronosArchiveError::Capacity)?
                .to_le_bytes(),
        )
    }
    fn u64(&mut self, val: u64) -> ArchiveResult<()> {
        self.raw(&val.to_le_bytes())
    }
    fn f64(&mut self, val: f64) -> ArchiveResult<()> {
        if !val.is_finite() {
            return Err(ChronosArchiveError::Malformed);
        }
        self.u64(val.to_bits())
    }
    fn point(&mut self, p: Point) -> ArchiveResult<()> {
        for x in p {
            self.f64(x)?;
        }
        Ok(())
    }
    fn count(&mut self, n: usize, max: usize) -> ArchiveResult<()> {
        if n > max {
            return Err(ChronosArchiveError::Capacity);
        }
        self.u32(n)
    }
    fn axis(&mut self, a: &Axis) -> ArchiveResult<()> {
        self.u32(a.degree())?;
        self.count(a.knots().len(), MAX_KNOTS)?;
        for &k in a.knots() {
            self.f64(k)?;
        }
        Ok(())
    }
    fn surface(&mut self, s: &Surface) -> ArchiveResult<()> {
        self.axis(s.axes().0)?;
        self.axis(s.axes().1)?;
        self.count(s.poles().len(), MAX_POLES)?;
        for (&p, &w) in s.poles().iter().zip(s.weights()) {
            self.point(p)?;
            self.f64(w)?;
        }
        Ok(())
    }
    fn edge(&mut self, e: EdgeRef) -> ArchiveResult<()> {
        self.u32(e.patch)?;
        self.u8(match e.edge {
            Edge::UMin => 0,
            Edge::UMax => 1,
            Edge::VMin => 2,
            Edge::VMax => 3,
        })
    }
    fn seam(&mut self, s: Seam) -> ArchiveResult<()> {
        self.edge(s.a)?;
        self.edge(s.b)?;
        self.u8(u8::from(s.reverse))?;
        self.u32(s.order)?;
        self.f64(s.widths[0])?;
        self.f64(s.widths[1])
    }
    fn edit(&mut self, e: Edit) -> ArchiveResult<()> {
        match e {
            Edit::Pole {
                patch,
                u,
                v,
                target,
            } => {
                self.u8(0)?;
                self.u32(patch)?;
                self.u32(u)?;
                self.u32(v)?;
                self.point(target)
            }
            Edit::Point { patch, uv, target } => {
                self.u8(1)?;
                self.u32(patch)?;
                self.f64(uv[0])?;
                self.f64(uv[1])?;
                self.point(target)
            }
        }
    }
    fn snapshot(&mut self, surfaces: &[Surface]) -> ArchiveResult<()> {
        self.count(surfaces.len(), MAX_PATCHES)?;
        for s in surfaces {
            self.count(s.poles().len(), MAX_POLES)?;
            for &p in s.poles() {
                self.point(p)?;
            }
        }
        Ok(())
    }
}

struct Reader<'a> {
    bytes: &'a [u8],
    pos: usize,
}
impl<'a> Reader<'a> {
    fn remaining(&self) -> usize {
        self.bytes.len() - self.pos
    }
    fn take(&mut self, n: usize) -> ArchiveResult<&'a [u8]> {
        let end = self
            .pos
            .checked_add(n)
            .filter(|&n| n <= self.bytes.len())
            .ok_or(ChronosArchiveError::Malformed)?;
        let result = &self.bytes[self.pos..end];
        self.pos = end;
        Ok(result)
    }
    fn u8(&mut self) -> ArchiveResult<u8> {
        Ok(self.take(1)?[0])
    }
    fn u32(&mut self) -> ArchiveResult<usize> {
        let mut b = [0; 4];
        b.copy_from_slice(self.take(4)?);
        usize::try_from(u32::from_le_bytes(b)).map_err(|_| ChronosArchiveError::Capacity)
    }
    fn u64(&mut self) -> ArchiveResult<u64> {
        let mut b = [0; 8];
        b.copy_from_slice(self.take(8)?);
        Ok(u64::from_le_bytes(b))
    }
    fn f64(&mut self) -> ArchiveResult<f64> {
        let x = f64::from_bits(self.u64()?);
        if !x.is_finite() {
            return Err(ChronosArchiveError::Malformed);
        }
        Ok(x)
    }
    fn point(&mut self) -> ArchiveResult<Point> {
        Ok([self.f64()?, self.f64()?, self.f64()?])
    }
    fn count(&mut self, max: usize, min_item_bytes: usize) -> ArchiveResult<usize> {
        let n = self.u32()?;
        if n > max {
            return Err(ChronosArchiveError::Capacity);
        }
        if n.checked_mul(min_item_bytes)
            .filter(|&n| n <= self.remaining())
            .is_none()
        {
            return Err(ChronosArchiveError::Malformed);
        }
        Ok(n)
    }
    fn axis(&mut self) -> ArchiveResult<Axis> {
        let degree = self.u32()?;
        if !(1..=12).contains(&degree) {
            return Err(ChronosArchiveError::Malformed);
        }
        let n = self.count(MAX_KNOTS, 8)?;
        let mut knots = Vec::with_capacity(n);
        for _ in 0..n {
            knots.push(self.f64()?);
        }
        Axis::new(degree, knots).map_err(|e| ChronosArchiveError::Geometry(e.into()))
    }
    fn surface(&mut self, total_poles: &mut usize) -> ArchiveResult<Surface> {
        let u = self.axis()?;
        let v = self.axis()?;
        let expected = u
            .pole_count()
            .checked_mul(v.pole_count())
            .ok_or(ChronosArchiveError::Capacity)?;
        let n = self.count(MAX_POLES, 32)?;
        if n != expected {
            return Err(ChronosArchiveError::Malformed);
        }
        *total_poles = total_poles
            .checked_add(n)
            .filter(|&n| n <= MAX_POLES)
            .ok_or(ChronosArchiveError::Capacity)?;
        let mut poles = Vec::with_capacity(n);
        let mut weights = Vec::with_capacity(n);
        for _ in 0..n {
            poles.push(self.point()?);
            weights.push(self.f64()?);
        }
        let s = Surface::new(u, v, poles, weights.clone())
            .map_err(|e| ChronosArchiveError::Geometry(e.into()))?;
        if s.weights()
            .iter()
            .zip(weights)
            .any(|(a, b)| a.to_bits() != b.to_bits())
        {
            return Err(ChronosArchiveError::Malformed);
        }
        Ok(s)
    }
    fn edge(&mut self) -> ArchiveResult<EdgeRef> {
        let patch = self.u32()?;
        let edge = match self.u8()? {
            0 => Edge::UMin,
            1 => Edge::UMax,
            2 => Edge::VMin,
            3 => Edge::VMax,
            _ => return Err(ChronosArchiveError::Malformed),
        };
        Ok(EdgeRef { patch, edge })
    }
    fn seam(&mut self) -> ArchiveResult<Seam> {
        let a = self.edge()?;
        let b = self.edge()?;
        let reverse = match self.u8()? {
            0 => false,
            1 => true,
            _ => return Err(ChronosArchiveError::Malformed),
        };
        let order = self.u32()?;
        Ok(Seam {
            a,
            b,
            reverse,
            order,
            widths: [self.f64()?, self.f64()?],
        })
    }
    fn edit(&mut self) -> ArchiveResult<Edit> {
        let tag = self.u8()?;
        let patch = self.u32()?;
        match tag {
            0 => Ok(Edit::Pole {
                patch,
                u: self.u32()?,
                v: self.u32()?,
                target: self.point()?,
            }),
            1 => Ok(Edit::Point {
                patch,
                uv: [self.f64()?, self.f64()?],
                target: self.point()?,
            }),
            _ => Err(ChronosArchiveError::Malformed),
        }
    }
    fn verify_snapshot(&mut self, surfaces: &[Surface]) -> ArchiveResult<()> {
        let n = self.count(MAX_PATCHES, 4)?;
        if n != surfaces.len() {
            return Err(ChronosArchiveError::ReplayMismatch);
        }
        for s in surfaces {
            let n = self.count(MAX_POLES, 24)?;
            if n != s.poles().len() {
                return Err(ChronosArchiveError::ReplayMismatch);
            }
            for &p in s.poles() {
                let q = self.point()?;
                if p.iter().zip(q).any(|(a, b)| a.to_bits() != b.to_bits()) {
                    return Err(ChronosArchiveError::ReplayMismatch);
                }
            }
        }
        Ok(())
    }
}

impl ChronosDocument {
    /// Export bounded, canonical version 1 archive bytes. The checksum
    /// detects accidental corruption; it authenticates neither author nor source.
    /// The document identity is deliberately absent; import allocates a new one.
    pub fn export_archive_v1(&self) -> ArchiveResult<Vec<u8>> {
        let mut w = Writer { bytes: Vec::new() };
        w.raw(MAGIC)?;
        w.u32(VERSION as usize)?;
        w.u64(0)?;
        let original = self.original.surfaces();
        w.count(original.len(), MAX_PATCHES)?;
        for s in original {
            w.surface(s)?;
        }
        w.count(self.archive_seams.len(), MAX_SEAMS)?;
        for &seam in &self.archive_seams {
            w.seam(seam)?;
        }
        let dirs = self
            .original
            .projected_normals()
            .ok_or(ChronosArchiveError::Semantic)?;
        w.count(dirs.len(), MAX_PATCHES)?;
        for &p in dirs {
            w.point(p)?;
        }
        w.count(self.protected.len(), MAX_PROTECTED)?;
        for &edit in &self.protected {
            w.edit(edit)?;
        }
        w.count(self.handles.len(), MAX_HANDLES)?;
        for (&id, h) in &self.handles {
            w.u64(id)?;
            w.u32(h.patch)?;
            w.f64(h.uv[0])?;
            w.f64(h.uv[1])?;
        }
        w.count(self.revisions.len(), MAX_REVISIONS)?;
        for (&id, rev) in &self.revisions {
            w.u64(id)?;
            w.count(rev.parents.len(), 2)?;
            for &parent in &rev.parents {
                w.u64(parent)?;
            }
            w.count(rev.intents.len(), MAX_HANDLES)?;
            for (&id, &target) in &rev.intents {
                w.u64(id)?;
                w.point(target)?;
            }
            w.snapshot(&rev.surfaces)?;
        }
        w.count(self.branches.len(), MAX_BRANCHES)?;
        for (name, branch) in &self.branches {
            w.count(name.len(), 48)?;
            w.raw(name.as_bytes())?;
            w.u64(branch.head)?;
            w.u64(branch.epoch)?;
        }
        let payload_len = w.bytes.len() - HEADER_BYTES;
        w.bytes[12..20].copy_from_slice(&(payload_len as u64).to_le_bytes());
        let integrity = checksum(&w.bytes);
        w.u64(integrity)?;
        Ok(w.bytes)
    }

    /// Import as a new native document. Every revision is reconstructed
    /// against the immutable original and its bit-exact snapshot is checked.
    /// No existing document is modified, and no foreign proposal is accepted.
    pub fn import_archive_v1(bytes: &[u8]) -> ArchiveResult<Self> {
        if bytes.len() > MAX_BYTES {
            return Err(ChronosArchiveError::Capacity);
        }
        if bytes.len() < HEADER_BYTES + TRAILER_BYTES {
            return Err(ChronosArchiveError::Malformed);
        }
        let mut h = Reader { bytes, pos: 0 };
        if h.take(8)? != MAGIC {
            return Err(ChronosArchiveError::Malformed);
        }
        if h.u32()? != VERSION as usize {
            return Err(ChronosArchiveError::UnsupportedVersion);
        }
        let len = usize::try_from(h.u64()?).map_err(|_| ChronosArchiveError::Malformed)?;
        if len.checked_add(HEADER_BYTES + TRAILER_BYTES) != Some(bytes.len()) {
            return Err(ChronosArchiveError::Malformed);
        }
        let body_end = HEADER_BYTES + len;
        let mut tail = Reader {
            bytes: &bytes[body_end..],
            pos: 0,
        };
        if checksum(&bytes[..body_end]) != tail.u64()? {
            return Err(ChronosArchiveError::Integrity);
        }
        let mut r = Reader {
            bytes: &bytes[HEADER_BYTES..body_end],
            pos: 0,
        };
        let n = r.count(MAX_PATCHES, 20)?;
        if n == 0 {
            return Err(ChronosArchiveError::Semantic);
        }
        let mut surfaces = Vec::with_capacity(n);
        let mut total = 0;
        for _ in 0..n {
            surfaces.push(r.surface(&mut total)?);
        }
        let n = r.count(MAX_SEAMS, 31)?;
        let mut seams = Vec::with_capacity(n);
        for _ in 0..n {
            seams.push(r.seam()?);
        }
        let n = r.count(MAX_PATCHES, 24)?;
        let mut directions = Vec::with_capacity(n);
        for _ in 0..n {
            directions.push(r.point()?);
        }
        let n = r.count(MAX_PROTECTED, 37)?;
        let mut protected = Vec::with_capacity(n);
        for _ in 0..n {
            protected.push(r.edit()?);
        }
        let n = r.count(MAX_HANDLES, 28)?;
        let mut handles = Vec::with_capacity(n);
        let mut prev = 0;
        for _ in 0..n {
            let id = r.u64()?;
            if id <= prev {
                return Err(ChronosArchiveError::Semantic);
            }
            prev = id;
            handles.push(IntentHandle {
                id,
                patch: r.u32()?,
                uv: [r.f64()?, r.f64()?],
            });
        }
        let mut doc = Self::new(surfaces, seams, handles, protected, directions)?;
        let n = r.count(MAX_REVISIONS, 20)?;
        if n == 0 {
            return Err(ChronosArchiveError::Semantic);
        }
        for idx in 0..n {
            let id = r.u64()?;
            if id != idx as u64 {
                return Err(ChronosArchiveError::Semantic);
            }
            let count = r.count(2, 8)?;
            let mut parents = Vec::with_capacity(count);
            for _ in 0..count {
                let p = r.u64()?;
                if p >= id || parents.contains(&p) {
                    return Err(ChronosArchiveError::Semantic);
                }
                parents.push(p);
            }
            let count = r.count(MAX_HANDLES, 32)?;
            let mut intents = Intents::new();
            let mut prev = 0;
            for _ in 0..count {
                let handle = r.u64()?;
                if handle <= prev || !doc.handles.contains_key(&handle) {
                    return Err(ChronosArchiveError::Semantic);
                }
                prev = handle;
                intents.insert(handle, r.point()?);
            }
            let replay = match parents.as_slice() {
                [] if id == 0 && intents.is_empty() => doc.original.surfaces().to_vec(),
                [parent] if id != 0 && doc.revision(*parent)?.intents != intents => {
                    doc.replay(&intents)?
                }
                [a, b] if id != 0 => {
                    let (_, merged) = doc
                        .merge_intents(*a, *b)
                        .map_err(|_| ChronosArchiveError::Semantic)?;
                    if merged.len() != intents.len()
                        || merged.iter().zip(&intents).any(|((a, p), (b, q))| {
                            a != b || p.iter().zip(q).any(|(x, y)| x.to_bits() != y.to_bits())
                        })
                    {
                        return Err(ChronosArchiveError::Semantic);
                    }
                    doc.replay(&intents)?
                }
                _ => return Err(ChronosArchiveError::Semantic),
            };
            r.verify_snapshot(&replay)?;
            if id != 0 {
                doc.revisions.insert(
                    id,
                    Revision {
                        parents,
                        intents,
                        surfaces: replay,
                    },
                );
            }
        }
        doc.next_revision = n as u64;
        let count = r.count(MAX_BRANCHES, 21)?;
        let mut branches = BTreeMap::new();
        let mut previous = String::new();
        for _ in 0..count {
            let len = r.count(48, 1)?;
            let name =
                std::str::from_utf8(r.take(len)?).map_err(|_| ChronosArchiveError::Malformed)?;
            if !valid_name(name) || name <= previous.as_str() {
                return Err(ChronosArchiveError::Semantic);
            }
            previous = name.to_owned();
            let head = r.u64()?;
            let epoch = r.u64()?;
            if !doc.revisions.contains_key(&head) {
                return Err(ChronosArchiveError::Semantic);
            }
            branches.insert(name.to_owned(), Branch { head, epoch });
        }
        if !branches.contains_key("trunk") {
            return Err(ChronosArchiveError::Semantic);
        }
        if r.remaining() != 0 {
            return Err(ChronosArchiveError::Malformed);
        }
        doc.branches = branches;
        // Canonical exact data comparison also detects any normalized bit pattern.
        if doc.export_archive_v1()? != bytes {
            return Err(ChronosArchiveError::ReplayMismatch);
        }
        Ok(doc)
    }
}
