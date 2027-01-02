# CHRONOS research increment 2 — canonical versioned native revision archive

This is the owner-approved second X4 Chronos research slice. Prior
semantic branch/merge/rollback is retained. This adds persistence of the
bounded authored native rational revision document; it is not another
history implementation or a Living handle solver. No production app,
benchmark criteria, external dependencies or existing public types or
signatures are changed.

## Contract and scope

`ChronosDocument::export_archive_v1() -> Result<Vec<u8>, ChronosArchiveError>`
returns a canonical version-1 byte sequence. The opt-in static
`ChronosDocument::import_archive_v1(&[u8]) -> Result<ChronosDocument, ChronosArchiveError>`
creates a fresh document identity. It never mutates an existing document;
old proposals cannot commit into the new instance.
The archive preserves ordered original native support identity, exact
axes/knots/positive normalized weights/poles, ordered seam definitions,
projected-normal directions, original protected point/pole targets,
stable native UV handles, all historical records, ordered merge
parents, sorted complete absolute intent maps, exact snapshot pole bits
and all named branch heads/epochs. The next revision ID follows the last
retained record. Even rolled-back revisions remain accessible. Fixed
topology only, with the same existing native sparse network solver and
protection/continuity limits.

The binary layout is little-endian: 8-byte WXCHRON NUL magic, u32 version,
u64 payload length, payload, u64 FNV-1a checksum over preceding bytes.
All list counts are u32; revision/handle IDs and branch epochs are u64;
finite floating values use exact IEEE-754 f64 bit representations.
Payload order is original support list (each two degree/knot arrays,
counted interleaved point/weight pairs), seams (two patch/edge refs,
reverse, order, width pair), normal directions, protected edits (tag,
patch, native index/UV, point), handles (ID, patch, UV), revision records
(ID, ordered parents, sorted intents, snapshot patch/pole arrays),
then sorted branch names/heads/epochs. Snapshot axes/weights are the
original fixed identities, not a second editable geometry representation.
Bound: 32 MiB total before reading; existing Chronos 128 revision/32
branch/128 handle caps; admitted native sparse geometry ≤32 supports,
2048 total poles, 64 seams, ≤4096 protected edits for this archive
profile. Every count is checked before allocation with minimum remaining
byte checks and checked arithmetic. No arbitrary trailing data, unknown
version, malformed tag, nonfinite or noncanonical record ordering.

Import validates original native geometry and protected constraints with
the existing constructor, requires contiguous IDs and earlier distinct
parents, rejects no-op edits, recomputes the unique maximal common base
and three-way semantic map for each merge, runs the actual entire native
solve from the immutable original for every revision and compares every
snapshot coordinate bit exactly. It checks branch names, heads and
canonical re-export; no stored mesh, hash or cached surface is trusted to
satisfy geometry. This is integrity against accidental corruption and
semantic-invalid data even if a checksum is recomputed. FNV is not
cryptographic authentication or provenance; any valid independently
authored archive may be imported as a new document. Bitwise replay is
deliberately fail-closed: results from different architectures/compiler
floating-point behavior may refuse if bits differ. No claim of arbitrary
cross-platform byte equivalence or authenticated history.

## Reproduction

```sh
WX_CHRONOS_ARCHIVE_EVIDENCE=/tmp/chronos-native.wxchron \
  cargo +1.101.0 test --test chronos_archive --test chronos_semantic_history -- --nocapture
python3 tools/chronos_archive_reference.py --archive /tmp/chronos-native.wxchron
```

The actual native test produces only synthetic fixture bytes. The
standard-library Python oracle independently walks the little-endian
archive and evaluates the real archived rational surfaces via exact
Fraction Cox-de Boor derivative recurrence and rational quotient rule.
It checks four actual revisions, original coefficient fixture, protected
point/pole targets, merged absolute handles, 51 seam stations per
revision, ordered lineage and branch epochs. This is a selected analytic
fixture, not a general CAD compatibility test.

Initial red-only source cf18a242 (immutable d1ceba873f36561fdaa9523ba053e0fa1611a5bd)
on exact79b1 failed compilation with E0432/E0599 absent archive API.
The test exercises repeated canonical export, fresh import, exact
historical snapshots, retained merge after rollback, future revision
continuation and old proposal refusal. Checksum-valid malicious self
parent, wrong merge map, snapshot mutation, invalid branch head,
nonfinite source coordinate, incorrect length/version, truncation,
corruption, oversized bytes/count and trailing payload refuse without
modifying the original.

## Focused actual native evidence

Pinned Rust 1.101.0 checked-release with debug assertions and overflow
checks: four new archive and three retained Chronos native tests pass.
The synthetic output is exactly 8300 bytes with SHA256
81a9f716712324813eb313de8274e8fb630d8d0bae8f1eedd88b70990b97a893.
Four historical records survive export/import bit-exactly; retained merge
3 parents1/2 after left rollback to revision1, right revision2, trunk
root, left/right/trunk epochs3/1/0. Future merge allocates revision4
identically on source and restored documents, and old proposals refuse.
Native merged 51-station physical-chart seam peak 4.178737747335438e-13
and protected pole movement 1.5888373308612094e-14 mm. Actual independent
Fraction reference checks 50 original rational coefficients, 108
protected point/pole constraints, four stored semantic targets and 204
seam stations across all four snapshots: max protected
1.5888373308612094e-14 mm, max handle target 9.626887024582477e-15 mm,
max world seam derivative residual 3.775419998858866e-13.
A checksum-valid alternate signed-zero encoding of a merge intent also
refuses because deterministic merged intent values are compared by
their IEEE-754 bits, not merely numeric equality.
No claim of arbitrary CAD serialization, formal WXD100 score, source
CI, integration, or production release from this focused evidence.
