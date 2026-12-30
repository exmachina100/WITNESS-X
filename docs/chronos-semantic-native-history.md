# CHRONOS research — immutable native revision DAG and semantic merges

Owner-approved X4 Chronos: actual reversible native geometry records
and semantic branch/merge, with explicit conflict refusal rather than
silently replacing geometry. This bounded prototype is independent of
the production app and the Living research module.

`ChronosDocument` owns an immutable original native compatible spline
network, explicit protected original pose/point locks, declared
per-surface projected-normal directions, and a registry of stable
native UV handle identities. Every immutable revision has ordered
parent IDs, a complete sorted map of absolute handle intents, and the
actual validated native rational surfaces. The root revision is exact
original geometry. Up to 128 revision records and 32 named branches
are admitted; bounds refuse operation rather than losing history.

A branch starts from an existing head (`fork`). `preview_edit`
applies handle-target insert/remove changes to the branch's intent map,
replaying ALL current intents simultaneously against the original fixed
native geometry and protected hard constraints. It deliberately does
not sequentially deform the last branch's control points, eliminating
branch edit-order dependence for a fixed final semantic map.
`preview_merge` finds the unique maximal common ancestor of target and
source revision DAGs; incomparable common bases refuse rather than
choosing an arbitrary latest ID. It performs a three-way merge keyed by
stable handle ID, merging unchanged/changed and identical changes,
including intent removals. Different changed targets on one ID yield
`IntentConflict(id)`; disjoint handle edits may still be inconsistent
as physical constraints, in which case the actual native spline solver
refuses the entire merge. No last-writer-wins or uncontrolled averaging.

Commit independently replays the proposal against the immutable source,
compares actual native candidate equality and only advances the target
branch if both target and source (for a merge) heads and epochs still
match. A foreign document or stale proposal cannot alter history.
Rollback only moves a named branch to an ancestor and increments the
branch epoch, preventing stale ABA commits even after returning to the
same revision ID. Undo goes to the first parent, preserving both the
merge record and second parent. Historical geometry remains accessible
and byte-identical in memory; other branch heads do not change.

The solver retains fixed native knots, weights, seam coefficient and
point constraints, and all admitted projected-normal guards. This
prototype handles stable registered surface-handle intents only;
topological edits, schema changes, CAD persistent naming across
retrim, arbitrary geometry branch algebra, file serialization,
collaboration/network transport and production UI are outside scope.
No existing document interface or benchmark criteria changed.

## Actual pinned native evidence
Rust 1.101.0 red-first check failed E0432 before the module existed.
Three new native tests passed. On two distinct nonstationary rational
multi-span panels sharing C2 seam constraints and fixed exterior poles,
independent branch handles at native seam parameters .3 and .7 move
their targets +3 and -2 mm. The merge records parents 1 and 2, base 0,
and an independent direct replay of the merged intent map in reverse
input order produces bit-for-bit equal native surface values. At 51
independent seam stations the max shared transverse derivative residual
through order 2 in declared physical mm coordinates is
2.1316282072803006e-14. Rollback and undo restore exact prior support
snapshots while the merge result remains accessible. Two different
targets on the same semantic ID refuse; separate IDs on opposite
charts of the exact same seam point also refuse as actual inconsistent
geometry. Non-root merge base and inherited intent deletion verify
true three-way behavior. Source-branch head ABA after edit/undo,
target-branch ABA, and foreign proposals refuse without changing
heads or geometry.
