# J19/J23: exact native indexed orthogonal grid

The previous bounded native orthogonal solid construction evaluated the
half-open box-membership predicate separately for every box at every cell
of the coordinate cut grid. With 128 boxes and up to 32 intervals per
axis, high-cardinality grids repeatedly examine the same coordinates.
Assign each input box index its unique u128 bit (including bit 127).
At each exact interval lower bound, the corresponding axis mask is the
set of indices satisfying that axis's unchanged half-open predicate.
A cell belongs to the union iff the bitwise intersection of its three
axis masks is nonempty. This is exactly the original existential
conjunction, not rounded spatial hashing or a new tolerance.
Work is O(B*(nx+ny+nz) + nx*ny*nz); at most 1536 bytes of interval
membership payload, independent of B. Native Boolean composition now
precalculates the original partition-point source lookup once per
output-axis interval per operand. The output cell index, occupancy
layout, cut ordering, deterministic face ordering, exact volume/area
summation, manifold validation, stable serialized representation and
refusal limits are unchanged. Empty operands map to absent cells.

Tests exercise the full 128-box admitted set, bit 127, exact 128 distinct
closed components, analytic volume and area, deterministic reversal,
serialization, and 384 independent body-interior membership checks
across union/intersection/difference. Duplicate, adjacent, empty,
edge-only contact and limit refusals are retained. The benchmark is the
actual native regularized solid pipeline, not an isolated predicate:
three complete builds and three complete Boolean operations per trial,
with actual faces, analytic masses, body and shell counts, and WXOS
bytes/ordered face-coordinate signatures. Three warmups and 10 timed
trials per 4 / 32 / 128-box fixture; two alternating baseline/candidate
release-process pairs on one Linux GitHub runner. The independent
workflow compiles base e58b6c0955c285ffbfa3334aa7b8ec65d96aac3c and the
actual checked-out candidate using Rust 1.101.0, with the same example.
It records full process CPU seconds and peak child RSS and asserts all
exact-output signatures match; no speed threshold and no score change.
The speedup, if observed, is limited to these admitted orthogonal
workloads, not general curved Booleans or full-kernel superiority.

Local pinned Rust 1.101.0 evidence: 63/63 focused tests passed
(2 new indexed-grid, 10 orthogonal Boolean, 11 orthogonal topology,
40 native STEP boundary tests). Strict focused Clippy -D warnings,
rustfmt and git diff check passed. Matched release results require the
separate exact-SHA workflow; no claim is made before it executes.
