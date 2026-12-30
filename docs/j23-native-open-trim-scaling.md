# J19/J23: repeated native trim tessellation topology work

For an unchanged ear triangle (a,b,c), an existing crossing directed
polygon edge or another still-present vertex in the triangle proves
that ear is inadmissible. The large-ring path records only such negative
witnesses. The vertex count and directed edge multiplicities exactly
track the active ring, including repeated bridge endpoints. Each removal
deletes two directed incidences, inserts the new diagonal, and reduces
the removed vertex count. If a prior witness is absent, the original
ordered edge/vertex tests run again. The search order and admissible
ear rule are unchanged; no positive decision is cached. Initial rings
below 64 vertices avoid witness-index setup. Each removed point creates
at most two new neighbor triples, bounding cached keys by original
polygon size and removals. All original geometry predicates and EPS
values remain; the crossing predicate reuses identically computed
orientation values.

Constrained diagonal quality passes use a fixed two-incidence record
with overflow flag in the existing ordered edge map. A third use is
skipped exactly as the previous non-two-element case. Changed triangles
and validated vertex coverage use dense flags indexed by existing
identities instead of repeated tree insertions/lookups. No new
triangulation, chord tolerance, topology acceptance or source geometry
is introduced. This remains sampled display tessellation, not exact
solid surface construction. Added oracle runs the original first-ear
algorithm, compares ordered triangle arrays on concave and double-bridged
rings, validates matching degenerate refusal, and compares segment
predicate results on near-EPS and degenerate contacts.

Independent release benchmark executes the actual native free-trim
concave two-hole sheet from the retained planar/rational example at
refinement levels two and three. Input construction occurs once.
Every source vertex identity, UV/world coordinate and normal bit,
ordered triangle, arc station, all mesh evidence fields and OBJ export
feed a reproducible signature. It also checks two holes, Euler -1,
original 16 arcs and unchanged sampled tolerance. Two warmups and
three timed trials per case, two sequential alternating complete
baseline/candidate executions on the same Linux runner; CPU seconds,
wall median/p95, peak child RSS and exact output signatures reported.
Baseline integration is 1d912bf42addd12e5bb739d279b79a92f8eefced;
compiler Rust 1.101.0. No speed threshold, score change or full-kernel
speed claim.

Local pinned Rust 1.101.0 8/8 focused tests passed: two new exact
private predicate/ordered-triangle oracle tests, two retained open
free-trim/persistent-imprint tests, and four retained closed native
multi-hole display/serialization tests. Strict focused Clippy -D warnings,
rustfmt and git diff checks passed.

Preliminary matched quick debug execution (one timed sample per case,
shared cloud contention; identical C37 and candidate compiler/library
profiles): complete native workload CPU 29.946202 → 23.534198 seconds,
reported peak RSS 15996 → 14200 KiB. Planar 840.930430 → 897.234592 ms
(slight regression), rational 1046.058061 → 808.226985 ms, dense rational
11570.855567 → 8980.784852 ms. All full geometry and OBJ signatures match:
planar 281ca0548773e8e3, rational a57958807f1760dd, dense
637d3f581ace57f6. These are not release or general memory claims; the
separate independent exact-SHA release comparison remains required.
