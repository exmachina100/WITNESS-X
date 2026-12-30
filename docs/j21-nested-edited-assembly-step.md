# J21 — nested native edited assembly occurrence graph

The direct C36 assembly remains unchanged. The new parallel
`step::export_nested_edited_assembly` and
`StepFile::nested_edited_assembly` APIs admit explicit multi-level
AP242 occurrences. Part and assembly product definitions are each written
once; real NAUO, context-dependent shape representations and item-defined
transformations link them. Product definitions may have multiple parents
or be instantiated repeatedly with different placements.

The reader checks representation relationships against parent/child product
definitions, origin and target placements, then uses the canonical native
edited-product geometry reader for each part. Unique definitions and
occurrence identifiers, one root, all definitions reachable, valid target
types, no duplicate or unreferenced records, and acyclic reachable graphs
are required. Expanded instance paths preserve semantic identity and
compose world transforms from parent and child rigid placements without
duplicating the original local solids. Two to eight assembly and part
definitions each, up to 64 occurrence edges, and at most 128 expanded
solid leaves with a 512-visit bound.

The acceptance fixture contains the actual native curved bore and rounded
rim solids, a root with two instances of a shared subassembly and a direct
rim, and a nested insert within the shared subassembly. Native replay
asserts the three-level paths and independently calculated composed
quarter-turn and translation values. Independent OCCT XDE reads the
actual AP242 file, confirms one free root, the reused subassembly
definition and deeper insert, recursively applies instance transformations
and checks five valid placed solids' world-space centroids, volumes and
areas. The test refuses a reachable cyclic graph and duplicate or orphan
STEP records.

The scope remains positive-Z quarter-turn rotations and finite
translations in mm, not arbitrary orientations, PMI, interpart overlap
certification, or general AP242 interchange. No tolerance changes and no
new runtime dependence on OCCT.
