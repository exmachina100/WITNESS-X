# J21 — explicit edited-solid assembly occurrences in AP242

This builds on the independent edited-native-products profile. The
public `step::export_edited_assembly` writes a single parent product
definition and shape representation, 2–8 independently authored native
part definitions, and 2–32 real occurrences. References are actual STEP
NEXT_ASSEMBLY_USAGE_OCCURRENCE, PRODUCT_DEFINITION_SHAPE,
CONTEXT_DEPENDENT_SHAPE_REPRESENTATION, composite representation
relationship and ITEM_DEFINED_TRANSFORMATION records. A repeated part
is stored once and referred to by multiple distinct occurrences.

`StepFile::edited_native_assembly` checks the original definition links,
identity origins, rigid placements and parent/child relationships. It
validates each part using the existing canonical edited-native-products
reader, after removing only the explicitly validated identity placement
from its geometry representation. No second parser. The native result
retains distinct local native closed solids and exact occurrence semantics;
`AssemblyPlacement::world_point` maps local points into assembly coordinates.
Duplicate identifiers, missing or reused target placements, foreign roots,
unsupported frames, unused parts and unreferenced records refuse admission.

The test places an actual native Boolean through-bore twice with distinct
translations and quarter-turns, plus an actual rounded native rim. It
reads the exact emitted STEP natively, compares original measures and
topology, and independently validates the file with OCCT XDE: exactly one
assembly root, three child occurrence labels, two shared/referred part
definitions, actual valid solid geometry and each world centroid, area
and volume. OCCT's own generated toy assembly was used to verify standard
entity linkage conventions, not copied geometry.

Scope: direct one-level assembly; positive-Z quarter turns and finite
translation in mm. No nested subassemblies, arbitrary rotations, PMI,
cavities beyond admitted native shell profile, interpart collision/fusion
or generalized AP242 certification. Original single-solid/product geometry
acceptance tolerances remain unchanged.

Reference: OCCT STEP assembly documentation
https://github.com/Open-Cascade-SAS/OCCT/wiki/step (representation
relationships and item-defined transformations).
