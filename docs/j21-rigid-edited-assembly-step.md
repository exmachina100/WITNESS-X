# J21 — arbitrary proper rigid orientations in nested AP242 assemblies

The existing quarter-turn and direct assembly APIs are retained. The
nested graph implementation now shares its topology validation and
canonical native part reconstruction between two placement profiles.
`RigidAssemblyPlacement::from_axis_angle` accepts a finite rotation
angle in radians and any nonzero finite axis; the axis is normalized
using scaling, avoiding overflow/underflow. The alternative
`from_frame` accepts a complete frame of three column vectors with
translation in mm.

The proper-frame profile validates finite directions, squared unit norm,
mutual orthogonality and determinant +1 to a fixed 1e-12 residual.
The supplied Y column must agree with Z cross X. Scaled, sheared,
reflected and rank-deficient inputs refuse instead of being silently
repaired. X and Z binary64 directions are retained as stored STEP
AXIS2_PLACEMENT_3D directions; Y is reconstructed by the cross product.
Composition validates the result against the same tolerance, and refuses
nonfinite points or placements. No general geometry tolerance has
changed.

`export_rigid_nested_edited_assembly` writes the original real AP242
assembly definitions and item-defined transformations with these
directions. `StepFile::rigid_nested_edited_assembly` reconstructs the
same graph and placement values; `rigid_world_instances` composes local
placements along each instance path. The existing quarter-turn reader
continues to refuse non-quarter-turn placements. Native part geometry
remains in immutable local coordinates with separate instance frames.

The fixture uses two true edited closed solids, a reusable module with
two tilted and translated placements, and a directly placed rim.
Independent quaternion formulas verify native world matrices and
translations for five expanded occurrences with noncommuting arbitrary
axis rotations. A separate pinned OCCT XDE test reads the actual STEP,
checks one root and a reused module, validates all solids, and compares
every 3x3 world rotation matrix, translation, centroid, area and volume.
A direct corrupted STEP direction, invalid input frame and orphan
records refuse.

Scope: bounded existing nested graph and actual native edited solids;
finite proper rotations and translations only. No scaling, reflections,
nonrigid placements, PMI, interpart collision or arbitrary STEP
conformance claim. The native frame tolerance is an admission criterion,
not a certificate of exact binary64 orthogonality; large coordinate
rounding is not hidden by geometry mutation.
