# J14: selected outer top-edge fillet on an existing trimmed Boolean shell

The previously admitted top-chain operator accepted a pristine orthogonal
box only. This additive operator accepts actual selected exterior edge
identities of a native trimmed box shell. It verifies exact equality of
each of the six exterior source NURBS charts, orientation and outer ring
with the canonical native box scheme. It uses the existing rational
quarter-cylinder/miter geometry only after this check. It preserves the
actual original pocket faces and supports, every original hole pcurve,
hole edge/vertex identity, and all unchanged exterior arcs. A fresh
identity is allocated for changed arcs and new faces, never for a
protected pocket feature.

The complete positive-weight control hull of each non-exterior face,
and the original planar pcurve hull of the hole, must be strictly clear
of the selected side inset in physical mm. This is conservative; a valid
pocket with a wide control hull can be refused. The source is immutable.
It is assumed to be an admitted actual native closed shell; this is not
a general embedded-shell certificate. Existing untouched Boolean seams
are validated at the existing 1e-6 mm Boolean target; every new edge must
independently have a whole-interval lift bound <= the existing 1e-7 mm
solid fillet target. The complete new manifold must have the same genus
and positive volume equal to the source volume minus the independently
evaluated exterior-only fillet volume difference.

## Reproduction and independent comparison

Actual Boolean input: 40×30×20 mm box less a radius-5 cylinder centered
(20,15), extending from z=10 to z=25 mm. Blind depth is 10 mm. Select the
actual south and east top edge IDs and radius 2 mm. The pocket cylinder
retains its original supports and original segmented Boolean pcurves.
No substitute pocket, fitted exterior band, mesh or source rescaling.

Pinned Rust 1.101 release native test: `cargo test --release --test
blind_hole_rim_fillet -- --nocapture`. The independent same-input OCCT
script `python tools/occt_trimmed_box_fillet_reference.py /path/to/log`
builds the Boolean first, selects the same two real edges, and computes
its own volume, area, B-rep validity and point distances to the boundary.
It separately executes the circular-mouth fillet to expose the remaining
capability gap; that is not implemented by this native slice.

Observed native: 13 faces, 251 edges, 241 vertices, genus 0; volume
23155.280287642705 mm³, area 5451.787566188712 mm².
Independent analytic volume 23155.280285072815 mm³, residual 2.570e-6 mm³;
native radius stations residual 1.510e-14 mm, tangent direction residual
1.256e-15, maximum new whole edge lift 5.024e-8 mm. Independent OCCT
volume 23155.280285042038 mm³, area 5451.78756579558 mm², actual 42 native
landmarks max distance to OCCT boundary 1.465e-14 mm.

Unimplemented: the actual circular hole mouth, arbitrary chamfered or
curved exterior source charts, and interacting inner and outer selected
chains, variable radius corner solving. The native API explicitly
refuses hole edge identities, duplicate selections, ambiguous or
unrecognized exterior charts and insufficient clearance. OCCT executes
the separate R2 mouth successfully (volume 23185.224690026345 mm³),
which is not counted as native support or as competitive parity.
The Boolean result's mouth currently has many paired fitted cubic arcs;
an exact analytic circular rim recovery and selected-chain topology map
with certified source support and trims are needed before inserting a
torus band. No frozen criteria or existing public signatures changed.

The separate full circular mouth profile was subsequently implemented
in [actual blind-pocket mouth recovery](j14-blind-pocket-mouth-recovery.md).
The exterior-top operator itself deliberately continues to refuse
mouth IDs; combined intersecting inner/outer chains remain unsupported.
