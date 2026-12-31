# X0.4 native edited whole-material STEP with closed voids

This additive AP242 exchange route is bounded to one outward closed boundary
and 1–16 disjoint inward closed cavities, with strict signed containment
validated by the existing `NativeSolid::from_signed_shells` forest. The old
single-positive-shell writer and reader remain unchanged in behavior, and
standalone inward shells remain refused. Orthogonal or assembly exchange is
not altered. Disconnected material components and positive islands inside a
void require a different exchange contract and are explicitly refused here.

Each boundary is independently serialized through the existing edited-shell
strict writer; an inward boundary is exactly reversed in memory solely to
serialize its positive geometry. Only its validated CLOSED_SHELL dependency
closure is reindexed into the whole-material representation. A single
BREP_WITH_VOIDS references the positive outer and `.F.` ORIENTED_CLOSED_SHELL
cavity uses. No standalone cavity product is emitted. Native readback uses
the same strict geometry and sewing proof as the old shell reader, reverses
cavity use, verifies the signed forest, then compares the reindexed whole
boundary geometry/IDs to each original strict source readback. Original
Boolean source face and shell maps remain explicitly available.

Public test-first predecessor `1c14115` refused the exact whole-material
one-cavity native Boolean input via the existing single-shell API; the
positive outer strict export already succeeded and the standalone inward
shell refused. That old contract remains intact. A separately invented
public 320×260×240 stock and one/two fully contained oblique circular
cylinders prove the new route. Native strict seams ≤2.556e−8 mm at unchanged
1e−6 mm tolerance; actual independent OCCT validates one material solid with
2/3 correctly signed shells. Both cases meet fixed 1e−4 mm³ volume,
1e−4 mm² area, 1e−6 mm centroid gates, including analytic volume/area/centroid
and converged integration. Maximum independent ΔV4.471e−8 mm³,
ΔA6.927e−9 mm², centroid1.303e−13 mm; 686 grid memberships and eight explicit
cavity/material/exterior witnesses agree. Malformed orientation and duplicate
shell references refuse; touching, overlapping, exterior cavities are covered
by independent reader adversary tests.

No frozen score, guarantee for general STEP BREP_WITH_VOIDS, private geometry,
external commercial kernel runtime dependency, or tolerance relaxation.
