# X0.4ci–cr: native orthogonal solid Boolean foundation
Owner deadline 20:00 IST, 2026-12-27. This is a bounded implementation batch
within X0.4 topology and WX-K100 evidence, not a new roadmap or general
Boolean claim. No changes to Witness 3D production.

| Slice | Implementation | Observable acceptance |
|---|---|---|
| ci | Finite, positive-volume axis-aligned box primitive | Reject NaN, zero, inverted and overflowing extents |
| cj | Bounded exact-coordinate orthogonal cell complex | Union input boxes without duplicate occupied volume; reject excessive grid |
| ck | Interior/boundary/exterior classification | Internal shared cell planes are interior, exterior faces boundary |
| cl | Regularized union | Overlapping boxes match analytic volume; face-touch merge |
| cm | Regularized intersection | Empty contact-only intersection, analytic overlap |
| cn | Regularized subtraction | Cutouts/cavities preserve material and exact boundaries |
| co | Analytic volume and exposed area | Overlap, cutout, disjoint and empty fixtures |
| cp | Oriented conforming boundary quads and exact planar NURBS patches | Outward normals, no internal duplicate faces, independent area checks |
| cq | Closed manifold incidence, vertex links and connected components | Reject edge/point-only nonmanifold union; count separate bodies/cavity shells |
| cr | Stable repeatable operations and benchmark | Boolean algebra fixtures, deterministic ordered topology, measured correctness/performance |

Representation: sorted exact input coordinate cuts, occupied open cells,
closed regularized set; no geometric snapping, no triangulation as geometry.
Bound grid and work, reject numerically unrepresentable measures. Surface
patches remain planar analytic NURBS. Boundary is conforming orthogonal
quad cell topology (may retain redundant coplanar subdivisions), not
general curved B-rep Boolean or STEP. Nonmanifold results fail closed.
Test-first combined fixture; no tolerance relaxation. Record actual CI and
native benchmark results; competitive scores unavailable.
