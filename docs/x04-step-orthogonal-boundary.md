# X0.4jq–lf — 40 orthogonal B-rep and STEP solid extension slices

Previous 366-test CI 52136754816 green. Preserve original gates.
Native rectangular boundary reconstruction: 1 coordinate inventory; 2 exact
rectangle validation; 3 finite validation; 4 reject degenerate sides; 5 reject
diagonal edges; 6 reject nonplanar quads; 7 bounded cut grid; 8 signed face
coverage; 9 duplicate tile rejection; 10 X sweep occupancy; 11 reject missing
exit; 12 reject inward shell; 13 reject duplicate entry; 14 verify Y/Z boundary
coverage; 15 reject nonmanifold links; 16 exact concave union; 17 through hole;
18 enclosed cavity; 19 multiple components at native level; 20 deterministic
compact reconstruction.
STEP translation: 21 preserve original planar shell IDs; 22 accept multiple
rectangular sides; 23 reject sloped/curved faces; 24 reject holes in individual
faces in this restricted profile; 25 reject coincident distinct vertex IDs;
26 exactly shared edge identity; 27 outer shell positive orientation; 28
BREP_WITH_VOIDS; 29 ORIENTED_CLOSED_SHELL with orientation FALSE;
30 reject void outside; 31 reject nested/overlap voids; 32 one material body;
33 export conforming native rectangle topology; 34 deterministic IDs;
35 correct cavity shell orientation; 36 native self-validation; 37 analytic
volume; 38 analytic area; 39 Boolean/edit roundtrip; 40 fixed release benchmark.
Only axis-aligned rectangular face patches, including subdivided coplanar
faces. Not general polygonal/curved solid import. Exact native coordinates,
no snapping; validate grid tile boundary equality, then native manifold checks.
Bound work using existing native grid limits, max 128 faces per STEP shell,
max 16 voids and 4096 input quads. The void's referenced closed shell is
outward relative to its own interior; wrapper reverses it into material
orientation. No nested voids, disconnected material or general external CAD
claim. Public schema semantics:
https://www.steptools.com/stds/smrl/data/resource_docs/geometric_and_topological_representation/sys/6_schema.htm
https://www.steptools.com/docs/stp_aim/html/t_oriented_closed_shell.html
No production changes.
