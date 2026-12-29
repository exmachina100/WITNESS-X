# G44 exact regular SubD-to-native surface conversion

`subd_conversion::RegularSubdGrid` admits explicit consistently oriented
rectangular quad lattices (original vertex IDs, original quad IDs and
native parameter origin/steps). It rejects reordered/missing/duplicate or
nonregular topology, numeric collapse and unsupported control geometry.
This first profile intentionally excludes open-boundary limit faces and
extraordinary-vertex sectors; excluded original face IDs are returned,
not silently replaced by fitted patches.

Each original regular interior Catmull-Clark face has an exact uniform
bicubic B-spline limit. The tensor product of the one-dimensional
uniform-B-spline-to-Bezier mask converts its original 4x4 control
neighborhood to a weight-one clamped native cubic Surface. Original face,
16 source vertex IDs and global parameter domains survive. Actual native
surface first/second jet evaluation is checked against independent
original uniform cardinal basis evaluation at 81 stations per patch.
Neighboring regular patches retain original shared control edge IDs and
their source-coordinate C0/C1/C2 evidence; no generic G3/irregular
subdivision or arbitrary topology claim.

`subdivide_regular_grid` separately executes the actual Catmull-Clark
face, edge and valence-four vertex masks (the open-boundary control rules
do not assert boundary limit conversion). Existing vertex IDs survive
and new IDs are monotonic; child faces explicitly map to original parent
face IDs. The regression independently evaluates original native and
actual four subdivided child surfaces at 600 off-grid common native
stations through second derivatives. Mathematically exact regular
surface conversion plus measured binary64 residual, not a sampled SubD
mesh approximation or generic extraordinary-patch fitting.

```sh
cargo +1.101.0 test --test native_subd_conversion -- --nocapture
```

The positive nonplanar/non-translated control lattice exercises 6 original
native surfaces, 7 C2 joins and true child limit invariance. Bad topology,
duplicate identity, degenerate geometry and boundary selection refuse.
No production application changes or benchmark criteria change.
