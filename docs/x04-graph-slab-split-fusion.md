# X0.4 exact partial-wall split and conformal slab fusion

`fuse_split_graph_slabs` closes the T-junction gap left by full-wall
fusion. It takes certified positive-thickness graph slabs with disjoint
projected interiors and returns an actual native sewn boundary, the
certified child slab cells and a map from every retained output face to
its exact original source face and child-cell identity.

## Admitted geometry and evidence

The original supports must have strictly affine separable world
projection. Every source endpoint coordinate forms a common projected
grid; the grid partitions each original rectangle exactly. No overlaps
in projected interiors are permitted, even if the heights are separate.
The bounded grid supports at most 32 resulting cells.

Each grid cell is restricted using the canonical native knot insertion,
with exact normalized dyadic cut parameters and exact native-domain
mapping. The existing independent outward-rounded polynomial blossom
certificate is tightened to require **zero** discrepancy from the exact
restricted Bernstein coefficient interval. Thus source curvatures and
walls are carried through a genuine restriction, never refit or snapped.
Both lower and upper support restrictions are independently checked.
Each child is re-certified as a native six-face positive-volume solid.
The original source indices, projected subrectangles and zero fidelity
bounds remain available; retained exterior faces are mapped back to the
original source face IDs. Any generated subdivision wall surviving the
fusion is refused.

The exact full-wall fusion operation is reused without weaker equality
tolerances. It requires both wall control nets to be exactly equal with
opposed face orientation, removes only those interfaces, and checks the
native pcurves, vertex links, connectivity and closed orientable genus-zero
shell. Since partition interiors are disjoint and each cell is an exact
restriction, the outward-rounded sum of certified cell volumes encloses
the original geometric union volume.

## Explicit limitations

Nonlinear projection, non-dyadic cuts, nonzero restriction coefficient
uncertainty, degree-unequal representations, partial height overlap,
near-coincident mismatched walls, projected overlap, corner-only
nonmanifold contacts, disconnected components, and unsupported topology
are refused. The common coordinate grid may over-subdivide distant
cells and refuse a cut even if a more elaborate local partition could
work. No general arbitrary B-rep healing, tolerance merging, face
coalescing, or higher-genus fusion is implied.

## Local acceptance

The test-first run failed with E0432 (new public operation absent).
With implementation, `cargo test --offline --test
graph_slab_split_fusion -- --nocapture` passes all 3 tests. Two curved
T-junction source arrangements with different world-axis permutations
and reversed native parameter directions both yield three child slabs,
two removed common walls, 14 retained native faces and Euler
characteristic 2. The analytic union volume of 10 mm³ is enclosed within
a width of 6.039613253961e-14 mm³. All source coefficient fidelity bounds
are zero. Across 700 independent off-grid comparisons of retained
output support against original source supports, the largest measured
gap is 1.350644602893e-15 mm. Non-dyadic cuts, nonlinear projection,
partial height overlap, sub-tolerance wall mismatch, and projected
interior overlap are explicitly refused by negative tests.
Strict Clippy (`--offline --lib --test graph_slab_split_fusion -- -D warnings`) and `cargo fmt --all -- --check` also pass.
