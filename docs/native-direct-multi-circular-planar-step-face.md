# Native opt-in multiple strictly separated direct circular planar STEP holes

Additive `StepFile::direct_multi_circular_planar_face` returns a separate
`MultiCircularPlanarStepFace` with variable bound/source maps for exactly
2..15 holes (existing maximum 16 face bounds including the rectangle).
The existing single-hole `CircularPlanarStepFace` retains exact public
fixed-array shape and exact two-bound admission; the existing original
polygon, pcurve, planar shell and editable solid paths remain unchanged.
Shared original face-only proof core retains direct circle orientation,
exact signed-axis chart and TwoSum affine control lift, exact original
edge endpoint identity, positive rational conic spans and source bound,
edge, oriented edge, material direction and directed local rational span.
Outer first; original relative order of all hole bounds remains. Multiple
explicit outer bounds, wrapped geometry, duplicate edge/bound/vertex IDs,
non-direct-circle or extra rectangular inner loops, wrong source winding,
off-plane/unsupported source and any unproved admission refuse. No new
solid/pcurve/SSI algorithm or arbitrary face claim.

Each original circle requires original direct-circle locus proof <=1e-8
mm, exact affine chart, strict original rectangle margin, and original
FreeTrimRegion complete validation. Before building any region, all pairs
must pass strict outward squared separation. Exact binary center deltas
are required (unrepresentable differences refuse). Downward-rounded
sum of squared deltas is the lower bound, upward-rounded squared sum of
radii plus twice original ENDPOINT_MM is upper bound. Lower strictly
larger than upper is mandatory. Overflow/unresolved, tangent, intersecting,
nested and sub-margin positive gaps all refuse. No control-box overlap
shortcut or sampling admission. Original FreeTrimRegion arc/region limits
remain unchanged, so geometrically separable but unresolved arrangements
still refuse. One rectangle plus source circle holes retains analytic
source area (rectangle minus sum πr²); no polygon approximation.

Independent actual OCCT 7.8.1.1 original public two/three-hole rectangular
block fixtures generated from scratch by `--generate` in the checked-in
oracle; exact 90×63×13 stock, radius6/8/(5) at (18,18),(45,37),(72,19).
Each actual OCCT readback is one valid physical solid; native scope is
only cap faces, not that solid. Four actual original caps both top +Z
and bottom −Z; two-hole areas5355.840734641022 mm², three-hole
5277.300918301277 mm², 396 actual OCCT membership comparisons, 56 native
source-mapped arc records, 16 exact line spans,40 whole exact Fraction
conic spans,8 pair proofs; max exact radial bound7.291529234839384e-16mm.
Independent source circle entity IDs determine actual hole order (not
provider insertion order). Native pair tests reject nested, intersecting,
tangent and sub-margin dyadic 2^-27 gap; actual diagonal disjoint pair
with overlapping control boxes succeeds. Independent Fraction strict
margin adversaries verify all four negative and positive 2^-24 and
diagonal controls. Mixed full-turn and source order permutation accepted,
old single API continues to refuse multi and multi API refuses single.
Exact prior two original single-hole native result structures replayed
against successor: identical complete ordered Debug bytes SHA256
0da85480403cba1b4ee6ba2fa2053bee0841469e5514c4a8d9716e7a7f64caca
for those tested inputs. No universal byte-parity assertion beyond them.

Actual test-only red on public33f66d (E0599 multi-face API absent). Final
focused three multi integration tests, strict pair unit and 119 retained
native STEP tests green, strict/fmt pass. Full exact local and source CI
remain required before integration. No private material, benchmark or
score change.
