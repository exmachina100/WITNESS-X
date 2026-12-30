# C43 actual WITNESS-3DX sequential stress acceptance

Provenance: exact staged C43 tree
`8c15f99f0081dd3657b8da885f68a2dca7472c47` (isolated local
synthetic checkout `134b5add8fd42959c56931d5fcae5c6eb6c5081b`).
The app source is WITNESS-3DX e04cef9,
crates/w3dx-kernel/tests/raw_kernel.rs, cases arch(100.) and
holes(.01), holes(1.). Both previously reported refusals are
already resolved on C43; no additional kernel source change.

The exact app orthogonal box and rational cylinder charts from
0475ce3 remain the fixture constructor. For completeness original
operand creation follows the app's documented input-only sewing
retry sequence after vertex/seam failure; every raw Boolean
uses unchanged ShellBooleanOptions::default() and its actual
output paired edge tolerance is checked at 1e-6 mm. No rescaling
inside this test. The 4500 mm arch uses 4500×1800×1400 box and
radius360 cylinder from (900,500,100) along -Y for500. Actual
original 450×200×12 plate at each k, each raw native Difference
uses the preceding actual Boolean output as next input: 32
individual cylinders at (25+50*(i%8),25+50*(i/8))*k,
r=(4+3*(i%5))*k, from z=0 to z=12*k. No reconstructed plate,
proxy predrilled hole or simulation.

Pinned Rust1.101 release three native tests pass, 67 total raw
operations. Each actual output verifies original native source
support identity, physical paired sewing ≤1e-6 mm, independent
analytical volume (circle-segment or summed cylinder removal)
and correct manifold genus. The 32-hole sequence has exact
genus increment on every operation; both final results are
134 faces,396 edges,264 vertices,genus32.

| App raw case | Independent abs volume residual mm³ |
|---|---:|
| 4500mm wheel arch Union | 4.196e-4 |
| 4500mm wheel arch Difference | 4.711e-4 |
| 4500mm wheel arch Intersection | 4.787e-4 |
| Actual sequential plate k=.01, hole17 | 1.709743458e-14 |
| Actual sequential plate k=1, hole17 | 1.781154424e-8 |
| Actual sequential plate k=.01, hole32 | 3.752553823e-14 |
| Actual sequential plate k=1, hole32 | 3.608874977e-8 |

Release wall runtime38.88s for these three tests (parallel standard
harness, measured environment). This provides actual app reproducer
coverage beyond the earlier one-shot prebuilt 17-hole regression.
It is not a new generic Boolean capability or score criterion and
does not cover the separate bolt-circle segmentation issue.
