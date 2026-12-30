# J14: atomic composition of disjoint outer and inner fillet chains

The bounded native selected exterior top-chain and native blind-pocket
mouth operations previously returned independent candidates from the
same original source. The new `fillet_disjoint_blind_box_chains` takes
both original edge-ID sets and radii in a single immutable request;
it does not commit either intermediate or attempt to rediscover a
sharp edge after the first operation.

Both existing strict operators run on the actual original shell. They
verify their existing source chart, trim, edge ownership and selected
chain rules. Their independently generated native geometry is retained.
Only the shared original top face is changed by both: retain its
actual original affine support, the exterior candidate's exact outer
ring and the mouth candidate's exact expanded hole ring. An overlapping
changed non-top face refuses. Existing exterior candidate new-face and
edge identities remain unchanged; fresh mouth candidate identities are
remapped above the exterior's ID range. All surviving original source
IDs are retained. There is no copied pocket geometry, mesh or fitted
blend.

The original outer top-chain candidate proves its removed geometry lies
outside its inset footprint. Check each actual retained/changed pocket
support positive-weight control hull, every new mouth torus control
hull, and every expanded hole pcurve hull against that inset rectangle,
including the protected pocket floor hull found through its actual
original lower-edge adjacency. Positive physical XY clearance is a
sufficient, conservative no-interaction condition over the entire
domain, not a set of sampled distances. Binary64 scale allowance is
subtracted from the reported minimum. Potentially compatible but
overlapping hulls still refuse. The exact final native rings/seams are
sewn at the unchanged 1e-7 mm solid fillet target, preserve topology
and positive volume, and must agree with the independent volume/area
differences from both verified candidates.

## Fixture and same-input independent operator

The actual source is the 40×30×20 mm native Boolean box minus R5 blind
pocket (center 20,15; floor z10, cutter extent to z25). Select actual
south/east top edges R2 and the complete original R2 mouth edge set.
The independent OCCT script builds the same Boolean source, applies the
outer chain on the source, then selects and rounds the actual circular
mouth on the resulting OCCT body. The comparison uses only genuine
sequential OCCT geometry and actual native output landmarks. There is
no exchange-file roundtrip or external native dependency.

Pinned Rust 1.101 release:
`cargo test --release --test disjoint_blind_box_fillets -- --nocapture`.
Then use
`python tools/occt_trimmed_box_fillet_reference.py /path/to/log`.
The test also runs both individual operations at outer radius7 and
mouth radius4; both individually succeed, but the expanded mouth
intersects the selected exterior inset, so the combined operation must
return typed InvalidInput without changing the source.

This is a single atomic geometry candidate with source equality
checking, not a revision mutation or arbitrary interacting fillet
solver. The two original separate APIs remain unchanged. No other
exterior geometry, variable radii, mixed partial rim or touching chains
are admitted. No frozen criteria, production app, or Boolean API
changes.

Final pinned release: 15/15 tests across eight native test targets,
including the two independently retained actual trimmed-shell
operations, the combined result and the five original native fillet
suites. Strict rustfmt and all-target Clippy passed.

Actual result: 17 faces, 37 edges, 23 vertices, genus zero;
conservative complete pocket support hull clearance 5.500 mm,
maximum whole-edge lift 5.024e-8 mm. Native volume
23125.903138496582 mm³ and area 5426.599209431803 mm².
Independent OCCT sequential outer then mouth valid single solid:
volume 23125.903138465663 mm³, area 5426.599209424162 mm².
All 378 actual native landmarks lie on the OCCT shell within
8.140e-15 mm maximum. The individually admissible interacting
R7/R4 case refuses the combined request, preserving the source.
