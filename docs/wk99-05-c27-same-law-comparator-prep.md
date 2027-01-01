# WK99-05 — additive C27 exact same-law OCCT comparator

## Basis and explicit scope

Exact accepted integration `1236ead2d3f775addf35924c8bb53b5710438af9`,
tree `f94cfc9a0a0069d5d11234711cbd19e8e37e1bf5`. This is an additive independently executed comparator; no new native
geometry algorithm, stock loft equivalence, benchmark score or changed
frozen result is claimed.

C27 already implements `loft_native_rational_sections` in
`src/graph_lens/rational_loft.rs` (blob
`631461812ca0b1b784e355f85c265a614c147833`). Frozen v1/v2 explicitly
report no verified independent OCCT implementation of this **specific
quintic station-law operation**, not a native capability failure.
The actual current selected frozen v1 remains 12/13 and v2 16/19,
formal score/rank null; no original frozen report, rule, comparator,
weights or tolerance is modified. The new independent evidence is
additive only.

The comparator is **not** OCCT's stock generic loft operator. It is
an independent same-law construction using original input section curves
and a genuine OCCT `Geom_BSplineSurface` and bounded topological face.
No native output geometry/STEP/mesh is fed to OCCT as the reference.
After independently deriving and constructing the surface, native
output controls, evaluation stations and curves are used as validation
targets only. Do not infer stock algorithm equivalence or timing parity.

## Original public inputs

Reuse exact source fixtures from `tests/native_rational_loft.rs` (blob
`4007e5b2fbcd1d9bc39c19c6eecd5209f097c278`), without editing any original
test:

- Three nontranslated original quadratic rational sections on U [-3,7],
  identical normalized positive original weights [.5,.5,1], V stations
  [-2,3,13], original physical signed gauge +Z.
- Actual same three original sections reversed, stations [-2,8,13], signed
  gauge -Z.
- Actual original fourth section at station 18, three V cells and two
  exact C2 original station joins.
- Actual original typed adverse controls for incompatible weights,
  inconsistent gauge station, nonplanar source, folded projection,
  translate-only input, and unrepresentable native station fifth.
  A rejection by the explicitly admitted native profile does NOT claim
  that a general OCCT loft refuses the geometry. The independent
  original-source predicate must identify the same specific violation.

Original input station, pole, knot and weight binary64 records are emitted
separately from actual native output rows and station/edge/classification
evidence by `examples/occt_c27_same_law_native.rs`.

## Independent construction and proofs

For every physical station interval, define local exact t on [0,1].
Transverse coordinate law is

`P(t) = L + (R-L)(10t^3 - 15t^4 + 6t^5)`.

This is the unique degree-five polynomial satisfying the original end
values and zero first/second transverse derivatives at both endpoints.
Axial gauge coordinate is `L + (R-L)t`. With identical original
positive rational U weights, V is polynomial and the original U
denominator factors exactly. An independent power-to-Bernstein algebra
derives each degree-five V coefficient as

`b_i = sum_{j=0}^i a_j * C(i,j)/C(5,j)`.

Use exact Fraction arithmetic from original binary64 sections. Verify
each coefficient is exactly representable, the repeated native U weights
remain the original exact weights, and assemble V knot multiplicities
6 at endpoints, 5 at interior original stations. Each pair of cells
shares its exact original station row. Prove full C2 identities on every
homogeneous control row in physical native V units, including nonuniform
cell lengths and reversed signed gauge:

- first left/right endpoint differences scaled by 5 / interval length;
- second left/right endpoint second differences scaled by
  20 / interval length squared;
- same original U denominator, so U and mixed partials through order two
  follow the same coefficient identities.

Verify actual OCCT stored poles/weights/knots match the independently
derived exact data. Then compare the actual native output to that
representation (not used as construction input). Native and OCCT
must retain the original section and parameter identities. Independent
exact original projected control-gap lower bound uses the same published
mathematical certificate, checked conservatively against the reported
native lower. No global geometry beyond the admitted chart is claimed.

OCCT uses the actual local derivative operator `Geom_BSplineSurface.LocalD2`
with explicitly selected U/V cells. The conservative V knot multiplicity
5 implies nominal C0 in OCCT's knot metadata even though the actual
coefficients have C2 joins. At every original interior V knot, evaluate
both one-sided actual OCCT D0/D1/D2 from adjacent cell indices separately
against each other and the actual native jet; do not substitute a nearby
sample or assert global OCCT D2 metadata. Independent original section
curves are actual `Geom_BSplineCurve` D2 evaluations.

Build a genuine actual OCCT rectangular trimmed face from the independently
constructed surface, require valid B-rep, exact UV bounds, 1F/4E/4V,
actual topological curve endpoints and native parameter intervals with
1-to-1 original boundary matches (reversal only if measured), actual
edge-point comparison and original UV material membership (inside,
boundary, outside). This is one open face, not solid, sewing or general
CAD loft. No healing or native source substitution.

Acceptance thresholds: original position, first and second/mixed native
jets 1e-8, original normal comparison 0.1 degrees, original native whole
projection/area bound, original negative input decisions. No tolerance
relaxations or spectral shape/fit substitution.

## Reproducible validation

```sh
cargo +1.101.0 test --release --test native_rational_loft
cargo +1.101.0 run --release --example occt_c27_same_law_native > /tmp/c27-native.csv
python tools/wk99_05_occt_c27_same_law_reference.py /tmp/c27-native.csv --output /tmp/c27-independent.json
```

Use pinned existing reference packages cadquery-ocp==7.8.1.1.post1 and
numpy==2.2.6. Verify actual native and independent source/gate outcomes
before any separately authorized publication. Additive report hashes
and lineage are recorded separately; frozen benchmark criteria, inventory
and unavailable entries remain unchanged. This is the same-law
independent mathematical construction gap, not a new stock OCCT modeling
operation or a formal score change.

## Separate next native capability, not this comparator task

Existing C27 requires `nu == degree+1` (one native U cell) and identical
U axes/weights; existing G22 common rational denominator broadening also
uses single-span sections. A subsequent isolated implementation may admit
genuine identical original multispan U axes/weights, initially two positive
native cells and sufficient original U continuity. Use exact homogeneous
knot-cell extraction and independent whole-cell positive rational projected
derivative bounds and original U knot/cell continuity, retaining exact
original U controls/knots/weights. Same signed linear V gauge and exact
quintic station C2 law; no approximate arbitrary mixed U basis fitting,
unproved near-coincident knot coalescing, generic section orientation,
offset, trim/sewing, or active Carbon/Neon/Claude/J14/C07/Photon/WK99-02
overlap. Test-first original C27 family with an exact inserted U knot
as compatibility control plus genuinely distinct multispan section
control nets as the new red/green; original actual U/V one-sided jets,
typed fold/weight/axis/continuity/budget refusals. Independent exact
Fraction plus actual OCCT same-law construction can reuse this verifier's
mathematical fixtures, extended explicitly to real original U cells.
No work on that new native capability in this comparator.

## Actual focused local evidence

Pinned Rust 1.101, original native rational loft tests 3/3. Actual
independent OCCT 3 valid bounded faces, 1,449 surface jets, 230 original
section jets, 92 one-sided join comparisons and four exact whole C2
coefficient joins, 396 topological boundary samples, 75 membership
classifications, six typed original-profile refusal controls. Max gap
1.782e-14 mm; first jet 6.344e-15; second/mixed 6.007e-15; normal angle
1.777e-13 degrees; actual edge gap 1.005e-14 mm. Original 1e-8 jet
gates unchanged. Raw output SHA-256
`60657955becdf918fc310d1e49a7630e1ccce622157a082222b89abae0a44c58`,
independent report SHA-256
`ff7e96e60ab48f71a7662542ed93fc2ff0da68dcdbe1f7064c3ad44234501d6e`.
Dedicated workflow repeats actual original-input proof with pinned
compiler and OCCT/Python packages, fail-closed shell and raw artifact.
