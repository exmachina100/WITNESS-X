# WXPANEL-STABILITY-V1 (B39)

This is an independent correctness/stability procedure, not a timing run,
industrial benchmark comparison, or a WX-K100 score. It keeps the exact
WXPANEL-V1 frozen fixture definition and hash unchanged. A temporary Cargo
harness compiles that original fixture definition prefix and exact extracted
P004 input block with the B39 measurement body.

Run `python3 tools/wxpanel_stability.py --profile release --output report.json`.
The exact frozen five operations are executed twice with bitwise metric
repeatability. Each operation then executes identity, repeat, cyclic XYZ axis
permutation with translation (64,-128,256 mm), and a deterministic small
perturbation: the same permutation with slightly changed translation, source
height scaled by 1+2^-12, aperture UV center shifted (+2^-15,-2^-15), and
ribbon middle rational weight scaled by 1+2^-12. The N001 operation only
consumes UV topology; rigid world transform does not change that input,
while the actual perturbed hole center still must be rejected.

Every native solve uses actual transformed poles/weights and returns the
original independent fixture metrics at their unchanged thresholds. Identity
and repeat compare actual input words, output position/jet samples and
metrics bitwise. Rigid cases check same-parameter output position and jet
invariance against the actual baseline after the known transformation.
The perturbed hood/character cases also check the affine correspondence;
for shifted aperture/weight-modified ribbon, the native correspondence
itself changes so only analytic metrics and actual physical displacement are
reported, not a fictitious same-parameter invariance. Perturbation drift is
bounded at 0.2 mm; rigid invariance at 1e-7. Negative typed refusal is
required, and failed/nonfinite values remain failed, not numerical zeros.

Input SHA-256 uses actual emitted ordered 64-bit control/axis/weight/guide
words (big-endian hexadecimal), distinct from the original fixture-definition
SHA-256. Report includes generated harness/source digests, exact variant
parameters, expected/observed statuses, original metric values and limits,
actual stability values, stations, and input digests. These sampled
invariance observations do not certify mathematical global equivalence.

## Measured release evidence

Pinned Rust 1.101.0, Linux x86_64 release profile. The exact native generated
harness passed strict Clippy (-D warnings), standalone rustfmt, and the
report-provenance/failure tests. All five original frozen operations had
bitwise repeat and exact identity metric matches. All 20 transformed rows
passed, including 16 actual accepts and four typed `InvalidInput` refusals;
2,432 independent analytic observations plus four typed refusal checks
(2,436 total reported stations), 1,984 geometry positions and 7,496
first/second native jet samples were recorded across those rows.

- Rigid worst same-parameter position residual 3.458e-12 mm, first jet
  5.518e-12 mm/native parameter, second jet 8.018e-12 mm/native parameter².
- All applicable rigid/affine invariance checks: worst position residual
  3.639e-12 mm, first jet 5.665e-12, second jet 8.018e-12 in their distinct
  native derivative units (each limit 1e-7).
- Largest actual perturbation displacement 0.0443573 mm, under the
  declared 0.2 mm drift limit. Aperture center and ribbon weight changes
  use their independent analytic metrics, not a fictitious invariance.
- Original fixture input SHA-256 `0ad63d02834b4df83b8ad3a8d46cae67546ba375b3685ce8e4a288b2b193950f`.
- Exact measurement-body SHA-256 `d1986bbc9274790ff8f826e55f7d35a1597a220edddb544d1508f4e36b91daae`.
- Generated native harness SHA-256 `8fae483735bcf75a355635b6eea4d0cd1decc880e78d4dbf451a9abfa17aef44`.
- Actual report `docs/evidence/wxpanel-stability-v1-release.json`, SHA-256
  `d0b12bf3b8487bb50947f621df9448a6dd876418106768ef07934fc0ca4f195b`.

The observed transformed-input fingerprints and measured values are in
that JSON; these results are not published commercial-kernel parity or a
score. The separate CI workflow re-executes the procedure on source changes.
