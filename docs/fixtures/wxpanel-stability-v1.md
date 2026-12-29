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
