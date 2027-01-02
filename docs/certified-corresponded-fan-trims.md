# Certified corresponded fan trim halves (bounded native capability)

The existing affine fan path remains unchanged. A new opt-in joint fan
operation `match_certified_corresponded_fan_trims` accepts an explicit
strictly increasing rational `TrimCorrespondence` for each half of a
selected original boundary. Every pair of halves has the same requested
G0/G1/G2 order as before. A source half is a native interval of an actual
trim arc on its immutable original support. No approximating curve,
tessellation or replacement source face is introduced.

## Method
- Restrict the original pcurve exactly to its supplied native interval,
  reverse it if requested, and compose the supplied normalized Bernstein
  correspondence. Compose the original native support with that curve and
  the existing retained-side transverse offset.
- Use the existing native positive-weight fan degree <=6, at most four
  native spans per axis, and existing solver budgets. The composition
  already runs in candidate direction: no second reversal or old native
  parameter interval is applied to the composed strip.
- Retain existing source midpoint compatibility, strip normal regularity,
  exact basis alignment, joint solve, source locks, perimeter and center
  checks. A false map does not get fitted or inferred.
- Finally certify each half directly against its **original** trim and
  source support under the provided map and seam chart. The existing
  outward-rounded whole-interval certifier uses the original native
  geometry, not the intermediate strip, station reports or solver residual.
  Unresolved certification refuses the entire new operation.

`CertifiedCorrespondedFan.trimmed_edges` carries the half bounds.
`fan.edges` includes intermediate solver edge reports (composed strips),
and `fan.spokes` retains the existing numerical station reports; neither
asserts whole-domain continuity of all the fan's interior spokes or native
grid edges. The whole-half bounds are one-sided edge statements, not
whole-corner or extraordinary-vertex certification. G3, arbitrary rational
denominator incompatibility, larger source degrees or unsupported knot
preimages are not covered. Unchanged gates: distance <=1e-8 mm, G1 angle
<=0.1 degree, G2 world shape operator <=1e-7/mm.

## Exact new fixture
A planar 8x4 rectangular fan has a degree-2 original candidate bottom edge
with controls [0,1.5,4,6.5,8] in x and knot break at 0.5 with multiplicity
two. The actual neighbor trim is the original straight edge x=0..8 on an
immutable planar support, with selected intervals [0,0.5] and [0.5,1]
(the second reversed). Both candidate halves follow
phi(f)=0.75 f+0.25 f^2, Bernstein ordinates [0,0.375,1].
In real arithmetic their original map is exact by the three Bernstein
coefficients, while the legacy affine gauge differs by 0.25 mm at f=0.5.
The added regression executes G1 and G2 with 129 independent original
world evaluations per half/request and wrong-map, reverse, duplicate and
mixed-order refusals. The legacy affine refusal remains. The independent
input-only Fraction oracle can be run with
`python tools/wx_mapped_fan_fixture_oracle.py`; it is not a certificate
of the actual returned surface.

## Focused evidence
Exact base a70c0dbb5ff923701f8cdd7387c90e7b4722b778. Test-first missing API
Rust 1.101 cargo check red E0432 exit101. The exact unchanged test then
compiles and runs on the new implementation. Focused native 9/9 across
new and two retained fan test binaries, including older rational,
multi-span and nonplanar regressions. New measured whole-half bound max
1.1387857981183925e-13 mm and normal 5.526430595222954e-11 degrees.
G2 planar near-zero shape bound 9.164669104392801e-162/mm. The new mapped
fixture is planar; no claim of new mapped nonplanar cases. No native
full gate, external provider comparison, formal score change or integration
before exact reviewed CI.
