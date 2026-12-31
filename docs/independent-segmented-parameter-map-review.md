# Independent segmented trim proof review and native parameter correspondence

## Exact reviewed source

Public `claude/x49-single-arc-whole-domain-proof` at
`77ebdca224cec6f878c3e2e3a503d408893aac06`, tree
`d550c69525537dcacf25c290fd0544b13ca88bc3`, was independently cloned.
The retained seven boundary proof test targets ran on pinned Rust 1.101.0
release: **44 passed, zero failed or ignored**, including the five original
adversarial fixes, direct single-arc budget regression, and all 12 sheared
single-arc tests. This is separate from the author's reported full 2,173
native, 108 surfacing adapter and five Photon adapter tests; the latter have
not been independently replayed here.

The original source fixes the collapsed native interval, caller-selected
discarded side, nonconstant endpoint/graze contact and invalid chart.
It computes the difference on original support cells and original pcurves,
not reconstructed parent, station samples, or auxiliary strip. Segmented
and additive single-arc certified calls share the whole-domain enclosure.
The frozen position 1e-8 mm, angle 0.1 degree, and world shape-operator
1e-7/mm gates are unchanged.

## Independent red: noncollapsed rounding changes the reported map

Four straight source arcs are the side u=.5 on a 100 mm planar support,
with y positions 0, 25, 37.5, 75, 100 mm and exact side fractions
0, .25, .375, .75, 1. Candidate domain is [1e16, 1e16+8], with interior
knots +2, +4, +6. The candidate has the same five positions as control
points, but its interior point at native +4 represents normalized .5.
The end speeds agree, so candidate gauge is one.

On the original source, `certify_segmented_continuity` returned four
accepted G0 bounds, maximum 1.4423142456755139e-12 mm. At normalized f=.5,
the exactly representable candidate point is y=37.5 mm, whereas the
reported `SegmentParameterMap::native_parameter(.5)` on the original
source is y=50 mm. **Actual discrepancy 12.5 mm.** The .375 break is
rounded to +4 in the native domain, silently proving a different piecewise
parameter correspondence. This is not the earlier collapsed interval and
is not a corner-side convention issue. The focused regression is in
`tests/boundary_certifier_adversary.rs`.

## Correction design

Keep all rounded native interval representability and strict coverage
checks. Additionally require contiguous exact stored side fractions.
Intersect each side fraction interval with every candidate knot span in
global normalized coordinates, enclosing each native knot's normalized
fraction. Select exact original fraction or original candidate knot where
ordered; otherwise use an outward enclosure of their intersection.
Refuse an ambiguous zero-width intersection rather than skip it.

The homogeneous de Boor restriction evaluates its endpoint ratio through
relative offsets
`((global_lo - local_knot_lo) + f*(global_hi-global_lo))/(local_knot_hi-local_knot_lo)`
with outward intervals, without first rounding a large native offset.
The source arc local parameter is the same global fraction restricted to
its original side interval. Transverse shear is scaled by normalized block
length, algebraically removing the old absolute-width cancellation.
Derivative and residual gates are unchanged. The exact source mathematical
map is covered even when its native binary64 break is not itself representable.

Tight difference/product specializations use the TwoSum residual and fused
multiply-add residual only to narrow outward intervals; possible
subnormal underflow is explicitly enclosed. General operations retain the
existing interval bounds.

## Selected-edge corner scope

The original test for a hole edge on an interior support crease intentionally
certifies the retained side, although material can also approach a hole
corner through the other knot cell. An independent notched outer ring on a
roof z=0,1,0 at y=0,5,10 with slope ±.2 produced the same behavior:
both adjacent upper/lower points classify Inside; selected-edge G1 bound
1.0343486121342306e-11 degree, position bound 9.14823772291135e-14 mm.
The two source-cell normals differ 22.6198649 degrees. This is valid
under the documented selected-edge one-sided-limit convention, not a
certificate of a unique normal of every approach through the whole
trimmed-face corner. The existing hole and retained side tests are untouched.
A separate corner-neighborhood certificate remains unimplemented.

## Composition scope

The exact compared common base is C48
`ee6d6014a05032f5a83701cf3090c9b90237113c`.
Current integration comparison point
`b855677eae0015bc6285cb19848f7049f2e0a4fb` is 24 commits ahead of that base
and changes 96 paths. The reviewed Claude branch is four commits ahead
and changes 17 paths. The sole shared changed path is STATUS.md;
no native/adapter/test/tool overlap. Compose only after this isolated
successor is independently verified, with exact ancestry, status
reconciliation and all inherited/frozen CI evidence unchanged.
No merge, score change, app pin or broad Class-A/corner claim.

## Independent correction result

Pinned Rust 1.101.0 release, **45/45 tests passed** in the same seven
proof targets (44 original tests unchanged, plus the new adversarial test).
The defective candidate now returns `ContinuityNotProved`, segment 1,
with refusing subinterval upper position bound 1.0000003492218088e-8 mm.
This upper bound need not equal the actual maximum discrepancy; the
independent exact f=.5 discrepancy remains 12.5 mm.
The positive control, uniformly parameterized candidate at the same
remote domain and same nonrepresentable mathematical .375 break, closes
all G0/G1/G2 bounds. The retained collapsed-break refusal, represented
remote-break acceptance, nonnormalized reversed candidate and the 12
single-arc shear tests are unchanged.

The actual Rust difference/product primitive function bodies were also
compiled in isolation and exercised on 119,889 finite pseudorandom binary64
pairs. Every outward interval enclosed the result independently computed
with Python's exact rational Fraction arithmetic. This supplemental check
does not replace the native proof fixture.

- Original exact-source release log SHA256:
  `ea451fc9763c2f5e2e3eb52a12652240d9da08adfb99a5a76d0cefeefab5e569`
- New red log SHA256:
  `378778e3d1f6e0590dd69733ad6771961792dcd4dc8eb042425db720b4f1d05a`
- Corrected targeted release log SHA256:
  `653810e47ddd413020b43cd33ff43618b78015d239746e80cd1a0daa80901e87`
- Strict pinned root library and all seven affected test targets:
  `cargo clippy --release --lib --test boundary_certifier_adversary --test boundary_certified_trim_budget --test boundary_certified_trim_shear --test boundary_segmented_trim_budget --test boundary_segmented_trim_c48 --test boundary_segmented_trim_match --test boundary_segmented_trim_proof -- -D warnings`
  passed. `cargo fmt --all --check` and `git diff --check` passed.
  Full workspace, adapter, and frozen matrix remain required on the
  composed candidate; no full-suite pass is claimed from this focused run.
