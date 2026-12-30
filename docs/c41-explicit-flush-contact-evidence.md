# C41 — retain new flush cases without changing accepted native contracts

Two useful acceptance cases were found on Claude's independent
`claude/x04-flush-reconcile` exact tip 0600d6721bd103d23b29839f6e35239bc9e6416e:
a round cap overhanging a rectangular plate edge and a non-dyadic decimal
triangle crossing the same plate. That branch is not merged. Its contact
algorithm blob 0d65fe0a0f1fc6f97248e0e2cacd8709336a2d9a already exists exactly as
`src/shell_boolean/flush_contact.rs` in accepted C39. The alternate branch
routes that algorithm through the existing exact regularized API and
replaces two old refusal tests, touches strict arrangement logic, and
renames the explicit preview lane. None of those changes are required
to exercise these geometries. The WITNESS 3DX app pins the C39 explicit
`boolean_shells_flush` and `preview_flush`; those contracts remain unchanged.

Actual accepted C39 test-first independent replay of the four directed
Union cases passed without production changes:
- overhanging rational circle: worst volume gap5.684341886080801e-13 mm³,
  area2.8066438062523957e-12 mm², paired lift6.179055031380976e-10 mm;
- decimal triangle: worst volume gap3.197442310920451e-14 mm³,
  area7.815970093361102e-14 mm², paired lift2.2282622968994309e-10 mm;
- one genus-zero shell each, strict and exact regularized APIs still
  refuse both orders. No new capability is claimed.

The isolated C41 evidence port adds only positive fixtures and explicit
preview transaction checks; no production source file, previous refusal
tests, native API, tolerance or criterion changes. The new independent
OCCT comparison reconstructs both original native NURBS supports and
original pcurves (not native output) for actual Fuse; it verifies
one valid solid and matches volume, area, centroid and native topology
within the same limits as the prior polygon evidence. All previous
general 66-case, contained, crossed and polygon reference workloads
still run unchanged, now with four extra directed evidence cases.

## Exact local release and OCCT evidence

Pinned Rust 1.101.0 optimized native tests 2/2 passed: positive
contacts both directions, original strict and regularized refusals,
source original face mapping, whole edge bounds and immutable originals;
explicit caller preview dispatch, stale proposal refusal, exact undo/redo.
Focused strict Clippy -D warnings and formatting passed.

Actual independent OCCT 7.8.1.1 Fuse of independently reconstructed
original support/pcurve geometry: **4/4** valid one-solid matches.
Overhanging round native12F/33E/23V Euler2, volume gap1.4371792645e-10
mm³, area8.7128313453e-9 mm², centroid1.6441976679e-11 mm;
decimal native13F/29E/18V Euler2, max volume2.8421709430e-14
mm³, area2.9132252166e-13 mm², centroid1.6165091242e-15 mm.
Paired lift bounds as above. Actual native original-input export
[here](evidence/flush-contact-extra-native-v1.json), independent
report [here](evidence/flush-contact-extra-occt-v1.json). No new
capability point or score change.
