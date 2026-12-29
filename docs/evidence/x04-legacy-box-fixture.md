# Independent checked-in Witness 3D top-box surfacing fixture

This is the checked-in reproduction, **not** proof of the exact user's
historical app session. No production application was modified, rebuilt,
pinned, deployed or remotely written. The old app itself was not launched.

## Provenance

- Legacy Witness-3D commit `7f6d8b838d37164dff9eb9f4a9113187a3eece8d`.
- [Browser fixture, lines 90–100](https://github.com/exmachina100/Witness-3D/blob/7f6d8b838d37164dff9eb9f4a9113187a3eece8d/web/test/browser-xnurbs.cjs#L90-L100):
  50 mm initial cube, picks four top-edge midpoints, cycles G0 -> G1 -> G2,
  expects preview/angle hint and committed sheet. It does not assert
  endpoint-inclusive G1/G2 acceptance.
- [App edge side reader](https://github.com/exmachina100/Witness-3D/blob/7f6d8b838d37164dff9eb9f4a9113187a3eece8d/web/src/app/App.js#L16300-L16381)
  samples actual source edges (201 stations), face D2 frames (41 stations),
  uses the actual source face mesh to determine outward exit and chooses
  the face whose exit points most toward the boundary's center.
- [App startup and solver path](https://github.com/exmachina100/Witness-3D/blob/7f6d8b838d37164dff9eb9f4a9113187a3eece8d/web/src/app/App.js#L16388-L16610):
  degree 3, automatic spans, Tension .5, Flatness .95 (tolerance control),
  Adjacent with Quad off maps to Normal, 0.01 mm / 0.1° requested. The actual
  surface fitter is `web/src/square.js`, not OCCT MakeFilling. The fitter's
  own default angle refinement target is 0.5° and reports along interior
  edge stations only. The UI reports/warns on requested tolerance miss.
- [Browser OCCT sheet constructor](https://github.com/exmachina100/Witness-3D/blob/7f6d8b838d37164dff9eb9f4a9113187a3eece8d/web/src/splineSheet.js)
  and [desktop constructor](https://github.com/exmachina100/Witness-3D/blob/7f6d8b838d37164dff9eb9f4a9113187a3eece8d/vendor/opencascade-sys/include/w3d.hxx#L3773-L3808)
  instantiate the fitted NURBS support with OCCT / MakeFace(1e-7), not a
  proprietary kernel. The production browser uses replicad-opencascadejs
  1.1.0; this independent harness uses installed OCP 7.8.1.1 for equivalent
  source BRep primitives/frame evaluation and actual B-spline face construction.
- Native WITNESS-X exact base `47d0d5ce603f479c604e36ed8f0fa729325abd53`
  with disposable typed consumer session only; no core/adapter geometry change.

## Reproducible process

Generate the same axis-aligned source box in browser model coordinates
[x,z,-y], actual edge D2 samples and adjacent-face D2 frames from its
OCCT source B-rep, mesh triangles, then run the authorized unchanged
legacy `square.js` fitting function with same selected edge order and
app exit-direction rules. Each selected side is a vertical retained
box face, with paired source normals orthogonal at the four shared
corners. For the native request use the same actual source endpoints,
source face UV bounds/corners (exact affine native planar NURBS), original
selected native span/reversal, and user requested settings; no synthetic
rails or added constraints. Width mapping and algorithm are native
semantics, not a claim the two fit objectives are identical.

The native reproducible input is `crates/witness-x-surfacing-adapter/tests/fixtures/top_box_requests.jsonl` (three requests, one per continuity order). The native regression and optional approximation are exercised by `cargo test --manifest-path crates/witness-x-surfacing-adapter/Cargo.toml --test approximation`. The independent legacy comparison used authorized private source files; those files and code dependent on them are intentionally not vendored here. Legacy numerical measurements below record that one independent run; rerunning the legacy comparison requires authorized access to the pinned app source and equivalent OCCT tooling.

Independent OCP reconstitutes actual B-spline poles/degrees/knots using
the same MakeFace tolerance, checks BRepCheck validity, samples each actual
output edge with exact source interval correspondence at 65 stations
including both endpoints, evaluates analytic D2 and source planar tangent
normals, and computes full Frobenius shape-operator norm to the planar
zero reference (hypot of principal curvatures). The 65×65 sampled grid
checks Jacobian/projected orientation; it is not global embedding proof.

## Verified results

| Mode | Output | App reported turn | Independent max gap (mm) | Independent max angle incl endpoints | Independent max shape gap (1/mm) |
|---|---|---:|---:|---:|---:|
| Legacy JS G0 | OCCT face valid | n/a | 1.77636e-15 | 90° (not requested) | 3.81317e-16 |
| Legacy JS G1 | OCCT face valid | 2.6716093° | 4.81914e-14 | 89.999999999986° | 5.43058 |
| Legacy JS G2 | OCCT face valid | 3.8870092° | 4.03511e-14 | 89.999999999998° | 4.07294 |
| Native G0 | committed one native fill; independent OCCT face valid | n/a | 0 | 90° (not requested) | 0 |
| Native G1 | refused; no commit | n/a | n/a | lower bound 45° vs 0.1° target | n/a |
| Native G2 | refused; no commit | n/a | n/a | lower bound 45° vs 0.1° target | n/a |

Legacy G1 spans reached 64×64, G2 reached 48×48. Old app own G2 directional
curvature report 0.267603 1/mm is not the same as full shape operator.
Independent denser interior max angle (excluding endpoints) is 7.125°
for G1 and 13.929° for G2. All three valid legacy faces and native G0
have no singular grid stations or significant negative projected-normal
samples in this finite sample; validity is not performance or Class-A
continuity certification.

The legacy 2.6716093° number matches the reported 2.7° behavior on this
actual checked-in fixture, but does not prove the original user session
had the same app version or selected source. A regular single patch has
one tangent plane at a corner; two immutable source planes differ by
90°, so its worst-case endpoint angle is necessarily at least 45°.
Native refusal therefore preserves requested tolerance instead of
silently returning a different geometry or downgrading continuity.
No Parasolid behavior is measured here. No general kernel parity claim.

The derived native request fixture is included at the path above; the legacy source and large output control nets are deliberately omitted. The numeric per-edge and endpoint evidence from the independent run is linked in [x04-legacy-box-metrics.json](x04-legacy-box-metrics.json); this is recorded evidence, not a live legacy-app test in native CI.
