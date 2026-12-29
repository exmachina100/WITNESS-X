# C36 — matched curved Boolean modeling, independent OCCT reference

This is actual independent modeling, not simply a STEP readback test.
The native emitter constructs the original B35 curved graph operands
`pair(axis, axes)` as exact native positive six-face slabs, writes the
actual operands in AP242 STEP, and runs the native crossing Boolean solver
on those same source objects. The reference script imports these original
A/B STEP files and performs actual pinned OCCT
`BRepAlgoAPI_Fuse`, `BRepAlgoAPI_Common` and `BRepAlgoAPI_Cut` operations.
The native result STEP is separately imported only for comparison; it
never enters the external Boolean operation.

The six admitted cases span two crossing coordinates and world-axis
permutations. Curved lower support is `along²/8`; top A and B are
`lower + 2 ± (cross-1)/2` on the world projected rectangle [0,2]².
Independent analytic operand volumes are 8 mm³ each; actual Union,
Intersection and A-minus-B volumes are 9, 7 and 1 mm³ respectively. The
Difference uses the native actual five-face wedge construction, not a
zero-thickness slab.

The independent reader checks both actual results are positive, genuine
one-solid/one-closed-shell B-reps with BRepCheck validity. Native source
face correspondence is measured with original native trimmed-interior
face stations against the actual external Boolean's trimmed faces.
Reverse direction samples actual OCCT trim-valid UV positions (not merely
underlying supports), comparing to the separately imported native result's
trimmed faces. Every distance is to the boundary faces, not to the solid
membership interior. Native and external topology inventories are kept
separate; extra valid partition faces in native vs external results are
not forcibly matched or claimed equal. Independent analytic world-space
points (strictly off source boundaries) are classified by OCCT against
both imported operands, native result and actual independently modeled
reference result.

Reproduce with pinned cadquery-ocp 7.8.1.1.post1 / numpy 2.2.6:

```sh
cargo run --release --example wx_k100_matched_curved_boolean -- --emit /tmp/wx-matched-boolean
python tools/occt_matched_curved_boolean.py /tmp/wx-matched-boolean
```

The separate OCCT workflow retains the original four operand STEP files,
the six native result STEP files, actual six independently computed OCCT
result STEP files (written after measurement, not reread for measurement),
all original forward/native and reverse/OCCT stations, the manifest,
per-case metrics and SHA-256 hashes. Inputs and analytic source geometry
are unchanged. It is not an external runtime dependency.

## Observed measured outcome

Independent GitHub Actions run 52521969671, job 162493394093, succeeded
on exact source commit 906d7e67e1d34ab34b653893cfbad893921c8fe6.
[Actual run](https://github.com/exmachina100/WITNESS-X/actions/runs/52521969671).
Artifact ID 18144562820 is the complete original evidence archive
(122,306 bytes; archive SHA-256
e520f6e9bce1fd1f1fa3b6a3a16713afb961369c3ea936e4ee7a25ee17167682).
The independent source-only predecessor run 52521807041 also
reproduced identical metrics.

- Six actual matched independent operations passed.
- 2,322 original native-to-reference trimmed-face stations.
- 2,150 actual OCCT reverse trimmed-face stations.
- 1,656 analytic classification stations, each comparing both operands
  and both actual output solids with independent expectations.
- Maximum native-to-reference gap: 9.930136612989092e-16 mm.
- Maximum reference-to-native gap: 9.42055475210265e-16 mm.
- Maximum native volume error: 1.7763568394002505e-15 mm³.
- Maximum actual OCCT operation volume error: 2.0090595853616833e-12 mm³.

Acceptance limits are 0.001 mm bidirectional trimmed-face position
distance and 1e-9 relative analytic volume error. These are measurements
on a bounded exact-profile matched modeling fixture, not a general
Boolean robustness, speed, commercial kernel parity, or score claim.

The separately executed local OCP 7.8.1.1 run reproduced all six CI
measurements bit-for-bit. Its original machine-readable per-case report
and 24 SHA-256 exact input/output record hashes are preserved in
`docs/evidence/x04-occt-matched-curved-boolean.json`. Exact reference
topology was observed rather than inferred from native topology:

| Operation (each permutation) | Native faces/edges/vertices | Actual OCCT faces/edges/vertices | Native / reference sample counts | Analytic inside / outside |
|---|---:|---:|---:|---:|
| Union | 10/20/12 | 13/25/14 | 490 / 541 | 80 / 196 |
| Intersection | 10/20/12 | 7/15/10 | 490 / 331 | 40 / 236 |
| Difference | 5/9/6 | 5/9/6 | 181 / 203 | 20 / 256 |

All twelve modeled output inventories above are one positive,
closed, BRepCheck-valid solid with one shell. Differing inventories for
Union and Intersection are reported deliberately; both surfaces and
enclosures pass the independent geometry and classification checks.
