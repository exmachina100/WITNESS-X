# G46/C38 supplemental original G20/G18 operation comparisons

Preserve the frozen C36/C37/C38 v1 eleven matched cases and two measured
nonmatches. The fresh v2 runner executes those unchanged, then independently
constructs and models four original native operation cases. No STEP readback
is considered an independent modeled operation. No normative score or rank
is derived here.

- G20 original ellipse and rounded rectangle from accepted core20
  `tests/native_planar_extrusion.rs` (blob aa68d0f1c3d416c86750d517bb219492ee831a50).
  Native rational input poles, weights and native scalar domains are emitted
  directly from the original native source; OCP constructs exact B-splines,
  closes a wire, forms the planar face and invokes
  `BRepPrimAPI_MakePrism` independently. No native output solid is given to OCP.
- G18 original coaxial through cuts from `tests/native_cylinder_boolean.rs`
  (blob 33e91a3ebc46f6e95f1503a42fe128f7707e4e6c). OCP constructs both
  actual cylinder operands from the original same input dimensions and invokes
  `BRepAlgoAPI_Cut`. The native cylinder Boolean preserves original rational
  support faces; actual original operand and result stations are compared
  independently.
- Actual result surface, source edge, and physical rim station distances are
  measured to the independent trimmed shell/edge compound. Native chart
  seams need not be OCCT topological edges for a periodic cylinder.
  Actual unique vertex/edge/face counts and ring-adjusted Euler/genus are
  compared, along with valid one closed solid/shell, native certified volume
  interval, independent actual cap-edge Green integration at 24/48 Gauss\n  nodes times actual modeled cap separation (with convergence), and actual point\n  classifications. Built-in OCCT adaptive volume is recorded separately; an\n  observed rounded-prism error above the unchanged 1e-9 limit is explicitly\n  retained as a failed built-in volume diagnostic, not silently discarded.
  G18 classification is a bounded axial product of the actual retained native cap
  trim classification and actual cap z bounds, not a new general native public
  classifier. G20 uses its existing native public classifier.
- Native zero-length extrusion and eccentric cylinder refusal are actual
  measured nonmatched dispositions, not pass credit. Commercial Parasolid
  is unavailable without a licensed provider; general curved Boolean is not
  implied by these profiles.

The supplemental geometric gap limit is 1e-8 mm (stricter than the prior
0.001 mm C36 gate), the independent relative volume limit remains 1e-9,
and the original G20/G18 native volume certificate criteria are unchanged.
Selectively comparing actual admitted operators is not proof of industrial
or commercial parity. All reports are fresh and versioned, with SHA256
provenance and formal score/rank explicitly null.

Run:
```sh
python tools/wx_k100_frozen_operation_suite_v2.py --output /tmp/wx-frozen-operations-v2
```

No production/main/integration branch modification is implied by this branch.
