# J04 — bounded exact regularized solid contacts

The strict transverse entry point `shell_boolean::boolean_shells` is unchanged.
`shell_boolean::boolean_shells_regularized` is a separate regularized volumetric
operation, including contact cases not currently admitted by the transverse
intersection tracer; it falls back to that existing operation where the
specific contact proofs below do not apply.

- **Coincident**: exact one-to-one equality of original rational supports,
  trim regions and orientation, independent of input topology identifiers or
  face ordering. Union/intersection retain the first operand and its lineage;
  difference is empty. Positive oriented volume and requested seam budget
  remain required. Embedded source operands are a caller precondition as
  for the strict solver.
- **Fully shared planar cap**: geometrically identical original cap charts and
  trims with opposite topological orientation, supported by a coordinate
  plane. For each operand every remaining native support is strictly on its
  respective side, or has exactly one zero boundary control row/column,
  corresponding to a whole-domain linear trim arc shared with the cap.
  Because weights are positive, the nonnegative rational basis certifies
  that the only possible plane contacts are these cap edges. This does
  not extrapolate a sampled coincidence to the whole surface.
- **Zero-volume contact**: if the coordinate-wise control hull extrema
  separate two embedded solid boundaries, even with equality at one plane,
  intersection is empty and difference retains the first operand. This
  includes partial face, shared edge and corner contacts. An unsupported
  union still goes through the strict solver, which will refuse uncertified
  contact; lower-dimensional intersection never becomes a fake solid.
- Full-cap union actually removes both shared cap faces, pairs original
  directed edge/vertex IDs using identical cap pcurves, preserves all
  remaining support/trim and orientation records, invokes the existing
  strict ring-aware native sewer, and checks positive-volume consistency.
  Every output face has its original source operand/face identity. Inputs
  are immutable, and the sewn union owns its own remapped topology IDs.

The regression `tests/regularized_shell_contacts.rs` begins with two actual
rational cylinders whose side supports are curved, and whose exact curved
trim circles meet at a planar cap. The analytic outside surface area is
(2\pi R(R+H)) and volume is (\pi R^2H), for R=1.2 mm and total H=5 mm.
The suite also checks a unit box pair, a multiknot curved shell with distinct
IDs, exact separated volumes, immutable source snapshots, and partial/grazing
union refusal. It does not replace the existing strict transverse random
geometry tests. Baseline red was directly observed with pinned Rust 1.101
`cargo check --test regularized_shell_contacts` (E0432, missing import).

Limits: no differently parameterized cap equivalence, arbitrary tilted or
nonplanar common interfaces, partial-contact union, general tangent overlap,
or embeddedness proof for arbitrary sources. No commercial parity or new
benchmark score is established. No tolerance changes, mesh substitution,
or dependency changes.
