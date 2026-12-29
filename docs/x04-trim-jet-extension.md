# X0.4 auxiliary trim boundary-jet extension

## Admission and construction

The original `trim_edge_strip` operation still returns only a collar
equivalent to the original source surface throughout its native UV strip.
A slanted knot preimage inside that collar is not a tensor-product knot
line, so the original-equivalent operation refuses it.

The separate `trim_edge_jet_strip` operation constructs an **auxiliary**
surface matching the source boundary jets at transverse parameter
(s=0), through requested order one or two. It is not an off-trim
representation of the source support.

1. Restrict the original rational UV arc to the specified native span.
2. For each source axis with more than one occupied native knot cell,
   require a strictly signed rational coordinate tangent cone and isolate
   each native knot intersection. Combine both axes' verified preimages;
   exact coincident roots share a break, near distinct roots are refused.
3. Restrict the arc to each interval, admit its original boundary control
   hull in a single source cell, and prove a strictly transverse offset.
   The offset itself can extend outside that cell: this is a mathematical
   cell extension, not a source-equivalent collar.
4. Compose the positive homogeneous rational cell with the restricted
   rational UV arc. Keep only the Taylor coefficients in transverse
   parameter through the requested order, i.e.
   (H_0 + s H_s + s^2 H_{ss}/2) for order two. Convert the resulting
   degree-one or degree-two transverse polynomial into Bernstein form.
   No sampled curve fitting is involved.
5. Stitch full homogeneous strip seams with one shared weight scale,
   then perform exact reconstructible inverse knot insertion. Reject if
   the requested order cannot be reconstructed at every auxiliary knot.
6. Independently compare original source position and requested first/
   second chain-rule derivatives at the real native pcurve, including
   each piece and both sides of every break. The samples supplement,
   rather than replace, the algebraic boundary-jet construction.

The match operation tries the original-equivalent collar first. Only
the explicit unsupported knot-cell case can invoke the auxiliary path
for G1/G2. Source-region inward direction, original boundary immutability,
strict projected regularity, simultaneous network constraints and
independent original-source seam residual checks remain unchanged. The
solved candidate's along knot order is independently checked for the
auxiliary path. `TrimMatchReport.used_auxiliary_jet_strip` distinguishes
the two paths.

## Evidence

Local tests: 3/3 passed, with 48 source stations in each accepted case.

| Actual seam fixture | Position gap mm | Normal angle deg | Shape operator gap |
|---|---:|---:|---:|
| Straight trim, genuine cubic C2 native U/V knots, G1 | 5.71414e-15 | 3.89231e-13 | — |
| Straight trim, genuine quintic C4 native U/V knots, G2 | 1.08875e-14 | 7.42538e-13 | 5.06001e-13 |
| Curved rational trim, genuine U2 C1 / V3 C2 knots, G1 | 4.44089e-15 | 7.16628e-13 | — |

The auxiliary geometry is deliberately shown to differ from the source
away from the trim; insufficient native knot continuity for G2 is
refused. Source and original candidate remain unchanged.

## Current limits

Not a general trimming or arbitrary G2 capability. Unresolved or
nonmonotone knot crossings, near-coincident distinct roots, excessive
degrees/span counts, incompatible rational denominator jets, nonpositive
Taylor weights, and insufficient full auxiliary tensor-strip continuity
fail closed. A source that is C2 can still be insufficient for a C2
auxiliary tensor strip because higher mixed derivatives affect the
transverse Taylor fields. The original source's off-trim equivalence is
never inferred from this operation.

### One-sided coincident native knot slab

A positively weighted original trim can lie exactly on an interior native support knot while traversing another genuine knot in a non-affine native parameterization. If the transverse UV offset uniquely enters one adjacent slab, the auxiliary exact Taylor construction restricts the *original immutable source* to that slab and uses it for the original-source independent derivative audit. The opposite support side may be only G1-compatible and carry different curvature; no request to match it is made. This does not lower the along-trim knot continuity requirement, does not treat the auxiliary strip as source-equivalent off the trim, and does not snap near-coincident coordinates. Tangential/ambiguous side selection or offsets crossing another knot in the coincident coordinate refuse; match operations still verify the actual retained region before solving.

The source-checkpoint test constructs a weighted non-affine native trim on the C1 knot, compares the left and right one-sided G2 derivatives, reflects the admitted retained Taylor polynomial for an editable candidate, and independently samples the final source geometry. Runtime acceptance is pending verification.
