# X0.4 External Analytic STEP to Editable Native B-Rep Bridge

## Scope

This slice adds an explicit, additive bridge from admitted `ExternalAnalyticSolid` records (`src/step/external_analytic.rs`) to canonical editable `NativeHoledTrimShell` solids (`src/sewing.rs`) in `src/step/external_editable_bridge.rs`.

Entry points:
- `ExternalAnalyticSolid::to_editable_native_shell(&self) -> Result<ExternalEditableSolid, ExternalEditableBridgeError>`
- `StepFile::external_analytic_editable_shell(&self, solid_id: u64) -> Result<ExternalEditableSolid, ExternalEditableBridgeError>`

No existing STEP parser defaults, external analytic admission rules, Boolean algorithms, or tolerance/score criteria are modified.

## Supported Families and Exact Mathematical Mapping

1. **External Convex Planar Polyhedra (`ExternalAnalyticSolidKind::ConvexPlanar`)**
   - Converts each validated external planar face directly to an exact bilinear planar NURBS `Surface` (`S(u, v) = origin + u * x + v * y`, degree 1x1, padded UV domain to avoid 1-ULP boundary overshoot while keeping exact affine plane geometry) trimmed by exact degree-1 UV line segments from the external `VERTEX_POINT` loop.
   - Respects external `ADVANCED_FACE.same_sense`: reversed faces reverse their UV loop and sew-arc traversal while setting `NativeSewFace.reversed = true`, preserving exact outward face normals and positive volume.
   - Preserves **1-to-1** STEP face, edge, and vertex source IDs (`ExternalFaceProvenance::Exact`, `ExternalEdgeProvenance::Exact`, `ExternalVertexProvenance::Exact`).

2. **External Periodic Right Circular Cylinders (`ExternalAnalyticSolidKind::Cylinder`)**
   - Aligns local frame `(e0, e1, z)` to the external seam azimuth `seam_azimuth_rad` so chart 0 begins directly on the external `seam_edge_id` and its `bot_vertex_id` / `top_vertex_id`.
   - Splits the periodic cylindrical face into **8 exact 45-degree rational NURBS octant charts** (degree 2 in `u`, degree 1 in `v`, exact middle weight `w = cos(pi/8)`, zero mesh/fitting/approximation) with bitwise-identical periodic wraparound endpoints.
   - Trims both planar circular caps on exact bilinear planes with 8 exact rational quadratic circular UV arcs (`w = cos(pi/8)`), preserving exact outward cap normals (`reversed = true` on bottom cap, `false` on top cap).
   - Preserves exact original IDs for the two caps, the original seam edge, and both original seam vertices, and assigns deterministic collision-free IDs (`> max_source_id`) with explicit many-to-one/split provenance:
     - Cylindrical octant faces: `ExternalFaceProvenance::ChartSplit { source_face_id, chart_index, chart_count: 8 }`
     - Circular arc edges: `ExternalEdgeProvenance::SplitFromEdge { source_edge_id, segment_index, segment_count: 8 }`
     - Internal chart seam edges: `ExternalEdgeProvenance::ChartSplitOnFace { source_face_id, seam_index }`
     - Internal circle split vertices: `ExternalVertexProvenance::ChartSplitOnEdge { source_edge_id, split_index }`

3. **Independent Verification Inside the Bridge**
   - Sews via `sew_closed_native_region_shell`, then independently verifies `measure_shell(&shell)` for:
     - positive volume and agreement with `ExternalAnalyticSolid::report().volume_mm3` within `1e-6` relative tolerance,
     - surface area agreement with `ExternalAnalyticSolid::report().area_mm2` within `1e-6` relative tolerance,
     - whole stored support deviation `max_support_deviation_mm <= 1e-6 mm` against the originating analytic planes/cylinder (outward interval Bernstein proof, below). Existing centroid limit remains 1e-4 mm.

## Explicit Refusals and Limits

- `ExternalAnalyticSolidKind::ConeFrustum` and `ExternalAnalyticSolidKind::PointedCone` return `Err(ExternalEditableBridgeError::UnsupportedSolidKind(kind))`. Pointed-cone apex singularity and frustum chart mapping are intentionally excluded from this slice.
- Non-convex planar faces, faces with inner holes, tori, spheres, B-spline surfaces, and assemblies are outside this bridge's scope and remain gated by `ExternalAnalyticSolid` admission.
- Original handoff verification used synthetic OCCT-layout STEP and Rust 1.100. It is not independent CAD evidence. The dedicated actual OCCT test uses real STEPControl writer/reader and independent Boolean/whole-boundary samples.


## Independent verification and mathematical corrections

The original patch (SHA256 `c5b5966021362dd3207d303c13ec86d9b637f18112f9d2435e0f12987236f5ba`) is preserved as a distinct source commit with its original external-analytic parent. The independently verified external admission correction is a second merge parent. The wrapped AP242 FILE_SCHEMA lexer correction is the exact already reviewed scoped hunk from local `3e25237`; DATA strings and geometry admission remain unchanged.

The bridge's generated IDs are disjoint from contributing source topology IDs. The 45 required identities (14 split vertices, 16 split ring arcs, 7 internal chart seams, 8 chart faces) are range-checked before allocating; an admitted seam ID at `u64::MAX` now refuses explicitly before any wrap/debug panic or invalid sewing.

The previous 5×5 support samples have been replaced by conservative whole-chart bounds. For a positive rational plane surface, signed distance to the source plane is a convex combination of original control-point signed distances. For each degree-(2,1) cylindrical Bezier chart, homogeneous vector polynomial `X = Σ B_i w_i ((P_i−O)×Z)` and scalar `W = Σ B_i w_i` satisfy
```
radial² − R² = (X·X − R²(Z·Z)W²) / ((Z·Z)W²).
```
The numerator's degree-(4,2) Bernstein coefficients are enclosed with outward-rounded binary64 operations and exact binomial ratios enclosed outward. The positive denominator uses the minimum stored weight and lower squared-axis norm. Dividing by R bounds absolute radial distance because radial+R≥R. The proof covers the stored chart rather than relying on exact mathematical trigonometric identities or a fixed sample grid. The two original cap planes are also checked, not only the generated local cap frames.

Native sewing independently checks paired lifted-edge evidence over complete common curve parameter intervals using the existing native profile and its unchanged physical threshold. Exact source vertex identity is verified against original STEP CARTESIAN_POINT coordinates in native mm; periodic split indices and source edge/face identity sets are checked separately from generated IDs. The explicit chart split order is around +source cylinder axis, starting at the original seam. Native topology alone does not claim general embedded volume certification; these bounded admitted analytic families and independent downstream operations are the evidence.

The independent oracle generates tilted AP214 mm and AP242 inch boxes and cylinders and two AP242 cones with actual OCCT 7.8.1.1 STEPControl_Writer. It reads the original and native STEP export, performs its own cut against the separately exported cutting tool, then compares valid closed geometry, volume, area, centroid and bidirectional trimmed-boundary distances. Trimmed-boundary samples are external evidence, not a continuous certificate. Native whole paired-lift and support proofs remain separate. Both cone kinds are explicitly refused; no claim of arbitrary curves, conic solids, or assembly occurrence editing.

### Actual independent measured evidence (Rust 1.101 / OCCT 7.8.1.1)

Four actual STEP source solids each produce a valid native bridge and an independently
verified through-bore edit. Across all eight exported actual geometry comparisons,
there are 7,972 bidirectional trimmed-world stations; max absolute volume difference
(6.531\times 10^{-8}\) mm³, area (6.411\times10^{-9}\) mm², centroid
(1.269\times10^{-11}\) mm and sampled world-boundary gap
(5.954\times10^{-11}\) mm. OCCT validates one closed solid in each comparison;
Euler characteristic 2/genus 0 before editing and 0/genus 1 afterwards, even where
native chart subdivision adds edges. The 72 original native sewn edges were checked
at 257 stations each against their complete paired-lift certificate, maximum observed
gap (9.939\times10^{-11}\) mm. The actual source-vertex positions are compared to
the original STEP coordinates with the admitted unit conversion. Both genuine cone
families refuse at the bridge. [Independent numeric report](evidence/native-external-editable-bridge-occt.json).

## Cone frustum successor

The exact original Neon frustum patch SHA256
`a1aa1485881bbf06c2d90768162d265e439240e70624b50aee7242a95f329988`
is local source `7691752`, direct original editable bridge parent `d756639`.
The distinct composition `4a2ca17` retains that original source and verified
bridge `9f0d2e5` as ordered merge parents. The previous refusal and four
box/cylinder measured evidence above describe that predecessor, not the new
frustum capability.

The bridge extends the periodic chart construction to positive nonzero endpoint
radii varying linearly with source axial height. Both increasing and decreasing
tapers reuse the original contributing face/edge/vertex provenance, and a
checked 45-ID allocation preflight prevents identity exhaustion. The original
cap source planes are certified by the same outward control hull bound; no
source geometry, unit handling, distance tolerance, mass or centroid gate
changes.

For axial direction Z, original source reference radius R, stored source
half-angle α, and source origin O, the physical source radius law is
```
z = (P−O)·Z / |Z|
r(z) = R + z tan(α).
```
Write the positive rational chart denominator W and homogeneous vector/scalar
polynomials X=Σ Bᵢ wᵢ ((Pᵢ−O)×Z),
Q=Σ Bᵢ wᵢ (R |Z| + tan(α)(Pᵢ−O)·Z).
Then
```
radial²−r(z)² = (X·X−Q²)/((Z·Z)W²).
```
The degree-(4,2) Bernstein numerator coefficients are enclosed with directed
binary64 intervals; the exact stored half-angle tangent is bounded by
alternating sin/cos Taylor series and a first-omitted-term remainder (not by
assuming a correctly rounded libm tan). Every control's affine radius-law
interval has a strictly positive lower bound, so a positive rational convex
combination gives a whole-chart lower radius, used with the positive weight
and axis norm lower bounds to derive a conservative radial deviation. The
same row weights make the native axial parameter an exact affine blend of
row parameters: bound stored-control axial deviations from their row values
to enclose the entire native axial lift. This supports the original
1e-6 mm support gate on the whole stored chart, not a test grid.

The regularity test also certifies the whole ruled chart. Because the two
rows share identical angular weights W(u), set homogeneous row vectors
P0,P1 and D=P1−P0. The numerator of the Jacobian orientation of either row is
```
(P' W−P W') × D
```
with positive denominator W³ (native v-span positive). Its projection along
the chart's outward mid-radial direction is a degree-5 Bernstein polynomial
in u. All coefficient lower bounds must be strictly positive for both rows,
so the affine blend in v remains positive over the entire chart, including
every edge. No sampling substitutes for a between-station regularity proof.
The collapsed pointed-cone row cannot pass and both pointed-cone orientations
remain explicitly refused at the API. No dormant apex-triangle work or general
conic topology claim is introduced.

The actual independent corpus extends the predecessor's genuine four boxes and
cylinders with four tilted frusta from OCCT STEPControl_Writer: AP214 mm increase,
AP242 inch decrease, AP214 mm decrease, and AP242 mm increase. All source
face/edge/vertex split indices and original physical source vertex lifts are
checked. A true malformed seam pcurve and near-u64-limit identity are tested
for explicit refusal. Real native through-bore Difference and native edited
STEP readback are checked against independent OCCT cut, mass, centroid,
face-wire Euler/genus and bidirectional actual trimmed-boundary distances.
The dedicated workflow also runs the adversarial support/Jacobian unit tests.

### Frustum actual independent measured evidence
Pinned Rust 1.101 optimized 24/24 bridge and retained external admission tests
pass, including the prior genuine four boxes/cylinders and four genuine frusta;
both pointed-cone orientations explicitly refuse, and original synthetic frustum
and offset-seam inch assertions remain unchanged. Actual source frustum bridge
and true through-bore volumes (mm³) are 172923.732→165923.732, 129733.329→122113.329,
214248.241→206648.241, and 190459.055→182959.055. Each frustum's 24 sewn edges
are sampled at 257 stations against the existing whole paired-lift bound; maximum
observed native seam gap (6.030\times10^{-14}\) mm.

Independent actual OCCT 7.8.1.1 original and exported STEP geometry + independently
computed cuts pass all 16 bridge/cut comparisons (8 frustum, 8 retained family).
All are valid closed solids, face-wire Euler 2→0/genus 0→1. Across the 8 frustum
geometry comparisons and 9,912 bidirectional trimmed-boundary stations, maximum
absolute volume difference (1.159\times10^{-7}\) mm³, area
(1.004\times10^{-8}\) mm², centroid (1.158\times10^{-11}\) mm and sampled
trimmed-boundary gap (8.185\times10^{-11}\) mm. The whole combined actual
corpus has 17,884 external trimmed-boundary stations.
[Independent expanded evidence report](evidence/native-external-cone-frustum-bridge-occt.json).

## Regular ring torus successor

Exact original Neon ring torus patch SHA256
`bde37aa1c63b70665603f326ecc7fdc4d0e27d39f115b5be7a4b87d1861d990f`
is local source `19d4ed3`, direct original frustum parent `7691752`.
Composition `258f1c8` retains original and independently corrected frustum
`14b3058` as true ordered merge parents. Prior strict associated-pcurve
incident support ownership/count applies to torus as well. The prior actual
plane/cylinder/frustum evidence above remains historical.

The admitted source profile is one outward regular ring torus face with two
closed distinct circular seam edges, shared vertex, exactly two original
pcurves per seam, opposite topological uses and a positive winding. Major radius
strictly exceeds minor radius and the existing physical guard; horn/spindle
and malformed topology refuse. The already validated external length scale is
applied to the actual torus placement, and radians are required, rather than
borrowing a generic parser unit context. Source circles' normals, centers and
radii bound the complete circle displacement, not only the shared vertex.
Both actual original seam pcurve lines are bounded across the complete other
coordinate period using the torus physical minor or largest azimuthal radius;
line drift and endpoint/period mismatch are checked in millimetres. A
dimensionless-small slope or normal tilt that creates a physically-large seam
gap refuses. Bounded raw angular representatives avoid ambiguous huge periodic
gauges.

The editable representation preserves exact seam vertex provenance, each of the
two original seam edges split into eight arcs, 112 interior chart edges, 49
interior vertices, and 64 chart face indices. The 255 new identities are
range-checked before allocation. The mathematical surface is a tensor-product
of two rational circular octants, producing 64 degree-(2,2) single clamped
cells; positive weights, periodic wraparound and existing whole paired-pcurve
sewing stay unchanged.

### Whole implicit surface and Jacobian certificates

Let H be the weighted homogeneous vector polynomial for P−O, with positive
denominator W. Source torus axis Z, major radius R and tube radius r give
```
S = H·H + (R²−r²) W²
C = H×Z
F = |Z|² S² − 4R²(C·C)W²
  = |Z|² W⁴ (t²−r²) ((rho+R)²+z_ax²−r²)
```
where rho is physical distance to the axis and t the physical distance to the
spine circle. Bound every degree-(8,8) Bernstein coefficient of F by outward
interval products on the stored binary64 poles and weights. The second factor
is positive for R>r. It is tightened conservatively with a lower rho bound
from the fixed mid-chart radial projection of all stored control points (a
positive rational convex combination). The positive denominator uses the
source axis norm lower bound and minimum stored weight. First use t+r≥r to
obtain a coarse radial distance bound; then use t+r≥2r−coarse to tighten when
positive. This is a whole stored-chart distance certificate, not an ideal
trigonometric identity or 3×3 support sample.

For the actual stored chart the homogeneous derivative numerators
`A=H_u W−H W_u` and `B=H_v W−H W_v` yield physical oriented Jacobian
`A×B/W⁴` (normalization of positive parameter spans does not change sign).
The degree-(7,7) Bernstein coefficients of its projection along the outward
mid-chart direction must all have strictly positive interval lower bounds.
Thus nonzero oriented Jacobian holds throughout the full cell, including its
boundary. A collapsed patch refuses. No blanket general embedded-surface
certificate is claimed; this is a regular ring torus construction with
bounded whole support, paired lifts, and independent actual geometry.

The dedicated actual OCCT test generates real tilted AP214 mm and AP242 inch
torus sources plus a separate larger real torus for physically excessive UV
drift and seam-circle tilt, horn/spindle/angle-context/orientation refusal.
Actual source vertex positions, seam and interior index sets and 129 stations
on every paired edge are checked. Native bridge STEP exports are reread,
alongside deterministic analytic exports, and a bounded outer-rim notch
is attempted as a real native Difference. OCCT independently computes the
same cut, checks valid topology, mass, area, centroid, and actual trimmed
boundary when strict native edited export admits the result. A native edit
accepted before a typed edited-export refusal is reported separately;
unsupported through-hole or arbitrary torus booleans are not claimed.

### Ring torus actual independent bounded result and known strict reference gap
Pinned Rust 1.101 optimized 30/30 passed (six torus and 24 retained external
analytic/editable cases). All 24 prior actual plane/cylinder/frustum native
source/tool/edited STEP outputs reproduce byte-for-byte. Actual tilted AP214
mm and AP242 inch ring tori admit to 64 faces, 128 edges, 64 vertices, genus
1. Both source analytic and native editable STEP exports re-import; the
entire implicit support bounds are 1.924e-12 and 1.826e-12 mm respectively,
and 129 stations on each of 128 whole native paired edges observe zero
lift gap. Both actual native bounded notches commit and export/re-import.
All original synthetic support and geometry assertions remain unchanged.
Large actual source seam physical drift, circle plane tilt, horn/spindle,
angle-context and inward orientation refuse. No generic predicate, exporter
or physical tolerance was loosened.

Independent OCCT 7.8.1.1 reads both original and native geometries and cuts
the independently verified same tool. All six raw comparisons preserve
one valid genus-1 solid; 21,884 bidirectional trimmed-boundary stations,
max world gap 3.033e-11 mm. Both actual source analytic exports and both
native bridge exports qualify the original strict limits, as does AP214
outer notch (absolute volume gap 5.0963e-6 mm³). AP242 inch outer notch
**remains raw strict OCCT RED**: absolute volume difference 1.3224257e-5
mm³ exceeds the unchanged 1e-5 mm³ comparator. Its other raw criteria
(area 9.607e-7 mm², centroid 1.250e-9 mm and boundary 3.033e-11 mm) pass.

This discrepancy is independently investigated, not scored away.
The interval proof script tools/occt_torus_notch_interval.py reads exact STEP
decimal radii/units, constructs the interval-normalized original frame,
checks the six tool's raw exported bilinear supports, full unit-square trims,
exact shared corner coordinates and outward orientation. The tool's projected
corner errors are below 1.893e-14 mm and 1.345e-14 mm, giving strict 1e-13 mm
boundary tubes. Corresponding bilinear boundary homotopy encloses actual
removed material between expanded/shrunken ideal tools. The exact circular
torus notch integral is bracketed using smooth endpoint substitutions and
outward Simpson integration with interval automatic-differentiation fourth
derivative bounds over each full subinterval. Both independent volume
interval widths are below 4e-9 mm³. In the inch case the certified remaining
volume is [96396.387946262360978..., 96396.387946265900622...] mm³.
The native internal remaining volume differs by +[2.8618,2.8654]e-6 mm³,
and the exported native volume evaluated by OCCT by +[2.7975,2.8011]e-6
mm³; both fit 1e-5. OCCT's independent cut volume differs by
−[1.042670,1.042316]e-5 mm³, outside. Its volume integration remains stable
from epsilon 1e-8 through 1e-14. OCCT default fuzzy operation value 1e-7
mm and source/tool read max tolerance 1e-7 mm were unchanged, but its own
cut assigns edge tolerance 5e-6 mm and vertex tolerance 5.000001e-6 mm.
The source STEP inch declared uncertainty is 2.54e-6 mm (1e-7 file units),
mm source 1e-7 mm, native tool 1e-6 mm. This identifies a reference
disagreement; it does not establish full strict OCCT notch parity.

The new dedicated workflow uses explicitly bounded qualification: both
source analytic/native reexports and AP214 strict notch must pass; the
exploratory inch notch's raw red is always retained, with the other raw
checks and independent native interval bounds required. The default full
oracle (scope all) remains nonzero/red. No frozen benchmark or numerical
threshold is changed. Arbitrary through-hole or full torus Boolean parity
remains unclaimed. [Machine-readable six comparisons and certified
interval report](evidence/native-external-ring-torus-occt.json).
