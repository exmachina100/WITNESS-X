# X0.4 mixed corner fan native/trimmed source continuity

`FanTrimEdgeMatch` identifies an original fan boundary and its two
trimmed neighboring half spans. The convenience constructor splits a
selected original native pcurve span at the affine midpoint, matching
the existing corner fan split. Patch i VMin follows start to midpoint;
patch i+1 UMin follows end to midpoint. Source reversal is retained per
half. Callers can instead supply explicit half correspondences when
the original edge has two different neighboring source faces.

`match_corner_fan_mixed_neighbors` prepares each selected trim half
using the same exact actual collar or explicit auxiliary boundary-jet
path as ordinary trim matching. It proves the inward UV side and,
for G1/G2, strict source-strip regularity in its own local normal
direction. Original source one-sided jets at the common midpoint
are checked for the requested continuity; a source midpoint conflict
is a refusal, not a continuity downgrade.

The admitted half strips are immutable source supports in **one**
existing canonical joint corner-fan solve alongside any native grid
neighbors. Existing original boundary and center locks, internal spoke
orders, fixed source locks and strict output regularity remain in force.
Final trimmed half reports are independently measured from the original
source pcurve and native one-sided support, not merely from the solver's
auxiliary strip. Each report retains its original ring, arc, native span,
traversal, requested order and auxiliary-strip flag. A G0 request may
use an order-one auxiliary geometry preparation as a stronger admission
condition; the solve remains G0 and reports no angular or curvature
measurements.

## Bounded scope

- 3–8 corner fan patches, compatible single-span polynomial Bezier
  sources and fan surfaces, degree at most six.
- Per-original-edge G0/G1/G2, same requested order on both halves;
  per-spoke order remains explicit and unchanged.
- No multi-span/rational fan support, no sequential patch solve, no
  relaxation of hard locks or residual tolerances.
- Actual/auxiliary trim admissibility and local transverse-map
  feasibility remain separate. Incompatible map/spoke/source
  combinations fail rather than silently downgrading requested orders.

## Local evidence

Three focused tests passed. A curved original source G1 edge matched its
two actual trim halves with a native grid neighbor; max gap
2.22e-16 mm and angle 3.63e-13 degrees. A planar original source G2 edge
crossed a slanted source-cell knot, using distinct explicitly reported
auxiliary halves; max gap 2.52e-15 mm and angle/shape gap zero. These
fixtures explicitly requested G0 internal spokes. Requested G0 on the
same slanted-knot source independently passed with auxiliary order-one
preparation, actual position gap at most 2.52e-15 mm and neither
angular nor curvature measurements reported.

A separately constructed compatible nonplanar target supplied two
actual interior-trim half face sources; all internal spokes requested
and passed G1 in the joint solve, with source half gap at most
2.10e-15 mm and angle at most 1.20e-12 degrees. Outward offset and
duplicate original boundary requests were refused. Sources and
original boundary/center geometry remained unchanged.
