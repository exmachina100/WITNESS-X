# X52 composed-normal budget independent source review

Reviewed exact `fc8bd04cc589a2ce51554ed9c559bebbbb4eebe4` on
`claude/x52-composed-normal-budget`, +2/-0 descendant of X51
`b492a5752ef5da711a45740bb65e277f78c38656`. Final commit is workflow/docs
only. Previous X52 source changes are reviewed against exact X51 including
the prior independently reproduced decimal presentation bug. No source
mutation, native build, merge, new criterion or score change.

## Exact reduction and unchanged budgets

For derivative direction of degree n, write a homogeneous Bezier H as
(1-t)A+tB, where A and B are degree n-1 subnets, with the other tensor
direction unchanged. H'=n(B-A) in normalized coordinates. Then
W Q' - Q W' = n(A_w B_q - A_q B_w), since the self terms cancel and
(1-t)+t=1. Native extent division accounts for parameter scaling.
Therefore numerator tensor degrees are (2p-2,2q) for U and
(2p,2q-2) for V; exactly the same mathematical polynomials as the
expanded (2p-1,2q)/(2p,2q-1) controls. Degree elevation forms convex
combinations, so the expanded hull is contained in the minimal hull:
the smaller net cannot create a falsely tighter hull merely by its
representation. Existing implementation is floating-point sufficient
normal guard, not an interval global embedding certificate.

At p=12,q=5 the old pair count is 24*11*25*10=66,000; minimal
23*11*25*9=56,925. Above 65,536 original per-cell budget the old
representation refuses; new minimal-only fallback fits that same budget.
At p=12,q=6, the reduced count is 23*13*25*11=82,225, still refused.
The exact checked multiplicative admission is opt-in for existing
composed trim guard only, retaining old expanded net wherever admitted.
Existing generic guard degree limits, composed degree12, per-cell65,536,
aggregate262,144, 256 per-axis work limits and 1e-12 projected margin
are unchanged. Actual retained code checks computed pair count against
admission and aggregate. Native tests include irregular positive rational
net comparison after independent elevation, both axes, varied degrees,
known normal and fold refusal. Edge positional/normal/shape gates are
unchanged. Degree12 by5 quadratic trim/map now can be admitted; no
arbitrary higher-degree or universal G2 claim.

## Decimal presentation correction

X51 previously checked exact binary64 against Fraction but returned a
decimal representation potentially below it (7/66 observed). X52 now
compares F(repr(f)) to the exact required value, advances by nextafter
toward +infinity if necessary, refuses unrepresentable or negative
values and tests F(0.1), subnormal and large cases. The check of all 120
printed metrics against exact underlying values is present in the
retained-report test. Exact acceptance always remained independent of
presentation. Source fix addresses the reproduced defect.

## Actual repository evidence and CI

Retrieved exact v3 report blob `04389dfd01da035ed4cd1fa1a3a9e4facb07ecc5`
from candidate commit. Verified stored schema3 ok=true, actual inventory
40 edges x65 points (2,600), all40 bounds_dominate; order counts G0=3,
G1=22, G2=15. Max reported positional upper 1.823365186943222e-11 mm,
G1/G2 normal angle 3.683876043401277e-11 degrees and G2 shape upper
9.706294790899422e-14/mm. Maximum native G2 bound
9.148384316170245e-8/mm, close to unchanged 1e-7 gate, not a broader
margin claim. This verifies published report structure and content only.
An independent local 40x65 Python rerun was attempted but cloud
environment attachment/list returned HTTP502 backend unavailable. Do not
conflate remote workflow success or published evidence with an
independently executed rerun.

Exact push workflow 53020492746 Certified trim reference audit completed
success; 53020492699 Frozen panel stability completed success;
53020492748 Geometry evidence was in progress. The reference workflow
audits retained dumps with Python on Windows and Linux, regenerates
native dumps on Ubuntu using Rust1.101, verifies all expected filenames
and freshly solves/audits exact native output on that machine, and
requires byte-equal report reproduced from retained dumps only. It does
not require last-bit identity for freshly solved floats across machines.
This corrects the earlier workflow's inappropriate fresh-dump byte
comparison; no native source or evidence change in final commit.
Windows reference audit reads retained dumps rather than generating new
native dumps there; exact Geometry CI remains necessary.

## Readiness

No reproduced source geometry defect. Source-only algebra, exact published
report inventory and actual reference workflow success support continuing
the frozen Class-A composition after current Geometry and retained
integration gates green. Keep this as bounded composed-trim capability,
not global fairness, surface embedding, N-sided coverage, competitive
parity or formal WX-K100 score. No further research detour.
