# C38 — frozen expanded actual matched operation suite

The C36 six original curved Boolean operators and C37 three original
signed normal offsets plus singular collapse are replayed by the new
runner without modifying their existing fixtures, comparators or reports.
C38 adds two original C26 native fixed-frame rail section sweeps, one
polynomial cubic and one reversed positive-weight rational cubic nonplanar
rail. The actual independent OCCT operator is
`BRepOffsetAPI_MakePipeShell.SetMode(gp_Ax2)`, adding the original section
wire at the original rail's first vertex with both contact and correction
disabled. The input is the exact same original curve poles, weights,
degree, parameter domain and orientation as native C26. No native output
surface, STEP transfer, or other proxy is fed to the OCCT operator.

Native outputs are emitted from release operation results, including
original source D1 stations, actual surface positions and first partials,
and four original native boundary curves. OCCT is required to recreate the
source coefficients and D1, build a valid open one-face topology
(1F/4E/4V), preserve the actual native UV domain and match the full
483 native output stations per case. All four actual topological edge
curves are matched independently by both endpoints and native domain;
88 native boundary samples per case compare to the actual OCCT edge
curve, not to a simulated isocurve. The new runner records OCCT's actual
approximation error, matched position and first-jet residuals, normal
angle and independent source correspondence; sampled area is compared
with the original native whole-support lower bound. This is not a claim
of an independently proven full-domain OCCT embedding certificate.

A third native request has nonmonotone original rail gauge controls,
which the kernel explicitly refuses because its whole-domain certificate
is not admitted. OCCT is actually invoked with those original inputs;
the outcome is recorded separately, never counted as a matched pass.
Even a valid OCCT B-rep does not prove this native profile admissible.
C27's exact C2 quintic station interpolation law has no verified
same-semantics independent implementation in this suite; it is recorded
as unavailable, not claimed through generic loft or readback. No licensed
Parasolid comparator is available.

The matched position/first-jet limits remain 1e-8 in native units and
the angular gate remains the original WX-K100 0.1 degrees. None of the
normative scoring criteria, original tolerances or earlier evidence are
changed. All output artifacts and their independent hashes are generated
by fresh execution.

Reproduce, using pinned `cadquery-ocp==7.8.1.1.post1 numpy==2.2.6`:
```sh
python tools/wx_k100_frozen_operation_suite.py --output /tmp/wx-frozen-operations
```

The output directory must have no existing C36/C37/C38 children. Each
provider report contains exact source evidence; the aggregate lists
matched passes and nonmatched/unsupported separately and retains
unavailable providers/operations, formal WX-K100 score and rank null.
The eleven selected matched cases are not eleven additional capabilities
and cannot establish full Parasolid parity.

## Actual measured release evidence

Exact source `5b7ad97c41ba6792b78bf3a7383e0d3fb047e954`,
[CI 52537962946](https://github.com/exmachina100/WITNESS-X/actions/runs/52537962946):
all three actual same-input operation groups succeeded. 11 matched
operations (six C36, three C37, two genuinely new C38 cases), 2 measured
nonmatched cases. The C38 positive cases have 966 output stations,
176 actual topological-edge evaluations and 88 positive original-source
stations; the measured unsupported input adds 44 original-source stations.

| Source rail | Direct position gap mm | Direct first-jet gap | Normal gap deg | Actual edge curve gap mm |
|---|---:|---:|---:|---:|
| Nonplanar polynomial cubic | 6.526751786450488e-15 | 3.4112268649252394e-15 | 9.411397264362299e-14 | 4.0943002132167226e-15 |
| Reversed nonplanar rational cubic | 1.5282913843594244e-11 | 2.4399616672380507e-10 | 9.986791015225502e-09 | 1.5282727817279165e-11 |

Both independent OCCT outputs are valid 1F/4E/4V with exact original native
parameter bounds. The output signed-area magnitudes sampled were at least
0.3124784827 / 0.201246118, above their original native certified whole
bounds 0.045 / 0.0225. OCCT reported its own approximation residual
9.7379441e-15 / 2.0948925e-11 mm respectively. The unproved gauge case
explicitly refused natively; the actual independent OCCT operator built
a valid 1F/4E/4V face but that is not evidence for native admission or
a proven full-domain embedding. It is not a matched pass.

Exact source/artifact hashes are embedded in the generated provider
reports and aggregate inventory. Formal WX-K100 score/rank remain null.
