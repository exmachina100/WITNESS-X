# STEP-ELLIPSE-LENS-OCCT001: independent curved solid readback

Run from the repository root:

```sh
cargo run --release --example wx_k100_ellipse_lens_reference -- --emit /tmp/wx-ellipse-reference
python -m pip install cadquery-ocp==7.8.1.1.post1 numpy==2.2.6
python tools/occt_ellipse_lens_reference.py /tmp/wx-ellipse-reference
```

The emitter constructs three **actual** original WITNESS X surfaces and
embedded solids (ordinary, swapped/reversed native axes and UV ranges,
actual regularized slab Boolean A-minus-B). Each STEP file is the native
rational ellipse lens writer output, not a fitted or tessellated substitute.
For each source face the emitter independently calculates 49 world-space
interior stations directly from its unchanged original surface, validates
inside classification against its actual ellipse trim and retains original
face mapping. No external CAD geometry is used to fabricate the source
samples.

Independent pinned OCP 7.8.1.1 (package cadquery-ocp 7.8.1.1.post1)
reads the actual STEP bytes and checks closed solid topology and
BRepCheck validity, with no manual shape healing, calls to WITNESS X or
surface fitting in the external reader. It finds a one-to-one
correspondence by actual trimmed B-rep distance for all interior sample
points. OCCT's own adaptive volume integration is compared with independent
analytic ellipse-lens volume, not with an OCCT-shape-derived reference.
Acceptance requires max distance <=0.001 mm, relative analytic volume
error <=1e-9, actual 1 solid / 1 closed shell / 2 faces / 4 edges / 4
vertices and no reader-reported load or transfer diagnostics.

Observed local readback: **3/3 passed**, 294 original interior stations.
Max trimmed-face world gap 3.8264712728836685e-16 mm, max absolute
volume error 1.3877787807814457e-17 mm³, max relative volume error
1.4135798584282297e-16. All interval exceedances zero, all three genuine
closed native manifolds valid, no load/transfer diagnostics. The actual
Boolean Difference case has external volume 0.09817477042468105 mm³
vs analytic 0.09817477042468103 mm³. Binary64 numerical residuals here are
measurements on this bounded fixture, not arbitrary exact arithmetic or
general CAD conformance claims.

Machine-readable actual results:
`docs/evidence/x04-occt-ellipse-lens-summary.json`.

SHA-256 of exact emitted input and source records from this run:

| File | SHA-256 |
|---|---|
| actual-difference.stp | a9eeac885a52b24087ac17d4f4eddae2938201e43f4b197e29e43266a3a3be2f |
| direct.stp | bae612bd8c0f5fccc9a92c36c04cf18ca7ea3bc1e675ee3f5f4b8ad00bc742b1 |
| swapped-reversed.stp | 9d86de2daec41d9f48992d1f02e982cebbd1021552dbce278442ba54cd64d49b |
| manifest.csv | b85d3fea830932ce92e25eadfdd7cb3a0abc5b331f2f05604a419d9a76f3afe1 |
| samples.csv | b231ab536264fa64ae5df567d806dfa2012e627f003f2d98bddc4e2abbecfa66 |

The independent workflow pins OCP, generates the original native fixture,
runs the actual reader and uploads all input/output files as reproducible
evidence. This gate is separate from the native geometry CI and is not a
runtime dependency or a competitive OCCT operation comparison.
