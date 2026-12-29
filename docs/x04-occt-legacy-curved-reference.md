# C34 — independent legacy curved product STEP readback

The repository's Rust fixture emitter produces three actual
product-linked curved STEP source files with physical unit context:
AP203 inch complex conversion measure, AP203 inch simple conversion
measure, and AP214 centimetres. The same exact source support data
are evaluated independently before exporting the expected source
stations. Native import of the two AP203 encodings produces exactly
equal native objects and retained source IDs.

Pinned OCP 7.8.1.1 independently reads these original files,
transfers their product roots, checks BRep validity and closed
six-face topology, compares complete actual trimmed face stations,
and integrates enclosed volume. No native kernel is used for the
external reader. Actual report:
[evidence/x04-occt-legacy-curved-product.json](evidence/x04-occt-legacy-curved-product.json).

| Original source | Independent result | Actual volume mm³ | Max source gap mm |
|---|---|---:|---:|
| AP203 inch, simple measure | Accepted, 6F/12E/8V | 139290.04399999994 | 1.6383220776192e-14 |
| AP214 centimetres | Accepted, 6F/12E/8V | 12500 | 1.0841599276764049e-14 |
| AP203 inch, complex measure | Externally refused | 8.5 (wrong physical units) | no face correspondence |

Two real source roots and 312 independent original stations are
accepted. The maximum observed gap among the accepted inputs is
1.6383220776192e-14 mm, absolute volume error
5.820766091346741e-11 mm³, relative volume error
4.178881651689866e-16; both integrated volumes fall in their native
certified intervals.

The third original file was explicitly refused by the independent
physical geometry gate: the pinned reader reports that parameter
"conversion_factor" has illegal type for the complex measure.
It transfers an apparently closed valid shell but incorrectly keeps
raw inch coordinates, giving 8.5 rather than 139290.044 mm³.
That result is not counted as acceptance. The original complex input,
its diagnostic, wrong volume, failed geometry matching and source
file hash remain in the fixture report. The reproduction gate
requires the two actual successes and this exact observed external
refusal. It does not permit an arbitrary failure to masquerade as
expected refusal.

This establishes a bounded real curved direct legacy product
interoperability profile for the accepted encodings, not universal
AP203/AP214 schema conformance or general legacy assembly support.
