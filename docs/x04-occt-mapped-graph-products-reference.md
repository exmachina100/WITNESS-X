# STEP-MAPPED-PRODUCT-OCCT001 — independent actual product placement

The native fixture emits a single actual AP242 mapped curved-product
document with two independent original native six-face curved slab
products. Their separate product link/definition, local representation
and explicit standard MAPPED_ITEM/REPRESENTATION_MAP rigid operators
are preserved. Product A translates [10,-4,2] mm with no rotation;
product B rotates +90° about Z and translates [-8,7,-1] mm.
Original source world stations are calculated independently from
original local native surfaces by explicit analytic coordinate
permutation and translation, **not** by evaluating the native
reimported placed result or the external reader's coordinates.

Reproduce:

```sh
cargo run --release --example wx_k100_mapped_product_reference -- --emit /tmp/wx-mapped-products
python -m pip install cadquery-ocp==7.8.1.1.post1 numpy==2.2.6
python tools/occt_mapped_product_reference.py /tmp/wx-mapped-products
```

The separately pinned OCP 7.8.1.1 reader directly opens the actual file,
checks two real independent transfer roots and two transferred positive
closed solids, and matches each body's six actual trimmed faces to
its manually placed original world stations. It checks actual
BRepCheck validity, closed shell, 6 faces/12 edges/8 vertices per product,
world-position tolerance <=0.001 mm, independent analytic volume
relative error <=1e-9 and no external load/transfer warnings.
No native runtime or manual shape healing is used by the external
reader, and this is direct product-instance geometry readback, not
general assembly metadata parity.

Observed actual local readback: **2/2** roots transferred and accepted,
two actual closed valid solids, 312 original manually placed source
stations. Max measured gap **1.9860273225978185e-15 mm**.
Volume A exactly 8.5 mm³, B exactly 12.5 mm³ within measured binary64
precision (max observed absolute error 0); no load/transfer warnings.

Raw per-product result and three exact emitted input record SHA-256
hashes are preserved in
`docs/evidence/x04-occt-mapped-graph-products.json`. The separate
pinned workflow generates and uploads all actual input and output
evidence files. This is bounded AP242 representation placement
interoperability only, not assembly hierarchy or general AP conformance.
