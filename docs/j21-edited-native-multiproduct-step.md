# J21 — independent edited native products in AP242

The C34 single edited shell is now a reusable building block for bounded
multi-product interchange. `step::export_edited_products(&[EditedProductSpec])`
accepts 2–8 separately authored positive native sewn shells, unique product
identifiers, name and revision. It outputs a single canonical AP242 document
with one actual ADVANCED_BREP_SHAPE_REPRESENTATION and product-definition
root per body, plus scoped native-to-STEP face/edge/vertex/PCURVE maps.
The existing single-solid exporter first certifies both lifts of every
piecewise cubic shared edge at the unchanged 1e-6 mm bound.

The canonical `StepFile::edited_native_products()` traverses the actual
product definition links, checks identity and context, rejects shared
record scopes and orphan records, and independently validates every
body's original NURBS and native UV pcurves with the existing strict
edited-native-shell reader. Export self-checks original surface equality,
edge and vertex mapping and every UV arc (including orientation reversal)
against the reimported bodies. Product scopes have disjoint STEP entity
identities even when original native identities collide across bodies.

Acceptance uses the actual native Boolean through-bore and the native
filleted rim from C34 in the same STEP file; no reconstructed proxy.
Native checks preserve each topology, exact original supports, product
identifier/name/revision (including quoted apostrophe) and independently
computed volume, area, centroid. Duplicate product identifiers and orphan
records refuse. Separate independent OCCT 7.8.1.1 readback checks two
transfer roots, valid solids, and matches each body's geometric measures,
not face enumeration. See `tests/edited_multiproduct_step.rs` and
`tools/occt_edited_products_reference.py`.

Scope: direct independently placed product roots already in world mm,
not arbitrary assembly relationships, instancing, mixed units, cavities,
shared record contexts or PMI. No fused-volume or inter-body collision
claim. Bounded original UV Bézier arc/edge-certification requirements
from the original exporter and global canonical parser limits remain.
