# Independent opposite-edge reference admission

The eight committed opposite-neighbor synthetic requests cover mixed G1/G2
orders and both relative upper-edge traversal directions. Native JSON
comparison independently checked 8/8 candidate outputs: maximum gap
1.776573666601473e-15 mm, tangent-plane error 2.0680553851230844e-14 degrees,
G2 shape operator gap 1.5023849922161381e-16 1/mm.

For an optional independent OCCT 7.8.1.1 test, create a JSON lines file:
```sh
node --input-type=module -e "import {oppositeNeighborRequests} from './crates/witness-x-surfacing-adapter/scripts/opposite-neighbor-cases.mjs'; for (const r of oppositeNeighborRequests()) console.log(JSON.stringify(r));" > /tmp/opposite-requests.jsonl
python tools/occt_opposite_reference.py /tmp/opposite-requests.jsonl
```
The reference uses exactly the two selected native edges retained by their
original planes, with requested G1 or G2 per edge and the same numerical
targets. No invented closing rails are provided. All 8 OCCT MakeFilling
calls returned one face with IsDone true, but BRepCheck_Analyzer rejected
every result. Invalid reference results are deliberately unmeasured for
surface parity. This is evidence of admission difference for this very
specific two-constraint API and fixture, not general OCCT superiority,
Parasolid comparison or validation of the user's original app fixture.
See docs/evidence/opposite-edge-occt-admission.json.

A separate independent rational basis reconstruction audit of actual web
WASM checked four projected guide flow modes and the concave U closure
with 24 native patches, 6 regions and 5 diagonals: maximum projected guide
reconstruction gap 7.022e-16 mm, original boundary gap 0, diagonal gap
1.388e-17 mm, ring/cap gap 1.986e-15 mm across 2340 checks.
Run node scripts/mapping-review.mjs from the adapter after generating
its web pkg.
