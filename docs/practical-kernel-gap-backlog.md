# WITNESS X — practical capability gap implementation backlog

Owner direction (29 Dec 2026): implement the supplied Witness X kernel gaps list; **do not change the existing WX-K100/WX-D100 benchmark criteria, scoring, target, or acceptance gates.** This is an additional implementation backlog, not a replacement benchmark. Existing production Witness 3D and the WITNESS 3DX kernel pin remain unchanged until separately approved. Native bounded capability, broader supported capability, and full app usability are distinct statuses. Do not mark any row complete solely from unit tests or a synthetic fixture.

Source: owner-provided gap audit of integration aac992f8, 29 Dec 2026. At backlog start, candidate17 6220e35c accepted; candidate18 7c6aac31 in exact gates. New additions are not evidence of arbitrary input support. Refer to `docs/x04-capability-batch-c.md` for original tasks and frozen benchmark definitions.

## Execution order and evidence

| ID | Implementation task | First deliverable / requirement | Status |
|---|---|---|---|
| G01 | Arbitrary uniform four-sided fill spans | Actual native Coons fill for 3, 5, 6 and 12 per-side spans through app request; preserve exact boundary, no power-of-two workaround | bounded candidate21 actual native adapter uniform 3/5/6/12 spans and browser; nonuniform mismatch refusal |
| G02 | Full-face opposite-edge G1 bridge | App sends original entire wall/neighbor faces, correct native trim and orientation, actual box and sloped probe; report infeasible case separately | queued |
| G03 | Corner infeasibility and approximation | Keep genuine impossible convex corner refusal and numerical diagnostics; explicit user-selected approximations only | bounded existing; broaden app |
| G04 | General trimmed-edge G1 | Broaden supported source trims, nonmonotone cell crossing where mathematically valid, original native tangent checks | partial |
| G05 | General trimmed-edge G2 | Original second-jet/curvature continuity on broader rational and multisided inputs with honest refusal | partial |
| G06 | Arbitrary 3D boundary loop fill | More non-star-shaped curved loops, multiple holes and valid chart partition; certified topology and original edge agreement | partial |
| G07 | Internal continuity of N-sided fills | Actual G1/G2 between regions on curved rational, nonaxis-aligned sides; preserve outer originals | partial |
| G08 | Mixed per-edge continuity | Broaden mixed G0/G1/G2 across rational and curved boundaries beyond straight projected 3–8 sides | partial |
| G09 | Guide network generalization | Mixed native iso and projected, multiple open/closed/floating guides with real correspondence | partial |
| G10 | Flatness and Tension | Extend true shaping beyond single rectangular supports and run real app control behavior | partial |
| G11 | Boundary flow | Extend Natural/Normal/Next/Adjacent beyond single rectangle; no unsupported commercial parity claim | partial |
| G12 | Quad-sided surface output | Genuine rational untrimmed four-sided output where feasible; quality-ranked decomposition otherwise | partial |
| G13 | One-closed-curve output | Native trimmed patch/loop display and usable sheet creation in disposable app | partial |
| G14 | Live regenerate & history | Stable original edge IDs, revision-safe fill preview/commit/recompute/undo/redo; no mutation on failure | C32 and follow-on |
| G15 | App adapter breadth | Native Rust and actual browser WASM dispatch for supported fill/solid operations, explicit unsupported; no production pin change | bounded C32 actual Rust/CLI+WASM dispatcher in candidate20; production pin unaffected |
| G16 | Generalized curved B-rep intersection | Native robust disconnected/tangent branch handling beyond common graph profiles, paired UV and original geometry | bounded candidate22 native original parallel cylinder side disconnected transverse and tangent exact paired UV; general branches open |
| G17 | Generalized solid Boolean union | Multiple independently curved sources, true manifold output with unchanged source faces | bounded candidate21 actual stepped coaxial rational cylinder union, original cap shoulder and source supports |
| G18 | Generalized solid Boolean subtraction | Real solid cut beyond boxes and admitted graph slabs, preserve cavities and edge identity | bounded candidate22 actual concentric/eccentric one and two original through-cylinder cavities; broad arbitrary shapes open |
| G19 | Generalized solid Boolean intersection | Nonshared lower-support/topology and arbitrary admissible orientations | bounded candidate21 actual stepped coaxial rational cylinder intersection, original cap disk and clipped walls |
| G20 | Native extrude | Actual sketch or face along native vector, original rational and multi-span trim/rings; genuine closed solid when valid | bounded candidate20 exact original planar rational ring extrusion; oblique/holes/general app open |
| G21 | Native revolve | Exact rational closed periodic revolve with source profile and true seam topology; broaden to useful profile families | bounded candidate22 actual original curved capped monotone rational meridian plus ring torus, app/general profile open |
| G22 | Native loft | Broaden C27 beyond fixed shared rational basis; actual section interpolation, guides and original end constraints | bounded C27 candidate |
| G23 | Native sweep | Broaden C26 fixed-frame toward supported frame transport, guide and trim topology and real bend transitions | bounded C26 candidate |
| G24 | Constant-radius fillet | Actual native circular/rolling-ball solutions on bounded curved source edge pair; trim and corner compatibility | bounded candidate21 actual constant-radius circular terminal rim rolling-ball fillet on original curved cylinder and cap |
| G25 | Variable-radius fillet | Generalize C23 beyond right-angle planes and straight linear-radius edge | partial |
| G26 | G2 shape blend | Generalize C24 to curved neighbors and real varying continuity constraints | bounded candidate22 actual native cylinder-plane noncircular G2 selected rim; general source supports open |
| G27 | Corner and vertex blends | C25 spherical cap is bounded G1; broaden multiple valences, compatible setback and true trimmed neighbor topology | partial |
| G28 | Chamfer | Actual closed B-rep chamfer on selected edge, original trims, dimensional law and typed impossible combinations | bounded candidate21 actual conical terminal rim chamfer preserving original six source supports |
| G29 | Offset/thicken/shell | Broader true normal offset and variable thickness on curved input, closure/regularity/singularity checks | bounded candidate22 true signed normal ring torus offset and nested native material layer; general shell open |
| G30 | Draft face | Actual native angle-controlled face edit with regenerated intersections and validated closed topology | bounded candidate22 actual rational cylinder side draft anchored one original cap; generic curved B-rep draft open |
| G31 | Direct edit move/offset | Extend selected native face edits and actual neighboring B-rep regeneration, stable source identity | bounded candidate22 actual selected cap move regenerates original neighbors; generic edits open |
| G32 | Direct edit remove/replace | Actual topology replacement/healing with explicit bounds and refusal if not reconstructible | bounded candidate22 actual through-hole removal restores original target exact; arbitrary face replacement open |
| G33 | Imprint/project | C17 native paired imprint, C29 native directional projection; expand beyond admitted graph charts and expose in app | bounded candidate22 actual original native paired cylindrical side imprint plus prior C17/C29; broad source charts/app open |
| G34 | Cut/split | Original paired native curves, distinct valid retained original regions and genuine generalization beyond height fields | bounded candidate22 native horizontal cylinder split into two closed original-support bodies; arbitrary split open |
| G35 | Sew/join and repair | C18 curved shell sewing, broader edge pair tolerance with explicit repair reports, no silent healing/nonmanifold acceptance | bounded candidate22 exact circular and eccentric annular sewing plus original topological ID repair report; general healing open |
| G36 | Native primitives | Cylinder, sphere, cone, torus with real topology, accurate seam/poles and typed singular limits | bounded candidate22 exact regular sphere and cylinder/frustum plus prior torus; apex singular and arbitrary primitives open |
| G37 | Native curve tools | Curve offset, curve fillet, curve/curve intersection using original rational curves with parameter/provenance | bounded candidate22 true original circular offset, orthogonal line G1 fillet, rational curve/line root; general curve solver open |
| G38 | Persistent IDs and history | Broader native stable edge/face IDs across edits, actual rollback and persistent original references | bounded candidate22 actual native cylinder edit transaction with stable source IDs, replay and undo; app broadening open |
| G39 | STEP import and export | Expand native AP203/214/242 real-curved topology and assembly cases with independent original source/consumer checks | bounded candidate22 native canonical closed ring-torus STEP candidate and prior open-sheet products; broader body assembly open |
| G40 | Additional exchange formats | Prioritize implementable documented IGES shapes; distinguish SAT/X_T/DWG availability rather than fake proprietary support | bounded candidate21 actual native IGES type126/128 exact geometry; trim/B-rep and proprietary formats still open |
| G41 | Display mesh with edges | Actual tessellation of trimmed native faces, holes, shared seam/edge IDs, tolerance and browser/desktop draw, no fake wireframe | bounded candidate22 original C16 two-hole open mesh + prior closed annulus; browser exact gate pending and broad mesh open |
| G42 | Mesh export | Real STL/OBJ/3MF on supported native bodies with verified topology; explicit unsupported | bounded candidate22 open OBJ and explicit solid-export refusal plus prior closed STL/OBJ/3MF; general app integration open |
| G43 | Mass properties | Validated volume, area, centroid, inertia on broader native bodies with analytic/integration checks and bounds | bounded candidate21 original graph slab and orthogonal oriented cavity volume/area/centroid/inertia; arbitrary bodies open |
| G44 | SubD conversion | Real admissible subdivision-to-native surface conversion, clear exact vs approximate error and seam quality | bounded candidate21 actual regular Catmull-Clark bicubic native limit conversion; extraordinary and boundary rules open |
| G45 | Large-model scaling | Native reusable real-operation scaling executable, measured environment, p95 and actual memory where available | bounded candidate20 measured native scaling executable; large production workloads still open |
| G46 | Matched workload expansion | Same original inputs and independent actual operations, supported/refused/unavailable distinguished; frozen criteria retained | bounded candidate20 frozen 11 actual matched operators; broader normative comparator evidence still open |

## Non-negotiable distinction

- This list supplies new code work and broader app acceptance. It does not alter or reweight existing score criteria.
- A positive result on one bounded shape family must be labeled bounded. Native success does not prove arbitrary commercial capability.
- No geometry receipt without actual native original-source numeric evidence, topology/orientation checks where appropriate, explicit refusal, and deterministic regression.
- App acceptance means a real request through the actual adapter/browser or disposable native consumer, not only invoking a unit-level helper. No production application pin changes.
- Promote only exact candidate with existing regression, release, browser and independent comparison gates green. Record matched cases; unsupported/unavailable are not passes.
