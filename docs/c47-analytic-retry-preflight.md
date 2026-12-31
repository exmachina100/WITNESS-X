# C47 analytic retry preflight (isolated source stage)

In the flush Boolean, a first accepted but heavily fragmented solid or a
specific unresolved/arrangement result can trigger the existing analytic
alternate. Its success is conditional: `Fuse::trace` must set
`used_analytic` from at least one nonempty exact native
`axis_sections::complete` result. Otherwise `run` returns no alternate
after tracing; the caller preserves the first result. An error from the
alternate also preserves the first result. No output may be assembled or
returned from that analytic alternate unless this existing gate passes.

The expensive work before that gate includes extending every support,
general paired branch discovery, clipping, crossing outlines and settling
vertices. The existing caller still needs the initial first-result
contract and all successful alternate geometry checks.

## Exact eligibility preflight

After the existing Fuse contact preparation (unchanged order of corner
collection, settling, edge crossing, touching check and final settling),
preflight evaluates the same original face-pair eligibility and same
exact structural section constructor used by the old tracing pass:

- Same-support and separated-support skip are factored into one shared
  predicate. No alternate bounding box or tolerance is introduced.
- For every remaining pair, call precisely the old
  `axis_sections::complete` with original support references and
  caller's unchanged curve and separation tolerances.
- A nonempty section only makes the alternate potentially useful when
  the same settled-state smooth seam check is empty. Preflight can avoid
  checking seams of pairs without nonempty analytic sections.
- If no such pair exists, return no alternate before extending supports
  or discovering a generic branch. This is not a geometric no-intersection
  declaration. It says only that the analytic retry's existing success
  condition cannot occur. The first-result caller contract is unchanged.
- If at least one positive pair exists, retain all exact constructor
  outcomes in a local map keyed by original face pair, including
  `Some(empty)` (a justified section separation) versus absent
  `None` (requires generic tracing). The original full trace consumes
  these exact sections rather than computing them twice; seam coverage,
  section order, generic branch discovery, clipping, topology,
  classification, whole paired-lift sewing and compact-equivalence
  acceptance remain unchanged.

The original trace only reads Fuse face/seam state while collecting all
pairs; it mutates shared edges/vertices only after collecting them. Thus
preflight sees the same settled edge marks as the later pair checks. An
active nonempty section in the old trace is necessarily included by this
preflight. No potential successful alternate can be skipped. When a
preflight-only arithmetic/contact failure occurs before tracing, the sole
caller already treats an alternate error as preservation of the first
result, as previously. The early negative does not indicate that strict
or regularized Boolean is impossible, and it does not change any geometry,
parameter, whole-lift tolerance, arc budget or score threshold.

## Test-first public synthetic fixtures

1. Two overlapping original orthogonal boxes transformed by the integer
   affine map (x,y,z)→(x+y,y+z,x+2z), positive determinant 3, so all original
   plane directions involve multiple world axes. No original analytic
   axis-plane section is eligible. The test explicitly exercises the
   ungated reference alternate and the new gated alternate, asserts no
   successful analytic result in either path, and checks the retained
   accepted union against exact affine volume 126 and equality of complete
   native result records, including unchanged operands.
2. Positive existing public blind box/cylinder compact construction:
   an exact axis-plane/round section must remain in the plan; old and
   gated analytic runs must return identical complete solid records and
   the public flush result must retain the 11-face/24-edge/16-vertex
   compact output. No new private app inputs are included.

Both are new source tests; the ungated analytic reference remains local
only, no public flag or alternate API. They have **not yet run** at the
source-only stage; there is no speedup measurement or assertion beyond
the exact absence of any generic trace on the gated negative path.

Next gate: pinned test-first native fixture red/green and strict checks,
retained true-scale and compact-blind fillet suites, actual same-input
instruction-count profiling with exact result equality on the app team's
separately controlled workload. No score, tolerance change, public
publication or integration is authorized at this stage.
