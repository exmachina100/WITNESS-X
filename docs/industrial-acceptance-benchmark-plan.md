# Later industrial acceptance benchmark
Owner approval 2026-12-29: add this to the roadmap now, execute **after**
the existing Parasolid capability gap and WX-K100 target are closed.
Do not stop current development for this new phase.

## Public industrial validation references
- CAx-IF implementation test rounds and AP242 recommended practices:
  https://www.mbx-if.org/home/cax/ and https://www.mbx-if.org/home/cax/recpractices/
- NIST MBE PMI Validation and Conformance Testing, public CAD and STEP
  fixtures: https://www.nist.gov/ctl/smart-connected-systems-division/smart-connected-manufacturing-systems-group/mbe-pmi-0
  and the https://www.nist.gov/services-resources/software/step-file-analyzer-and-viewer
  validation tool. Attribute test cases and models; no implied NIST endorsement.
- Aerospace LOTAR EN/NAS 9300 archiving and independent verification practice:
  https://www.prostep.org/fileadmin/events/stepap242/A02_STEP_Vision___Outlook_prostepivip_AFNeT_STEPDay2024.pdf
- Alias Class-A evaluation, OEM-specific surface quality guidance:
  https://help.autodesk.com/view/ALIAS/2027/ENU/?guid=GUID-64611955-D2CC-44F2-98F0-D4F1FE931D8B
- Independent capability comparisons: Parasolid, CGM/CATIA, OCCT, and
  app-level Alias/automotive workflows. Use authorized test access only.

## Proposed Witness X acceptance gates (not universal published tolerances)
- 100% validity of admitted closed solids; zero silently accepted bad
  geometry; explicit unsupported/refused cases counted separately.
- G0 boundary gap at most 0.001 mm, while preserving stricter existing
  native gates (e.g. 1e-8 mm where specified). G1 max 0.1 degrees; G2/G3
  per established measured shape-operator/derivative targets and selected
  surface quality envelope. No downgrade without explicit agreement.
- AP242 round trip surface deviation at most 0.001 mm, full native
  topology and validation properties; staged assemblies, PMI and GD&T.
- 1,000 reproducible chained editing operations with valid topology,
  stable identities, exact/revision-safe undo and redo, deterministic
  results and no silent geometry repair.
- Desktop Rust and browser WASM geometry identical within the same
  applicable tolerance. Performance/memory measured at same machine
  envelope and workload, never inferred from test count.
- Blinded automotive panel fixtures, difficult trims, blends, fillets and
  highlight/curvature flow evaluation with documented OEM tolerances and
  valid CAD exchange. Match equivalent operations and geometry against
  licensed reference kernels; record unavailable references as unmeasured.

No competitive score or industrial certification until actual independently
verified matched acceptance results. No third-party source implementation
reuse. No changes to existing release thresholds or roadmap priorities.
