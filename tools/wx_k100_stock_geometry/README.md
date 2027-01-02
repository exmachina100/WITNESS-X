# Reproducible selected WX-K100 stock OCCT geometry observations

This directory is an **independent, offline comparison laboratory** for original
fixed public fixtures in `docs/wx-k100-protocol.md`. It does not alter the Rust
kernel, its dependency graph, the original fixtures, acceptance thresholds,
frozen benchmark dispositions or category weights. The archived native baseline
is exact integration source `a70c0dbb5ff923701f8cdd7387c90e7b4722b778`;
its actual native CI run and job are
[53280448683 / 165001714741](https://github.com/exmachina100/WITNESS-X/actions/runs/53280448683/job/165001714741).

The comparator scripts are original Python implementations using installed
stock OCCT via OCP 7.8.1.1 (the observed Python package version was
`cadquery-ocp 7.8.1.1.post1`), with no copied kernel code. OCCT implementation
and its license/exception can be reviewed in the
[official V7_8_1 source](https://github.com/Open-Cascade-SAS/OCCT/tree/V7_8_1)
and [LGPL exception](https://github.com/Open-Cascade-SAS/OCCT/blob/V7_8_1/OCCT_LGPL_EXCEPTION.txt).
Use the provider only in a separately provisioned comparison environment.
No new runtime dependency, download, paid provider or automatic CI registration
is made by these scripts.

## Review the archived observations

Run from repository root with Python 3:

```sh
python -B tools/wx_k100_stock_geometry/verify_archives.py --source-root .
(cd tools/wx_k100_stock_geometry && python -B -m unittest -v test_verify_archives.py)
```

The standard-library verifier requires --source-root on its entry point and checks the fixed exact original fixture roster and protocol
Git blob identities, exact script and raw output SHA-256 values, provider and
trial inventory, unchanged limits, original successful native CI excerpts, duplicate JSON fields/fixture IDs and
reproduction of the machine-readable [matrix](../../docs/evidence/wx-k100-stock-geometry-v1/matrix.json).
The complete [provenance](../../docs/evidence/wx-k100-stock-geometry-v1/provenance.json)
and five raw stock reports are next to the matrix. The provenance manifest is
historical traceability, not a cryptographic signature from the provider.

## Independently rerun

Use a separate output directory outside these archived evidence paths.
The scripts require both the exact installed cadquery-ocp package version and OCP version; they reject assertion-disabled Python (-O). The fresh guard is the only added prefix before the byte-identical historical actual script body. For example:

```sh
mkdir -p /tmp/wx-stock-geometry-rerun
python -B tools/wx_k100_stock_geometry/int001_int002_occt.py > /tmp/wx-stock-geometry-rerun/int001_int002_occt.log
python -B tools/wx_k100_stock_geometry/int345_occt.py > /tmp/wx-stock-geometry-rerun/int345_occt.log
python -B tools/wx_k100_stock_geometry/map_int006_occt.py > /tmp/wx-stock-geometry-rerun/map_int006_occt.log
python -B tools/wx_k100_stock_geometry/trace_seed_loop_occt.py > /tmp/wx-stock-geometry-rerun/trace_seed_loop_occt.log
python -B tools/wx_k100_stock_geometry/eval_refine_occt.py > /tmp/wx-stock-geometry-rerun/eval_refine_occt.log
```

All scripts use the original public geometry, grid/operation requirements,
three warmups and ten measured trials. The trace/seed/loop script may take
several minutes. A successful process exit can include an **observed geometric
nonmatch**, by design; read each result's status and residuals. The archive
verifier is for the pinned historical records. Fresh runs must retain their
actual new outputs, including any changed disposition; they must not overwrite
the old archive or silently replace failures.

## Interpretation

- **same_input_correctness_match:** INT-001, INT-002, INT-003, REFINE-001.
  Actual stock results satisfy original correctness after explicit independent
  bracket/measurement checks. The brackets are not returned by OCCT itself.
- **bespoke_adapter_pass_not_stock_match:** MAP-001. Stock projection returns
  point parameters; the fixture-specific inverse derivative/composition
  adapter is separate. This is not an established equivalent stock graph-map API.
- **stock_named_path_nonmatch:** INT-004, INT-005, INT-006, INT-TRACE001,
  INT-SEED001, INT-LOOP001 and EVAL-001. Actual named stock fitted-curve and
  projection paths are not native equivalents of seeded correction,
  subdivision or pseudo-arclength continuation. Closure and winding may pass
  while source residual fails. EVAL extraction geometry passes; only strict
  requested-value reproducibility fails (stock D0 vs D3, no material geometry
  error implied). Stock APIs do not return unrequested slots.

These are bounded observations of the tested route, not evidence that other
OCCT methods cannot satisfy these inputs. Timing and process memory are
recorded only as diagnostics; machines, binding overhead and algorithms differ.
The normative suite remains incomplete, formal score and rank are null, and
these observations are not additive points or a claim of industrial superiority.
