# WITNESS 3DX master plan

WITNESS 3DX is a separate, surface-first design application powered by WITNESS X. A designer should be able to direct how connected geometry responds to a change, inspect the consequences and accept or discard the result. Existing Witness 3D stays independent and unchanged.

## Product architecture

| Layer | Responsibilities |
| --- | --- |
| WITNESS 3DX | Viewport, selection, surface creation, handles, live constraints, inspection, undo and redo, AI and MCP controls |
| Intelligence and optimization | Design intent, inverse design, physics and AI proposals evaluated against measurable objectives |
| WITNESS X | Native Rust rational NURBS, differential geometry, topology, constraints, numerical optimization and revision-safe transactions |

Supported native operations remain independent of OCCT and Parasolid. The first useful interaction is a surface edit with visible seam and protected-feature evidence. A failed operation leaves the original intact.

## Research portfolio

The following are design objectives. The [status log](STATUS.md) and [exit audit](docs/x04-exit-evidence.md) describe actual evidence.

| # | Capability | Intended designer action |
| --- | --- | --- |
| 01 | Living Geometry | Move a handle and see connected surfaces respond together. |
| 02 | Photon | Direct a reflection line to change a surface. |
| 03 | Emotional Geometry | Relate character descriptions to measurable shape attributes. |
| 04 | Geometric DNA | Carry a design language across distinct products. |
| 05 | Quantum Design States | Compare linked alternatives under common constraints. |
| 06 | Surface Immunity | Detect defects and inspect bounded repairs. |
| 07 | Geometry Time Machine | Branch, compare, merge and reverse edits. |
| 08 | Material-Aware Geometry | Include manufacturing and material limits in edits. |
| 09 | Fourth-Dimensional Surfacing | Vary geometry across time and configurations. |
| 10 | Geometry from Forces | Drive shape with physical or mathematical fields. |
| 11 | Geometry Transplantation | Transfer local surface features between unrelated forms. |
| 12 | Designing the Invisible | Protect voids and clearance volumes. |
| 13 | Resolution-Independent CAD | Adapt complexity within measured shape error. |
| 14 | Autonomous Geometric Intelligence | Evaluate agent proposals against explicit constraints. |
| 15 | Self-Evolving Products | Use field feedback to guide future versions. |

The longer-term product needs robust solids, Booleans, trims, fillets, STEP exchange and independent industrial validation. See [roadmap](ROADMAP.md), [decisions](DECISIONS.md) and [approved kernel plan](PLAN.md).
