<picture><source media="(prefers-reduced-motion: reduce)" srcset="docs/readme/header-still.svg"><img src="docs/readme/header.svg" width="100%" alt="Witness X. A geometry kernel written from the equations up. Rust. Research stage."></picture>

Witness X is the geometry kernel under Witness 3DX. It is native Rust, made for automotive and product design, and it does not use OpenCascade or Parasolid at run time.

> [!NOTE]
> This is research, not a finished CAD kernel. It works inside stated limits and refuses cases outside them. It makes no verified Class-A claim.
>
> This page describes the development branch, [`experiment/x04-integration`](https://github.com/exmachina100/WITNESS-X/tree/experiment/x04-integration). The `main` branch holds an earlier, verified step, X0.3.

<picture><source media="(prefers-reduced-motion: reduce)" srcset="docs/readme/works-still.svg"><img src="docs/readme/works.svg" width="100%" alt="What works now, in early form: cut and join curved solids, round edges with exact fillets, fill openings up to G3, write STEP and read it back."></picture>

## Six experiments with code

<p>
<picture><source media="(prefers-reduced-motion: reduce)" srcset="docs/readme/living-still.svg"><img src="docs/readme/living.svg" width="49%" alt="Living. Pull one handle. The whole skin follows."></picture>
<picture><source media="(prefers-reduced-motion: reduce)" srcset="docs/readme/photon-still.svg"><img src="docs/readme/photon.svg" width="49%" alt="Photon. Paint the reflection. The surface solves for it."></picture>
<picture><source media="(prefers-reduced-motion: reduce)" srcset="docs/readme/genome-still.svg"><img src="docs/readme/genome.svg" width="49%" alt="Genome. Pass a character on to the next design."></picture>
<picture><source media="(prefers-reduced-motion: reduce)" srcset="docs/readme/multiverse-still.svg"><img src="docs/readme/multiverse.svg" width="49%" alt="Multiverse. Hold several valid versions at once."></picture>
<picture><source media="(prefers-reduced-motion: reduce)" srcset="docs/readme/immunity-still.svg"><img src="docs/readme/immunity.svg" width="49%" alt="Immunity. Find the flaw. Heal the surface."></picture>
<picture><source media="(prefers-reduced-motion: reduce)" srcset="docs/readme/chronos-still.svg"><img src="docs/readme/chronos.svg" width="49%" alt="Chronos. Rewind, branch and merge."></picture>
</p>

Each one is an early version with limits. Four more are ideas for now: Matter, Morph, Field and Sentience.

## The core

| | |
|---|---|
| Surfaces | Rational B-splines, degree 1 to 12, up to 256 control points per axis |
| Derivatives | Analytic, to the third order |
| Edits | Preview first, then commit. Old or broken proposals are refused |
| Exchange | STEP, IGES and WXNS, inside stated limits |
| Tests | 2,346 passed, 0 failed, on 2 January 2027 |

## Run it

```sh
git switch experiment/x04-integration
cargo test --all-targets
cargo run --example living_panel
```

The Python reference is separate mathematical evidence:

```sh
python3 -m unittest discover -s tests -p 'test_reference.py' -v
```

## Read more

- [STATUS.md](https://github.com/exmachina100/WITNESS-X/blob/experiment/x04-integration/STATUS.md): what is verified, with the evidence and the limits
- [PLAN.md](https://github.com/exmachina100/WITNESS-X/blob/experiment/x04-integration/PLAN.md): the gates from X0 to X6. Work is at X0.4
- [CONSTRAINTS.md](https://github.com/exmachina100/WITNESS-X/blob/experiment/x04-integration/CONSTRAINTS.md): the rules that every change must pass
- [ROADMAP.md](https://github.com/exmachina100/WITNESS-X/blob/experiment/x04-integration/ROADMAP.md) and [DECISIONS.md](https://github.com/exmachina100/WITNESS-X/blob/experiment/x04-integration/DECISIONS.md)

**Before you edit, and for AI agents:** read [PLAN.md](https://github.com/exmachina100/WITNESS-X/blob/experiment/x04-integration/PLAN.md), [AGENTS.md](https://github.com/exmachina100/WITNESS-X/blob/experiment/x04-integration/AGENTS.md), [CONSTRAINTS.md](https://github.com/exmachina100/WITNESS-X/blob/experiment/x04-integration/CONSTRAINTS.md) and [STATUS.md](https://github.com/exmachina100/WITNESS-X/blob/experiment/x04-integration/STATUS.md) first. The [Witness 3D inventory](https://github.com/exmachina100/WITNESS-X/blob/experiment/x04-integration/docs/witness3d-interfaces.md) describes the future adapter.
