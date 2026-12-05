# Tutorials.jl — Agent Navigation Guide

Quick-reference for any agent working on this repository.

---

## Repository Layout

Tutorials is the ecosystem's gallery of worked examples: a documentation repository
whose pages execute real `OptimalControl` code at build time. There is no package to
test; the deliverable is the site.

```text
docs/src/        # Tutorial pages (Markdown with @setup/@example blocks, run at build time)
docs/make.jl     # Documentation site (DocumenterVitepress)
docs/preview.sh  # Local preview: build then serve without breaking the running server
.ct-conventions/ # ct-conventions, cloned at the pinned tag (git-ignored)
.ct-agents/      # ct-agents, cloned at the pinned tag (git-ignored)
```

---

## Conventions

The coding conventions live in
[ct-conventions](https://github.com/control-toolbox/ct-conventions), pinned below to a
SemVer release tag (`vX.Y.Z`). Read them from a local clone in `.ct-conventions/`
(git-ignored, not a submodule). If it is missing, or `git -C .ct-conventions describe --tags`
is not the pinned tag, (re)create it:

```bash
rm -rf .ct-conventions
git -c advice.detachedHead=false clone --quiet --depth 1 --branch v0.15.0 https://github.com/control-toolbox/ct-conventions.git .ct-conventions
```

**Pinned version: ct-conventions v0.15.0.** Cite rules by identifier (`MOD3`, `TST1`), and
state the version you applied in plans and reports.

Read in this order:

| File | Content |
| :--- | :--- |
| [`rules/general.md`](.ct-conventions/rules/general.md) | Rules that hold everywhere — **always read** |
| [`README.md`](.ct-conventions/README.md) | Index of the rule files, one per area (`MOD`, `TYP`, `DIM`, `EXC`, `PERF`, `DOC`, `TST`, `SITE`, `CHG`, `REL`) |
| [`method.md`](.ct-conventions/method.md) | How to work: tests, coverage, docs build, output capture |
| [`plan-template.md`](.ct-conventions/plan-template.md) | Template for a substantial piece of work |

How agents behave on these repositories is described in
[ct-agents](https://github.com/control-toolbox/ct-agents). The CI workflows and their
trigger labels are described in
[CTActions `docs/WORKFLOWS.md`](https://github.com/control-toolbox/CTActions/blob/main/docs/WORKFLOWS.md).

---

## Key Conventions

- **English everywhere** — code, docs, commits, issues, PRs (`GEN1`).
- **The docs environment comes first** — build with `julia --project=docs docs/make.jl`
  from the repository root, `LOAD_PATH` appended with `push!` in `make.jl` (`SITE18`).
- **Plots are rendered as SVG** — `Base.showable(::MIME"image/png", ::Plots.Plot) = false`
  in `make.jl` (`SITE12`).
- **Draft mode** — every page runs its code by default (`draft = false` in `make.jl`);
  `DOCS_DRAFT=true` builds in draft mode, so the `@example` blocks do not run. A page can
  be put in draft with a `Draft = true` `@meta` block (`docs/build-pages.sh` does it).
- **Plan before code** — a local agent proposes a plan
  ([`plan-template.md`](.ct-conventions/plan-template.md)) and waits for confirmation
  before working on code. The process for remote agents is still to be defined.
- **The human merges** — an agent never merges a pull request, except a release PR in
  `autonomous` mode, and then only with `release.jl merge` (see below).

---

## Recurring tasks

How a recurring task is done lives in [ct-agents](https://github.com/control-toolbox/ct-agents),
pinned below to a SemVer release tag (`vX.Y.Z`). Read it from a local clone in `.ct-agents/`
(git-ignored, not a submodule). If it is missing, or `git -C .ct-agents describe --tags` is
not the pinned tag, (re)create it:

```bash
rm -rf .ct-agents
git -c advice.detachedHead=false clone --quiet --depth 1 --branch v0.5.0 https://github.com/control-toolbox/ct-agents.git .ct-agents
```

**Pinned version: ct-agents v0.5.0.** State it, with the ct-conventions version, in
plans and reports.

- **Release.** When asked, in any language, to prepare a release, follow
  [`recipes/release.md`](.ct-agents/recipes/release.md) (rules `REL1`–`REL7`). Stable or
  beta is the human's choice: if the request does not say, ask; never infer it. State in
  the proposal the versions you apply: ct-agents, ct-conventions, and the commit of the
  CTActions clone `release.jl` runs from.
