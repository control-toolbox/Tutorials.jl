# Changelog

All notable changes to Tutorials.jl will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.6.0] - 2026-12-16

### Added

- A home page with a hero, as on the OptimalControl.jl site: its logo, a tagline, and a
  card per section; figures, thumbnails and the navbar logo follow the dark mode.
- A gallery of the tutorials on the home page, by section, with a thumbnail of each
  page saved at build time, and a line of facts under the title of each tutorial
  (`docs/src/components/tutorials.ts`, same mechanism as the OptimalControl.jl gallery).
- A shared animation player (`docs/animations/`): play/pause, a time slider, light and
  dark themes, paused off screen and under reduced motion. New animations: the closed
  loop of the MPC tutorial, Newton's method on the shooting function, the wagons of the
  free-times tutorial; the rockets and the cart-pole use it too.
- `docs/build-pages.sh`, to build each page alone with the others in draft mode, and
  `--check`, the whole site in draft mode with broken references as errors.

### Changed

- **Discretisation** rewritten: the order of each scheme is measured against a reference
  solution computed by shooting (cost, state, control, costate), the cost of a digit in
  unknowns of the NLP, and the collapse of the orders on the Goddard problem; the costate offset is
  linked to its upstream issues (CTDirect.jl#640, #659, CTModels.jl#518).
- **Free times**: the three pages are merged into one, `tutorial-free-times.md`, with a section
  per case, checked against the exact solution; the old URLs redirect to its sections.
- **LQR**: checked against the Riccati equation; the matrix form no longer needs
  `backend=:default`.
- Sidebar regrouped: Modelling, Direct methods, Indirect methods, Applications.
- Every `@extref` points to the stable OptimalControl documentation, which is now v3, with
  the v3 page ids; the v2 ids no longer resolved against the code the pages run.
- `.markdownlint.json` follows ct-conventions `GEN2`.
- **CI** is now the draft check of the site (`docs/build-pages.sh --check`): no tutorial
  code runs, a broken `@ref`/`@extref` or a VitePress error fails it. It runs on `main`
  and on a pull request with the label `run ci github-runner`.
- Build the documentation against `OptimalControl` v3 (#91):
  `docs/Project.toml` now requires `OptimalControl = "3.0.1"`, `MadNLP = "0.10"` and
  `OrdinaryDiffEq = "7"`.
- Tutorial pages updated for the v3 API: `variable=` on NonFixed flows,
  `saveat` dropped from flow calls, `ad(X, f)` replaces `⋅`, constrained flows
  use `multipliers=g => μ`, and the NLP step-by-step pipeline goes through
  `build_model` / `BuiltModel`.
- Workflows migrated to the CTActions label-dispatch model (`Labels.yml`),
  `use_ct_registry` enabled for the documentation build, and a
  `DocPreviewCleanup` workflow added.

### Removed

- The hidden MINPACK→NonlinearSolve fallback of the shooting pages, the
  `Plots.plot(::Function, ::Float64)` method (type piracy) of the shooting page, and the
  local `solve` method of the MPC page (renamed `solve_navigation`).
- Unused documentation dependencies `LiveServer` and `Suppressor`, and the `TagBot`
  workflow: the package is not registered, tags come from `release.yml`.
- The package scaffolding: `test/` (Aqua on an empty module), `Coverage.yml` and
  `codecov.yml`, the `greet()` stub, and the Coverage and code-style badges of the README
  template. `src/Tutorials.jl` stays as an empty module, needed by the shared
  Documentation workflow.

### Fixed

- The `Release` workflow no longer fails on a push to `main` that touches the changelog
  while it has no `## [X.Y.Z]` section yet: with nothing to release, the job succeeds.
- `docs/make.jl` sets `GKSwstype=100`: a figure saved before any figure was shown made GR
  start its viewer and wait for it, and the local build hung.
- The links to `Project.toml` and `Manifest.toml` on the home page opened the 404 page.
- The DeepWiki badge of the README (its image no longer loaded) and the MadNLP.jl link of
  the NLP tutorial.
