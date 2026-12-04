# Tutorials.jl

<!-- 
For instructions on how to customize this README.template.md and use the centralized workflow,
please see the user guide: https://github.com/orgs/control-toolbox/discussions/67
-->

The Tutorials.jl repo is part of the [control-toolbox ecosystem](https://github.com/control-toolbox).

<!-- INCLUDE_BADGES: Documentation, CI, Coverage, Release, License, CodeStyle -->

<!-- INCLUDE_ABOUT -->

<!-- INCLUDE_CONTRIBUTING -->

## Versioning

Tutorials.jl follows [Semantic Versioning](https://semver.org/spec/v2.0.0.html),
with tags `vX.Y.Z`. The public interface is the documentation site: its pages
and the code they run.

| | What triggers it |
| --- | --- |
| **major** | a page is removed or renamed (a link breaks), or the tutorials are ported to an incompatible OptimalControl version |
| **minor** | a tutorial page or a substantial section is added |
| **patch** | rewording, fixes, typos, environment bumps that leave the pages unchanged |

While the version is `0.x`, a minor bump may contain breaking changes.

## Releasing

1. Move the `[Unreleased]` entries of [`CHANGELOG.md`](CHANGELOG.md) under a new
   `## [X.Y.Z] - YYYY-MM-DD` heading, and set `version = "X.Y.Z"` in
   [`Project.toml`](Project.toml).
2. Merge the change on `main`.
3. That is all: on the push to `main`, the [`Release`](.github/workflows/release.yml)
   workflow tags the merge commit `vX.Y.Z` and creates the GitHub release, with the
   changelog section as notes. It does nothing if the first `## [X.Y.Z]` section is
   already tagged; it can be rerun by hand (`workflow_dispatch`).
