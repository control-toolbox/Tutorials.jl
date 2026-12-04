# Changelog

All notable changes to Tutorials.jl will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Changed

- Build the documentation against `OptimalControl` v3.0.0-beta (#91):
  `docs/Project.toml` now requires `OptimalControl = "3"` (resolved from
  `ct-registry`), `MadNLP = "0.10"` and `OrdinaryDiffEq = "7"`.
- Tutorial pages updated for the v3 API: `variable=` on NonFixed flows,
  `saveat` dropped from flow calls, `ad(X, f)` replaces `⋅`, constrained flows
  use `multipliers=g => μ`, and the NLP step-by-step pipeline goes through
  `build_model` / `BuiltModel`.
- Workflows migrated to the CTActions label-dispatch model (`Labels.yml`),
  `use_ct_registry` enabled for the documentation build, and a
  `DocPreviewCleanup` workflow added.
