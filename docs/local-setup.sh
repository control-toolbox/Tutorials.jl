#!/usr/bin/env bash
# Local-only setup, sourced by docs/preview.sh and docs/build-pages.sh. It does nothing on
# CI or on any other machine than the maintainer's, so the online builds are unchanged.
#
# On Apple silicon, the registered MINPACK.jl cannot pass a Julia closure to C (`@cfunction`
# closures are unsupported on aarch64), and `cminpack_jll` has a broken `enorm` there. The
# maintainer's clone of MINPACK.jl carries the fix (branch `apple-silicon-jacobian`); this
# function develops it into the docs environment when it is not already, once per
# `docs/Manifest.toml` (git-ignored: the committed `docs/Project.toml` is not touched).
# The rebuilt cminpack is an artifact override, set once in `~/.julia/artifacts/Overrides.toml`
# (see `local-cminpack/README.md` in that clone).

local_minpack() {
    local clone="${MINPACK_LOCAL:-/Users/ocots/Research/logiciels/dev/control-toolbox/MINPACK.jl}"
    [ -z "${CI:-}" ] && [ "$(id -un)" = "ocots" ] && [ -d "$clone" ] || return 0
    # already developed: the manifest records a path for MINPACK
    if grep -A4 '^\[\[deps.MINPACK\]\]' "$DOCS_DIR/Manifest.toml" 2>/dev/null | grep -q '^path = '; then
        return 0
    fi
    echo "local setup: developing MINPACK.jl from $clone" >&2
    julia --project="$DOCS_DIR" -e 'using Pkg; Pkg.develop(path=ARGS[1])' "$clone" >&2
}
