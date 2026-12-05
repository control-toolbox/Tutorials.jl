#!/usr/bin/env bash
# Build the documentation once per page, each page alone: the page under test runs its
# code, every other page is built in draft mode (a `Draft = true` `@meta` block put at its
# top). A failing page is then easy to find, and its time is its own.
#
# Usage, from anywhere:
#
#   docs/build-pages.sh [PAGE.md ...]   build each given page alone (default: every page
#                                       of docs/src/ that has @example blocks)
#   docs/build-pages.sh --check         build once with every page in draft, with
#                                       DOCS_CHECK=true: no code runs, a broken reference
#                                       fails the build, the exit code is the build's.
#                                       This is the CI check (.github/workflows/CI.yml).
#
# The output of each build goes to docs/build-pages/<page>.log, and a summary line per
# page to docs/build-pages/summary.txt: exit code, time, and the number of lines of the log
# that report a problem (an error, a warning, a block that failed to run). The site of the
# last build is in docs/build/1, as after `julia --project=docs docs/make.jl`.
#
# The script puts pages in draft by adding a `Draft = true` `@meta` block at their top, and
# removes that block on exit, whatever happens (a failure, Ctrl-C). It only removes what it
# added, so a page edited while a build runs keeps its edits. `docs/build-pages/` is git-ignored.

set -euo pipefail

DOCS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$DOCS_DIR")"
SRC="$DOCS_DIR/src"
OUT="$DOCS_DIR/build-pages"

source "$DOCS_DIR/local-setup.sh"

DRAFT_HEADER='```@meta
Draft = true
```'
to_draft() { # a Draft = true block, then a blank line, at the top of the page
    { printf '%s\n\n' "$DRAFT_HEADER"; cat "$1"; } > "$1.tmp" && mv "$1.tmp" "$1"
}
from_draft() { # remove the block added by to_draft, and nothing else
    local f
    for f in "$SRC"/*.md; do
        if [ "$(head -n 3 "$f")" = "$DRAFT_HEADER" ]; then
            tail -n +5 "$f" > "$f.tmp" && mv "$f.tmp" "$f"
        fi
    done
}
trap from_draft EXIT

if [ "${1:-}" = "--check" ]; then
    cd "$REPO_DIR"
    DOCS_DRAFT=true DOCS_CHECK=true julia --project=docs docs/make.jl
    exit $?
fi

if [ $# -gt 0 ]; then
    PAGES=("$@")
else
    PAGES=()
    while IFS= read -r f; do PAGES+=("$(basename "$f")"); done \
        < <(grep -l '^```@example' "$SRC"/*.md | sort)
fi

mkdir -p "$OUT"
: > "$OUT/summary.txt"
cd "$REPO_DIR"
local_minpack
for page in "${PAGES[@]}"; do
    from_draft
    for f in "$SRC"/*.md; do
        [ "$(basename "$f")" = "$page" ] && continue
        to_draft "$f"
    done
    log="$OUT/${page%.md}.log"
    start=$(date +%s)
    rc=0
    julia --project=docs docs/make.jl > "$log" 2>&1 || rc=$?
    problems=$(grep -cE 'failed to run|Error|ERROR|Warning' "$log" || true)
    line="$page  exit=$rc  time=$(( $(date +%s) - start ))s  problem-lines=$problems"
    echo "$line" | tee -a "$OUT/summary.txt"
done
