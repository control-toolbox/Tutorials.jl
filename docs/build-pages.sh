#!/usr/bin/env bash
# Build the documentation once per page, each page alone: the page under test runs its
# code, every other page is built in draft mode. A failing page is then easy to find, and
# its time is its own.
#
# Usage, from anywhere:
#
#   docs/build-pages.sh [PAGE.md ...]   build each given page alone (default: every page
#                                       of docs/src/ that opts out of draft mode)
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
# The script switches pages to draft by editing their `Draft = false` marker in place, and
# restores every page on exit, whatever happens (a failure, Ctrl-C). It does not use git:
# uncommitted changes are kept. `docs/build-pages/` is git-ignored.

set -euo pipefail

DOCS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$DOCS_DIR")"
SRC="$DOCS_DIR/src"
OUT="$DOCS_DIR/build-pages"
BACKUP="$(mktemp -d)"

source "$DOCS_DIR/local-setup.sh"

cp -R "$SRC/." "$BACKUP/"
restore() { cp -R "$BACKUP/." "$SRC/"; rm -rf "$BACKUP"; }
trap restore EXIT

if [ "${1:-}" = "--check" ]; then
    for f in "$SRC"/*.md; do perl -0pi -e 's/Draft = false/Draft = true/' "$f"; done
    cd "$REPO_DIR"
    DOCS_CHECK=true julia --project=docs docs/make.jl
    exit $?
fi

if [ $# -gt 0 ]; then
    PAGES=("$@")
else
    PAGES=()
    while IFS= read -r f; do PAGES+=("$(basename "$f")"); done \
        < <(grep -l 'Draft = false' "$SRC"/*.md | sort)
fi

mkdir -p "$OUT"
: > "$OUT/summary.txt"
cd "$REPO_DIR"
local_minpack
for page in "${PAGES[@]}"; do
    cp -R "$BACKUP/." "$SRC/"
    for f in "$SRC"/*.md; do
        [ "$(basename "$f")" = "$page" ] && continue
        perl -0pi -e 's/Draft = false/Draft = true/' "$f"
    done
    log="$OUT/${page%.md}.log"
    start=$(date +%s)
    rc=0
    julia --project=docs docs/make.jl > "$log" 2>&1 || rc=$?
    problems=$(grep -cE 'failed to run|Error|ERROR|Warning' "$log" || true)
    line="$page  exit=$rc  time=$(( $(date +%s) - start ))s  problem-lines=$problems"
    echo "$line" | tee -a "$OUT/summary.txt"
done
