#!/bin/bash
#
# Update the copyright notices in EM's source files, so that their
# year ranges end in YEAR (which defaults to the current year):
#
#   'Copyright 2016-2025' -> 'Copyright 2016-YEAR'
#   'Copyright 2025'      -> 'Copyright 2025-YEAR'
#
# A notice that already ends in YEAR is left as it is.
#
# Usage:
#
#   scripts/fix_copyrights.sh [YEAR]
#
# Only files tracked by git below src/ are changed. The legacy AMP
# code in src/amp, which carries its own notices (or none), is left
# alone.

set -euo pipefail

year=${1:-$(date +%Y)}

if [[ ! $year =~ ^[0-9]{4}$ ]]; then
    echo "Usage: $0 [YEAR]" >&2
    exit 1
fi

cd "$(git -C "$(dirname "$0")" rev-parse --show-toplevel)"

tmp=$(mktemp)
trap 'rm -f "$tmp"' EXIT

# Use awk (writing to a temporary file) rather than sed -i, whose
# syntax differs between macOS and GNU/Linux. Only notices naming
# Rich Townsend are changed, so that third-party notices keep their
# own years. Symbolic links are skipped, so that their targets are
# only processed once.

git ls-files -z -- src ':!src/amp' | \
    while IFS= read -r -d '' f; do
        if [[ -f $f && ! -L $f ]] && grep -q "Copyright [0-9-]* Rich Townsend" "$f"; then
            awk -v year="$year" '
                match($0, /Copyright [0-9][0-9][0-9][0-9](-[0-9][0-9][0-9][0-9])? Rich Townsend/) {
                    notice = substr($0, RSTART, RLENGTH)
                    split(notice, words, " ")
                    split(words[2], years, "-")
                    if (years[1] != year) {
                        new = "Copyright " years[1] "-" year " Rich Townsend"
                        $0 = substr($0, 1, RSTART-1) new substr($0, RSTART+RLENGTH)
                    }
                }
                { print }' "$f" > "$tmp"
            if ! cmp -s "$tmp" "$f"; then
                echo "$f"
                cat "$tmp" > "$f"
            fi
        fi
    done
