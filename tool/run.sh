#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -lt 4 ]; then
    echo "Usage: $0 <queries.faa> <db.faa> <out.tsv> <threads>" >&2
    exit 1
fi

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ ! -x "$DIR/bin/kestrel" ]; then
    "$DIR/build.sh"
fi

export OMP_NUM_THREADS="$4"
exec "$DIR/bin/kestrel" "$1" "$2" "$3" "$4"
