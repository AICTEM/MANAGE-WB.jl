#!/usr/bin/env bash
# Usage: tools/gdx2csv.sh file.gdx SYMBOL > out.csv     (or: tools/gdx2csv.sh file.gdx  to list symbols)
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
if [ $# -eq 1 ]; then exec "$here/bin/gdxdump" "$1" symbols; fi
exec "$here/bin/gdxdump" "$1" symb="$2" format=csv
