#!/usr/bin/env bash
# Build GAMS's open-source GDX library and tools (gdxdump, gdxdiff, gdxmerge) without a GAMS
# installation. Needs git, a C++17 compiler, cmake and ninja (both installable with `pip install cmake ninja`).
# Result: tools/bin/{libgdxcclib64.dylib,gdxdump,gdxdiff,gdxmerge}
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
src="${TMPDIR:-/tmp}/gdx-src"; build="${TMPDIR:-/tmp}/gdx-build"
[ -d "$src" ] || git clone --depth 1 https://github.com/GAMS-dev/gdx.git "$src"
mkdir -p "$build" "$here/bin"
cmake -S "$src" -B "$build" -G Ninja -DCMAKE_BUILD_TYPE=Release -DNO_TESTS=ON -DNO_EXAMPLES=ON
ninja -C "$build"
cp "$build"/libgdxcclib64.* "$build"/src/tools/gdxdump/gdxdump "$build"/src/tools/gdxdiff/gdxdiff "$build"/src/tools/gdxmerge/gdxmerge "$here/bin/"
echo "GDX tools installed in $here/bin"
