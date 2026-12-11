#!/bin/bash
# Install the FEM plugin bundled in this app into the plugins folder SolidCraft scans.
#
# Usage: Contents/Resources/install-fem-plugin.sh [options]
#   --studies-dir DIR   folder the plugin may read and write (default: ~/Documents/FEM studies)
#   --plugins-dir DIR   plugins folder to install into (default: the app's own,
#                       ~/Library/Application Support/SolidCraft/plugins)
#   --replace           allow replacing an installed fem-modules package
#   -h, --help          this text
#
# The install runs the app's own executable in CLI mode (`SolidCraft --cli`) and the engine's
# plugin.install command. Approvals are written to the plugins folder's grant store
# (--keep-plugin-approvals), which the desktop app shares, so the plugin runs without asking again:
#   - command group `file` (the plugin exports the design with file.export_step),
#   - one folder named `fem-studies`, read and write, at --studies-dir,
#   - the fuel and memory limits plugin.json asks for.
set -euo pipefail

APP="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
BIN="$APP/Contents/MacOS/SolidCraft"
PLUGIN="$APP/Contents/Resources/plugins/fem-modules"
STUDIES="$HOME/Documents/FEM studies"
PLUGINS_DIR=""
REPLACE=0

usage() { sed -n '2,19p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; }
die() { echo "install-fem-plugin: $*" >&2; exit 1; }

while [ $# -gt 0 ]; do
  case "$1" in
    --studies-dir) STUDIES="${2:?--studies-dir needs a path}"; shift 2 ;;
    --plugins-dir) PLUGINS_DIR="${2:?--plugins-dir needs a path}"; shift 2 ;;
    --replace) REPLACE=1; shift ;;
    -h | --help) usage; exit 0 ;;
    *) die "unknown argument: $1 (try --help)" ;;
  esac
done

[ -x "$BIN" ] || die "no executable at $BIN: run this script from inside SolidCraft.app"
[ -f "$PLUGIN/plugin.json" ] || die "no bundled FEM plugin at $PLUGIN"
WASM="$(plutil -extract runtime.module raw -o - "$PLUGIN/plugin.json")" || die "plugin.json has no runtime.module"
[ -f "$PLUGIN/$WASM" ] || die "plugin.json names $WASM, which is not bundled"
FUEL="$(plutil -extract runtime.limits.fuel raw -o - "$PLUGIN/plugin.json")" || die "plugin.json has no runtime.limits.fuel"
MEMORY="$(plutil -extract runtime.limits.memory_mib raw -o - "$PLUGIN/plugin.json")" || die "plugin.json has no runtime.limits.memory_mib"

# The approved folder must exist: the host canonicalizes it and refuses a missing directory.
mkdir -p "$STUDIES"
STUDIES="$(cd "$STUDIES" && pwd)"

WORK="$(mktemp -d "${TMPDIR:-/tmp}/fem-plugin-install.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT

# The package the installer reads: plugin.json and its component, without sources, tests or the
# AppleDouble files a plain zip of a folder can carry.
mkdir -p "$WORK/fem-modules"
cp "$PLUGIN/plugin.json" "$PLUGIN/$WASM" "$WORK/fem-modules/"
ditto -c -k --norsrc --noextattr --keepParent "$WORK/fem-modules" "$WORK/fem-modules.zip"

json_escape() { printf '%s' "$1" | sed -e 's/\\/\\\\/g' -e 's/"/\\"/g'; }
cat >"$WORK/install.json" <<EOF
{"commands":[{"command":"plugin.install","params":{"path":"$(json_escape "$WORK/fem-modules.zip")","replace":$([ "$REPLACE" = 1 ] && echo true || echo false),"approve":{"command_groups":["file"],"folders":[{"name":"fem-studies","path":"$(json_escape "$STUDIES")","read":true,"write":true}],"fuel":$FUEL,"memory_mib":$MEMORY}}}]}
EOF

ARGS=(--cli --keep-plugin-approvals)
if [ -n "$PLUGINS_DIR" ]; then ARGS+=(--plugins-dir "$PLUGINS_DIR"); fi
ARGS+=(run -)

if ! "$BIN" "${ARGS[@]}" <"$WORK/install.json" >"$WORK/run.log" 2>&1; then
  cat "$WORK/run.log" >&2
  die "plugin.install failed"
fi

TARGET="${PLUGINS_DIR:-$HOME/Library/Application Support/SolidCraft/plugins}/fem-modules"
[ -f "$TARGET/plugin.json" ] || die "plugin.install reported success but $TARGET/plugin.json is missing"
echo "Installed FEM modules into $TARGET"
echo "Studies folder: $STUDIES"
