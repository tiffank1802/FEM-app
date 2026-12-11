#!/usr/bin/env bash
# Assemble a runnable, ad-hoc-signed SolidCraft.app for macOS from an existing SolidCraft release
# binary, with the FEM plugin bundled inside it.
#
# The app is a thin bundle around the binary: Info.plist and icons come from the SolidCraft source
# tree (packaging/macos and assets/), and Contents/Resources/plugins/fem-modules holds the FEM
# plugin. Contents/Resources/install-fem-plugin.sh installs that plugin into the app's plugins
# folder. Nothing here rebuilds SolidCraft.
#
# Usage: scripts/build-macos-app.sh [options]
#   --binary PATH          SolidCraft release binary (default: $SOLIDCRAFT_BIN, then
#                          ../../fem-tools/bin/solidcraft next to this worktree)
#   --solidcraft-src PATH  SolidCraft source tree with packaging/macos and assets/
#                          (default: $SOLIDCRAFT_SRC, then ../../fem-tools/solidcraft-src)
#   --plugin PATH          FEM plugin package folder (default: $FEM_PLUGIN, then
#                          solidcraft-plugin/fem-modules in this repository)
#   --out PATH             output .app path (default: $OUT, then dist/SolidCraft.app)
#   --version VERSION      bundle version (default: the binary's --version output)
#   --bundle-id ID         CFBundleIdentifier (default: io.tangencylabs.solidcraft)
#   --strip                strip the copied executable (smaller app, no symbol names)
#   --no-sign              skip code signing and its verification
#   -h, --help             this text
#
# Environment variables with the same names as the flags' defaults are read when the flag is
# absent: SOLIDCRAFT_BIN, SOLIDCRAFT_SRC, FEM_PLUGIN, OUT.
#
# The app is ad-hoc signed (codesign --sign -): it runs on this Mac without a Developer ID, but
# Gatekeeper still blocks it on another Mac until the user allows it (right-click > Open).
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BINARY="${SOLIDCRAFT_BIN:-$ROOT/../../fem-tools/bin/solidcraft}"
SRC="${SOLIDCRAFT_SRC:-$ROOT/../../fem-tools/solidcraft-src}"
PLUGIN="${FEM_PLUGIN:-$ROOT/solidcraft-plugin/fem-modules}"
OUT="${OUT:-$ROOT/dist/SolidCraft.app}"
BUNDLE_ID=io.tangencylabs.solidcraft
VERSION=
STRIP=0
SIGN=1

usage() { sed -n '2,35p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; }
die() { echo "build-macos-app: $*" >&2; exit 1; }

while [ $# -gt 0 ]; do
  case "$1" in
    --binary) BINARY="${2:?--binary needs a path}"; shift 2 ;;
    --solidcraft-src) SRC="${2:?--solidcraft-src needs a path}"; shift 2 ;;
    --plugin) PLUGIN="${2:?--plugin needs a path}"; shift 2 ;;
    --out) OUT="${2:?--out needs a path}"; shift 2 ;;
    --version) VERSION="${2:?--version needs a value}"; shift 2 ;;
    --bundle-id) BUNDLE_ID="${2:?--bundle-id needs a value}"; shift 2 ;;
    --strip) STRIP=1; shift ;;
    --no-sign) SIGN=0; shift ;;
    -h | --help) usage; exit 0 ;;
    *) die "unknown argument: $1 (try --help)" ;;
  esac
done

# ---- inputs --------------------------------------------------------------------------------------
[ -x "$BINARY" ] || die "no executable SolidCraft binary at $BINARY (use --binary)"
[ -f "$SRC/assets/platforms/macos/Info.plist.in" ] || die "no SolidCraft source tree at $SRC: assets/platforms/macos/Info.plist.in is missing (use --solidcraft-src)"
[ -f "$SRC/assets/icons/app/macos/exports/icon.icns" ] || die "no app icon in $SRC/assets/icons/app/macos/exports"
[ -f "$PLUGIN/plugin.json" ] || die "no FEM plugin package at $PLUGIN: plugin.json is missing (use --plugin)"
WASM="$(plutil -extract runtime.module raw -o - "$PLUGIN/plugin.json" 2>/dev/null)" || die "$PLUGIN/plugin.json has no runtime.module"
[ -f "$PLUGIN/$WASM" ] || die "$PLUGIN/plugin.json names $WASM, which is not in $PLUGIN"

if [ -z "$VERSION" ]; then
  VERSION="$("$BINARY" --version 2>/dev/null | sed -n 's/^solidcraft //p')" || true
  VERSION="${VERSION:-0.0.0}"
fi
SHORT_VERSION="${VERSION%%-*}"

APP="$OUT"
RES="$APP/Contents/Resources"

echo "==> SolidCraft $VERSION: $APP"
echo "    binary: $BINARY"
echo "    source: $SRC"
echo "    plugin: $PLUGIN ($WASM)"

# ---- app bundle ----------------------------------------------------------------------------------
rm -rf "$APP"
mkdir -p "$APP/Contents/MacOS" "$RES"

cp "$BINARY" "$APP/Contents/MacOS/SolidCraft"
chmod +x "$APP/Contents/MacOS/SolidCraft"
if [ "$STRIP" = 1 ]; then
  strip "$APP/Contents/MacOS/SolidCraft"
fi

# The CLI entry point: SolidCraft.app ships one engine binary under two names, and this launcher
# starts it in CLI mode (the official package uses a compiled stub; a script is enough here).
cat >"$APP/Contents/MacOS/solidcraft-cli" <<'EOF'
#!/bin/sh
# The app's own executable in CLI mode.
exec "$(dirname "$0")/SolidCraft" --cli "$@"
EOF
chmod +x "$APP/Contents/MacOS/solidcraft-cli"

# Icons: the layered app icon (Assets.car) and its older-macOS fallback, plus the document icons
# Info.plist names for the file types.
cp "$SRC/assets/icons/app/macos/exports/Assets.car" "$RES/Assets.car"
cp "$SRC/assets/icons/app/macos/exports/icon.icns" "$RES/SolidCraft.icns"
for kind in part:Part assembly:Assembly drawing:Drawing drawing-template:DrawingTemplate; do
  cp "$SRC/assets/icons/documents/macos/exports/${kind%%:*}.icns" "$RES/${kind#*:}.icns"
done

# Info.plist from the official template. The template hard-codes the bundle id; override only
# CFBundleIdentifier so the file types and URL scheme keep their upstream identities.
sed -e "s|@VERSION@|$VERSION|g" -e "s|@SHORT_VERSION@|$SHORT_VERSION|g" \
  "$SRC/assets/platforms/macos/Info.plist.in" >"$APP/Contents/Info.plist"
if [ "$BUNDLE_ID" != "io.tangencylabs.solidcraft" ]; then
  /usr/libexec/PlistBuddy -c "Set :CFBundleIdentifier $BUNDLE_ID" "$APP/Contents/Info.plist"
fi
plutil -lint "$APP/Contents/Info.plist"
printf 'APPL????' >"$APP/Contents/PkgInfo"

# The FEM plugin travels inside the app; install-fem-plugin.sh installs it into the plugins folder
# the app scans. Only the package files are copied, not the sources and tests.
PLUGIN_DEST="$RES/plugins/fem-modules"
mkdir -p "$PLUGIN_DEST"
cp "$PLUGIN/plugin.json" "$PLUGIN/$WASM" "$PLUGIN_DEST/"
[ -f "$PLUGIN/README.md" ] && cp "$PLUGIN/README.md" "$PLUGIN_DEST/"
cp "$ROOT/packaging/macos/install-fem-plugin.sh" "$RES/install-fem-plugin.sh"
chmod +x "$RES/install-fem-plugin.sh"

# ---- signing and checks --------------------------------------------------------------------------
if [ "$SIGN" = 1 ]; then
  # Nested code first, then the bundle over the whole thing (ad-hoc: no identity, no hardened
  # runtime, no notarization).
  codesign --force --sign - --identifier "$BUNDLE_ID.cli" "$APP/Contents/MacOS/solidcraft-cli"
  codesign --force --deep --sign - "$APP"
  codesign --verify --deep --strict --verbose=2 "$APP"
else
  echo "==> --no-sign: skipping signing"
fi

plutil -lint "$APP/Contents/Info.plist"
"$APP/Contents/MacOS/SolidCraft" --help >/dev/null
"$APP/Contents/MacOS/SolidCraft" --version
test -x "$APP/Contents/MacOS/solidcraft-cli"

echo "==> done: $APP"
echo "    install the FEM plugin: \"$RES/install-fem-plugin.sh\""
