# macOS packaging: SolidCraft.app with the FEM plugin

`scripts/build-macos-app.sh` assembles a runnable `SolidCraft.app` from an existing SolidCraft
release binary, bundles the FEM plugin inside it, and ad-hoc signs the result. It does not
rebuild SolidCraft or the plugin; it only packages what is already built.

Official reference: `packaging/macos/package.sh` and `assets/platforms/macos/Info.plist.in` in
the SolidCraft source tree.

## Inputs

| Input | Default | What it is |
| --- | --- | --- |
| SolidCraft binary | `../../fem-tools/bin/solidcraft` | arm64 release binary of the SolidCraft app (0.60.2 at the time of writing) |
| SolidCraft source | `../../fem-tools/solidcraft-src` | read for `assets/platforms/macos/Info.plist.in` and the icon exports |
| FEM plugin | `solidcraft-plugin/fem-modules` | `plugin.json` and its `fem-modules.wasm` |
| Output | `dist/SolidCraft.app` | the assembled bundle |

Every default can be overridden with a flag (`--binary`, `--solidcraft-src`, `--plugin`, `--out`)
or with the environment variable of the same name (`SOLIDCRAFT_BIN`, `SOLIDCRAFT_SRC`,
`FEM_PLUGIN`, `OUT`).

## Build the app

```sh
scripts/build-macos-app.sh --out /Users/tongue/dev/fem-tools/SolidCraft-FEM.app
```

The app is written outside this repository on purpose: it is a build artifact, not a source
file. `dist/` is git-ignored for the same reason. The script:

1. copies the binary to `Contents/MacOS/SolidCraft` and writes a small `Contents/MacOS/solidcraft-cli`
   launcher (`SolidCraft --cli "$@"`);
2. copies `Assets.car`, `SolidCraft.icns` and the document icons from the SolidCraft source;
3. expands the official `Info.plist.in` with the binary's version (`solidcraft X.Y.Z` from
   `--version`) and writes `PkgInfo`;
4. copies `plugin.json` and the component named by `runtime.module` to
   `Contents/Resources/plugins/fem-modules`, plus `install-fem-plugin.sh`;
5. ad-hoc signs the launcher and the bundle (`codesign --force --deep --sign -`);
6. validates `Info.plist` (`plutil -lint`), the signature (`codesign --verify --deep --strict`)
   and that the executable starts (`--help`, `--version`).

Flags: `--strip` strips the executable (smaller app, no symbol names), `--no-sign` skips
signing, `--bundle-id` changes `CFBundleIdentifier`, `--version` overrides the version.

The bundle at `/Users/tongue/dev/fem-tools/SolidCraft-FEM.app` (built 2026-12-11, SolidCraft
0.60.2) is 516 MB, ad-hoc signed, and `codesign --verify --deep --strict` reports
`valid on disk` / `satisfies its Designated Requirement`.

## Install the FEM plugin

The app scans `~/Library/Application Support/SolidCraft/plugins`. The plugin travels inside the
app and is installed with:

```sh
"/Users/tongue/dev/fem-tools/SolidCraft-FEM.app/Contents/Resources/install-fem-plugin.sh"
```

The script runs the app's own executable in CLI mode (`SolidCraft --cli`) with the engine's
`plugin.install` command. It writes the package and its approvals into the plugins folder's
grant store (`.grants/`), which the desktop app shares, so the plugin runs without a second
approval prompt:

- command group `file` (the plugin calls `file.export_step`),
- one folder named `fem-studies`, read and write, default `~/Documents/FEM studies`
  (`--studies-dir DIR`),
- the fuel and memory limits from `plugin.json`.

Options: `--studies-dir DIR`, `--plugins-dir DIR` (install somewhere else, e.g. for testing),
`--replace` (replace an already installed `fem-modules`), `-h`.

To test the installer without touching the user's plugins folder:

```sh
TMP="$(mktemp -d)"
.../Contents/Resources/install-fem-plugin.sh --plugins-dir "$TMP/plugins" --studies-dir "$TMP/studies"
.../Contents/MacOS/solidcraft-cli plugin check "$TMP/plugins/fem-modules"
# fem-modules 0.1.0 (command plugin): no problems
```

A second install without `--replace` fails with
`“FEM modules” 0.1.0 is already installed; confirm to replace it`.

## Validation

```sh
APP=/Users/tongue/dev/fem-tools/SolidCraft-FEM.app
plutil -lint "$APP/Contents/Info.plist"
codesign --verify --deep --strict --verbose=2 "$APP"
"$APP/Contents/MacOS/SolidCraft" --help
"$APP/Contents/MacOS/SolidCraft" --version   # solidcraft 0.60.2
open "$APP"                                 # opens the window; quit with Cmd-Q
```

## Updating

### A new SolidCraft binary

Put the new release binary at `/Users/tongue/dev/fem-tools/bin/solidcraft` (or pass
`--binary PATH`) and rerun the build command. The version in `Info.plist` comes from the
binary's own `--version`, so nothing else needs editing. Reinstalling the plugin is not needed
unless the plugin changed.

### A new FEM plugin build

Rebuild `fem-modules.wasm` (see `solidcraft-plugin/fem-modules/scripts/build.sh`), then rerun
the app build and reinstall with `--replace`:

```sh
scripts/build-macos-app.sh --out /Users/tongue/dev/fem-tools/SolidCraft-FEM.app
"/Users/tongue/dev/fem-tools/SolidCraft-FEM.app/Contents/Resources/install-fem-plugin.sh" --replace
```

### New icons or Info.plist template

Point `--solidcraft-src` at a SolidCraft source tree with the matching `assets/` exports and
rerun the build.

## Signing and Gatekeeper

The bundle is ad-hoc signed (`codesign --sign -`): no Developer ID, no hardened runtime, no
notarization. It runs on this Mac as built. Copied to another Mac, Gatekeeper blocks the first
launch until the user allows it (right-click > Open), or the quarantine attribute is removed
(`xattr -dr com.apple.quarantine SolidCraft-FEM.app`).

The official package adds `com.apple.security.cs.allow-unsigned-executable-memory` for the
WebAssembly JIT under the hardened runtime. An ad-hoc signature without the hardened runtime
does not need it; a Developer ID build of this bundle would have to add the entitlement.

## Differences from the official package

- No Quick Look extensions (`Contents/PlugIns/*.appex`), no DMG, no notarization, no crash
  symbol indexes, no licence folder.
- `Contents/MacOS/solidcraft-cli` is a shell launcher here; the official bundle ships a
  compiled stub with the same job.
- The FEM plugin is bundled and installed by a script rather than shipped in the release.

## Files

- `scripts/build-macos-app.sh` - assembles and signs the app
- `packaging/macos/install-fem-plugin.sh` - installs the bundled plugin
- `docs/macos-packaging.md` - this document
