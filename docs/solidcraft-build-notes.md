# SolidCraft build notes (macOS spike)

Verified reproducible recipe for building the SolidCraft Rust workspace on macOS/arm64.
Source under test: `/Users/tongue/dev/fem-tools/solidcraft-src` (read-only base), pinned
toolchain from its `rust-toolchain.toml`. Build artifacts were redirected into this worktree
(`CARGO_TARGET_DIR`), so the source checkout stayed untouched.

- Date: 2026-12-10
- Host: macOS 27.2.1 (build 26B131), Apple Silicon (`aarch64-apple-darwin`), 10 cores, 16 GB RAM
- Disk: ~49 GiB free before the spike, ~18 GiB free after the full release build

## Toolchain

| Tool | Version |
| --- | --- |
| rustup | 1.29.3 |
| Rust (pinned by `rust-toolchain.toml`) | 1.99.1 (58cf8f9c3 2026-10-13), host `aarch64-apple-darwin` |
| Cargo | 1.99.1 (5f94df478 2026-08-27) |

`rust-toolchain.toml` pins `1.99.1` with `rustfmt`, `clippy`, the `wasm32-unknown-unknown`
target and `profile = "minimal"`. It was not installed on this machine, so it was added with:

```sh
rustup toolchain install 1.99.1 --profile minimal \
  --component rustfmt --component clippy --target wasm32-unknown-unknown
```

Took 16 s. Note: this machine's rustup default is `stable-x86_64-apple-darwin`, but inside the
SolidCraft directory the override resolves to `1.99.1-aarch64-apple-darwin` (native arm64,
`rustc --version` confirms 1.99.1), so builds are not running under Rosetta.

## Prerequisites

- Xcode Command Line Tools (`/Library/Developer/CommandLineTools`, SDK 26.5) for the linker
  and system frameworks. Already installed.
- Nothing else was needed: **no Homebrew packages, no pixi, no pkg-config**. `pkg-config` is
  not installed on this machine and none of the checked/built crates required it.

## Commands, results and timings

All commands run from the SolidCraft source root with:

```sh
export CARGO_TARGET_DIR=/Users/tongue/dev/fem-wt/solidcraft-build-spike/.solidcraft-target
```

| Command | Result | Time (real) |
| --- | --- | --- |
| `cargo check --locked -p solidcraft-cli` | success | 4 m 32 s |
| `cargo check --locked -p solidcraft-ui-egui` | success (warm cache) | 2 m 20 s |
| `cargo build --locked --release -p solidcraft` | success | 36 m 9 s |

The release build produced `.solidcraft-target/release/solidcraft` (517 MB with
`debug = "line-tables-only"`), which answers `--help` correctly. Peak disk use of the target
directory: ~26 GB total (~6 GB after the checks, ~20 GB more for the release build). Keep at
least ~30 GB free before running the release build.

## Known warnings / remaining failures

- No failures.
- The release link prints one benign macOS linker warning:
  `ld: __eh_frame section too large (max 16MB) to encode dwarf unwind offsets in compact unwind table, performance of exception handling might be affected`.
  It comes from the debug line tables in a very large Rust binary; it does not affect
  correctness.
- The `wasm32-unknown-unknown` target was installed per the pin but no wasm build was
  attempted in this spike.

## Recommended recipe

```sh
# once
rustup toolchain install 1.99.1 --profile minimal \
  --component rustfmt --component clippy --target wasm32-unknown-unknown
export CARGO_TARGET_DIR=$PWD/../solidcraft-target   # or any path with ~30 GB free

cd /Users/tongue/dev/fem-tools/solidcraft-src
cargo check --locked -p solidcraft-cli        # ~5 min cold
cargo check --locked -p solidcraft-ui-egui    # ~2 min warm
cargo build --locked --release -p solidcraft  # ~36 min, thin LTO
```

## Recommended next step

- Full test parity: `cargo xtask test` (needs the `xtask` tooling; `pixi run` tasks such as
  `pixi run setup` / `pixi run doctor` are the upstream-supported path if the xtask scripts
  require extra tools we have not installed yet).
- Logs for every command above are kept untracked in `.build-logs/` in this worktree
  (`rustup-install.log`, `check-cli.log`, `check-ui-egui.log`, `build-release-app.log`).
