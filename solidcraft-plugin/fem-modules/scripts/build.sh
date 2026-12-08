#!/bin/sh
# Build fem-modules.wasm, the SolidCraft plugin component.
#
# The component is linked by wasm-component-ld, which Rust ships in
# lib/rustlib/<host>/bin. It needs a wasm-ld; a symlink to the toolchain's
# rust-lld works because lld picks its flavour from the program name.
#
# On a machine with the wasm32-unknown-unknown standard library installed this
# is a plain `cargo build --target wasm32-unknown-unknown`. Here it is usually
# missing, so the script builds core, alloc and panic_abort from the rust-src
# component with -Zbuild-std (nightly), using stub crates for the sysroot's
# unused registry dependencies (scripts/make_vendor.py).
#
# Build output goes to ../target so the package folder stays clean: a plugin
# package may not contain links or build files (solidcraft-cli plugin check).
set -eu

package_dir=$(cd "$(dirname "$0")/.." && pwd)
build_dir=$(cd "$package_dir/.." && pwd)
cd "$package_dir"

toolchain=${TOOLCHAIN:-nightly}
target=wasm32-unknown-unknown
export CARGO_TARGET_DIR="$build_dir/target"

sysroot=$(rustc "+$toolchain" --print sysroot)
host=$(rustc "+$toolchain" -vV | awk '/^host: /{print $2}')
wasm_component_ld="$sysroot/lib/rustlib/$host/bin/wasm-component-ld"
rust_lld="$sysroot/lib/rustlib/$host/bin/rust-lld"
wasm_std=$(rustc "+$toolchain" --print target-libdir --target "$target")

if [ ! -x "$wasm_component_ld" ]; then
    echo "error: $wasm_component_ld is missing; use Rust 1.82 or newer" >&2
    exit 1
fi

mkdir -p "$CARGO_TARGET_DIR/link"
ln -sf "$rust_lld" "$CARGO_TARGET_DIR/link/wasm-ld"
python3 scripts/single-world.py wit/plugin.wit "$CARGO_TARGET_DIR/panel-plugin.wit" panel-plugin

flags="-C link-arg=--wasm-ld-path=$CARGO_TARGET_DIR/link/wasm-ld"
flags="$flags -C link-arg=--wasi-adapter=none"
flags="$flags -C link-arg=--component-type=$CARGO_TARGET_DIR/panel-plugin.wit"
export CARGO_TARGET_WASM32_UNKNOWN_UNKNOWN_LINKER="$wasm_component_ld"
export CARGO_TARGET_WASM32_UNKNOWN_UNKNOWN_RUSTFLAGS="$flags"

if [ -d "$wasm_std" ]; then
    echo "using the installed $target standard library"
    cargo "+$toolchain" build --release --target "$target"
else
    echo "$target standard library not installed: building it from rust-src"
    python3 scripts/make_vendor.py "$sysroot" "$CARGO_TARGET_DIR/wasm-vendor"
    cargo "+$toolchain" build --release --target "$target" \
        -Zbuild-std=core,alloc,panic_abort \
        --config 'source.crates-io.replace-with="vendored-sources"' \
        --config "source.vendored-sources.directory='$CARGO_TARGET_DIR/wasm-vendor'"
fi

cp "$CARGO_TARGET_DIR/$target/release/fem_modules.wasm" fem-modules.wasm
echo "built $package_dir/fem-modules.wasm"
