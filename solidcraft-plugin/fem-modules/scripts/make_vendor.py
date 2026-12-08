"""Create a stub crates.io source for `cargo -Zbuild-std` on an offline machine.

`-Zbuild-std` builds the Rust standard library from the rust-src component, but
Cargo resolves the whole sysroot workspace first, and that workspace lists
crates.io dependencies (rustc-demangle, object, ...) that are only needed by
parts we do not build. With no network, Cargo cannot even fetch their index
entries.

This script writes one stub package per registry dependency of the sysroot's
own Cargo.lock. Cargo resolves them, and `core`, `alloc` and `panic_abort`
never compile them. Use it through a source replacement:

    cargo build -Zbuild-std=core,alloc,panic_abort \
      --config 'source.crates-io.replace-with="vendored-sources"' \
      --config 'source.vendored-sources.directory="target/wasm-vendor"'

The stub checksums are the ones the sysroot lockfile records, so Cargo's
lockfile check is satisfied. Nothing here is used when the wasm32 standard
library is installed.
"""

import os
import re
import sys

# Features the sysroot crates ask of their dependencies. A stub only has to
# declare them; it is never compiled.
FEATURES = """alloc allocator-api2 archive as_crate async bin cargo_bench_support
compiler-builtins compiler-builtins-mem compression core default-hasher derive elf env
f16 fallible-iterator float full global integer llvm-libunwind loader macho macros mem mutex
native overlapped-lists panic-handler panic-unwind pe public-dependency raw-entry read_core
read-core rustc-dep-of-std serde serialize small_rng spin_mutex std unaligned unbiased
unmangled-names unstable-float unstable-public-internals visit-mut walltime wasm wasm_js
wasmbind windows xcoff unwinder fde-custom fde-gnu-eh-frame-hdr hide-trace debug
system-llvm-libunwind gcc""".split()


def main(sysroot: str, destination: str) -> None:
    lockfile = os.path.join(
        sysroot, "lib", "rustlib", "src", "rust", "library", "Cargo.lock"
    )
    if not os.path.exists(lockfile):
        raise SystemExit(
            f"{lockfile} is missing: install the rust-src component for this toolchain"
        )

    text = open(lockfile).read()
    written = 0
    for block in text.split("[[package]]"):
        match = re.search(r'name = "([^"]+)"\nversion = "([^"]+)"', block)
        checksum = re.search(r'checksum = "([0-9a-f]+)"', block)
        if not match or "source = " not in block:
            continue
        name, version = match.group(1), match.group(2)
        package = checksum.group(1) if checksum else "0" * 64
        folder = os.path.join(destination, name)
        os.makedirs(os.path.join(folder, "src"), exist_ok=True)
        features = "\n".join(f"{feature} = []" for feature in FEATURES)
        with open(os.path.join(folder, "Cargo.toml"), "w") as manifest:
            manifest.write(
                f'[package]\nname = "{name}"\nversion = "{version}"\nedition = "2015"\n\n'
                f'[lib]\npath = "src/lib.rs"\n\n[features]\ndefault = []\n{features}\n'
            )
        open(os.path.join(folder, "src", "lib.rs"), "w").close()
        with open(os.path.join(folder, ".cargo-checksum.json"), "w") as checksum_file:
            checksum_file.write('{"files":{},"package":"' + package + '"}')
        written += 1
    print(f"wrote {written} stub packages to {destination}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
