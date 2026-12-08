"""Write a single-world WIT file for the component linker.

The official craft:plugin WIT declares 13 worlds. wit-bindgen selects a world in
code, but wasm-component-ld takes a WIT file and refuses one with several worlds.
This script keeps the package, every interface and only the chosen world.
"""

import re
import sys

KEEP = "command-plugin"

source = open(sys.argv[1]).read()
out = []
depth = 0
skipping = False
for line in source.splitlines(keepends=True):
    match = re.match(r"world (\S+) \{", line)
    if depth == 0 and match:
        skipping = match.group(1) != KEEP
        depth = 1 if skipping else 0
        if not skipping:
            out.append(line)
        continue
    if skipping:
        depth += line.count("{") - line.count("}")
        if depth <= 0:
            skipping = False
        continue
    out.append(line)

open(sys.argv[2], "w").write("".join(out))
