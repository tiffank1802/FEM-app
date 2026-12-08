"""Write a single-world WIT file for the component linker.

The official craft:plugin WIT declares many worlds. wit-bindgen selects a world
in code, but wasm-component-ld takes a WIT file with exactly one world. This
script keeps the package and every interface, and writes only the chosen world,
with its `include`d worlds expanded in place (recursively).

Usage: single-world.py IN.wit OUT.wit [WORLD]   (WORLD defaults to command-plugin)
"""

import re
import sys

keep = sys.argv[3] if len(sys.argv) > 3 else "command-plugin"

source = open(sys.argv[1]).read()

# Split the source into top-level world blocks, keyed by name.
worlds = {}
current = None
depth = 0
for line in source.splitlines(keepends=True):
    if current is None:
        match = re.match(r"world (\S+) \{", line)
        if match:
            current = match.group(1)
            worlds[current] = [line]
            depth = 1
        continue
    worlds[current].append(line)
    depth += line.count("{") - line.count("}")
    if depth <= 0:
        current = None


def body(name):
    """The lines inside a world, with its includes expanded."""
    lines = []
    # The last line closes the world; the first opens it.
    for line in worlds[name][1:-1]:
        match = re.match(r"\s*include (\S+);", line)
        if match:
            lines.extend(body(match.group(1)))
        else:
            lines.append(line)
    return lines


out = []
current = None
depth = 0
for line in source.splitlines(keepends=True):
    if current is None:
        match = re.match(r"world (\S+) \{", line)
        if match:
            current = match.group(1)
            depth = 1
            if current == keep:
                out.append(line)
                out.extend(body(current))
            continue
        out.append(line)
        continue
    depth += line.count("{") - line.count("}")
    if depth <= 0:
        if current == keep:
            out.append(line)
        current = None

open(sys.argv[2], "w").write("".join(out))
