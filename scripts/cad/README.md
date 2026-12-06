# SolidCraft export scripts

These scripts drive the headless SolidCraft CLI. They produce STEP files that
Gmsh can import.

```sh
solidcraft-cli run --script-relative plate.json
```

The script writes `fixtures/cad/plate.step` (paths are resolved relative to the
script because of `--script-relative`). Check the available commands and
their parameters in your installed version:

```sh
solidcraft-cli commands
solidcraft-cli exec engine.describe '{"command":"file.export"}'
```

Notes:

- SolidCraft works in millimetres.
- STEP AP242 keeps body names, colours and assembly structure.
- For a single-body FEM part, export one body. For a multi-material analysis,
  export the assembly and keep one body per material.
