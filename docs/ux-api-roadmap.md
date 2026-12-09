# UX and API roadmap

Status: draft, 2026-12-09.

This note lists user-facing features and the API each one requires. The rule is
API-first: every UI action goes through a named command with a typed input and
output, so the same action works from the desktop UI, the web UI, the sidecar
and an agent (MCP). No feature lives only in a button handler.

## 1. Layers

```
Slint UI (desktop / web)
   |
   v
Workbench commands  (stable ids, typed schemas, undoable)
   |
   +-- Project / Study
   +-- Geometry (SolidCraft, STEP, named selections)
   +-- Mesh (Gmsh)
   +-- Materials
   +-- Boundary conditions / load cases
   +-- Solver / job queue
   +-- Results / reports
   +-- Verification / provenance
   +-- Optimization / DOE
   |
   v
Solver backends (deal.II, OpenFOAM, Kratos, NGSolve, ...)
```

Every command is also an MCP tool and a JSON script step, like SolidCraft's
command surface. The UI is one client among others.

## 2. Feature catalogue

### 2.1 Project and study management

| UX feature | User value | API behind it | Data |
|---|---|---|---|
| Project dashboard with recent projects and templates | Start in one click | `project.list_recent`, `project.open`, `project.create`, `template.list`, `template.instantiate` | Project index, template registry |
| Duplicate / rename / archive a study | Compare variants quickly | `study.clone`, `study.rename`, `study.archive` | StudyEntry |
| Study comparison view | See two designs side by side | `study.compare`, `result.diff` | Study ids, result fields |
| Autosave and crash recovery | Never lose work | `project.autosave`, `recovery.list`, `recovery.restore` | Snapshots, journal |
| Undo / redo across the workbench | Confident editing | `history.undo`, `history.redo`, `history.list` | Command journal |

### 2.2 Geometry and CAD

| UX feature | User value | API behind it | Data |
|---|---|---|---|
| Live SolidCraft link | Edit CAD without leaving the app | `cad.connect`, `cad.open_design`, `cad.pull_step`, `cad.push_changes` | Design id, revision |
| STEP import/export | Interoperate with any CAD | `geometry.import_step`, `geometry.export_step` | B-Rep, units |
| Geometry health check | Catch bad solids before meshing | `geometry.validate`, `geometry.repair`, `geometry.summary` | Volumes, faces, gaps |
| Named selections | Reuse faces/edges for BCs and materials | `selection.create`, `selection.list`, `selection.resolve` | Name -> entity ids |
| Body/assembly browser | Understand a multi-body part | `geometry.bodies`, `geometry.components` | Tree |
| Parameter link | Drive CAD from study parameters | `parameter.link`, `parameter.update` | Parameter graph |

### 2.3 Meshing

| UX feature | User value | API behind it | Data |
|---|---|---|---|
| Size presets and local refinement | Fast, controllable mesh | `mesh.generate`, `mesh.refine`, `mesh.size_field` | Mesh config |
| Boundary-layer controls | Better CFD results | `mesh.boundary_layer` | Layers, growth |
| Quality dashboard | Spot bad cells | `mesh.quality`, `mesh.statistics` | Min/max metrics |
| Group inspector | Check BC/material groups | `mesh.groups`, `mesh.group_map` | Physical tags |
| Mesh-independence study | Trust the result | `mesh.study`, `mesh.convergence` | Several meshes + results |

### 2.4 Materials

| UX feature | User value | API behind it | Data |
|---|---|---|---|
| Material library with search | Reuse calibrated data | `material.list`, `material.search`, `material.get` | MaterialCard |
| Unit-aware entry | No factor-1000 mistakes | `material.set`, `quantity.parse` | SI values |
| Temperature-dependent properties | Realistic thermal/structural | `material.table`, `material.eval(T)` | Property tables |
| Assignment to groups | Per-body materials | `material.assign`, `material.assignments` | Group -> material |

### 2.5 Boundary conditions and loads

| UX feature | User value | API behind it | Data |
|---|---|---|---|
| Pick a face, choose a condition | Natural workflow | `bc.create`, `bc.update`, `bc.list`, `bc.delete` | BC records |
| Expression editor with units | Power without syntax errors | `expression.validate`, `expression.preview` | Parsed expression |
| Load cases and combinations | Real design practice | `loadcase.create`, `loadcase.combine` | Cases, factors |
| Preview arrows and colors | Catch mistakes visually | `bc.preview` | Render data |

### 2.6 Solver and jobs

| UX feature | User value | API behind it | Data |
|---|---|---|---|
| Module-specific settings with presets | Guided setup | `solver.defaults`, `solver.schema`, `solver.set` | Typed schema |
| Resource selection (cores, MPI, GPU) | Use the machine well | `job.resources`, `job.submit` | Job request |
| Live residuals and log | Know it is working | `job.status`, `job.residuals`, `job.log` | Progress events |
| Cancel, pause, checkpoint, restart | Control long runs | `job.cancel`, `job.pause`, `job.checkpoint`, `job.restart` | Job state |
| Queue with priorities | Run several studies | `queue.list`, `queue.reorder` | Job queue |
| Convergence diagnostics | Understand failures | `solver.diagnostics` | Residual history |

### 2.7 Results

| UX feature | User value | API behind it | Data |
|---|---|---|---|
| Field viewer (stress, temperature, pressure...) | See the answer | `result.fields`, `result.field_data` | VTU / field arrays |
| Probes and min/max | Quantify | `result.probe`, `result.min_max`, `result.stats` | Samples |
| Section and clip views | Look inside | `result.section`, `result.clip` | Geometry + field |
| Compare variants | Design decisions | `result.compare`, `result.diff` | Two results |
| Report export | Share | `report.build`, `report.export_pdf` | Template + data |
| Error and convergence metrics | Trust | `result.error_norms`, `result.convergence` | Tables |

### 2.8 Verification and provenance

| UX feature | User value | API behind it | Data |
|---|---|---|---|
| "Verified" badge per module | Know what is trustworthy | `verification.status`, `verification.cases` | Verification matrix |
| Benchmark browser | Learn from known cases | `benchmark.list`, `benchmark.run` | Case registry |
| Provenance of every result | Reproduce | `provenance.record`, `provenance.show` | Mesh, code, options, git hash |

### 2.9 Optimization, DOE and UQ

| UX feature | User value | API behind it | Data |
|---|---|---|---|
| Parameter sweep | Explore the design | `sweep.create`, `sweep.run` | Parameter ranges |
| DOE | Efficient sampling | `doe.generate` | Design matrix |
| Optimization | Improve the design | `optimization.setup`, `optimization.run` | Objective, constraints |
| Uncertainty quantification | Robustness | `uq.sample`, `uq.statistics` | Distributions |

### 2.10 Assistant and extensibility

| UX feature | User value | API behind it | Data |
|---|---|---|---|
| Natural-language setup | Lower the barrier | `assistant.setup`, `assistant.explain` | Prompt + tools |
| Command palette | Fast access | `command.search`, `command.run` | Command registry |
| Backend manager | Choose the engine | `backend.list`, `backend.enable` | Backend registry |
| Plugin/module marketplace | Extend the app | `plugin.install`, `plugin.list` | Plugin registry |

## 3. Priority

| Priority | Features | Why |
|---|---|---|
| P0 | Command registry, project/study CRUD, job submit/status, result summary | Everything else depends on them |
| P1 | Geometry link, mesh inspector, material assignment, BC editor, solver presets | The daily workflow |
| P2 | Live residuals, results viewer, reports, verification badge | Trust and usability |
| P3 | DOE/optimization, UQ, assistant, marketplace | Advanced workflows |

## 4. Next ten API slices

1. `command.registry`: ids, typed schemas, JSON in/out, MCP exposure.
2. `project.*`: create/open/save/list/autosave.
3. `study.*`: create/clone/rename/delete/activate.
4. `job.*`: submit/status/cancel/log.
5. `result.summary`: backend, status, iterations, outputs, error.
6. `mesh.inspect`: groups, quality, statistics.
7. `material.assign`: group -> MaterialCard.
8. `bc.edit`: create/update/list/delete.
9. `solver.schema`: per-module typed settings.
10. `verification.status`: module -> cases -> pass/fail.

Each slice lands with a headless test and a Slint binding before it is marked
done.

## 5. Open questions

- Remote vs local jobs: one API with a location field, or two services?
- How much of the ANSYS tree metaphor (systems, cells, schematic) to keep in
  the project tree?
- Should the command registry be the same one the SolidCraft plugin talks to,
  so the plugin and the workbench share a vocabulary?
