# ADR 0008: Move the workbench UI to Rust and egui

- Status: Accepted
- Date: 2026-12-10

## Context

The Slint shell is not usable as a modelling environment: it has no interactive
3D viewport, and its workflow is form-driven. SolidCraft is an open-source Rust
CAD application built on egui, egui-wgpu and wgpu, with a real CAD kernel,
viewport, dockable panels and a large feature set. The user asked to abandon
Slint and continue on a SolidCraft-based Rust/egui architecture.

## Decision

1. The next UI is a Rust/egui application, `fem-studio`, in `rust/fem-studio/`.
2. It follows SolidCraft's architecture (eframe/egui, shared document, modular
   crates) and reuses SolidCraft crates where practical.
3. The product is organized around four synchronized workspaces: **3D**,
   **Sheet**, **Render**, **Simulation**.
4. The four workspaces share one `Document` through `Arc<RwLock<Document>>` and
   a typed `EventBus`.
5. The numerical engine stays C++/deal.II behind the `fem_sidecar` HTTP JSON
   boundary. It is not rewritten in Rust.
6. The Slint UI remains as legacy until the Rust studio replaces it; no new
   features are added to it.

## Consequences

- The UI and document model are pure Rust; the compute engine is a process
  boundary, which keeps MPI and external engines out of the UI process.
- The SolidCraft kernel can be adopted incrementally instead of forking the
  whole application at once.
- The Rust workspace is built separately from the C++ one; CI needs both.
- Solver results still arrive as JSON/VTU from the sidecar.
