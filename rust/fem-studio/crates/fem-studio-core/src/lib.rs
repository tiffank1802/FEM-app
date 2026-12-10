//! FEM Studio's document model, parametric geometry, studies and event bus.
//!
//! This crate holds the state every workspace of the studio shares and knows
//! nothing about the UI: the app locks one [`Document`] behind a
//! [`SharedDocument`] and the workspaces read and write it, publishing
//! [`Event`]s on the [`EventBus`] when something changes.

pub mod document;
pub mod event;
pub mod geometry;
pub mod modules;
pub mod study;

pub use document::{Document, SharedDocument, read_document, shared_document, write_document};
pub use event::{Event, EventBus};
pub use geometry::{Face, Mesh, PlateParams, PlateWithHole, Vec3};
pub use modules::{ModuleId, ModuleStatus};
pub use study::{Study, StudyResult};
