//! FEM Studio's document model, parametric feature tree, studies and event
//! bus.
//!
//! This crate holds the state every workspace of the studio shares and knows
//! nothing about the UI: the app locks one [`Document`] behind a
//! [`SharedDocument`] and the workspaces read and write it, publishing
//! [`Event`]s on the [`EventBus`] when something changes.

mod csg;
pub mod document;
pub mod event;
pub mod geometry;
pub mod model;
pub mod modules;
pub mod study;

pub use document::{Document, SharedDocument, read_document, shared_document, write_document};
pub use event::{Event, EventBus};
pub use geometry::{Face, FaceRole, FaceTag, Geometry, Mesh, Vec3};
pub use model::{
    CIRCLE_SEGMENTS, ExtrudeParameters, Feature, FeatureId, FeatureKind, History, HoleParameters,
    Model, ModelError, Parameters, SketchCircleParameters, SketchRectangleParameters,
    TransformParameters,
};
pub use modules::{ModuleId, ModuleStatus};
pub use study::{Study, StudyResult};
