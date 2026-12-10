//! A small software 3D viewport on top of `egui::Painter`.
//!
//! The crate is deliberately renderer-agnostic: [`OrbitCamera`] turns world
//! points into screen positions and depths, [`pick`] answers "what is under the
//! pointer", and [`draw`] paints grids, axes, edges and shaded faces. The app
//! owns the interaction (drag, pan, zoom); this crate owns the maths.

pub mod camera;
pub mod draw;
pub mod pick;

pub use camera::{OrbitCamera, ProjectedPoint, Projection};
pub use pick::{depth_sorted_faces, pick_face, pick_vertex, point_in_polygon};
