//! The parametric feature tree, its evaluator and its undo history.
//!
//! A [`Model`] is an ordered list of [`Feature`]s. [`Model::rebuild`] walks the
//! list and produces a [`Geometry`]: sketches define a profile, extrudes turn
//! it into a solid, holes and boolean cuts subtract from it and transforms
//! move it. The same list feeds the feature-tree UI and the [`History`] that
//! implements undo/redo.

use crate::csg::{self, Polygon, V3};
use crate::geometry::{FaceRole, FaceTag, Geometry, Vec3};
use std::fmt;

/// Stable identifier of a feature inside a [`Model`].
pub type FeatureId = u64;

/// Number of segments of the polygonal approximation of circles.
pub const CIRCLE_SEGMENTS: usize = 32;

/// How far the hole tool extends past the solid on each side, so the
/// subtraction never leaves coplanar caps (millimetres).
const HOLE_OVERSHOOT: f64 = 1.0;

/// The kind of a feature: what it does to the model when rebuilt.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FeatureKind {
    SketchRectangle,
    SketchCircle,
    Extrude,
    Hole,
    BooleanCut,
    Transform,
}

impl FeatureKind {
    pub const ALL: [Self; 6] = [
        Self::SketchRectangle,
        Self::SketchCircle,
        Self::Extrude,
        Self::Hole,
        Self::BooleanCut,
        Self::Transform,
    ];

    /// Full name, used in panels and tooltips.
    pub fn label(self) -> &'static str {
        match self {
            Self::SketchRectangle => "Rectangle sketch",
            Self::SketchCircle => "Circle sketch",
            Self::Extrude => "Extrude",
            Self::Hole => "Hole",
            Self::BooleanCut => "Boolean cut",
            Self::Transform => "Transform",
        }
    }

    /// Short name, used to name new features.
    pub fn short_label(self) -> &'static str {
        match self {
            Self::SketchRectangle => "Rectangle",
            Self::SketchCircle => "Circle",
            Self::Extrude => "Extrude",
            Self::Hole => "Hole",
            Self::BooleanCut => "Cut",
            Self::Transform => "Transform",
        }
    }

    /// A glyph for the feature tree.
    pub fn icon(self) -> &'static str {
        match self {
            Self::SketchRectangle => "▭",
            Self::SketchCircle => "◯",
            Self::Extrude => "⬒",
            Self::Hole => "◎",
            Self::BooleanCut => "⊖",
            Self::Transform => "✥",
        }
    }
}

/// Parameters of a rectangular sketch.
#[derive(Clone, Debug, PartialEq)]
pub struct SketchRectangleParameters {
    pub width: f32,
    pub height: f32,
}

/// Parameters of a circular sketch.
#[derive(Clone, Debug, PartialEq)]
pub struct SketchCircleParameters {
    pub radius: f32,
}

/// Parameters of an extrusion: the depth applied to the current sketch.
#[derive(Clone, Debug, PartialEq)]
pub struct ExtrudeParameters {
    pub distance: f32,
}

/// Parameters of a drilled hole, positioned in the sketch plane.
#[derive(Clone, Debug, PartialEq)]
pub struct HoleParameters {
    pub diameter: f32,
    pub x: f32,
    pub y: f32,
}

/// Parameters of a rigid transform of the current solid.
#[derive(Clone, Debug, PartialEq)]
pub struct TransformParameters {
    pub translate: Vec3,
    /// Euler angles in degrees, applied X then Y then Z.
    pub rotate_degrees: Vec3,
}

impl Default for TransformParameters {
    fn default() -> Self {
        Self {
            translate: Vec3::ZERO,
            rotate_degrees: Vec3::ZERO,
        }
    }
}

/// The editable parameters of a feature. The variant matches the feature's
/// [`FeatureKind`].
#[derive(Clone, Debug, PartialEq)]
pub enum Parameters {
    SketchRectangle(SketchRectangleParameters),
    SketchCircle(SketchCircleParameters),
    Extrude(ExtrudeParameters),
    Hole(HoleParameters),
    BooleanCut,
    Transform(TransformParameters),
}

impl Parameters {
    pub fn rectangle(width: f32, height: f32) -> Self {
        Self::SketchRectangle(SketchRectangleParameters { width, height })
    }

    pub fn circle(radius: f32) -> Self {
        Self::SketchCircle(SketchCircleParameters { radius })
    }

    pub fn extrude(distance: f32) -> Self {
        Self::Extrude(ExtrudeParameters { distance })
    }

    pub fn hole(diameter: f32, x: f32, y: f32) -> Self {
        Self::Hole(HoleParameters { diameter, x, y })
    }

    pub fn transform(translate: Vec3, rotate_degrees: Vec3) -> Self {
        Self::Transform(TransformParameters {
            translate,
            rotate_degrees,
        })
    }

    /// The kind this parameter set belongs to.
    pub fn kind(&self) -> FeatureKind {
        match self {
            Self::SketchRectangle(_) => FeatureKind::SketchRectangle,
            Self::SketchCircle(_) => FeatureKind::SketchCircle,
            Self::Extrude(_) => FeatureKind::Extrude,
            Self::Hole(_) => FeatureKind::Hole,
            Self::BooleanCut => FeatureKind::BooleanCut,
            Self::Transform(_) => FeatureKind::Transform,
        }
    }

    /// The parameters a freshly added feature of `kind` starts with.
    pub fn default_for(kind: FeatureKind) -> Self {
        match kind {
            FeatureKind::SketchRectangle => Self::rectangle(100.0, 60.0),
            FeatureKind::SketchCircle => Self::circle(25.0),
            FeatureKind::Extrude => Self::extrude(10.0),
            FeatureKind::Hole => Self::hole(20.0, 0.0, 0.0),
            FeatureKind::BooleanCut => Self::BooleanCut,
            FeatureKind::Transform => Self::Transform(TransformParameters::default()),
        }
    }

    /// Checks that every numeric parameter is usable by the rebuild.
    pub fn validate(&self, feature: FeatureId) -> Result<(), ModelError> {
        match self {
            Self::SketchRectangle(parameters) => {
                positive(feature, "width", parameters.width)?;
                positive(feature, "height", parameters.height)
            }
            Self::SketchCircle(parameters) => positive(feature, "radius", parameters.radius),
            Self::Extrude(parameters) => positive(feature, "distance", parameters.distance),
            Self::Hole(parameters) => {
                positive(feature, "diameter", parameters.diameter)?;
                finite(feature, "x", parameters.x)?;
                finite(feature, "y", parameters.y)
            }
            Self::BooleanCut => Ok(()),
            Self::Transform(parameters) => {
                finite_vector(feature, "translate", parameters.translate)?;
                finite_vector(feature, "rotation", parameters.rotate_degrees)
            }
        }
    }
}

fn positive(feature: FeatureId, parameter: &'static str, value: f32) -> Result<(), ModelError> {
    if value.is_finite() && value > 0.0 {
        Ok(())
    } else {
        Err(ModelError::InvalidParameter {
            feature,
            parameter,
            reason: "must be a positive number",
        })
    }
}

fn finite(feature: FeatureId, parameter: &'static str, value: f32) -> Result<(), ModelError> {
    if value.is_finite() {
        Ok(())
    } else {
        Err(ModelError::InvalidParameter {
            feature,
            parameter,
            reason: "must be a finite number",
        })
    }
}

fn finite_vector(
    feature: FeatureId,
    parameter: &'static str,
    value: Vec3,
) -> Result<(), ModelError> {
    if value.is_finite() {
        Ok(())
    } else {
        Err(ModelError::InvalidParameter {
            feature,
            parameter,
            reason: "must be a finite vector",
        })
    }
}

/// One node of the feature tree.
#[derive(Clone, Debug, PartialEq)]
pub struct Feature {
    pub id: FeatureId,
    pub name: String,
    pub kind: FeatureKind,
    pub parameters: Parameters,
    pub suppressed: bool,
}

impl Feature {
    pub fn new(id: FeatureId, kind: FeatureKind) -> Self {
        Self {
            id,
            name: format!("{} {id}", kind.short_label()),
            kind,
            parameters: Parameters::default_for(kind),
            suppressed: false,
        }
    }

    /// Replaces the parameters, keeping `kind` in sync with them.
    pub fn set_parameters(&mut self, parameters: Parameters) {
        self.kind = parameters.kind();
        self.parameters = parameters;
    }

    /// Checks the parameters belong to this feature's kind and are usable.
    pub fn validate(&self) -> Result<(), ModelError> {
        if self.kind != self.parameters.kind() {
            return Err(ModelError::KindMismatch { feature: self.id });
        }
        self.parameters.validate(self.id)
    }
}

/// Why a feature tree could not be evaluated.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ModelError {
    /// A feature's parameters do not match its kind.
    KindMismatch { feature: FeatureId },
    /// A numeric parameter is out of range or not finite.
    InvalidParameter {
        feature: FeatureId,
        parameter: &'static str,
        reason: &'static str,
    },
    /// An extrude with no sketch before it.
    NoSketch { feature: FeatureId },
    /// A hole, cut or transform with no solid to work on.
    NoBody { feature: FeatureId },
    /// A boolean cut with fewer than two solids.
    NotEnoughBodies { feature: FeatureId },
    /// The tree evaluated to nothing at all.
    EmptyResult,
}

impl ModelError {
    /// The feature the error points at, when it is feature-specific.
    pub fn feature(&self) -> Option<FeatureId> {
        match self {
            Self::KindMismatch { feature }
            | Self::InvalidParameter { feature, .. }
            | Self::NoSketch { feature }
            | Self::NoBody { feature }
            | Self::NotEnoughBodies { feature } => Some(*feature),
            Self::EmptyResult => None,
        }
    }
}

impl fmt::Display for ModelError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::KindMismatch { feature } => {
                write!(
                    formatter,
                    "feature #{feature}: parameters do not match its kind"
                )
            }
            Self::InvalidParameter {
                feature,
                parameter,
                reason,
            } => write!(formatter, "feature #{feature}: {parameter} {reason}"),
            Self::NoSketch { feature } => {
                write!(
                    formatter,
                    "feature #{feature}: extrude needs a sketch before it"
                )
            }
            Self::NoBody { feature } => {
                write!(formatter, "feature #{feature}: there is no solid to modify")
            }
            Self::NotEnoughBodies { feature } => {
                write!(
                    formatter,
                    "feature #{feature}: boolean cut needs two solids"
                )
            }
            Self::EmptyResult => write!(formatter, "the feature list produces no geometry"),
        }
    }
}

impl std::error::Error for ModelError {}

/// An ordered, evaluated list of features.
#[derive(Clone, Debug, PartialEq)]
pub struct Model {
    features: Vec<Feature>,
    next_id: FeatureId,
}

impl Default for Model {
    /// The part the studio opens with: a 200 x 100 x 5 plate with a Ø 40 hole.
    fn default() -> Self {
        Self::plate_with_hole()
    }
}

impl Model {
    /// An empty feature tree.
    pub fn new() -> Self {
        Self {
            features: Vec::new(),
            next_id: 1,
        }
    }

    pub fn plate_with_hole() -> Self {
        let mut model = Self::new();
        model.add_with(Parameters::rectangle(200.0, 100.0));
        model.add_with(Parameters::extrude(5.0));
        model.add_with(Parameters::hole(40.0, 0.0, 0.0));
        model
    }

    pub fn features(&self) -> &[Feature] {
        &self.features
    }

    pub fn len(&self) -> usize {
        self.features.len()
    }

    pub fn is_empty(&self) -> bool {
        self.features.is_empty()
    }

    pub fn feature(&self, id: FeatureId) -> Option<&Feature> {
        self.features.iter().find(|feature| feature.id == id)
    }

    pub fn feature_mut(&mut self, id: FeatureId) -> Option<&mut Feature> {
        self.features.iter_mut().find(|feature| feature.id == id)
    }

    pub fn index_of(&self, id: FeatureId) -> Option<usize> {
        self.features.iter().position(|feature| feature.id == id)
    }

    /// Appends a feature with the default parameters of `kind`.
    pub fn add(&mut self, kind: FeatureKind) -> FeatureId {
        self.add_with(Parameters::default_for(kind))
    }

    /// Appends a feature with explicit parameters.
    pub fn add_with(&mut self, parameters: Parameters) -> FeatureId {
        let id = self.next_id;
        self.next_id += 1;
        let mut feature = Feature::new(id, parameters.kind());
        feature.set_parameters(parameters);
        self.features.push(feature);
        id
    }

    pub fn remove(&mut self, id: FeatureId) -> Option<Feature> {
        let index = self.index_of(id)?;
        Some(self.features.remove(index))
    }

    /// Moves a feature `delta` places in the tree, keeping it in range.
    pub fn move_by(&mut self, id: FeatureId, delta: isize) -> bool {
        let Some(index) = self.index_of(id) else {
            return false;
        };
        let target = index as isize + delta;
        if target < 0 || target as usize >= self.features.len() {
            return false;
        }
        let feature = self.features.remove(index);
        self.features.insert(target as usize, feature);
        true
    }

    pub fn set_suppressed(&mut self, id: FeatureId, suppressed: bool) -> bool {
        match self.feature_mut(id) {
            Some(feature) => {
                feature.suppressed = suppressed;
                true
            }
            None => false,
        }
    }

    /// The diameter of the first active hole, for the drawing views.
    pub fn hole_diameter(&self) -> Option<f32> {
        self.features
            .iter()
            .filter(|feature| !feature.suppressed)
            .find_map(|feature| match feature.parameters {
                Parameters::Hole(HoleParameters { diameter, .. }) => Some(diameter),
                _ => None,
            })
    }

    /// Evaluates the tree into a display geometry.
    ///
    /// Sketches set the current profile, extrudes push a solid built from it,
    /// holes and boolean cuts subtract, transforms move the current solid. All
    /// solids left at the end are unioned. A suppressed feature is skipped; an
    /// invalid one is reported with the feature that caused it.
    pub fn rebuild(&self) -> Result<Geometry, ModelError> {
        let mut profile: Option<Profile> = None;
        let mut bodies: Vec<Vec<Polygon>> = Vec::new();
        let mut active = 0usize;

        for feature in &self.features {
            if feature.suppressed {
                continue;
            }
            feature.validate()?;
            active += 1;
            match &feature.parameters {
                Parameters::SketchRectangle(parameters) => {
                    profile = Some(Profile::Rectangle {
                        width: parameters.width,
                        height: parameters.height,
                    });
                }
                Parameters::SketchCircle(parameters) => {
                    profile = Some(Profile::Circle {
                        radius: parameters.radius,
                        segments: CIRCLE_SEGMENTS,
                    });
                }
                Parameters::Extrude(parameters) => {
                    let profile = profile.ok_or(ModelError::NoSketch {
                        feature: feature.id,
                    })?;
                    bodies.push(profile.extrude(
                        parameters.distance,
                        FaceTag::new(feature.id, FaceRole::Cap),
                        FaceTag::new(feature.id, FaceRole::Wall),
                    ));
                }
                Parameters::Hole(parameters) => {
                    let body = bodies.last_mut().ok_or(ModelError::NoBody {
                        feature: feature.id,
                    })?;
                    let (min, max) = csg::bounds(body).ok_or(ModelError::EmptyResult)?;
                    let center = V3::new(
                        parameters.x as f64,
                        parameters.y as f64,
                        (min.z + max.z) * 0.5,
                    );
                    let height = (max.z - min.z) + 2.0 * HOLE_OVERSHOOT;
                    let tag = FaceTag::new(feature.id, FaceRole::HoleWall);
                    let tool = csg::cylinder_polygons(
                        parameters.diameter as f64 * 0.5,
                        height,
                        center,
                        CIRCLE_SEGMENTS,
                        tag,
                        tag,
                    );
                    *body = csg::subtract(std::mem::take(body), tool);
                }
                Parameters::BooleanCut => {
                    if bodies.len() < 2 {
                        return Err(ModelError::NotEnoughBodies {
                            feature: feature.id,
                        });
                    }
                    let mut tool = bodies.pop().expect("checked above");
                    let target = bodies.pop().expect("checked above");
                    for polygon in &mut tool {
                        polygon.tag = FaceTag::new(feature.id, FaceRole::Cut);
                    }
                    bodies.push(csg::subtract(target, tool));
                }
                Parameters::Transform(parameters) => {
                    let body = bodies.last_mut().ok_or(ModelError::NoBody {
                        feature: feature.id,
                    })?;
                    let transform = Transform::from(parameters);
                    for polygon in body.iter_mut() {
                        polygon.map_vertices(|vertex| transform.point(vertex));
                    }
                }
            }
        }

        let polygons = bodies.into_iter().reduce(csg::union).unwrap_or_default();
        let geometry = Geometry::from_polygons(polygons);
        if active > 0 && geometry.is_empty() {
            return Err(ModelError::EmptyResult);
        }
        Ok(geometry)
    }
}

/// The 2D profile the next extrude turns into a solid.
#[derive(Clone, Copy, Debug)]
enum Profile {
    Rectangle { width: f32, height: f32 },
    Circle { radius: f32, segments: usize },
}

impl Profile {
    fn extrude(self, distance: f32, cap: FaceTag, wall: FaceTag) -> Vec<Polygon> {
        let distance = distance as f64;
        match self {
            Self::Rectangle { width, height } => csg::box_polygons(
                width as f64,
                height as f64,
                distance,
                V3::new(0.0, 0.0, 0.0),
                cap,
                wall,
            ),
            Self::Circle { radius, segments } => csg::cylinder_polygons(
                radius as f64,
                distance,
                V3::new(0.0, 0.0, 0.0),
                segments,
                cap,
                wall,
            ),
        }
    }
}

/// A translation plus Euler rotation, in double precision for the CSG kernel.
#[derive(Clone, Copy, Debug)]
struct Transform {
    translation: V3,
    rotation_degrees: V3,
}

impl From<&TransformParameters> for Transform {
    fn from(parameters: &TransformParameters) -> Self {
        Self {
            translation: V3::from(parameters.translate),
            rotation_degrees: V3::from(parameters.rotate_degrees),
        }
    }
}

impl Transform {
    fn point(self, point: V3) -> V3 {
        let (sin_x, cos_x) = self.rotation_degrees.x.to_radians().sin_cos();
        let (sin_y, cos_y) = self.rotation_degrees.y.to_radians().sin_cos();
        let (sin_z, cos_z) = self.rotation_degrees.z.to_radians().sin_cos();

        let (y, z) = (
            point.y * cos_x - point.z * sin_x,
            point.y * sin_x + point.z * cos_x,
        );
        let point = V3::new(point.x, y, z);
        let (x, z) = (
            point.x * cos_y + point.z * sin_y,
            -point.x * sin_y + point.z * cos_y,
        );
        let point = V3::new(x, point.y, z);
        let (x, y) = (
            point.x * cos_z - point.y * sin_z,
            point.x * sin_z + point.y * cos_z,
        );
        V3::new(x, y, point.z) + self.translation
    }
}

/// Snapshot undo/redo for the feature tree.
///
/// Every edit records the model as it was before. Consecutive edits sharing a
/// coalescing key (one drag on one parameter) keep only the first snapshot, so
/// dragging a dimension is a single undo step.
#[derive(Clone, Debug)]
pub struct History {
    undo: Vec<Model>,
    redo: Vec<Model>,
    last_key: Option<String>,
    limit: usize,
}

impl Default for History {
    fn default() -> Self {
        Self {
            undo: Vec::new(),
            redo: Vec::new(),
            last_key: None,
            limit: 128,
        }
    }
}

impl History {
    pub fn can_undo(&self) -> bool {
        !self.undo.is_empty()
    }

    pub fn can_redo(&self) -> bool {
        !self.redo.is_empty()
    }

    pub fn undo_depth(&self) -> usize {
        self.undo.len()
    }

    pub fn redo_depth(&self) -> usize {
        self.redo.len()
    }

    /// Records the state before an edit, clearing the redo branch.
    pub fn record(&mut self, before: Model, key: Option<&str>) {
        self.redo.clear();
        if key.is_some() && key == self.last_key.as_deref() {
            return;
        }
        self.last_key = key.map(str::to_owned);
        self.undo.push(before);
        if self.undo.len() > self.limit {
            self.undo.remove(0);
        }
    }

    /// Ends the current coalescing run, e.g. when a drag is released.
    pub fn break_coalescing(&mut self) {
        self.last_key = None;
    }

    pub fn undo(&mut self, current: &Model) -> Option<Model> {
        let previous = self.undo.pop()?;
        self.redo.push(current.clone());
        self.last_key = None;
        Some(previous)
    }

    pub fn redo(&mut self, current: &Model) -> Option<Model> {
        let next = self.redo.pop()?;
        self.undo.push(current.clone());
        self.last_key = None;
        Some(next)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn build(parameters: &[Parameters]) -> Model {
        let mut model = Model::new();
        for parameters in parameters {
            model.add_with(parameters.clone());
        }
        model
    }

    fn close(actual: f32, expected: f32, tolerance: f32) -> bool {
        (actual - expected).abs() <= tolerance
    }

    #[test]
    fn the_default_model_is_a_plate_with_a_hole() {
        let model = Model::default();
        let geometry = model.rebuild().expect("the default model is valid");
        let (x, y, z) = geometry.dimensions();
        assert!(close(x, 200.0, 1e-3));
        assert!(close(y, 100.0, 1e-3));
        assert!(close(z, 5.0, 1e-3));

        let hole = model.features()[2].id;
        assert!(geometry.face_count_of(hole) > 0, "the hole wall is tagged");
        assert!(
            geometry
                .face_tags
                .iter()
                .any(|tag| tag.role == FaceRole::HoleWall)
        );
        // Box minus a 32-gon prism of radius 20.
        let hole_area = 0.5 * 32.0 * 400.0 * (std::f32::consts::TAU / 32.0).sin();
        let expected = 200.0 * 100.0 * 5.0 - hole_area * 5.0;
        assert!(
            close(geometry.volume(), expected, 1.0),
            "{}",
            geometry.volume()
        );
        assert_eq!(model.hole_diameter(), Some(40.0));
    }

    #[test]
    fn a_box_is_an_extruded_rectangle() {
        let model = build(&[
            Parameters::rectangle(100.0, 60.0),
            Parameters::extrude(10.0),
        ]);
        let geometry = model.rebuild().unwrap();
        assert_eq!(geometry.mesh.faces.len(), 6);
        assert_eq!(geometry.dimensions(), (100.0, 60.0, 10.0));
        assert!(close(geometry.volume(), 60_000.0, 1e-2));
        assert!(geometry.face_tags.iter().all(|tag| tag.feature == 2));
        assert!(
            geometry.mesh.edges.len() == 12,
            "the box wireframe is 12 edges"
        );
    }

    #[test]
    fn a_cylinder_is_an_extruded_circle() {
        let model = build(&[Parameters::circle(25.0), Parameters::extrude(10.0)]);
        let geometry = model.rebuild().unwrap();
        assert_eq!(geometry.mesh.faces.len(), CIRCLE_SEGMENTS + 2);
        let (x, y, z) = geometry.dimensions();
        assert!(close(x, 50.0, 1e-3) && close(y, 50.0, 1e-3) && close(z, 10.0, 1e-3));
        let area = 0.5
            * CIRCLE_SEGMENTS as f32
            * 625.0
            * (std::f32::consts::TAU / CIRCLE_SEGMENTS as f32).sin();
        assert!(close(geometry.volume(), area * 10.0, 1.0));
    }

    #[test]
    fn suppression_removes_a_feature_from_the_result() {
        let mut model = Model::default();
        let hole = model.features()[2].id;
        let with_hole = model.rebuild().unwrap().volume();
        assert!(model.set_suppressed(hole, true));
        let without_hole = model.rebuild().unwrap().volume();
        assert!(close(without_hole, 200.0 * 100.0 * 5.0, 1.0));
        assert!(without_hole > with_hole);
        assert_eq!(model.hole_diameter(), None);
        assert!(model.set_suppressed(hole, false));
        assert!(close(model.rebuild().unwrap().volume(), with_hole, 1e-2));
    }

    #[test]
    fn parameter_edits_change_the_rebuilt_geometry() {
        let mut model = Model::default();
        let rectangle = model.features()[0].id;
        model
            .feature_mut(rectangle)
            .unwrap()
            .set_parameters(Parameters::rectangle(120.0, 80.0));
        let geometry = model.rebuild().unwrap();
        let (x, y, _) = geometry.dimensions();
        assert!(close(x, 120.0, 1e-3));
        assert!(close(y, 80.0, 1e-3));
    }

    #[test]
    fn invalid_parameters_are_reported_with_the_feature() {
        let model = build(&[Parameters::rectangle(0.0, 60.0), Parameters::extrude(10.0)]);
        let error = model.rebuild().unwrap_err();
        assert_eq!(
            error,
            ModelError::InvalidParameter {
                feature: 1,
                parameter: "width",
                reason: "must be a positive number"
            }
        );
        assert_eq!(error.feature(), Some(1));
        assert!(error.to_string().contains("width"));

        let model = build(&[
            Parameters::rectangle(f32::NAN, 60.0),
            Parameters::extrude(10.0),
        ]);
        assert!(model.rebuild().is_err());

        let model = build(&[Parameters::hole(10.0, 0.0, 0.0)]);
        assert_eq!(
            model.rebuild().unwrap_err(),
            ModelError::NoBody { feature: 1 }
        );

        let model = build(&[Parameters::extrude(10.0)]);
        assert_eq!(
            model.rebuild().unwrap_err(),
            ModelError::NoSketch { feature: 1 }
        );
    }

    #[test]
    fn kind_and_parameters_stay_in_sync() {
        let mut feature = Feature::new(7, FeatureKind::Hole);
        assert_eq!(feature.kind, FeatureKind::Hole);
        feature.set_parameters(Parameters::circle(5.0));
        assert_eq!(feature.kind, FeatureKind::SketchCircle);
        assert!(feature.validate().is_ok());

        feature.kind = FeatureKind::Extrude;
        assert_eq!(
            feature.validate(),
            Err(ModelError::KindMismatch { feature: 7 })
        );
    }

    #[test]
    fn a_boolean_cut_needs_two_solids() {
        let model = build(&[
            Parameters::rectangle(100.0, 60.0),
            Parameters::extrude(10.0),
            Parameters::BooleanCut,
        ]);
        assert_eq!(
            model.rebuild().unwrap_err(),
            ModelError::NotEnoughBodies { feature: 3 }
        );
    }

    #[test]
    fn a_boolean_cut_subtracts_the_last_solid_from_the_previous() {
        let model = build(&[
            Parameters::rectangle(100.0, 60.0),
            Parameters::extrude(10.0),
            Parameters::circle(10.0),
            Parameters::extrude(30.0),
            Parameters::BooleanCut,
        ]);
        let geometry = model.rebuild().unwrap();
        let hole_area = 0.5
            * CIRCLE_SEGMENTS as f32
            * 100.0
            * (std::f32::consts::TAU / CIRCLE_SEGMENTS as f32).sin();
        let expected = 60_000.0 - hole_area * 10.0;
        assert!(
            close(geometry.volume(), expected, 1.0),
            "{}",
            geometry.volume()
        );
        assert!(
            geometry
                .face_tags
                .iter()
                .any(|tag| tag.role == FaceRole::Cut)
        );
    }

    #[test]
    fn a_transform_moves_and_rotates_the_solid() {
        let model = build(&[
            Parameters::rectangle(100.0, 60.0),
            Parameters::extrude(10.0),
            Parameters::transform(Vec3::new(10.0, 0.0, 0.0), Vec3::ZERO),
        ]);
        let geometry = model.rebuild().unwrap();
        let (min, max) = geometry.mesh.bounds().unwrap();
        assert!(close(min.x, -40.0, 1e-3) && close(max.x, 60.0, 1e-3));

        let model = build(&[
            Parameters::rectangle(100.0, 60.0),
            Parameters::extrude(10.0),
            Parameters::transform(Vec3::ZERO, Vec3::new(0.0, 0.0, 90.0)),
        ]);
        let (x, y, _) = model.rebuild().unwrap().dimensions();
        assert!(close(x, 60.0, 1e-3) && close(y, 100.0, 1e-3));
    }

    #[test]
    fn an_empty_model_rebuilds_to_empty_geometry() {
        let geometry = Model::new().rebuild().unwrap();
        assert!(geometry.is_empty());
        assert_eq!(geometry.volume(), 0.0);
    }

    #[test]
    fn a_new_box_is_unioned_with_the_plate() {
        let mut model = Model::default();
        let plate_volume = model.rebuild().unwrap().volume();
        model.add_with(Parameters::rectangle(100.0, 60.0));
        model.add_with(Parameters::extrude(10.0));
        let geometry = model.rebuild().unwrap();
        assert!(!geometry.is_empty());
        assert!(geometry.volume() > plate_volume, "the box adds material");
    }

    #[test]
    fn the_rebuilt_mesh_is_well_formed() {
        let geometry = Model::default().rebuild().unwrap();
        assert_eq!(geometry.face_tags.len(), geometry.mesh.faces.len());
        assert!(!geometry.mesh.edges.is_empty());
        for face in &geometry.mesh.faces {
            assert!(face.indices.len() >= 3);
            assert!(
                face.indices
                    .iter()
                    .all(|&index| index < geometry.mesh.vertices.len())
            );
            assert!((face.normal.length() - 1.0).abs() < 1e-4);
        }
        assert!(
            geometry
                .mesh
                .vertices
                .iter()
                .all(|vertex| vertex.is_finite())
        );
        for [a, b] in &geometry.mesh.edges {
            assert!(*a < geometry.mesh.vertices.len() && *b < geometry.mesh.vertices.len());
        }
        assert!(geometry.volume() > 0.0);
    }

    #[test]
    fn features_can_be_added_removed_moved_and_suppressed() {
        let mut model = Model::default();
        let ids: Vec<_> = model.features().iter().map(|feature| feature.id).collect();
        assert_eq!(ids, [1, 2, 3]);

        let added = model.add(FeatureKind::Transform);
        assert_eq!(added, 4);
        assert!(model.move_by(4, -1));
        assert_eq!(model.features()[2].id, 4);
        assert!(!model.move_by(4, -10));
        assert!(model.set_suppressed(4, true));
        assert!(model.feature(4).unwrap().suppressed);
        assert!(model.remove(4).is_some());
        assert!(model.feature(4).is_none());
        assert_eq!(model.len(), 3);
    }

    #[test]
    fn history_undoes_and_redoes_edits() {
        let mut history = History::default();
        let mut model = Model::new();
        let before = model.clone();
        let rectangle = model.add(FeatureKind::SketchRectangle);
        history.record(before, None);

        let before = model.clone();
        model.add(FeatureKind::Extrude);
        history.record(before, None);
        assert_eq!(model.len(), 2);
        assert!(history.can_undo());

        model = history.undo(&model).unwrap();
        assert_eq!(model.len(), 1);
        assert_eq!(model.features()[0].id, rectangle);
        assert!(history.can_redo());

        model = history.undo(&model).unwrap();
        assert!(model.is_empty());
        assert!(!history.can_undo());
        assert!(history.undo(&model).is_none());

        model = history.redo(&model).unwrap();
        assert_eq!(model.len(), 1);
        model = history.redo(&model).unwrap();
        assert_eq!(model.len(), 2);
        assert!(!history.can_redo());
    }

    #[test]
    fn coalesced_edits_share_one_undo_step() {
        let mut history = History::default();
        let mut model = Model::default();
        let width = model.features()[0].id;

        for value in [210.0, 220.0, 230.0] {
            history.record(model.clone(), Some("width"));
            if let Some(feature) = model.feature_mut(width) {
                feature.set_parameters(Parameters::rectangle(value, 100.0));
            }
        }
        assert_eq!(history.undo_depth(), 1);

        history.break_coalescing();
        history.record(model.clone(), Some("width"));
        assert_eq!(history.undo_depth(), 2);

        let restored = history.undo(&model).unwrap();
        assert_eq!(
            restored.features()[0].parameters,
            Parameters::rectangle(230.0, 100.0)
        );
        let restored = history.undo(&restored).unwrap();
        assert_eq!(
            restored.features()[0].parameters,
            Parameters::rectangle(200.0, 100.0)
        );
    }
}
