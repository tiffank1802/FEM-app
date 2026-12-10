//! Geometry primitives and the display mesh rebuilt from the feature tree.
//!
//! [`Vec3`], [`Face`] and [`Mesh`] are the plain mesh types every workspace
//! consumes. [`Geometry`] adds one [`FaceTag`] per face so the studio knows
//! which feature produced it, and derives the invariants the drawing views and
//! tests use (dimensions, volume, faces of a feature).

use crate::csg::Polygon;
use crate::model::FeatureId;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap};
use std::ops::{Add, Mul, Neg, Sub};

/// Vertices closer than this are welded into one (millimetres).
const WELD_DISTANCE: f32 = 1e-4;

/// A point or direction in millimetres.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Vec3 {
    pub x: f32,
    pub y: f32,
    pub z: f32,
}

impl Vec3 {
    pub const ZERO: Self = Self::new(0.0, 0.0, 0.0);

    pub const fn new(x: f32, y: f32, z: f32) -> Self {
        Self { x, y, z }
    }

    pub fn dot(self, other: Self) -> f32 {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    pub fn cross(self, other: Self) -> Self {
        Self::new(
            self.y * other.z - self.z * other.y,
            self.z * other.x - self.x * other.z,
            self.x * other.y - self.y * other.x,
        )
    }

    pub fn length(self) -> f32 {
        self.dot(self).sqrt()
    }

    /// The unit vector in this direction; zero for a zero-length vector.
    pub fn normalized(self) -> Self {
        let length = self.length();
        if length > f32::EPSILON {
            self * (1.0 / length)
        } else {
            Self::ZERO
        }
    }

    pub fn distance(self, other: Self) -> f32 {
        (self - other).length()
    }

    pub fn lerp(self, other: Self, t: f32) -> Self {
        self + (other - self) * t
    }

    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }

    pub fn to_array(self) -> [f32; 3] {
        [self.x, self.y, self.z]
    }
}

impl Add for Vec3 {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::new(self.x + rhs.x, self.y + rhs.y, self.z + rhs.z)
    }
}

impl Sub for Vec3 {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.x - rhs.x, self.y - rhs.y, self.z - rhs.z)
    }
}

impl Mul<f32> for Vec3 {
    type Output = Self;
    fn mul(self, rhs: f32) -> Self {
        Self::new(self.x * rhs, self.y * rhs, self.z * rhs)
    }
}

impl Neg for Vec3 {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.x, -self.y, -self.z)
    }
}

/// Which part of a feature a face belongs to.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FaceRole {
    /// Top or bottom cap of an extruded profile.
    Cap,
    /// Side wall of an extruded profile.
    Wall,
    /// Wall of a drilled hole.
    HoleWall,
    /// Surface left by a boolean cut.
    Cut,
}

/// The feature and role that produced one face of a [`Geometry`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct FaceTag {
    pub feature: FeatureId,
    pub role: FaceRole,
}

impl FaceTag {
    pub fn new(feature: FeatureId, role: FaceRole) -> Self {
        Self { feature, role }
    }
}

/// One polygon of the display mesh, with an outward normal.
#[derive(Clone, Debug, PartialEq)]
pub struct Face {
    pub indices: Vec<usize>,
    pub normal: Vec3,
}

/// A polygonal display mesh.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Mesh {
    pub vertices: Vec<Vec3>,
    pub faces: Vec<Face>,
    /// Unique edges of the faces, for wireframe drawing.
    pub edges: Vec<[usize; 2]>,
}

impl Mesh {
    /// The axis-aligned bounds of the vertices, `None` for an empty mesh.
    pub fn bounds(&self) -> Option<(Vec3, Vec3)> {
        let mut vertices = self.vertices.iter();
        let first = *vertices.next()?;
        let mut min = first;
        let mut max = first;
        for vertex in vertices {
            min.x = min.x.min(vertex.x);
            min.y = min.y.min(vertex.y);
            min.z = min.z.min(vertex.z);
            max.x = max.x.max(vertex.x);
            max.y = max.y.max(vertex.y);
            max.z = max.z.max(vertex.z);
        }
        Some((min, max))
    }

    /// The average of a face's vertices.
    pub fn face_center(&self, face: usize) -> Option<Vec3> {
        let indices = &self.faces.get(face)?.indices;
        if indices.is_empty() {
            return None;
        }
        let sum = indices
            .iter()
            .filter_map(|&index| self.vertices.get(index))
            .fold(Vec3::ZERO, |sum, vertex| sum + *vertex);
        Some(sum * (1.0 / indices.len() as f32))
    }

    pub fn is_empty(&self) -> bool {
        self.vertices.is_empty() || self.faces.is_empty()
    }
}

/// The display mesh rebuilt from the feature tree, with one tag per face.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Geometry {
    pub mesh: Mesh,
    /// Parallel to [`Mesh::faces`]: `face_tags[i]` produced `mesh.faces[i]`.
    pub face_tags: Vec<FaceTag>,
}

impl Geometry {
    /// Welds a CSG polygon soup into a renderable mesh and tags every face.
    pub(crate) fn from_polygons(polygons: Vec<Polygon>) -> Self {
        let mut vertices: Vec<Vec3> = Vec::new();
        let mut welded: HashMap<(i64, i64, i64), usize> = HashMap::new();
        let mut faces: Vec<Face> = Vec::new();
        let mut face_tags: Vec<FaceTag> = Vec::new();

        for polygon in polygons {
            let mut indices: Vec<usize> = Vec::with_capacity(polygon.vertices.len());
            for vertex in &polygon.vertices {
                let vertex = vertex.to_vec3();
                let key = (
                    (vertex.x / WELD_DISTANCE).round() as i64,
                    (vertex.y / WELD_DISTANCE).round() as i64,
                    (vertex.z / WELD_DISTANCE).round() as i64,
                );
                let index = *welded.entry(key).or_insert_with(|| {
                    vertices.push(vertex);
                    vertices.len() - 1
                });
                if indices.last() != Some(&index) {
                    indices.push(index);
                }
            }
            if indices.len() > 1 && indices.first() == indices.last() {
                indices.pop();
            }
            if indices.len() < 3 {
                continue;
            }
            let normal = polygon.plane.normal;
            faces.push(Face {
                indices,
                normal: Vec3::new(normal.x as f32, normal.y as f32, normal.z as f32),
            });
            face_tags.push(polygon.tag);
        }

        let edges = visible_edges(&faces, &face_tags);
        Self {
            mesh: Mesh {
                vertices,
                faces,
                edges,
            },
            face_tags,
        }
    }

    pub fn is_empty(&self) -> bool {
        self.mesh.is_empty()
    }

    /// Overall size as `(x, y, z)`, zero for an empty geometry.
    pub fn dimensions(&self) -> (f32, f32, f32) {
        match self.mesh.bounds() {
            Some((min, max)) => (max.x - min.x, max.y - min.y, max.z - min.z),
            None => (0.0, 0.0, 0.0),
        }
    }

    pub fn face_tag(&self, face: usize) -> Option<&FaceTag> {
        self.face_tags.get(face)
    }

    /// Indices of the faces a feature produced.
    pub fn faces_of(&self, feature: FeatureId) -> impl Iterator<Item = usize> + '_ {
        self.face_tags
            .iter()
            .enumerate()
            .filter(move |(_, tag)| tag.feature == feature)
            .map(|(index, _)| index)
    }

    pub fn face_count_of(&self, feature: FeatureId) -> usize {
        self.faces_of(feature).count()
    }

    /// Signed volume of the closed mesh; positive when the normals point
    /// outwards, which is the invariant the feature tree maintains.
    pub fn volume(&self) -> f32 {
        let mut volume = 0.0f64;
        for face in &self.mesh.faces {
            let Some(&origin) = face.indices.first() else {
                continue;
            };
            let origin = self.mesh.vertices[origin];
            for pair in face.indices[1..].windows(2) {
                let a = self.mesh.vertices[pair[0]];
                let b = self.mesh.vertices[pair[1]];
                volume += (origin.x as f64)
                    * ((a.y as f64) * (b.z as f64) - (a.z as f64) * (b.y as f64))
                    + (origin.y as f64)
                        * ((a.z as f64) * (b.x as f64) - (a.x as f64) * (b.z as f64))
                    + (origin.z as f64)
                        * ((a.x as f64) * (b.y as f64) - (a.y as f64) * (b.x as f64));
            }
        }
        (volume / 6.0) as f32
    }
}

/// Edges worth drawing: boundaries, non-manifold edges and edges between faces
/// that are neither coplanar nor produced by the same feature. Edges internal
/// to the CSG splitting of one flat cap are hidden.
fn visible_edges(faces: &[Face], face_tags: &[FaceTag]) -> Vec<[usize; 2]> {
    let mut adjacency: BTreeMap<[usize; 2], Vec<usize>> = BTreeMap::new();
    for (index, face) in faces.iter().enumerate() {
        for edge in 0..face.indices.len() {
            let a = face.indices[edge];
            let b = face.indices[(edge + 1) % face.indices.len()];
            if a == b {
                continue;
            }
            adjacency
                .entry(if a < b { [a, b] } else { [b, a] })
                .or_default()
                .push(index);
        }
    }
    adjacency
        .into_iter()
        .filter(|(_, adjacent)| match adjacent.as_slice() {
            [first, second] => {
                !coplanar(&faces[*first], &faces[*second])
                    || face_tags[*first] != face_tags[*second]
            }
            _ => true,
        })
        .map(|(edge, _)| edge)
        .collect()
}

fn coplanar(a: &Face, b: &Face) -> bool {
    a.normal.dot(b.normal) > 0.9999
}

#[cfg(test)]
mod tests {
    use super::*;

    fn quad_mesh() -> Mesh {
        Mesh {
            vertices: vec![
                Vec3::new(-10.0, -5.0, 0.0),
                Vec3::new(10.0, -5.0, 0.0),
                Vec3::new(10.0, 5.0, 0.0),
                Vec3::new(-10.0, 5.0, 0.0),
            ],
            faces: vec![Face {
                indices: vec![0, 1, 2, 3],
                normal: Vec3::new(0.0, 0.0, 1.0),
            }],
            edges: vec![[0, 1], [1, 2], [2, 3], [3, 0]],
        }
    }

    #[test]
    fn vec3_arithmetic_and_normalisation() {
        let a = Vec3::new(1.0, 2.0, 3.0);
        let b = Vec3::new(4.0, 5.0, 6.0);
        assert_eq!(a + b, Vec3::new(5.0, 7.0, 9.0));
        assert_eq!(b - a, Vec3::new(3.0, 3.0, 3.0));
        assert_eq!(a.cross(b), Vec3::new(-3.0, 6.0, -3.0));
        assert!((a.normalized().length() - 1.0).abs() < 1e-5);
        assert_eq!(Vec3::ZERO.normalized(), Vec3::ZERO);
    }

    #[test]
    fn mesh_bounds_and_face_centers() {
        let mesh = quad_mesh();
        let (min, max) = mesh.bounds().unwrap();
        assert_eq!(min, Vec3::new(-10.0, -5.0, 0.0));
        assert_eq!(max, Vec3::new(10.0, 5.0, 0.0));
        assert_eq!(mesh.face_center(0), Some(Vec3::ZERO));
        assert_eq!(mesh.face_center(1), None);
        assert!(Mesh::default().bounds().is_none());
        assert!(Mesh::default().is_empty());
    }

    #[test]
    fn dimensions_come_from_the_bounds() {
        let geometry = Geometry {
            mesh: quad_mesh(),
            face_tags: vec![FaceTag::new(1, FaceRole::Cap)],
        };
        assert_eq!(geometry.dimensions(), (20.0, 10.0, 0.0));
        assert_eq!(Geometry::default().dimensions(), (0.0, 0.0, 0.0));
        assert_eq!(geometry.face_count_of(1), 1);
        assert_eq!(geometry.face_count_of(2), 0);
        assert_eq!(geometry.faces_of(1).collect::<Vec<_>>(), [0]);
        assert_eq!(geometry.face_tag(0), Some(&FaceTag::new(1, FaceRole::Cap)));
        assert_eq!(geometry.face_tag(1), None);
    }
}
