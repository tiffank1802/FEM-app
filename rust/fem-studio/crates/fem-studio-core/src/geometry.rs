//! Parametric geometry and the display mesh derived from it.
//!
//! The skeleton ships one parametric part, a rectangular plate with a central
//! circular hole. The parameters are the editable source of truth; the
//! vertices, faces and edges are regenerated from them and consumed by every
//! workspace (3D viewport, sheet views and render preview).

use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;
use std::ops::{Add, Mul, Neg, Sub};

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

/// The editable parameters of the plate-with-hole part, in millimetres.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PlateParams {
    pub width: f32,
    pub height: f32,
    pub thickness: f32,
    pub hole_radius: f32,
    /// Vertices around the hole and the outer boundary.
    pub radial_segments: usize,
    /// Rings between the hole and the outer boundary.
    pub ring_segments: usize,
}

impl Default for PlateParams {
    fn default() -> Self {
        Self {
            width: 200.0,
            height: 100.0,
            thickness: 5.0,
            hole_radius: 20.0,
            radial_segments: 32,
            ring_segments: 4,
        }
    }
}

impl PlateParams {
    /// The parameters with every value brought into the range the mesh
    /// generator can handle. Callers keep editing their own values; the
    /// geometry stores the sanitised copy it was built from.
    pub fn sanitized(&self) -> Self {
        let width = if self.width.is_finite() {
            self.width.clamp(10.0, 10_000.0)
        } else {
            200.0
        };
        let height = if self.height.is_finite() {
            self.height.clamp(10.0, 10_000.0)
        } else {
            100.0
        };
        let thickness = if self.thickness.is_finite() {
            self.thickness.clamp(0.1, 1_000.0)
        } else {
            5.0
        };
        let limit = width.min(height) * 0.45;
        let hole_radius = if self.hole_radius.is_finite() {
            self.hole_radius.clamp(0.5, limit)
        } else {
            20.0
        };
        Self {
            width,
            height,
            thickness,
            hole_radius,
            radial_segments: self.radial_segments.clamp(3, 256),
            ring_segments: self.ring_segments.clamp(1, 64),
        }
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

/// A rectangular plate with a central circular hole.
#[derive(Clone, Debug, PartialEq)]
pub struct PlateWithHole {
    pub params: PlateParams,
    pub mesh: Mesh,
}

impl Default for PlateWithHole {
    fn default() -> Self {
        Self::new(PlateParams::default())
    }
}

impl PlateWithHole {
    pub fn new(params: PlateParams) -> Self {
        let params = params.sanitized();
        let mesh = build_plate_mesh(&params);
        Self { params, mesh }
    }

    /// Rebuilds the mesh from new parameters.
    pub fn set_params(&mut self, params: PlateParams) {
        *self = Self::new(params);
    }

    /// The overall size as `(width, height, thickness)`.
    pub fn dimensions(&self) -> (f32, f32, f32) {
        (self.params.width, self.params.height, self.params.thickness)
    }

    pub fn hole_diameter(&self) -> f32 {
        self.params.hole_radius * 2.0
    }
}

/// The distance from the centre to the rectangle boundary along `(cos, sin)`.
fn rectangle_radius(half_width: f32, half_height: f32, cos: f32, sin: f32) -> f32 {
    let by_x = if cos.abs() > 1e-6 {
        half_width / cos.abs()
    } else {
        f32::INFINITY
    };
    let by_y = if sin.abs() > 1e-6 {
        half_height / sin.abs()
    } else {
        f32::INFINITY
    };
    by_x.min(by_y)
}

/// Newell's method: a stable normal for a polygon that need not be planar.
fn polygon_normal(points: &[Vec3]) -> Vec3 {
    let mut normal = Vec3::ZERO;
    for (index, current) in points.iter().enumerate() {
        let next = points[(index + 1) % points.len()];
        normal.x += (current.y - next.y) * (current.z + next.z);
        normal.y += (current.z - next.z) * (current.x + next.x);
        normal.z += (current.x - next.x) * (current.y + next.y);
    }
    normal.normalized()
}

fn build_plate_mesh(params: &PlateParams) -> Mesh {
    let segments = params.radial_segments;
    let rings = params.ring_segments;
    let half_width = params.width * 0.5;
    let half_height = params.height * 0.5;
    let half_thickness = params.thickness * 0.5;

    let mut vertices = Vec::with_capacity(2 * (rings + 1) * segments);
    // Front (z = +t/2) first, then back (z = -t/2); each is a ring-major grid.
    for z in [half_thickness, -half_thickness] {
        for ring in 0..=rings {
            let t = ring as f32 / rings as f32;
            for segment in 0..segments {
                let angle = std::f32::consts::TAU * segment as f32 / segments as f32;
                let (sin, cos) = angle.sin_cos();
                let outer = rectangle_radius(half_width, half_height, cos, sin);
                let radius = params.hole_radius + t * (outer - params.hole_radius);
                vertices.push(Vec3::new(radius * cos, radius * sin, z));
            }
        }
    }

    let ring_vertices = (rings + 1) * segments;
    let front = |ring: usize, segment: usize| ring * segments + segment % segments;
    let back = |ring: usize, segment: usize| ring_vertices + ring * segments + segment % segments;

    let mut indices: Vec<Vec<usize>> = Vec::new();
    for ring in 0..rings {
        for segment in 0..segments {
            // Front cap, counter-clockwise seen from +Z.
            indices.push(vec![
                front(ring, segment),
                front(ring + 1, segment),
                front(ring + 1, segment + 1),
                front(ring, segment + 1),
            ]);
            // Back cap, reversed so its normal points to -Z.
            indices.push(vec![
                back(ring, segment),
                back(ring, segment + 1),
                back(ring + 1, segment + 1),
                back(ring + 1, segment),
            ]);
        }
    }
    for segment in 0..segments {
        // Hole wall.
        indices.push(vec![
            front(0, segment),
            front(0, segment + 1),
            back(0, segment + 1),
            back(0, segment),
        ]);
        // Outer wall.
        indices.push(vec![
            front(rings, segment + 1),
            front(rings, segment),
            back(rings, segment),
            back(rings, segment + 1),
        ]);
    }

    let mut edge_set: BTreeSet<[usize; 2]> = BTreeSet::new();
    for face in &indices {
        for index in 0..face.len() {
            let a = face[index];
            let b = face[(index + 1) % face.len()];
            edge_set.insert(if a < b { [a, b] } else { [b, a] });
        }
    }

    let faces = indices
        .into_iter()
        .map(|indices| {
            let points: Vec<Vec3> = indices.iter().map(|&index| vertices[index]).collect();
            Face {
                normal: polygon_normal(&points),
                indices,
            }
        })
        .collect();

    Mesh {
        vertices,
        faces,
        edges: edge_set.into_iter().collect(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
    fn default_plate_has_the_expected_topology() {
        let plate = PlateWithHole::default();
        let params = &plate.params;
        let segments = params.radial_segments;
        let rings = params.ring_segments;

        assert_eq!(plate.mesh.vertices.len(), 2 * (rings + 1) * segments);
        assert_eq!(
            plate.mesh.faces.len(),
            2 * rings * segments + 2 * segments,
            "front and back caps plus the hole and outer walls"
        );
        assert!(!plate.mesh.edges.is_empty());
        assert!(plate.mesh.faces.iter().all(|face| face.indices.len() == 4));
        for face in &plate.mesh.faces {
            assert!(
                face.indices
                    .iter()
                    .all(|&index| index < plate.mesh.vertices.len())
            );
            assert!((face.normal.length() - 1.0).abs() < 1e-4);
        }
    }

    #[test]
    fn plate_bounds_match_its_dimensions() {
        let plate = PlateWithHole::new(PlateParams {
            width: 120.0,
            height: 80.0,
            thickness: 6.0,
            hole_radius: 10.0,
            ..PlateParams::default()
        });
        let (min, max) = plate.mesh.bounds().expect("non-empty mesh");
        assert!((min.x + 60.0).abs() < 1e-4);
        assert!((max.x - 60.0).abs() < 1e-4);
        assert!((min.y + 40.0).abs() < 1e-4);
        assert!((max.y - 40.0).abs() < 1e-4);
        assert!((min.z + 3.0).abs() < 1e-4);
        assert!((max.z - 3.0).abs() < 1e-4);
        assert_eq!(plate.dimensions(), (120.0, 80.0, 6.0));
        assert_eq!(plate.hole_diameter(), 20.0);
    }

    #[test]
    fn hole_ring_vertices_sit_on_the_hole_radius() {
        let plate = PlateWithHole::default();
        let segments = plate.params.radial_segments;
        for &vertex in &plate.mesh.vertices[..segments] {
            let radius = (vertex.x * vertex.x + vertex.y * vertex.y).sqrt();
            assert!(
                (radius - plate.params.hole_radius).abs() < 1e-3,
                "vertex {vertex:?} is {radius} from the centre"
            );
        }
    }

    #[test]
    fn parameters_are_sanitised() {
        let plate = PlateWithHole::new(PlateParams {
            width: -5.0,
            height: 0.0,
            thickness: f32::NAN,
            hole_radius: 10_000.0,
            radial_segments: 0,
            ring_segments: 0,
        });
        assert_eq!(plate.params.width, 10.0);
        assert_eq!(plate.params.height, 10.0);
        assert_eq!(plate.params.thickness, 5.0);
        assert!(plate.params.hole_radius <= 10.0 * 0.45);
        assert_eq!(plate.params.radial_segments, 3);
        assert_eq!(plate.params.ring_segments, 1);
        assert!(plate.mesh.vertices.iter().all(|vertex| vertex.is_finite()));
    }

    #[test]
    fn mesh_face_centers_are_inside_the_bounds() {
        let plate = PlateWithHole::default();
        let (min, max) = plate.mesh.bounds().unwrap();
        for face in 0..plate.mesh.faces.len() {
            let center = plate.mesh.face_center(face).unwrap();
            assert!((min.x..=max.x).contains(&center.x));
            assert!((min.y..=max.y).contains(&center.y));
            assert!((min.z..=max.z).contains(&center.z));
        }
    }
}
