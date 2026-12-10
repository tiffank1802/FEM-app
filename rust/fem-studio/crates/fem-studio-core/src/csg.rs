//! A small BSP-based CSG kernel used by the parametric feature tree.
//!
//! The public mesh types are `f32`, but the boolean operations run in `f64`:
//! plane classification and polygon splitting are the numerically delicate
//! part of CSG, and the extra precision keeps the coplanar faces of boxes and
//! cylinders from producing slivers. Every polygon carries the [`FaceTag`] of
//! the feature that created it through every split, so the rebuilt geometry
//! still knows which feature owns each face.
//!
//! The algorithm is the classic BSP solid-boolean of csg.js (Evan Wallace,
//! MIT): a polygon is classified against a plane as front, back, coplanar or
//! spanning, spanning polygons are split, and union/subtract combine two BSP
//! trees by clipping each against the other.

use crate::geometry::FaceTag;
use std::ops::{Add, Mul, Neg, Sub};

/// Distance below which a vertex counts as lying on a plane, in millimetres.
const EPSILON: f64 = 1e-6;

/// A point in double precision, internal to the CSG kernel.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct V3 {
    pub(crate) x: f64,
    pub(crate) y: f64,
    pub(crate) z: f64,
}

impl V3 {
    pub(crate) const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    pub(crate) fn dot(self, other: Self) -> f64 {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    pub(crate) fn cross(self, other: Self) -> Self {
        Self::new(
            self.y * other.z - self.z * other.y,
            self.z * other.x - self.x * other.z,
            self.x * other.y - self.y * other.x,
        )
    }

    pub(crate) fn length(self) -> f64 {
        self.dot(self).sqrt()
    }

    /// The unit vector in this direction; zero for a zero-length vector.
    pub(crate) fn normalized(self) -> Self {
        let length = self.length();
        if length > EPSILON {
            self * (1.0 / length)
        } else {
            Self::new(0.0, 0.0, 0.0)
        }
    }

    pub(crate) fn lerp(self, other: Self, t: f64) -> Self {
        self + (other - self) * t
    }
}

impl From<crate::geometry::Vec3> for V3 {
    fn from(vector: crate::geometry::Vec3) -> Self {
        Self::new(vector.x as f64, vector.y as f64, vector.z as f64)
    }
}

impl V3 {
    pub(crate) fn to_vec3(self) -> crate::geometry::Vec3 {
        crate::geometry::Vec3::new(self.x as f32, self.y as f32, self.z as f32)
    }
}

impl Add for V3 {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::new(self.x + rhs.x, self.y + rhs.y, self.z + rhs.z)
    }
}

impl Sub for V3 {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.x - rhs.x, self.y - rhs.y, self.z - rhs.z)
    }
}

impl Mul<f64> for V3 {
    type Output = Self;
    fn mul(self, rhs: f64) -> Self {
        Self::new(self.x * rhs, self.y * rhs, self.z * rhs)
    }
}

impl Neg for V3 {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.x, -self.y, -self.z)
    }
}

/// An oriented plane `normal · x = w`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Plane {
    pub(crate) normal: V3,
    pub(crate) w: f64,
}

impl Plane {
    fn from_points(a: V3, b: V3, c: V3) -> Option<Self> {
        let normal = (b - a).cross(c - a).normalized();
        // `normalized` yields zero for a degenerate (collinear) triangle.
        if normal.length() < 0.5 {
            return None;
        }
        Some(Self {
            normal,
            w: normal.dot(a),
        })
    }

    fn flip(&mut self) {
        self.normal = -self.normal;
        self.w = -self.w;
    }
}

/// A convex polygon with the tag of the feature that created it.
#[derive(Clone, Debug)]
pub(crate) struct Polygon {
    pub(crate) vertices: Vec<V3>,
    pub(crate) plane: Plane,
    pub(crate) tag: FaceTag,
}

impl Polygon {
    /// Builds a polygon from its vertices, dropping repeated points and
    /// rejecting degenerate ones.
    pub(crate) fn new(vertices: Vec<V3>, tag: FaceTag) -> Option<Self> {
        let mut vertices = vertices;
        vertices.dedup_by(|current, previous| (*current - *previous).length() < EPSILON);
        if vertices.len() > 1 && (vertices[0] - vertices[vertices.len() - 1]).length() < EPSILON {
            vertices.pop();
        }
        if vertices.len() < 3 {
            return None;
        }
        let plane = Plane::from_points(vertices[0], vertices[1], vertices[2])?;
        Some(Self {
            vertices,
            plane,
            tag,
        })
    }

    /// Moves every vertex through `map`, keeping the plane in sync.
    pub(crate) fn map_vertices(&mut self, map: impl Fn(V3) -> V3) {
        for vertex in &mut self.vertices {
            *vertex = map(*vertex);
        }
        if let Some(plane) =
            Plane::from_points(self.vertices[0], self.vertices[1], self.vertices[2])
        {
            self.plane = plane;
        }
    }

    fn flip(&mut self) {
        self.vertices.reverse();
        self.plane.flip();
    }
}

/// The axis-aligned bounds of a polygon soup, `None` when it is empty.
pub(crate) fn bounds(polygons: &[Polygon]) -> Option<(V3, V3)> {
    let mut vertices = polygons.iter().flat_map(|polygon| polygon.vertices.iter());
    let first = *vertices.next()?;
    let mut min = first;
    let mut max = first;
    for vertex in vertices {
        min = V3::new(
            min.x.min(vertex.x),
            min.y.min(vertex.y),
            min.z.min(vertex.z),
        );
        max = V3::new(
            max.x.max(vertex.x),
            max.y.max(vertex.y),
            max.z.max(vertex.z),
        );
    }
    Some((min, max))
}

/// The six quads of an axis-aligned box, caps tagged with `cap_tag` and the
/// four side walls with `wall_tag`.
pub(crate) fn box_polygons(
    width: f64,
    height: f64,
    depth: f64,
    center: V3,
    cap_tag: FaceTag,
    wall_tag: FaceTag,
) -> Vec<Polygon> {
    let (half_width, half_height, half_depth) = (width * 0.5, height * 0.5, depth * 0.5);
    let corner =
        |x: f64, y: f64, z: f64| center + V3::new(x * half_width, y * half_height, z * half_depth);
    let vertices = [
        corner(-1.0, -1.0, -1.0),
        corner(1.0, -1.0, -1.0),
        corner(1.0, 1.0, -1.0),
        corner(-1.0, 1.0, -1.0),
        corner(-1.0, -1.0, 1.0),
        corner(1.0, -1.0, 1.0),
        corner(1.0, 1.0, 1.0),
        corner(-1.0, 1.0, 1.0),
    ];
    // Counter-clockwise seen from outside, so the normals point outwards.
    let faces = [
        ([0usize, 3, 2, 1], cap_tag),
        ([4, 5, 6, 7], cap_tag),
        ([0, 1, 5, 4], wall_tag),
        ([1, 2, 6, 5], wall_tag),
        ([2, 3, 7, 6], wall_tag),
        ([3, 0, 4, 7], wall_tag),
    ];
    faces
        .into_iter()
        .filter_map(|(indices, tag)| {
            Polygon::new(indices.map(|index| vertices[index]).to_vec(), tag)
        })
        .collect()
}

/// A closed cylinder along Z: `segments` side quads plus two caps.
pub(crate) fn cylinder_polygons(
    radius: f64,
    height: f64,
    center: V3,
    segments: usize,
    cap_tag: FaceTag,
    wall_tag: FaceTag,
) -> Vec<Polygon> {
    let segments = segments.max(3);
    let half_height = height * 0.5;
    let mut bottom = Vec::with_capacity(segments);
    let mut top = Vec::with_capacity(segments);
    for segment in 0..segments {
        let angle = std::f64::consts::TAU * segment as f64 / segments as f64;
        let (sin, cos) = angle.sin_cos();
        let (x, y) = (radius * cos, radius * sin);
        bottom.push(center + V3::new(x, y, -half_height));
        top.push(center + V3::new(x, y, half_height));
    }

    let mut polygons = Vec::with_capacity(segments + 2);
    for (segment, &start) in bottom.iter().enumerate() {
        let next = (segment + 1) % segments;
        let quad = vec![start, bottom[next], top[next], top[segment]];
        if let Some(polygon) = Polygon::new(quad, wall_tag) {
            polygons.push(polygon);
        }
    }
    // Top cap counter-clockwise seen from +Z, bottom cap reversed.
    if let Some(polygon) = Polygon::new(top, cap_tag) {
        polygons.push(polygon);
    }
    bottom.reverse();
    if let Some(polygon) = Polygon::new(bottom, cap_tag) {
        polygons.push(polygon);
    }
    polygons
}

struct Split {
    front: Vec<Polygon>,
    back: Vec<Polygon>,
    coplanar_front: Vec<Polygon>,
    coplanar_back: Vec<Polygon>,
}

/// Splits `polygon` by `plane` into front/back/coplanar halves.
fn split_polygon(plane: &Plane, polygon: &Polygon) -> Split {
    // Per-vertex side: 0 coplanar, 1 front, 2 back.
    let types: Vec<u8> = polygon
        .vertices
        .iter()
        .map(|vertex| {
            let distance = plane.normal.dot(*vertex) - plane.w;
            if distance < -EPSILON {
                2
            } else if distance > EPSILON {
                1
            } else {
                0
            }
        })
        .collect();
    let polygon_type = types.iter().fold(0, |mask, side| mask | side);

    let mut split = Split {
        front: Vec::new(),
        back: Vec::new(),
        coplanar_front: Vec::new(),
        coplanar_back: Vec::new(),
    };
    match polygon_type {
        0 => {
            if plane.normal.dot(polygon.plane.normal) > 0.0 {
                split.coplanar_front.push(polygon.clone());
            } else {
                split.coplanar_back.push(polygon.clone());
            }
        }
        1 => split.front.push(polygon.clone()),
        2 => split.back.push(polygon.clone()),
        _ => {
            let mut front = Vec::new();
            let mut back = Vec::new();
            for index in 0..polygon.vertices.len() {
                let next = (index + 1) % polygon.vertices.len();
                let (current_side, next_side) = (types[index], types[next]);
                let (current, following) = (polygon.vertices[index], polygon.vertices[next]);
                if current_side != 2 {
                    front.push(current);
                }
                if current_side != 1 {
                    back.push(current);
                }
                if (current_side | next_side) == 3 {
                    let delta = plane.normal.dot(following - current);
                    let t = if delta.abs() > f64::EPSILON {
                        (plane.w - plane.normal.dot(current)) / delta
                    } else {
                        0.0
                    };
                    let crossing = current.lerp(following, t);
                    front.push(crossing);
                    back.push(crossing);
                }
            }
            if let Some(polygon) = Polygon::new(front, polygon.tag) {
                split.front.push(polygon);
            }
            if let Some(polygon) = Polygon::new(back, polygon.tag) {
                split.back.push(polygon);
            }
        }
    }
    split
}

/// A BSP tree node: a splitting plane, the polygons on it and two subtrees.
#[derive(Clone, Debug, Default)]
struct Node {
    plane: Option<Plane>,
    front: Option<Box<Node>>,
    back: Option<Box<Node>>,
    polygons: Vec<Polygon>,
}

impl Node {
    fn new(polygons: Vec<Polygon>) -> Self {
        let mut node = Self::default();
        node.build(polygons);
        node
    }

    fn invert(&mut self) {
        for polygon in &mut self.polygons {
            polygon.flip();
        }
        if let Some(plane) = &mut self.plane {
            plane.flip();
        }
        if let Some(front) = &mut self.front {
            front.invert();
        }
        if let Some(back) = &mut self.back {
            back.invert();
        }
        std::mem::swap(&mut self.front, &mut self.back);
    }

    /// Removes the parts of `polygons` that lie inside this solid.
    fn clip_polygons(&self, polygons: Vec<Polygon>) -> Vec<Polygon> {
        let Some(plane) = &self.plane else {
            return polygons;
        };
        let mut front = Vec::new();
        let mut back = Vec::new();
        for polygon in polygons {
            let split = split_polygon(plane, &polygon);
            front.extend(split.front);
            front.extend(split.coplanar_front);
            back.extend(split.back);
            back.extend(split.coplanar_back);
        }
        let front = match &self.front {
            Some(node) => node.clip_polygons(front),
            None => front,
        };
        let back = match &self.back {
            Some(node) => node.clip_polygons(back),
            None => Vec::new(),
        };
        front.into_iter().chain(back).collect()
    }

    fn clip_to(&mut self, other: &Node) {
        let polygons = std::mem::take(&mut self.polygons);
        self.polygons = other.clip_polygons(polygons);
        if let Some(front) = &mut self.front {
            front.clip_to(other);
        }
        if let Some(back) = &mut self.back {
            back.clip_to(other);
        }
    }

    fn build(&mut self, polygons: Vec<Polygon>) {
        if polygons.is_empty() {
            return;
        }
        let plane = *self.plane.get_or_insert(polygons[0].plane);
        let mut front = Vec::new();
        let mut back = Vec::new();
        for polygon in polygons {
            let split = split_polygon(&plane, &polygon);
            self.polygons.extend(split.coplanar_front);
            self.polygons.extend(split.coplanar_back);
            front.extend(split.front);
            back.extend(split.back);
        }
        if !front.is_empty() {
            self.front.get_or_insert_with(Default::default).build(front);
        }
        if !back.is_empty() {
            self.back.get_or_insert_with(Default::default).build(back);
        }
    }

    fn into_polygons(self) -> Vec<Polygon> {
        let mut polygons = self.polygons;
        if let Some(front) = self.front {
            polygons.extend(front.into_polygons());
        }
        if let Some(back) = self.back {
            polygons.extend(back.into_polygons());
        }
        polygons
    }
}

/// The union of two solids.
pub(crate) fn union(a: Vec<Polygon>, b: Vec<Polygon>) -> Vec<Polygon> {
    let mut a = Node::new(a);
    let mut b = Node::new(b);
    a.clip_to(&b);
    b.clip_to(&a);
    b.invert();
    b.clip_to(&a);
    b.invert();
    a.build(b.into_polygons());
    a.into_polygons()
}

/// The solid `a` minus the solid `b`.
pub(crate) fn subtract(a: Vec<Polygon>, b: Vec<Polygon>) -> Vec<Polygon> {
    let mut a = Node::new(a);
    let mut b = Node::new(b);
    a.invert();
    a.clip_to(&b);
    b.clip_to(&a);
    b.invert();
    b.clip_to(&a);
    b.invert();
    a.build(b.into_polygons());
    a.invert();
    a.into_polygons()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::FaceRole;

    fn tag(role: FaceRole) -> FaceTag {
        FaceTag { feature: 1, role }
    }

    /// Signed volume of a closed polygon soup (positive with outward normals).
    fn volume(polygons: &[Polygon]) -> f64 {
        let mut volume = 0.0;
        for polygon in polygons {
            let origin = polygon.vertices[0];
            for pair in polygon.vertices[1..].windows(2) {
                volume += origin.dot(pair[0].cross(pair[1])) / 6.0;
            }
        }
        volume
    }

    #[test]
    fn a_box_has_six_outward_faces() {
        let polygons = box_polygons(
            100.0,
            60.0,
            10.0,
            V3::new(0.0, 0.0, 0.0),
            tag(FaceRole::Cap),
            tag(FaceRole::Wall),
        );
        assert_eq!(polygons.len(), 6);
        assert!((volume(&polygons) - 60_000.0).abs() < 1e-6);
        for polygon in &polygons {
            let center = polygon
                .vertices
                .iter()
                .fold(V3::new(0.0, 0.0, 0.0), |sum, vertex| sum + *vertex)
                * (1.0 / polygon.vertices.len() as f64);
            assert!(
                polygon.plane.normal.dot(center) > 0.0,
                "normal of {center:?} points inwards"
            );
        }
    }

    #[test]
    fn a_cylinder_is_closed_and_has_the_prism_volume() {
        let segments = 32;
        let polygons = cylinder_polygons(
            20.0,
            5.0,
            V3::new(0.0, 0.0, 0.0),
            segments,
            tag(FaceRole::Cap),
            tag(FaceRole::Wall),
        );
        assert_eq!(polygons.len(), segments + 2);
        let area = 0.5 * segments as f64 * 400.0 * (std::f64::consts::TAU / segments as f64).sin();
        assert!((volume(&polygons) - area * 5.0).abs() < 1e-6);
    }

    #[test]
    fn subtracting_a_cylinder_from_a_box_keeps_the_difference() {
        let box_polygons = box_polygons(
            100.0,
            60.0,
            10.0,
            V3::new(0.0, 0.0, 0.0),
            tag(FaceRole::Cap),
            tag(FaceRole::Wall),
        );
        let tool = cylinder_polygons(
            10.0,
            20.0,
            V3::new(0.0, 0.0, 0.0),
            32,
            tag(FaceRole::HoleWall),
            tag(FaceRole::HoleWall),
        );
        let result = subtract(box_polygons, tool);
        assert!(!result.is_empty());
        let hole_area = 0.5 * 32.0 * 100.0 * (std::f64::consts::TAU / 32.0).sin();
        let expected = 60_000.0 - hole_area * 10.0;
        assert!(
            (volume(&result) - expected).abs() < 1e-3,
            "volume {} != {expected}",
            volume(&result)
        );
        assert!(
            result
                .iter()
                .any(|polygon| polygon.tag.role == FaceRole::HoleWall),
            "the hole wall keeps the tool's tag"
        );
    }

    #[test]
    fn union_of_overlapping_boxes_is_not_double_counted() {
        let first = box_polygons(
            100.0,
            60.0,
            10.0,
            V3::new(0.0, 0.0, 0.0),
            tag(FaceRole::Cap),
            tag(FaceRole::Wall),
        );
        let second = box_polygons(
            100.0,
            60.0,
            10.0,
            V3::new(50.0, 0.0, 0.0),
            tag(FaceRole::Cap),
            tag(FaceRole::Wall),
        );
        let result = union(first, second);
        // Two boxes overlapping in half their width: 1.5 boxes of volume.
        assert!((volume(&result) - 90_000.0).abs() < 1e-3);
    }
}
