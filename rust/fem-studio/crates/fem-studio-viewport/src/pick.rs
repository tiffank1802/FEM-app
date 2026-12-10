//! Picking and depth sorting on the projected mesh.

use crate::camera::OrbitCamera;
use egui::{Pos2, Rect};
use fem_studio_core::Mesh;

/// Even-odd rule: is `point` inside the polygon `polygon`?
pub fn point_in_polygon(polygon: &[Pos2], point: Pos2) -> bool {
    if polygon.len() < 3 {
        return false;
    }
    let mut inside = false;
    let mut previous = polygon.len() - 1;
    for current in 0..polygon.len() {
        let a = polygon[current];
        let b = polygon[previous];
        let crosses = (a.y > point.y) != (b.y > point.y);
        if crosses {
            let x = a.x + (point.y - a.y) * (b.x - a.x) / (b.y - a.y);
            if point.x < x {
                inside = !inside;
            }
        }
        previous = current;
    }
    inside
}

/// The vertex nearest to `screen` within `max_distance` pixels.
pub fn pick_vertex(
    camera: &OrbitCamera,
    rect: Rect,
    mesh: &Mesh,
    screen: Pos2,
    max_distance: f32,
) -> Option<usize> {
    mesh.vertices
        .iter()
        .enumerate()
        .filter_map(|(index, vertex)| {
            camera
                .project(*vertex, rect)
                .map(|projected| (index, projected))
        })
        .map(|(index, projected)| (index, projected.pos.distance(screen)))
        .filter(|(_, distance)| *distance <= max_distance)
        .min_by(|(_, a), (_, b)| a.total_cmp(b))
        .map(|(index, _)| index)
}

/// The nearest face whose projected polygon contains `screen`.
///
/// A face is only considered when all of its vertices project in front of the
/// camera; partially clipped faces are skipped rather than guessed.
pub fn pick_face(camera: &OrbitCamera, rect: Rect, mesh: &Mesh, screen: Pos2) -> Option<usize> {
    let mut best: Option<(usize, f32)> = None;
    for (index, face) in mesh.faces.iter().enumerate() {
        let projected: Option<Vec<_>> = face
            .indices
            .iter()
            .map(|&vertex| camera.project(mesh.vertices[vertex], rect))
            .collect();
        let Some(projected) = projected else {
            continue;
        };
        let polygon: Vec<Pos2> = projected.iter().map(|point| point.pos).collect();
        if !point_in_polygon(&polygon, screen) {
            continue;
        }
        let depth = projected.iter().map(|point| point.depth).sum::<f32>() / projected.len() as f32;
        if best.is_none_or(|(_, best_depth)| depth < best_depth) {
            best = Some((index, depth));
        }
    }
    best.map(|(index, _)| index)
}

/// The faces visible in `rect`, sorted far to near (painter's algorithm).
pub fn depth_sorted_faces(camera: &OrbitCamera, rect: Rect, mesh: &Mesh) -> Vec<(usize, f32)> {
    let mut faces: Vec<(usize, f32)> = mesh
        .faces
        .iter()
        .enumerate()
        .filter_map(|(index, face)| {
            let mut depth = 0.0;
            for &vertex in &face.indices {
                depth += camera.project(mesh.vertices[vertex], rect)?.depth;
            }
            Some((index, depth / face.indices.len() as f32))
        })
        .collect();
    faces.sort_by(|(_, a), (_, b)| b.total_cmp(a));
    faces
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::camera::Projection;
    use egui::{Rect, pos2, vec2};
    use fem_studio_core::{Face, Vec3};

    fn rect() -> Rect {
        Rect::from_min_size(pos2(0.0, 0.0), vec2(400.0, 400.0))
    }

    /// Looks straight down the -Z axis: screen x is world x, screen y is -world y.
    fn top_down() -> OrbitCamera {
        OrbitCamera {
            yaw: 0.0,
            pitch: std::f32::consts::FRAC_PI_2,
            distance: 482.96, // half_height = 200 at a 45 degree field of view
            projection: Projection::Orthographic,
            ..OrbitCamera::default()
        }
    }

    fn quad(z: f32) -> Mesh {
        Mesh {
            vertices: vec![
                Vec3::new(-10.0, -10.0, z),
                Vec3::new(10.0, -10.0, z),
                Vec3::new(10.0, 10.0, z),
                Vec3::new(-10.0, 10.0, z),
            ],
            faces: vec![Face {
                indices: vec![0, 1, 2, 3],
                normal: Vec3::new(0.0, 0.0, 1.0),
            }],
            edges: vec![[0, 1], [1, 2], [2, 3], [3, 0]],
        }
    }

    #[test]
    fn point_in_polygon_handles_convex_and_concave_shapes() {
        let square = [
            pos2(0.0, 0.0),
            pos2(10.0, 0.0),
            pos2(10.0, 10.0),
            pos2(0.0, 10.0),
        ];
        assert!(point_in_polygon(&square, pos2(5.0, 5.0)));
        assert!(!point_in_polygon(&square, pos2(15.0, 5.0)));
        assert!(!point_in_polygon(&square, pos2(5.0, -1.0)));

        // An L shape: the notch is outside.
        let l = [
            pos2(0.0, 0.0),
            pos2(10.0, 0.0),
            pos2(10.0, 4.0),
            pos2(4.0, 4.0),
            pos2(4.0, 10.0),
            pos2(0.0, 10.0),
        ];
        assert!(point_in_polygon(&l, pos2(2.0, 8.0)));
        assert!(!point_in_polygon(&l, pos2(8.0, 8.0)));
    }

    #[test]
    fn picks_the_nearest_projected_vertex() {
        let camera = top_down();
        let mesh = quad(0.0);
        let projected = camera.project(mesh.vertices[2], rect()).unwrap();
        assert_eq!(
            pick_vertex(&camera, rect(), &mesh, projected.pos + vec2(3.0, 2.0), 10.0),
            Some(2)
        );
        assert_eq!(
            pick_vertex(
                &camera,
                rect(),
                &mesh,
                projected.pos + vec2(50.0, 0.0),
                10.0
            ),
            None
        );
    }

    #[test]
    fn picks_the_face_under_the_pointer() {
        let camera = top_down();
        let mesh = quad(0.0);
        let center = camera.project(Vec3::ZERO, rect()).unwrap().pos;
        assert_eq!(pick_face(&camera, rect(), &mesh, center), Some(0));
        assert_eq!(pick_face(&camera, rect(), &mesh, pos2(1.0, 1.0)), None);
    }

    #[test]
    fn the_nearest_overlapping_face_wins() {
        let camera = top_down();
        let mut mesh = quad(0.0);
        // A second, identical quad farther from the camera (+Z looks down).
        let farther = quad(-100.0);
        let offset = mesh.vertices.len();
        mesh.vertices.extend(farther.vertices);
        for face in farther.faces {
            mesh.faces.push(Face {
                indices: face.indices.iter().map(|index| index + offset).collect(),
                normal: face.normal,
            });
        }
        let center = camera.project(Vec3::ZERO, rect()).unwrap().pos;
        assert_eq!(pick_face(&camera, rect(), &mesh, center), Some(0));
    }

    #[test]
    fn depth_sorting_puts_far_faces_first() {
        let camera = top_down();
        let mut mesh = quad(0.0);
        let farther = quad(-100.0);
        let offset = mesh.vertices.len();
        mesh.vertices.extend(farther.vertices);
        for face in farther.faces {
            mesh.faces.push(Face {
                indices: face.indices.iter().map(|index| index + offset).collect(),
                normal: face.normal,
            });
        }
        let sorted = depth_sorted_faces(&camera, rect(), &mesh);
        assert_eq!(sorted.len(), 2);
        assert_eq!(sorted[0].0, 1, "the far quad is painted first");
        assert!(sorted[0].1 > sorted[1].1);
    }
}
