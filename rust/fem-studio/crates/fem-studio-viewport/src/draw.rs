//! Painter helpers: grid, axes, wireframe and shaded faces.

use crate::camera::OrbitCamera;
use crate::pick::depth_sorted_faces;
use egui::{Align2, Color32, FontId, Painter, Pos2, Rect, Shape, Stroke};
use fem_studio_core::{Mesh, Vec3};

pub const AXIS_X: Color32 = Color32::from_rgb(235, 90, 90);
pub const AXIS_Y: Color32 = Color32::from_rgb(110, 200, 110);
pub const AXIS_Z: Color32 = Color32::from_rgb(100, 150, 240);

/// Multiplies a colour's channels by `factor`, keeping its alpha.
pub fn shade_color(color: Color32, factor: f32) -> Color32 {
    let factor = factor.clamp(0.0, 2.0);
    let [r, g, b, a] = color.to_array();
    let scale = |channel: u8| (channel as f32 * factor).round().clamp(0.0, 255.0) as u8;
    Color32::from_rgba_unmultiplied(scale(r), scale(g), scale(b), a)
}

/// A grid on the XY plane (z = 0).
pub fn draw_grid(painter: &Painter, camera: &OrbitCamera, rect: Rect, spacing: f32, extent: f32) {
    let minor = Stroke::new(1.0, Color32::from_rgba_unmultiplied(130, 138, 150, 36));
    let major = Stroke::new(1.0, Color32::from_rgba_unmultiplied(130, 138, 150, 80));
    if spacing <= 0.0 || extent <= 0.0 {
        return;
    }
    let steps = (extent / spacing).round().max(1.0) as i32;
    for i in -steps..=steps {
        let offset = i as f32 * spacing;
        let stroke = if i == 0 { major } else { minor };
        for (a, b) in [
            (
                Vec3::new(-extent, offset, 0.0),
                Vec3::new(extent, offset, 0.0),
            ),
            (
                Vec3::new(offset, -extent, 0.0),
                Vec3::new(offset, extent, 0.0),
            ),
        ] {
            if let (Some(a), Some(b)) = (camera.project(a, rect), camera.project(b, rect)) {
                painter.line_segment([a.pos, b.pos], stroke);
            }
        }
    }
}

/// The three world axes at the origin, with labels.
pub fn draw_axes(painter: &Painter, camera: &OrbitCamera, rect: Rect, length: f32) {
    let origin = Vec3::ZERO;
    for (direction, color, label) in [
        (Vec3::new(1.0, 0.0, 0.0), AXIS_X, "X"),
        (Vec3::new(0.0, 1.0, 0.0), AXIS_Y, "Y"),
        (Vec3::new(0.0, 0.0, 1.0), AXIS_Z, "Z"),
    ] {
        let end = origin + direction * length;
        if let (Some(a), Some(b)) = (camera.project(origin, rect), camera.project(end, rect)) {
            painter.line_segment([a.pos, b.pos], Stroke::new(2.0, color));
            painter.text(
                b.pos,
                Align2::LEFT_BOTTOM,
                label,
                FontId::monospace(11.0),
                color,
            );
        }
    }
}

/// The mesh edges as a wireframe.
pub fn draw_edges(
    painter: &Painter,
    camera: &OrbitCamera,
    rect: Rect,
    mesh: &Mesh,
    color: Color32,
    width: f32,
) {
    let stroke = Stroke::new(width, color);
    for [a, b] in &mesh.edges {
        let (Some(a), Some(b)) = (
            camera.project(mesh.vertices[*a], rect),
            camera.project(mesh.vertices[*b], rect),
        ) else {
            continue;
        };
        painter.line_segment([a.pos, b.pos], stroke);
    }
}

/// The mesh vertices as small dots.
pub fn draw_vertices(
    painter: &Painter,
    camera: &OrbitCamera,
    rect: Rect,
    mesh: &Mesh,
    color: Color32,
    radius: f32,
) {
    for vertex in &mesh.vertices {
        if let Some(projected) = camera.project(*vertex, rect) {
            painter.circle_filled(projected.pos, radius, color);
        }
    }
}

/// Shaded faces, painted far to near, lit by a directional light.
///
/// `light` points from the surface towards the light; `ambient` is the
/// fraction of the base colour visible without direct light. `selected` is
/// filled with `highlight` instead of the shaded material colour.
#[allow(clippy::too_many_arguments)]
pub fn draw_shaded_faces(
    painter: &Painter,
    camera: &OrbitCamera,
    rect: Rect,
    mesh: &Mesh,
    base_color: Color32,
    light: Vec3,
    ambient: f32,
    selected: Option<usize>,
    highlight: Color32,
) {
    let light = light.normalized();
    let ambient = ambient.clamp(0.0, 1.0);
    for (index, _) in depth_sorted_faces(camera, rect, mesh) {
        let face = &mesh.faces[index];
        let points: Option<Vec<Pos2>> = face
            .indices
            .iter()
            .map(|&vertex| camera.project(mesh.vertices[vertex], rect).map(|p| p.pos))
            .collect();
        let Some(points) = points else { continue };
        if points.len() < 3 {
            continue;
        }
        let diffuse = face.normal.dot(light).abs();
        let factor = ambient + (1.0 - ambient) * diffuse;
        let fill = if selected == Some(index) {
            highlight
        } else {
            shade_color(base_color, factor)
        };
        let outline = shade_color(fill, 0.6);
        painter.add(Shape::convex_polygon(
            points,
            fill,
            Stroke::new(0.7, outline),
        ));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shading_multiplies_the_channels() {
        let base = Color32::from_rgb(100, 200, 50);
        let dark = shade_color(base, 0.5);
        assert_eq!(dark, Color32::from_rgb(50, 100, 25));
        assert_eq!(shade_color(base, 1.0), base);
        // Clamped, never wrapping.
        assert_eq!(shade_color(base, 10.0), Color32::from_rgb(200, 255, 100));
    }
}
