//! Orbit camera with perspective and orthographic projection.
//!
//! The camera is a turntable around `target`: `yaw` spins it around the world
//! Z axis, `pitch` raises it above the XY plane and `distance` dollies it. The
//! geometry of the skeleton lives in the XY plane (Z is the plate thickness),
//! so Z is up.

use egui::{Pos2, Rect, Vec2, pos2};
use fem_studio_core::Vec3;

/// The pitch never reaches the pole exactly: the view's up vector would be
/// undefined there.
pub const PITCH_LIMIT: f32 = std::f32::consts::FRAC_PI_2 - 0.01;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Projection {
    #[default]
    Perspective,
    Orthographic,
}

impl Projection {
    pub fn label(self) -> &'static str {
        match self {
            Self::Perspective => "Perspective",
            Self::Orthographic => "Orthographic",
        }
    }

    pub fn toggled(self) -> Self {
        match self {
            Self::Perspective => Self::Orthographic,
            Self::Orthographic => Self::Perspective,
        }
    }
}

/// A world point in screen space, with its view-space depth (larger is
/// farther from the camera).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ProjectedPoint {
    pub pos: Pos2,
    pub depth: f32,
}

/// A turntable camera looking at `target`.
#[derive(Clone, Debug)]
pub struct OrbitCamera {
    /// Radians around the world Z axis, wrapped to `[-PI, PI)`.
    pub yaw: f32,
    /// Radians above the XY plane, clamped to `[-PITCH_LIMIT, PITCH_LIMIT]`.
    pub pitch: f32,
    pub distance: f32,
    pub target: Vec3,
    pub fov_y: f32,
    pub projection: Projection,
    pub min_distance: f32,
    pub max_distance: f32,
    /// Points closer than this along the view direction are not projected.
    pub near: f32,
}

impl Default for OrbitCamera {
    fn default() -> Self {
        Self {
            yaw: std::f32::consts::FRAC_PI_4,
            pitch: 0.45,
            distance: 320.0,
            target: Vec3::ZERO,
            fov_y: std::f32::consts::FRAC_PI_4,
            projection: Projection::Perspective,
            min_distance: 1.0,
            max_distance: 100_000.0,
            near: 0.1,
        }
    }
}

fn wrap_angle(angle: f32) -> f32 {
    let tau = std::f32::consts::TAU;
    (angle + std::f32::consts::PI).rem_euclid(tau) - std::f32::consts::PI
}

impl OrbitCamera {
    /// The camera position in world space.
    pub fn eye(&self) -> Vec3 {
        let cos_pitch = self.pitch.cos();
        let offset = Vec3::new(
            cos_pitch * self.yaw.sin(),
            -cos_pitch * self.yaw.cos(),
            self.pitch.sin(),
        );
        self.target + offset * self.distance
    }

    /// The view basis `(right, up, forward)`, all unit vectors. `forward`
    /// points from the eye to the target, so view-space depth is positive in
    /// front of the camera.
    pub fn basis(&self) -> (Vec3, Vec3, Vec3) {
        let forward = (self.target - self.eye()).normalized();
        // Straight down or up the world Z axis, Z cannot be the up reference.
        let world_up = if self.pitch.abs() > PITCH_LIMIT - 0.05 {
            Vec3::new(0.0, 1.0, 0.0)
        } else {
            Vec3::new(0.0, 0.0, 1.0)
        };
        let right = forward.cross(world_up).normalized();
        let up = right.cross(forward);
        (right, up, forward)
    }

    /// A point in view space: x right, y up, z forward depth.
    pub fn view_coords(&self, point: Vec3) -> Vec3 {
        let (right, up, forward) = self.basis();
        let relative = point - self.eye();
        Vec3::new(relative.dot(right), relative.dot(up), relative.dot(forward))
    }

    /// Half the visible world height in orthographic mode. It follows the
    /// distance so that zooming works the same in both projections.
    pub fn ortho_half_height(&self) -> f32 {
        self.distance * (self.fov_y * 0.5).tan()
    }

    /// World units per screen pixel at the target's depth.
    pub fn world_per_pixel(&self, viewport_height: f32) -> f32 {
        if viewport_height <= 0.0 {
            return 1.0;
        }
        2.0 * self.ortho_half_height() / viewport_height
    }

    /// Projects a world point into `rect`. Returns `None` behind the near
    /// plane, where a perspective divide would flip the point.
    pub fn project(&self, point: Vec3, rect: Rect) -> Option<ProjectedPoint> {
        let view = self.view_coords(point);
        if view.z <= self.near {
            return None;
        }
        let center = rect.center();
        let pos = match self.projection {
            Projection::Perspective => {
                let focal = 0.5 * rect.height() / (self.fov_y * 0.5).tan();
                pos2(
                    center.x + view.x * focal / view.z,
                    center.y - view.y * focal / view.z,
                )
            }
            Projection::Orthographic => {
                let scale = rect.height() / (2.0 * self.ortho_half_height());
                pos2(center.x + view.x * scale, center.y - view.y * scale)
            }
        };
        Some(ProjectedPoint { pos, depth: view.z })
    }

    /// Orbits by an angle delta, wrapping yaw and clamping pitch.
    pub fn orbit(&mut self, delta_yaw: f32, delta_pitch: f32) {
        self.yaw = wrap_angle(self.yaw + delta_yaw);
        self.pitch = (self.pitch + delta_pitch).clamp(-PITCH_LIMIT, PITCH_LIMIT);
    }

    /// Orbits from a pointer drag in pixels: right drags the camera right, up
    /// raises it (egui's y axis points down).
    pub fn orbit_drag(&mut self, delta: Vec2) {
        const SPEED: f32 = 0.01;
        self.orbit(delta.x * SPEED, -delta.y * SPEED);
    }

    /// Moves the target in the view plane from a pointer drag in pixels, so
    /// the model follows the pointer.
    pub fn pan(&mut self, delta: Vec2, viewport_height: f32) {
        let (right, up, _) = self.basis();
        let scale = self.world_per_pixel(viewport_height);
        self.target = self.target - right * (delta.x * scale) + up * (delta.y * scale);
    }

    /// Dollies in and out. Positive scroll (wheel up) zooms in.
    pub fn zoom(&mut self, scroll: f32) {
        self.distance =
            (self.distance * (-scroll * 0.0015).exp()).clamp(self.min_distance, self.max_distance);
    }

    /// Multiplies the distance by `factor`, clamped to the limits.
    pub fn dolly(&mut self, factor: f32) {
        self.distance = (self.distance * factor).clamp(self.min_distance, self.max_distance);
    }

    /// Frames an axis-aligned box: target at its centre, distance from its
    /// bounding sphere and the current field of view.
    pub fn fit(&mut self, min: Vec3, max: Vec3) {
        self.target = min.lerp(max, 0.5);
        let radius = (max - min).length() * 0.5;
        let radius = radius.max(1.0);
        self.distance =
            (radius / (self.fov_y * 0.5).tan() * 1.3).clamp(self.min_distance, self.max_distance);
    }

    /// Frames an axis-aligned box inside `rect`, keeping the whole box visible
    /// in both axes whatever the viewport's aspect ratio.
    pub fn fit_in_rect(&mut self, min: Vec3, max: Vec3, rect: Rect) {
        self.fit(min, max);
        let aspect = if rect.height() > 0.0 {
            rect.width() / rect.height()
        } else {
            1.0
        };
        if aspect < 1.0 {
            self.distance =
                (self.distance / aspect.max(0.05)).clamp(self.min_distance, self.max_distance);
        }
    }

    /// Points the camera at the object from a named direction.
    pub fn look_from(&mut self, yaw: f32, pitch: f32) {
        self.yaw = wrap_angle(yaw);
        self.pitch = pitch.clamp(-PITCH_LIMIT, PITCH_LIMIT);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui::{Rect, pos2, vec2};

    fn rect() -> Rect {
        Rect::from_min_size(pos2(0.0, 0.0), vec2(800.0, 600.0))
    }

    fn close(a: f32, b: f32) -> bool {
        (a - b).abs() < 1e-3
    }

    #[test]
    fn the_target_projects_to_the_viewport_center() {
        for projection in [Projection::Perspective, Projection::Orthographic] {
            let camera = OrbitCamera {
                projection,
                ..OrbitCamera::default()
            };
            let projected = camera.project(camera.target, rect()).unwrap();
            assert!(close(projected.pos.x, 400.0));
            assert!(close(projected.pos.y, 300.0));
        }
    }

    #[test]
    fn points_behind_the_camera_are_not_projected() {
        let camera = OrbitCamera::default();
        let (_, _, forward) = camera.basis();
        let behind = camera.eye() - forward * 10.0;
        assert!(camera.project(behind, rect()).is_none());
    }

    #[test]
    fn orthographic_projection_ignores_depth() {
        let camera = OrbitCamera {
            projection: Projection::Orthographic,
            ..OrbitCamera::default()
        };
        // Moving along the viewing axis changes depth, not the screen position.
        let (_, _, forward) = camera.basis();
        let near = camera.project(camera.target, rect()).unwrap();
        let far = camera
            .project(camera.target + forward * 500.0, rect())
            .unwrap();
        assert!(close(near.pos.x, far.pos.x));
        assert!(close(near.pos.y, far.pos.y));
        assert!(far.depth > near.depth);
    }

    #[test]
    fn perspective_shrinks_with_distance() {
        let camera = OrbitCamera::default();
        let (right, up, forward) = camera.basis();
        let target = camera.target;
        let near = camera
            .project(target + right * 10.0 + up * 10.0, rect())
            .unwrap();
        let far = camera
            .project(target + right * 10.0 + up * 10.0 + forward * 200.0, rect())
            .unwrap();
        let center = rect().center();
        assert!(near.pos.distance(center) > far.pos.distance(center));
        assert!(far.depth > near.depth);
    }

    #[test]
    fn orbit_keeps_the_distance_and_clamps_pitch() {
        let mut camera = OrbitCamera::default();
        let distance = camera.distance;
        camera.orbit(100.0 * std::f32::consts::TAU + 3.0, 100.0);
        assert!(camera.pitch <= PITCH_LIMIT && camera.pitch >= -PITCH_LIMIT);
        assert!(close(camera.eye().distance(camera.target), distance));
        assert!(camera.yaw >= -std::f32::consts::PI && camera.yaw < std::f32::consts::PI);

        camera.orbit(0.0, -100.0);
        assert!(close(camera.pitch, -PITCH_LIMIT));
    }

    #[test]
    fn zoom_respects_the_distance_limits() {
        let mut camera = OrbitCamera::default();
        for _ in 0..200 {
            camera.zoom(1000.0);
        }
        assert!(close(camera.distance, camera.min_distance));
        for _ in 0..200 {
            camera.zoom(-1000.0);
        }
        assert!(close(camera.distance, camera.max_distance));

        // One notch in, one notch out is (nearly) the identity.
        let mut camera = OrbitCamera::default();
        let distance = camera.distance;
        camera.zoom(120.0);
        assert!(camera.distance < distance);
        camera.zoom(-120.0);
        assert!(close(camera.distance, distance));
    }

    #[test]
    fn pan_moves_the_target_in_the_view_plane() {
        let mut camera = OrbitCamera::default();
        let (right, up, forward) = camera.basis();
        let start = camera.target;
        camera.pan(vec2(40.0, -20.0), 600.0);
        let moved = camera.target - start;
        assert!(moved.dot(forward).abs() < 1e-4);
        assert!(
            moved.dot(right) < 0.0,
            "dragging right moves the target left"
        );
        assert!(moved.dot(up) < 0.0, "dragging up moves the target down");
    }

    #[test]
    fn fit_frames_every_corner_of_the_bounds() {
        let min = Vec3::new(-60.0, -40.0, -5.0);
        let max = Vec3::new(60.0, 40.0, 5.0);
        for projection in [Projection::Perspective, Projection::Orthographic] {
            let mut camera = OrbitCamera {
                projection,
                ..OrbitCamera::default()
            };
            camera.fit(min, max);
            let rect = rect();
            for x in [min.x, max.x] {
                for y in [min.y, max.y] {
                    for z in [min.z, max.z] {
                        let projected = camera
                            .project(Vec3::new(x, y, z), rect)
                            .expect("corner in front of the camera");
                        assert!(
                            rect.contains(projected.pos),
                            "{projection:?}: {:?} outside {rect:?}",
                            projected.pos
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn standard_views_look_along_the_expected_axes() {
        let mut camera = OrbitCamera::default();
        camera.look_from(0.0, 0.0); // front: eye on -Y, looking +Y
        let (_, _, forward) = camera.basis();
        assert!(forward.y > 0.99);

        camera.look_from(0.0, std::f32::consts::FRAC_PI_2); // top: looking -Z
        let (_, _, forward) = camera.basis();
        assert!(forward.z < -0.99);

        camera.look_from(std::f32::consts::FRAC_PI_2, 0.0); // side: eye on +X
        let (_, _, forward) = camera.basis();
        assert!(forward.x < -0.99);
    }
}
