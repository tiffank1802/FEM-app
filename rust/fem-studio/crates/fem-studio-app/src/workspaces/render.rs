//! The Render workspace: a shaded preview of the same camera and geometry.

use crate::app::{StudioApp, VIEWPORT_BG};
use eframe::egui;
use egui::{Color32, CornerRadius, RichText, Sense};
use fem_studio_core::{Vec3, read_document};
use fem_studio_viewport::draw::{draw_edges, draw_shaded_faces};

const SELECTION_COLOR: Color32 = Color32::from_rgb(240, 160, 60);

/// Material and lighting controls of the preview.
#[derive(Clone, Debug)]
pub struct RenderSettings {
    pub material_color: Color32,
    pub light_azimuth: f32,
    pub light_elevation: f32,
    pub ambient: f32,
    pub show_edges: bool,
}

impl Default for RenderSettings {
    fn default() -> Self {
        Self {
            material_color: Color32::from_rgb(158, 172, 190),
            light_azimuth: 45.0,
            light_elevation: 60.0,
            ambient: 0.32,
            show_edges: true,
        }
    }
}

impl RenderSettings {
    /// The unit vector pointing from the surface towards the light.
    pub fn light_direction(&self) -> Vec3 {
        let azimuth = self.light_azimuth.to_radians();
        let elevation = self.light_elevation.to_radians();
        Vec3::new(
            elevation.cos() * azimuth.cos(),
            elevation.cos() * azimuth.sin(),
            elevation.sin(),
        )
    }
}

impl StudioApp {
    pub(crate) fn ui_render(&mut self, ui: &mut egui::Ui) {
        egui::CentralPanel::default().show(ui, |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.heading("Render");
                ui.separator();
                ui.label("Material");
                ui.color_edit_button_srgba(&mut self.render.material_color);
                let material_name = read_document(&self.document)
                    .active_study()
                    .and_then(|study| study.materials.keys().next().cloned());
                if let Some(name) = material_name {
                    ui.label(RichText::new(name).weak());
                }
                ui.separator();
                ui.add(
                    egui::Slider::new(&mut self.render.ambient, 0.0..=1.0)
                        .text("Ambient")
                        .fixed_decimals(2),
                );
                ui.add(
                    egui::Slider::new(&mut self.render.light_azimuth, 0.0..=360.0)
                        .text("Light")
                        .suffix("°")
                        .fixed_decimals(0),
                );
                ui.add(
                    egui::Slider::new(&mut self.render.light_elevation, 0.0..=90.0)
                        .text("Elevation")
                        .suffix("°")
                        .fixed_decimals(0),
                );
                ui.checkbox(&mut self.render.show_edges, "Edges");
            });
            ui.separator();

            let (response, painter) =
                ui.allocate_painter(ui.available_size(), Sense::click_and_drag());
            let rect = response.rect;
            painter.rect_filled(rect, CornerRadius::ZERO, VIEWPORT_BG);
            self.interact_camera(ui, &response, rect);

            {
                let document = read_document(&self.document);
                let mesh = &document.geometry.mesh;
                draw_shaded_faces(
                    &painter,
                    &self.camera,
                    rect,
                    mesh,
                    self.render.material_color,
                    self.render.light_direction(),
                    self.render.ambient,
                    document.selected_face,
                    SELECTION_COLOR,
                );
                if self.render.show_edges {
                    draw_edges(
                        &painter,
                        &self.camera,
                        rect,
                        mesh,
                        Color32::from_rgba_unmultiplied(10, 12, 16, 90),
                        0.6,
                    );
                }
            }

            painter.text(
                rect.left_top() + egui::vec2(10.0, 8.0),
                egui::Align2::LEFT_TOP,
                format!(
                    "Render · shared 3D camera · light {:.0}°/{:.0}° · ambient {:.2}",
                    self.render.light_azimuth, self.render.light_elevation, self.render.ambient
                ),
                egui::FontId::monospace(11.0),
                Color32::from_gray(170),
            );
        });
    }
}
