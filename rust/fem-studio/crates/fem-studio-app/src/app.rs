//! The application shell: shared state, workspace tabs and status line.

use crate::workspaces::render::RenderSettings;
use crate::workspaces::sheet::SheetState;
use crate::workspaces::simulation::SimulationState;
use crossbeam_channel::Receiver;
use eframe::egui;
use egui::{Color32, RichText};
use fem_studio_core::{
    Document, Event, EventBus, SharedDocument, read_document, shared_document, write_document,
};
use fem_studio_viewport::OrbitCamera;
use std::collections::VecDeque;

/// The four workspaces of the studio.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Workspace {
    Model3d,
    Sheet,
    Render,
    Simulation,
}

impl Workspace {
    pub const ALL: [Workspace; 4] = [
        Workspace::Model3d,
        Workspace::Sheet,
        Workspace::Render,
        Workspace::Simulation,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Self::Model3d => "3D",
            Self::Sheet => "Sheet",
            Self::Render => "Render",
            Self::Simulation => "Simulation",
        }
    }
}

/// The last messages shown in the status bar.
#[derive(Default)]
pub struct StatusLog {
    entries: VecDeque<String>,
}

impl StatusLog {
    pub fn push(&mut self, message: impl Into<String>) {
        self.entries.push_front(message.into());
        self.entries.truncate(8);
    }

    pub fn latest(&self) -> Option<&str> {
        self.entries.front().map(String::as_str)
    }

    pub fn entries(&self) -> impl Iterator<Item = &str> {
        self.entries.iter().map(String::as_str)
    }
}

/// One app instance shared by the four workspaces.
pub struct StudioApp {
    pub(crate) document: SharedDocument,
    pub(crate) bus: EventBus,
    pub(crate) events: Receiver<Event>,
    pub(crate) workspace: Workspace,
    /// The camera shared by the 3D and Render workspaces.
    pub(crate) camera: OrbitCamera,
    pub(crate) render: RenderSettings,
    pub(crate) sheet: SheetState,
    pub(crate) simulation: SimulationState,
    pub(crate) status: StatusLog,
}

impl StudioApp {
    pub fn new(cc: &eframe::CreationContext<'_>) -> Self {
        Self::new_with_context(&cc.egui_ctx)
    }

    /// Builds the app on a plain egui context (also used by the headless UI
    /// smoke test, which has no eframe window).
    pub fn new_with_context(ctx: &egui::Context) -> Self {
        let mut visuals = egui::Visuals::dark();
        visuals.panel_fill = Color32::from_rgb(24, 26, 30);
        visuals.window_fill = Color32::from_rgb(30, 32, 37);
        visuals.selection.bg_fill = Color32::from_rgb(56, 100, 160);
        ctx.set_visuals(visuals);

        let document = shared_document(Document::default());
        let bus = EventBus::new();
        let events = bus.subscribe();
        let mut status = StatusLog::default();
        status.push("FEM Studio ready · 4 workspaces · sidecar http://127.0.0.1:8080");

        Self {
            document,
            bus,
            events,
            workspace: Workspace::Model3d,
            camera: OrbitCamera::default(),
            render: RenderSettings::default(),
            sheet: SheetState::default(),
            simulation: SimulationState::default(),
            status,
        }
    }

    fn poll_events(&mut self) {
        for event in fem_studio_core::event::drain(&self.events) {
            let message = match event {
                Event::GeometryChanged => "Geometry rebuilt".to_owned(),
                Event::SelectionChanged { face } => match face {
                    Some(face) => format!("Selection → face #{face}"),
                    None => "Selection cleared".to_owned(),
                },
                Event::StudyChanged { index } => format!("Study #{index} edited"),
                Event::ResultReceived { study, status } => {
                    format!("Result for study #{study}: {status}")
                }
            };
            self.status.push(message);
        }
    }

    fn top_bar(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            ui.heading(RichText::new("FEM Studio").strong());
            ui.separator();
            for workspace in Workspace::ALL {
                ui.selectable_value(&mut self.workspace, workspace, workspace.label());
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let document = read_document(&self.document);
                ui.label(
                    RichText::new(format!(
                        "{} features · {} faces",
                        document.model.len(),
                        document.geometry.mesh.faces.len()
                    ))
                    .monospace()
                    .weak(),
                );
                ui.separator();
                ui.label(RichText::new(&document.project_name).strong());
            });
        });
    }

    fn status_bar(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            let latest = self.status.latest().unwrap_or("Ready");
            ui.label(RichText::new(latest).monospace().size(11.0))
                .on_hover_text(self.status.entries().collect::<Vec<_>>().join("\n"));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let document = read_document(&self.document);
                ui.label(
                    RichText::new(format!(
                        "{} studies · selection {} · zoom {:.0} mm",
                        document.studies.len(),
                        document
                            .selected_face
                            .map(|face| format!("#{face}"))
                            .unwrap_or_else(|| "none".to_owned()),
                        self.camera.distance,
                    ))
                    .monospace()
                    .size(11.0)
                    .weak(),
                );
            });
        });
    }

    /// Frames the parametric geometry in the shared camera.
    pub(crate) fn fit_camera_to_geometry(&mut self) {
        if let Some((min, max)) = read_document(&self.document).geometry.mesh.bounds() {
            self.camera.fit(min, max);
        }
    }

    /// Orbit, pan and zoom from a viewport response.
    pub(crate) fn interact_camera(
        &mut self,
        ui: &egui::Ui,
        response: &egui::Response,
        rect: egui::Rect,
    ) {
        if response.dragged_by(egui::PointerButton::Primary) {
            let delta = response.drag_delta();
            if ui.input(|input| input.modifiers.shift) {
                self.camera.pan(delta, rect.height());
            } else {
                self.camera.orbit_drag(delta);
            }
        }
        if response.hovered() {
            let scroll = ui.input(|input| input.smooth_scroll_delta.y);
            if scroll != 0.0 {
                self.camera.zoom(scroll);
            }
        }
        if response.double_clicked() {
            self.fit_camera_to_geometry();
        }
    }

    /// Publishes a document edit made by a workspace.
    pub(crate) fn notify(&mut self, event: Event) {
        self.bus.publish(event);
    }

    /// One frame of the studio: polls, then draws the active workspace.
    /// Kept apart from the `eframe::App` impl so it can run headless in tests.
    fn ui_root(&mut self, ui: &mut egui::Ui) {
        self.poll_events();
        self.simulation
            .poll(&self.document, &self.bus, &mut self.status);

        egui::Panel::top("studio_top").show(ui, |ui| {
            ui.add_space(2.0);
            self.top_bar(ui);
            ui.add_space(2.0);
        });
        egui::Panel::bottom("studio_status").show(ui, |ui| {
            ui.add_space(1.0);
            self.status_bar(ui);
            ui.add_space(1.0);
        });

        match self.workspace {
            Workspace::Model3d => self.ui_model3d(ui),
            Workspace::Sheet => self.ui_sheet(ui),
            Workspace::Render => self.ui_render(ui),
            Workspace::Simulation => self.ui_simulation(ui),
        }
    }
}

impl eframe::App for StudioApp {
    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        self.ui_root(ui);
    }
}

/// Shared viewport background.
pub(crate) const VIEWPORT_BG: Color32 = Color32::from_rgb(17, 19, 23);

/// Writes a face selection into the document and publishes it. Selecting a
/// face also selects the feature that produced it.
pub(crate) fn select_face(app: &mut StudioApp, face: Option<usize>) {
    let selected = write_document(&app.document).select_face(face);
    app.notify(Event::SelectionChanged { face: selected });
    app.status.push(match selected {
        Some(face) => format!("Selected face #{face}"),
        None => "Selection cleared".to_owned(),
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::workspaces::simulation::RunState;
    use fem_studio_core::StudyResult;

    fn frame(ctx: &egui::Context, app: &mut StudioApp) -> egui::FullOutput {
        let input = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(1360.0, 860.0),
            )),
            ..Default::default()
        };
        let mut output = ctx.run_ui(input, |ui| app.ui_root(ui));
        // Headless tests have no painter to upload the font atlas: discard it explicitly.
        output.textures_delta.clear();
        output
    }

    #[test]
    fn every_workspace_renders_a_frame() {
        let ctx = egui::Context::default();
        let mut app = StudioApp::new_with_context(&ctx);
        for workspace in Workspace::ALL {
            app.workspace = workspace;
            let output = frame(&ctx, &mut app);
            assert!(!output.shapes.is_empty(), "{workspace:?} painted nothing");
        }
    }

    #[test]
    fn every_simulation_run_state_renders() {
        let ctx = egui::Context::default();
        let mut app = StudioApp::new_with_context(&ctx);
        app.workspace = Workspace::Simulation;
        let states = [
            RunState::Idle,
            RunState::Running,
            RunState::Done(StudyResult {
                id: Some("study-1".to_owned()),
                backend: "LinearElasticity<3>".to_owned(),
                status: "done".to_owned(),
                iterations: Some(7),
                outputs: vec!["out.vtu".to_owned()],
                error: None,
                ..StudyResult::default()
            }),
            RunState::Done(StudyResult {
                backend: "x".to_owned(),
                status: "failed".to_owned(),
                error: Some("mesh not found".to_owned()),
                ..StudyResult::default()
            }),
            RunState::HttpError {
                status: 500,
                body: "backend exploded".to_owned(),
            },
            RunState::Unreachable("connection refused".to_owned()),
            RunState::BadResponse("not a result document".to_owned()),
        ];
        for state in states {
            app.simulation.run = state.clone();
            let output = frame(&ctx, &mut app);
            assert!(!output.shapes.is_empty(), "{state:?} painted nothing");
        }
    }

    #[test]
    fn the_document_is_shared_by_the_workspaces() {
        let ctx = egui::Context::default();
        let mut app = StudioApp::new_with_context(&ctx);
        app.workspace = Workspace::Model3d;
        frame(&ctx, &mut app);

        // A change made through the shared handle is what Sheet and Render read.
        let sketch = read_document(&app.document).model.features()[0].id;
        write_document(&app.document).edit_model(|model| {
            if let Some(feature) = model.feature_mut(sketch) {
                feature.set_parameters(fem_studio_core::Parameters::rectangle(150.0, 100.0));
            }
        });
        for workspace in [Workspace::Sheet, Workspace::Render, Workspace::Simulation] {
            app.workspace = workspace;
            frame(&ctx, &mut app);
        }
        let document = read_document(&app.document);
        assert!((document.geometry.dimensions().0 - 150.0).abs() < 1e-3);
    }

    #[test]
    fn selecting_a_face_selects_its_feature() {
        let ctx = egui::Context::default();
        let mut app = StudioApp::new_with_context(&ctx);
        app.workspace = Workspace::Model3d;
        frame(&ctx, &mut app);

        let (face, feature) = {
            let document = read_document(&app.document);
            (
                3,
                document
                    .geometry
                    .face_tag(3)
                    .expect("face 3 exists")
                    .feature,
            )
        };
        select_face(&mut app, Some(face));
        {
            let document = read_document(&app.document);
            assert_eq!(document.selected_face, Some(face));
            assert_eq!(document.selected_feature, Some(feature));
        }

        select_face(&mut app, None);
        assert_eq!(read_document(&app.document).selected_feature, Some(feature));
    }

    #[test]
    fn undo_restores_the_geometry_the_workspaces_share() {
        let ctx = egui::Context::default();
        let app = StudioApp::new_with_context(&ctx);
        let original = read_document(&app.document).geometry.dimensions();

        let sketch = read_document(&app.document).model.features()[0].id;
        write_document(&app.document).edit_model(|model| {
            if let Some(feature) = model.feature_mut(sketch) {
                feature.set_parameters(fem_studio_core::Parameters::rectangle(150.0, 100.0));
            }
        });
        assert!((read_document(&app.document).geometry.dimensions().0 - 150.0).abs() < 1e-3);

        assert!(write_document(&app.document).undo());
        let restored = read_document(&app.document).geometry.dimensions();
        assert!((restored.0 - original.0).abs() < 1e-3);
        assert!((restored.1 - original.1).abs() < 1e-3);
    }
}
