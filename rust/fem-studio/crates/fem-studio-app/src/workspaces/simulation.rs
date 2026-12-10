//! The Simulation workspace: module catalogue, study editor and sidecar run.

use crate::app::{StatusLog, StudioApp};
use crate::sidecar::{self, RunOutcome, SIDECAR_URL};
use eframe::egui;
use egui::{Color32, RichText};
use fem_studio_core::{
    Event, EventBus, ModuleId, SharedDocument, Study, StudyResult, read_document, write_document,
};
use std::collections::BTreeMap;
use std::sync::mpsc::{Receiver, TryRecvError};

const OK_COLOR: Color32 = Color32::from_rgb(120, 200, 130);
const ERROR_COLOR: Color32 = Color32::from_rgb(230, 120, 110);

/// The state of the last (or current) sidecar run.
#[derive(Clone, Debug, Default)]
pub enum RunState {
    #[default]
    Idle,
    Running,
    Done(StudyResult),
    HttpError {
        status: u16,
        body: String,
    },
    Unreachable(String),
    BadResponse(String),
}

/// Editor and run state of the Simulation workspace.
#[derive(Default)]
pub struct SimulationState {
    pub run: RunState,
    receiver: Option<Receiver<RunOutcome>>,
    last_posted: Option<String>,
    new_material: (String, String),
    new_boundary: (String, String),
    new_parameter: (String, String),
}

impl SimulationState {
    /// Collects the worker's answer, if there is one, into the document and
    /// the event bus.
    pub fn poll(&mut self, document: &SharedDocument, bus: &EventBus, status_log: &mut StatusLog) {
        let outcome = match self.receiver.as_ref().map(Receiver::try_recv) {
            None => return,
            Some(Ok(outcome)) => outcome,
            Some(Err(TryRecvError::Empty)) => return,
            Some(Err(TryRecvError::Disconnected)) => {
                self.receiver = None;
                self.run = RunState::Unreachable("the worker stopped without an answer".to_owned());
                return;
            }
        };
        self.receiver = None;
        match outcome {
            RunOutcome::Response(result) => {
                let study = read_document(document).active_study;
                write_document(document).last_result = Some(result.clone());
                bus.publish(Event::ResultReceived {
                    study,
                    status: result.status.clone(),
                });
                status_log.push(format!(
                    "Sidecar answered study #{study}: {} ({})",
                    result.status, result.backend
                ));
                self.run = RunState::Done(result);
            }
            RunOutcome::HttpError { status, body } => {
                status_log.push(format!("Sidecar returned HTTP {status}"));
                self.run = RunState::HttpError { status, body };
            }
            RunOutcome::Unreachable(detail) => {
                status_log.push("Sidecar unreachable");
                self.run = RunState::Unreachable(detail);
            }
            RunOutcome::BadResponse(detail) => {
                status_log.push("Unexpected sidecar answer");
                self.run = RunState::BadResponse(detail);
            }
        }
    }
}

impl StudioApp {
    pub(crate) fn ui_simulation(&mut self, ui: &mut egui::Ui) {
        egui::Panel::left("module_catalogue")
            .resizable(true)
            .default_size(250.0)
            .size_range(210.0..=360.0)
            .show(ui, |ui| self.module_catalogue(ui));
        egui::CentralPanel::default().show(ui, |ui| self.study_editor(ui));
    }

    fn module_catalogue(&mut self, ui: &mut egui::Ui) {
        ui.add_space(4.0);
        ui.heading("Modules");
        ui.separator();
        ui.label(
            RichText::new("Product catalogue of the workbench: eight modules.")
                .small()
                .weak(),
        );
        ui.add_space(4.0);

        let (active_module, active_index) = {
            let document = read_document(&self.document);
            (
                document.active_study().map(|study| study.module),
                document.active_study,
            )
        };
        for module in ModuleId::ALL {
            let selected = active_module == Some(module);
            let label = format!("{}  ·  {}", module.display_name(), module.status().label());
            if ui.selectable_label(selected, label).clicked() {
                {
                    let mut document = write_document(&self.document);
                    if let Some(study) = document.active_study_mut() {
                        study.module = module;
                    }
                }
                self.notify(Event::StudyChanged {
                    index: active_index,
                });
                self.status
                    .push(format!("Module selected: {}", module.display_name()));
            }
            ui.label(RichText::new(module.category()).small().weak());
            ui.add_space(3.0);
        }
    }

    fn study_editor(&mut self, ui: &mut egui::Ui) {
        let active_index = read_document(&self.document).active_study;
        let (module, mesh_path, study_count) = {
            let document = read_document(&self.document);
            (
                document
                    .active_study()
                    .map(|study| study.module)
                    .unwrap_or(ModuleId::StaticStructural),
                document
                    .active_study()
                    .map(|study| study.mesh_path.clone())
                    .unwrap_or_default(),
                document.studies.len(),
            )
        };

        ui.add_space(4.0);
        ui.horizontal(|ui| {
            ui.heading(format!("Study #{}", active_index + 1));
            ui.label(
                RichText::new(format!(
                    "{} · {} · {} of {}",
                    module.display_name(),
                    module.category(),
                    active_index + 1,
                    study_count
                ))
                .weak(),
            );
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if ui.button("Delete study").clicked()
                    && write_document(&self.document).remove_study(active_index)
                {
                    let index = read_document(&self.document).active_study;
                    self.notify(Event::StudyChanged { index });
                    self.status.push("Study deleted");
                }
                if ui.button("Duplicate study").clicked() {
                    let index = {
                        let mut document = write_document(&self.document);
                        match document.active_study().cloned() {
                            Some(study) => {
                                document.studies.push(study);
                                document.active_study = document.studies.len() - 1;
                                document.active_study
                            }
                            None => document.active_study,
                        }
                    };
                    self.notify(Event::StudyChanged { index });
                    self.status.push("Study duplicated");
                }
                if ui.button("+ New study").clicked() {
                    let index = write_document(&self.document).add_study(module);
                    self.notify(Event::StudyChanged { index });
                    self.status.push("Study added");
                }
            });
        });

        ui.horizontal_wrapped(|ui| {
            for (title, subtitle) in module.steps() {
                let card = format!("{title}\n{subtitle}");
                ui.label(RichText::new(card).monospace().size(10.0).weak());
                ui.separator();
            }
        });
        ui.separator();

        egui::ScrollArea::vertical()
            .auto_shrink([false, false])
            .show(ui, |ui| {
                ui.label(RichText::new("Mesh").strong());
                let mut mesh_path = mesh_path;
                let response = ui.add(
                    egui::TextEdit::singleline(&mut mesh_path)
                        .hint_text("path to the .msh file")
                        .desired_width(f32::INFINITY),
                );
                if response.changed() {
                    if let Some(study) = write_document(&self.document).active_study_mut() {
                        study.mesh_path = mesh_path;
                    }
                    self.notify(Event::StudyChanged {
                        index: active_index,
                    });
                }
                ui.add_space(6.0);

                let mut changed = false;
                {
                    let mut document = write_document(&self.document);
                    if let Some(study) = document.active_study_mut() {
                        changed |= edit_map(
                            ui,
                            "Materials",
                            &mut study.materials,
                            &mut self.simulation.new_material,
                        );
                        changed |= edit_map(
                            ui,
                            "Boundary conditions",
                            &mut study.boundary_conditions,
                            &mut self.simulation.new_boundary,
                        );
                        changed |= edit_map(
                            ui,
                            "Solver parameters",
                            &mut study.solver_parameters,
                            &mut self.simulation.new_parameter,
                        );
                    }
                }
                if changed {
                    self.notify(Event::StudyChanged {
                        index: active_index,
                    });
                }

                ui.add_space(6.0);
                let validation = {
                    let document = read_document(&self.document);
                    document
                        .active_study()
                        .map(Study::validate)
                        .unwrap_or_else(|| Err("no active study".to_owned()))
                };
                if let Err(error) = &validation {
                    ui.colored_label(ERROR_COLOR, format!("Study is incomplete: {error}"));
                }

                ui.separator();
                self.run_panel(ui, active_index, validation.is_ok());
            });
    }

    fn run_panel(&mut self, ui: &mut egui::Ui, active_index: usize, valid: bool) {
        let running = matches!(&self.simulation.run, RunState::Running);
        let mut run_clicked = false;
        ui.horizontal(|ui| {
            run_clicked = ui
                .add_enabled(
                    valid && !running,
                    egui::Button::new(RichText::new("▶ Run study").strong()),
                )
                .clicked();
            if running {
                ui.spinner();
                ui.label("Solver running…");
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                ui.monospace(SIDECAR_URL);
            });
        });
        if run_clicked {
            self.start_run(active_index);
        }

        ui.add_space(4.0);
        match &self.simulation.run {
            RunState::Idle => {
                ui.label(
                    RichText::new("Run the active study to POST its JSON to the sidecar.").weak(),
                );
            }
            RunState::Running => {
                ui.label("Waiting for the sidecar answer…");
            }
            RunState::Done(result) => {
                let color = if result.succeeded() {
                    OK_COLOR
                } else {
                    ERROR_COLOR
                };
                ui.horizontal_wrapped(|ui| {
                    ui.colored_label(
                        color,
                        RichText::new(format!("Status: {}", result.status)).strong(),
                    );
                    ui.label(format!("Backend: {}", result.backend));
                    if let Some(iterations) = result.iterations {
                        ui.label(format!("Iterations: {iterations}"));
                    }
                    if let Some(id) = &result.id {
                        ui.label(format!("Id: {id}"));
                    }
                });
                if !result.outputs.is_empty() {
                    ui.label(RichText::new("Outputs").strong());
                    for output in &result.outputs {
                        ui.monospace(output);
                    }
                }
                if let Some(error) = &result.error {
                    ui.colored_label(ERROR_COLOR, error);
                }
            }
            RunState::HttpError { status, body } => {
                ui.colored_label(ERROR_COLOR, format!("Sidecar returned HTTP {status}"));
                if !body.trim().is_empty() {
                    ui.monospace(body);
                }
            }
            RunState::Unreachable(detail) => {
                ui.colored_label(ERROR_COLOR, "Sidecar unreachable");
                ui.label(format!("Could not reach {SIDECAR_URL}."));
                ui.label(
                    "Start it from the repository root: ./build-dealii/apps/fem_sidecar --http 8080",
                );
                ui.monospace(detail);
            }
            RunState::BadResponse(detail) => {
                ui.colored_label(ERROR_COLOR, "Unexpected sidecar answer");
                ui.monospace(detail);
            }
        }

        if let Some(posted) = &self.simulation.last_posted {
            egui::CollapsingHeader::new("Posted study JSON").show(ui, |ui| {
                ui.monospace(posted);
            });
        }
    }

    fn start_run(&mut self, active_index: usize) {
        let study_json = match read_document(&self.document).active_study_json() {
            Ok(json) => json,
            Err(error) => {
                self.simulation.run = RunState::BadResponse(error);
                return;
            }
        };
        let (sender, receiver) = std::sync::mpsc::channel();
        let posted = study_json.clone();
        std::thread::spawn(move || {
            let _ = sender.send(sidecar::post_study(&study_json));
        });
        self.simulation.receiver = Some(receiver);
        self.simulation.run = RunState::Running;
        self.simulation.last_posted = Some(posted);
        self.status
            .push(format!("Posted study #{active_index} to {SIDECAR_URL}"));
    }
}

/// Edits a string map in place: values are editable, entries removable and
/// new ones added from the `new_entry` pair. Returns whether anything changed.
fn edit_map(
    ui: &mut egui::Ui,
    title: &str,
    map: &mut BTreeMap<String, String>,
    new_entry: &mut (String, String),
) -> bool {
    let mut changed = false;
    ui.label(RichText::new(title).strong());
    egui::Grid::new(title)
        .num_columns(3)
        .spacing([8.0, 4.0])
        .striped(true)
        .show(ui, |ui| {
            let mut remove: Option<String> = None;
            for (name, value) in map.iter_mut() {
                ui.label(name.as_str());
                changed |= ui
                    .add(egui::TextEdit::singleline(value).desired_width(200.0))
                    .changed();
                if ui.small_button("✕").clicked() {
                    remove = Some(name.clone());
                }
                ui.end_row();
            }
            if let Some(name) = remove {
                map.remove(&name);
                changed = true;
            }
            ui.add(
                egui::TextEdit::singleline(&mut new_entry.0)
                    .hint_text("name")
                    .desired_width(120.0),
            );
            ui.add(
                egui::TextEdit::singleline(&mut new_entry.1)
                    .hint_text("value")
                    .desired_width(200.0),
            );
            if ui.small_button("Add").clicked() && !new_entry.0.trim().is_empty() {
                map.insert(new_entry.0.clone(), new_entry.1.clone());
                new_entry.0.clear();
                new_entry.1.clear();
                changed = true;
            }
            ui.end_row();
        });
    ui.add_space(4.0);
    changed
}
