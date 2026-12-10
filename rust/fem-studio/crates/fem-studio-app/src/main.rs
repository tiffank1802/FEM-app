//! FEM Studio: a four-workspace desktop skeleton on egui.

mod app;
mod sidecar;
mod workspaces;

fn main() -> eframe::Result {
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_inner_size([1360.0, 860.0])
            .with_min_inner_size([960.0, 600.0])
            .with_title("FEM Studio"),
        ..Default::default()
    };
    eframe::run_native(
        "FEM Studio",
        options,
        Box::new(|cc| Ok(Box::new(app::StudioApp::new(cc)))),
    )
}
