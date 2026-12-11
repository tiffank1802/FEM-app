//! SolidCraft plugin that hands a FEM study to the sidecar solver.
//!
//! Each manifest entry is one simulation module, except `create-study`, the
//! Simulation panel's single action, which runs the module named by its
//! `module` input. Running an entry:
//!
//! 1. exports the open design as STEP into the granted `fem-studies` folder
//!    with the app command `file.export_step`;
//! 2. writes `<study>.study.json` beside it, in the workbench's Study schema;
//! 3. leaves the solve to the FEM sidecar, which watches the folder and runs
//!    the parallel solver (see docs/solidcraft-integration.md).
//!
//! The plugin never runs the solver: the WebAssembly sandbox links no process,
//! socket or WASI API, and the solver is a native MPI program.

#![no_std]
#![feature(alloc_error_handler)]

extern crate alloc;

mod host;
mod json;
mod materials;
mod report;
mod result;
mod state;
mod study;
mod ui;

use alloc::collections::BTreeMap;
use alloc::format;
use alloc::string::String;
use host::PluginError;
use study::Study;

/// Folder grant the manifest requests; the user picks its folder at install.
const GRANT: &str = "fem-studies";

/// The one entry that is not a module: the Simulation panel's Create study
/// action. It takes `module` and runs that module's entry.
const CREATE_STUDY: &str = "create-study";

/// The workspace entries: hooks the host runs on entering and leaving the
/// Simulation workspace, and the Results panel's reload action.
const WORKSPACE_ENTER: &str = "workspace-enter";
const WORKSPACE_EXIT: &str = "workspace-exit";
const REFRESH_RESULTS: &str = "refresh-results";
const CREATE_REPORT: &str = "create-report";

/// The Solver tab's entries: they run SolidCraft's native FEM sidecar process
/// commands (`fem.sidecar_start`, `fem.sidecar_stop`, `fem.sidecar_status`).
const SIDECAR_START: &str = "sidecar-start";
const SIDECAR_STOP: &str = "sidecar-stop";
const SIDECAR_STATUS: &str = "sidecar-status";

/// The material library entries: `materials` filters the embedded library
/// (and keeps the search), `use-material` fills the Study form from it.
const LIST_MATERIALS: &str = "materials";
const USE_MATERIAL: &str = "use-material";

/// One simulation module: its manifest entry, the name the workbench shows,
/// the module id in the study document, and the defaults of its study.
struct ModuleSpec {
    entry: &'static str,
    label: &'static str,
    module: &'static str,
    material: &'static str,
    material_properties: &'static str,
    boundary_conditions: &'static str,
    solver_parameters: &'static str,
}

const MODULES: &[ModuleSpec] = &[
    ModuleSpec {
        entry: "static-structural",
        label: "Static structural",
        module: "static_structural",
        material: "steel",
        material_properties: "E=210 GPa; nu=0.3; rho=7850 kg/m3",
        boundary_conditions: "fixed=all",
        solver_parameters: "backend=dealii-elasticity; linear_solver=direct; tolerance=1e-8",
    },
    ModuleSpec {
        entry: "modal",
        label: "Modal",
        module: "modal",
        material: "steel",
        material_properties: "E=210 GPa; nu=0.3; rho=7850 kg/m3",
        boundary_conditions: "fixed=all",
        solver_parameters: "backend=dealii-modal; modes=10; tolerance=1e-8",
    },
    ModuleSpec {
        entry: "thermal",
        label: "Thermal",
        module: "thermal",
        material: "steel",
        material_properties: "k=45 W/(m K); rho=7850 kg/m3; cp=470 J/(kg K)",
        boundary_conditions: "temperature=20 degC",
        solver_parameters: "backend=dealii-thermal; analysis=steady",
    },
    ModuleSpec {
        entry: "acoustics",
        label: "Acoustics",
        module: "acoustics",
        material: "air",
        material_properties: "rho=1.204 kg/m3; c=343 m/s",
        boundary_conditions: "radiation=open",
        solver_parameters: "backend=dealii-acoustics; frequency=1000 Hz",
    },
    ModuleSpec {
        entry: "electromagnetics",
        label: "Electromagnetics",
        module: "electromagnetics",
        material: "copper",
        material_properties: "sigma=5.96e7 S/m; mu_r=1",
        boundary_conditions: "current=1 A",
        solver_parameters: "formulation=A; frequency=50 Hz",
    },
    ModuleSpec {
        entry: "cfd",
        label: "Fluid dynamics",
        module: "cfd",
        material: "air",
        material_properties: "rho=1.204 kg/m3; mu=1.81e-5 Pa s",
        boundary_conditions: "inlet=1 m/s; outlet=0 Pa",
        solver_parameters: "backend=dealii-stokes; solver=stokes",
    },
    ModuleSpec {
        entry: "multiphysics",
        label: "Multiphysics",
        module: "multiphysics",
        material: "steel",
        material_properties: "E=210 GPa; nu=0.3; rho=7850 kg/m3; k=45 W/(m K)",
        boundary_conditions: "fixed=all; temperature=20 degC",
        solver_parameters: "backend=dealii-cht; coupling=partitioned",
    },
    ModuleSpec {
        entry: "optimization",
        label: "Optimization",
        module: "optimization",
        material: "steel",
        material_properties: "E=210 GPa; nu=0.3",
        boundary_conditions: "fixed=all; load=top",
        solver_parameters: "objective=compliance; volume_fraction=0.4; iterations=50",
    },
];

fn module_for(entry: &str) -> Option<&'static ModuleSpec> {
    MODULES.iter().find(|spec| spec.entry == entry)
}

/// Resolve the `module` input by manifest entry or by the workbench name, so
/// the panel's choice field and a script can both name it.
fn module_named(name: &str) -> Option<&'static ModuleSpec> {
    MODULES.iter().find(|spec| {
        spec.entry.eq_ignore_ascii_case(name) || spec.label.eq_ignore_ascii_case(name)
    })
}

/// One optional non-empty string parameter; a present non-string member is
/// refused, and an empty string means "not given", so a cleared dialog field
/// falls back to the default instead of failing.
fn string_param(params: &json::Json, key: &str) -> Result<Option<String>, PluginError> {
    match params.get(key) {
        None => Ok(None),
        Some(value) => value
            .as_str()
            .map(|text| {
                if text.is_empty() {
                    None
                } else {
                    Some(String::from(text))
                }
            })
            .ok_or_else(|| PluginError::invalid_input(key, "must be text (put it in quotes)")),
    }
}

/// A number parameter: `None` when absent, the number when given.
pub(crate) fn number_param(params: &json::Json, key: &str) -> Result<Option<f64>, PluginError> {
    match params.get(key) {
        None => Ok(None),
        Some(value) => value.as_number().map(Some).ok_or_else(|| PluginError::invalid_input(key, "must be a number")),
    }
}

/// The panel event the host wraps around an entry run from a widget:
/// `{"approval": ..., "params": <ui-event>, "ui_event": <ui-event>}`.
fn panel_event(params: &json::Json) -> Option<&json::Json> {
    params.get("ui_event").or_else(|| params.get("params"))
}

/// The text a `value` variant carries in the event JSON (`{"text": "..."}`).
fn event_text(event: &json::Json) -> Option<String> {
    let members = event.get("value")?.as_object()?;
    members.get("text")?.as_str().map(String::from)
}

/// The text of an event for `path`, when it is the one that changed.
fn event_value_for(event: &json::Json, path: &str) -> Option<String> {
    if event.get("path")?.as_str()? != path {
        return None;
    }
    event_text(event)
}

/// The module a Modules list row names: rows are the catalogue order.
fn event_row_module(event: &json::Json) -> Option<&'static ModuleSpec> {
    if event.get("path")?.as_str()? != "/modules" {
        return None;
    }
    let index = event.get("row")?.as_str()?.parse::<usize>().ok()?;
    MODULES.get(index)
}

/// The workspace a hook was called for: the host passes it as
/// `{"workspace": id}`; a ribbon press passes the event instead.
fn workspace_param(params: &json::Json) -> Result<String, PluginError> {
    Ok(string_param(params, "workspace")?
        .or_else(|| panel_event(params).and_then(event_text))
        .unwrap_or_else(|| String::from(ui::WORKSPACE_ID)))
}

/// A study name safe as one file name inside the granted folder.
fn sanitise(name: &str) -> Result<String, PluginError> {
    let valid = !name.is_empty()
        && name.len() <= 64
        && !name.starts_with('.')
        && name != "."
        && name != ".."
        && name
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'-' | b'_' | b'.'));
    if valid {
        Ok(String::from(name))
    } else {
        Err(PluginError::invalid_input(
            "study_name",
            "The study name must be 1 to 64 characters: letters, digits, '-', '_' or '.', and it cannot start with '.'.",
        ))
    }
}

/// A path safe as a relative file name inside the granted folder: plain
/// components only, no root, `..`, empty part or hidden name (the host refuses
/// those too, this names the field before the call).
fn relative_path(path: &str) -> Result<String, PluginError> {
    let valid = !path.is_empty()
        && path.len() <= 128
        && path.split('/').all(|part| {
            !part.is_empty()
                && part != "."
                && part != ".."
                && !part.starts_with('.')
                && part
                    .bytes()
                    .all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'-' | b'_' | b'.'))
        });
    if valid {
        Ok(String::from(path))
    } else {
        Err(PluginError::invalid_input(
            "result_path",
            "The result file must be a relative path inside the granted folder, at most 128 characters: letters, digits, '-', '_' and '.', with '/' between folders and no hidden names.",
        ))
    }
}

/// The result file `refresh-results` reads: the `result_path` input, or
/// `<study>.result.json` for the `study_name` input (default
/// `static-structural`). A field change arrives as a panel event, so its value
/// counts too: editing the Results form's file field refreshes that file.
fn result_path_param(params: &json::Json) -> Result<String, PluginError> {
    let event = panel_event(params);
    if let Some(path) = string_param(params, "result_path")?
        .or_else(|| event.and_then(|event| event_value_for(event, "/results/result_path")))
    {
        return relative_path(&path);
    }
    let study_name = string_param(params, "study_name")?
        .or_else(|| event.and_then(|event| event_value_for(event, "/study/study_name")))
        .unwrap_or_else(|| String::from("static-structural"));
    relative_path(&format!("{}.result.json", sanitise(&study_name)?))
}

/// Parse `name=value; other=value` text into the study's opaque string map.
fn parse_pairs(text: &str, field: &str) -> Result<BTreeMap<String, String>, PluginError> {
    let mut entries = BTreeMap::new();
    for part in text.split([';', '\n']) {
        let part = part.trim();
        if part.is_empty() {
            continue;
        }
        let Some((name, value)) = part.split_once('=') else {
            return Err(PluginError::invalid_input(
                field,
                format!("'{part}' has no '=': write name=value, for example fixed=all"),
            ));
        };
        let (name, value) = (name.trim(), value.trim());
        if name.is_empty() || value.is_empty() {
            return Err(PluginError::invalid_input(
                field,
                format!("'{part}' is missing a name or a value: write name=value"),
            ));
        }
        entries.insert(String::from(name), String::from(value));
    }
    Ok(entries)
}

/// The work of one entry: export STEP, then write the study document.
fn run(entry: &str, params_text: &str) -> Result<String, PluginError> {
    let params = json::parse(params_text)
        .map_err(|reason| PluginError::invalid_input("params", format!("not valid JSON: {reason}")))?;

    // The workspace entries update panels only; they never resolve a module.
    match entry {
        SIDECAR_START => return ui::sidecar_start(&params),
        SIDECAR_STOP => return ui::sidecar_stop(),
        SIDECAR_STATUS => return ui::sidecar_status(),
        WORKSPACE_ENTER => return ui::workspace_enter(&workspace_param(&params)?),
        WORKSPACE_EXIT => return ui::workspace_exit(&workspace_param(&params)?),
        REFRESH_RESULTS => return ui::refresh_results(&result_path_param(&params)?),
        CREATE_REPORT => return ui::create_report(&params),
        LIST_MATERIALS => return ui::list_materials(&params),
        USE_MATERIAL => return ui::use_material(&params),
        _ => {}
    }

    // The state the last session saved in this design: it fills the fields the
    // caller left out, and the study just written updates it.
    let saved = ui::saved_state();

    // `create-study` is the panel's single action: it names its module instead
    // of being one. Every other entry is one module.
    let spec = if entry == CREATE_STUDY {
        let event = panel_event(&params);
        let name = string_param(&params, "module")?
            .or_else(|| event.and_then(event_row_module).map(|spec| String::from(spec.entry)))
            .or_else(|| event.and_then(|event| event_value_for(event, "/study/module")))
            .or_else(|| {
                saved
                    .as_ref()
                    .filter(|saved| module_named(&saved.module).is_some())
                    .map(|saved| saved.module.clone())
            })
            .unwrap_or_else(|| String::from("static-structural"));
        module_named(&name).ok_or_else(|| {
            PluginError::invalid_input(
                "module",
                format!(
                    "'{name}' is not a simulation module: choose static-structural, modal, thermal, cfd, \
                     electromagnetics, acoustics, multiphysics or optimization"
                ),
            )
        })?
    } else {
        module_for(entry).ok_or_else(|| {
            PluginError::invalid_input(
                "entry",
                format!("'{entry}' is not a command of this plugin"),
            )
        })?
    };

    // One study field: an explicit parameter wins, then the value the panel
    // event carries, then the state saved for this module, then the default.
    let field = |key: &str| -> Result<Option<String>, PluginError> {
        Ok(string_param(&params, key)?.or_else(|| {
            panel_event(&params).and_then(|event| event_value_for(event, &format!("/study/{key}")))
        }))
    };
    let saved_for = saved.as_ref().filter(|saved| saved.module == spec.entry);
    let remembered = |key: fn(&state::WorkspaceState) -> &String| -> Option<String> {
        saved_for
            .map(|saved| key(saved).clone())
            .filter(|value| !value.is_empty())
    };
    let study_name =
        field("study_name")?.unwrap_or_else(|| String::from(spec.entry));
    let stem = sanitise(&study_name)?;
    let material = field("material")?
        .or_else(|| remembered(|saved| &saved.material))
        .unwrap_or_else(|| String::from(spec.material));
    let material_properties = field("material_properties")?
        .or_else(|| remembered(|saved| &saved.material_properties))
        .unwrap_or_else(|| String::from(spec.material_properties));
    let boundary_conditions = field("boundary_conditions")?
        .or_else(|| remembered(|saved| &saved.boundary_conditions))
        .unwrap_or_else(|| String::from(spec.boundary_conditions));
    let solver_parameters = field("solver_parameters")?
        .or_else(|| remembered(|saved| &saved.solver_parameters))
        .unwrap_or_else(|| String::from(spec.solver_parameters));
    let mesh_path = field("mesh_path")?
        .or_else(|| remembered(|saved| &saved.mesh_path))
        .unwrap_or_else(|| format!("{stem}.msh"));

    // What the workspace keeps of this run, captured before the strings move
    // into the study.
    let mut record = state::WorkspaceState {
        module: String::from(spec.entry),
        study_name: stem.clone(),
        mesh_path: mesh_path.clone(),
        material: material.clone(),
        material_properties: material_properties.clone(),
        boundary_conditions: boundary_conditions.clone(),
        solver_parameters: solver_parameters.clone(),
        last_result: String::new(),
        material_search: saved
            .as_ref()
            .map(|saved| saved.material_search.clone())
            .unwrap_or_default(),
    };

    let mut materials = BTreeMap::new();
    materials.insert(material, material_properties);

    let study = Study {
        module: spec.module,
        mesh_path,
        materials,
        boundary_conditions: parse_pairs(&boundary_conditions, "boundary_conditions")?,
        solver_parameters: parse_pairs(&solver_parameters, "solver_parameters")?,
    };
    study
        .validate()
        .map_err(|reason| PluginError::invalid_input("study", reason))?;

    let step_file = format!("{stem}.step");
    let study_file = format!("{stem}.study.json");

    host::progress(0.05, "Exporting the design as STEP");
    host::commands_run(
        "file.export_step",
        &format!(
            "{{\"path\":{}}}",
            json::quoted(&format!("grant:{GRANT}/{step_file}"))
        ),
    )?;

    if host::cancelled() {
        return Err(PluginError::Cancelled);
    }

    host::progress(0.6, "Writing the study document");
    let study_json = study.to_json();
    host::files_write_file(GRANT, &study_file, study_json.as_bytes())?;

    // The workspace panels show the latest handoff; the solver owns the rest.
    ui::note_study(&study_file, spec.module);
    record.last_result = study_file.clone();
    let state_status = ui::remember_study(&record);

    host::log(
        1,
        &format!("FEM study {study_file} written for module {}", spec.module),
    );
    host::progress(1.0, "Study queued for the FEM sidecar");

    Ok(format!(
        "{{\"module\":{},\"status\":\"queued-for-fem-sidecar\",\"step\":{},\"study\":{},\"mesh\":{},\"material\":{},\"material_properties\":{},\"state\":{}}}",
        json::quoted(spec.module),
        json::quoted(&step_file),
        json::quoted(&study_file),
        json::quoted(&study.mesh_path),
        json::quoted(&record.material),
        json::quoted(&record.material_properties),
        json::quoted(state_status),
    ))
}

/// The component's only export, `craft:plugin/entry@0.2.0#execute`.
///
/// The canonical ABI returns an indirect result as a pointer to a return area
/// the callee allocates; `host::finish` builds it.
#[export_name = "craft:plugin/entry@0.2.0#execute"]
pub extern "C" fn execute(
    entry_ptr: *const u8,
    entry_len: usize,
    params_ptr: *const u8,
    params_len: usize,
) -> *mut u8 {
    let entry = host::exported_string(entry_ptr, entry_len);
    let params = host::exported_string(params_ptr, params_len);
    host::finish(run(&entry, &params))
}

// The `ui-provider` exports the host calls for the Simulation panel. The panel
// is static, so `describe` builds the declarations and the event hooks accept
// everything: the widgets the panel declares (text and buttons) either have no
// action or run their entry themselves.
//
// `on-event` takes `ui-event` flattened: two string pairs, the event case, two
// more string pairs, `option<string>` row and `option<value>` (a case, an i64
// and an i32 after joining the value variant's cases). It returns a pointer to
// its return area, as `execute` does.

#[export_name = "craft:plugin/ui-provider@0.2.0#describe"]
pub extern "C" fn describe() -> *mut u8 {
    ui::declarations()
}

#[export_name = "craft:plugin/ui-provider@0.2.0#on-event"]
pub extern "C" fn on_event(
    _panel_ptr: i32,
    _panel_len: i32,
    _event: i32,
    _path_ptr: i32,
    _path_len: i32,
    _row_case: i32,
    _row_ptr: i32,
    _row_len: i32,
    _value_case: i32,
    _value_case_inner: i32,
    _value_number: i64,
    _value_text_len: i32,
) -> *mut u8 {
    host::finish_unit(Ok(()))
}

#[export_name = "craft:plugin/ui-provider@0.2.0#on-enter"]
pub extern "C" fn on_enter(workspace_ptr: *const u8, workspace_len: usize) -> *mut u8 {
    // Reserved: the host runs a workspace's hooks as the read entries its
    // workspace-spec names, not through this export. Kept coherent for a host
    // that calls it.
    let workspace = host::exported_string(workspace_ptr, workspace_len);
    host::finish_unit(ui::workspace_enter(&workspace).map(|_| ()))
}

#[export_name = "craft:plugin/ui-provider@0.2.0#on-exit"]
pub extern "C" fn on_exit(workspace_ptr: *const u8, workspace_len: usize) -> *mut u8 {
    let workspace = host::exported_string(workspace_ptr, workspace_len);
    host::finish_unit(ui::workspace_exit(&workspace).map(|_| ()))
}

#[panic_handler]
fn panic(_info: &core::panic::PanicInfo) -> ! {
    core::arch::wasm32::unreachable()
}

#[alloc_error_handler]
fn allocation_failed(_layout: core::alloc::Layout) -> ! {
    core::arch::wasm32::unreachable()
}
