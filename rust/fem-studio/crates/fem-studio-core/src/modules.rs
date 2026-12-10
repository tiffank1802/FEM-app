//! The simulation module catalogue.
//!
//! It mirrors `include/fem/modules/module_catalog.h` of the C++ workbench: the
//! same eight product-level modules, display names, categories and statuses.
//! The status is an implementation status, independent of the physics.

use serde::{Deserialize, Serialize};

/// One simulation module of the workbench.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ModuleId {
    StaticStructural,
    Modal,
    Thermal,
    Cfd,
    Electromagnetics,
    Acoustics,
    Multiphysics,
    Optimization,
}

/// Implementation status, independent from the physics feasibility.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ModuleStatus {
    Prototype,
    Planned,
}

impl ModuleStatus {
    pub fn label(self) -> &'static str {
        match self {
            Self::Prototype => "prototype",
            Self::Planned => "planned",
        }
    }
}

impl ModuleId {
    /// The catalogue in display order.
    pub const ALL: [ModuleId; 8] = [
        Self::StaticStructural,
        Self::Modal,
        Self::Thermal,
        Self::Cfd,
        Self::Electromagnetics,
        Self::Acoustics,
        Self::Multiphysics,
        Self::Optimization,
    ];

    /// The stable id used in study JSON.
    pub fn id(self) -> &'static str {
        match self {
            Self::StaticStructural => "static_structural",
            Self::Modal => "modal",
            Self::Thermal => "thermal",
            Self::Cfd => "cfd",
            Self::Electromagnetics => "electromagnetics",
            Self::Acoustics => "acoustics",
            Self::Multiphysics => "multiphysics",
            Self::Optimization => "optimization",
        }
    }

    pub fn display_name(self) -> &'static str {
        match self {
            Self::StaticStructural => "Static structural",
            Self::Modal => "Modal",
            Self::Thermal => "Thermal",
            Self::Cfd => "Fluid dynamics",
            Self::Electromagnetics => "Electromagnetics",
            Self::Acoustics => "Acoustics",
            Self::Multiphysics => "Multiphysics",
            Self::Optimization => "Optimization",
        }
    }

    pub fn category(self) -> &'static str {
        match self {
            Self::StaticStructural | Self::Modal => "Structures",
            Self::Thermal => "Thermal",
            Self::Cfd => "Fluids",
            Self::Electromagnetics => "Electromagnetics",
            Self::Acoustics => "Acoustics",
            Self::Multiphysics => "Multiphysics",
            Self::Optimization => "Optimization",
        }
    }

    pub fn status(self) -> ModuleStatus {
        match self {
            Self::StaticStructural => ModuleStatus::Prototype,
            _ => ModuleStatus::Planned,
        }
    }

    /// The pipeline steps shown in the study editor, as `(title, subtitle)`.
    pub fn steps(self) -> &'static [(&'static str, &'static str)] {
        match self {
            Self::StaticStructural => &[
                ("Geometry", "CAD · STEP"),
                ("Mesh", "Gmsh · MSH 2.2"),
                ("Materials", "Elasticity"),
                ("Boundary conditions", "Fixed · Load"),
                ("Solver", "deal.II"),
                ("Results", "VTU · Stress"),
            ],
            Self::Modal => &[
                ("Geometry", "CAD · STEP"),
                ("Mesh", "Gmsh · MSH 2.2"),
                ("Materials", "Elasticity"),
                ("Supports", "Fixed boundaries"),
                ("Modes", "Eigenvalue solver"),
                ("Results", "Frequencies · Mode shapes"),
            ],
            Self::Thermal => &[
                ("Geometry", "CAD · STEP"),
                ("Mesh", "Gmsh · MSH 2.2"),
                ("Materials", "Conductivity"),
                ("Thermal BCs", "Temperature · Flux · Convection"),
                ("Solver", "Steady · Transient"),
                ("Results", "Temperature field"),
            ],
            Self::Cfd => &[
                ("Geometry", "CAD · STEP"),
                ("Mesh", "Boundary layers"),
                ("Fluid properties", "Density · Viscosity"),
                ("Boundary conditions", "Inlet · Outlet · Wall"),
                ("Solver", "Stokes · Navier-Stokes"),
                ("Results", "Velocity · Pressure"),
            ],
            Self::Electromagnetics => &[
                ("Geometry", "CAD · STEP"),
                ("Mesh", "Gmsh · MSH 2.2"),
                ("Materials", "Conductivity · Permeability"),
                ("Excitation", "Current · Port"),
                ("Solver", "Maxwell"),
                ("Results", "Field · Impedance"),
            ],
            Self::Acoustics => &[
                ("Geometry", "CAD · STEP"),
                ("Mesh", "Gmsh · MSH 2.2"),
                ("Medium", "Density · Speed of sound"),
                ("Boundary conditions", "Impedance · Radiation"),
                ("Solver", "Helmholtz"),
                ("Results", "Pressure · SPL"),
            ],
            Self::Multiphysics => &[
                ("Geometry", "CAD · STEP"),
                ("Mesh", "Gmsh · MSH 2.2"),
                ("Physics coupling", "Thermal-structural · FSI"),
                ("Solver", "Partitioned · Monolithic"),
                ("Results", "Coupled fields"),
            ],
            Self::Optimization => &[
                ("Geometry", "CAD · STEP"),
                ("Mesh", "Gmsh · MSH 2.2"),
                ("Parameters", "Design variables"),
                ("Objective", "Compliance · Mass"),
                ("Optimizer", "SIMP · Gradient"),
                ("Results", "Optimized shape"),
            ],
        }
    }

    /// Parses a study JSON module id.
    pub fn from_id(id: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|module| module.id() == id)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn catalogue_is_stable_and_complete() {
        assert_eq!(ModuleId::ALL.len(), 8);
        let ids: Vec<&str> = ModuleId::ALL.iter().map(|module| module.id()).collect();
        assert_eq!(
            ids,
            [
                "static_structural",
                "modal",
                "thermal",
                "cfd",
                "electromagnetics",
                "acoustics",
                "multiphysics",
                "optimization",
            ]
        );
        for module in ModuleId::ALL {
            assert_eq!(ModuleId::from_id(module.id()), Some(module));
            assert!(!module.display_name().is_empty());
            assert!(module.steps().len() >= 5);
        }
        assert_eq!(ModuleId::from_id("nope"), None);
    }

    #[test]
    fn module_json_ids_are_snake_case() {
        for module in ModuleId::ALL {
            let json = serde_json::to_string(&module).unwrap();
            assert_eq!(json, format!("\"{}\"", module.id()));
            let parsed: ModuleId = serde_json::from_str(&json).unwrap();
            assert_eq!(parsed, module);
        }
    }

    #[test]
    fn status_mirrors_the_catalogue() {
        assert_eq!(ModuleId::StaticStructural.status(), ModuleStatus::Prototype);
        for module in ModuleId::ALL[1..].iter() {
            assert_eq!(module.status(), ModuleStatus::Planned);
        }
    }
}
