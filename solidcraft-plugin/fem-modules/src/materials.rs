//! The material library embedded in the plugin.
//!
//! Ten engineering materials with the properties a FEM study needs, as
//! compile-time data: no file is read and nothing is fetched at run time.
//! Units follow the solver's conventions:
//!
//! - Young's modulus `E` in MPa (the solver's `E=210000` is steel);
//! - Poisson ratio `nu` dimensionless;
//! - density `rho` in kg/m3;
//! - thermal conductivity `k` in W/(m K);
//! - specific heat `cp` in J/(kg K);
//! - dynamic viscosity `mu` in Pa s, for fluids only.
//!
//! Fluids have no Young's modulus or Poisson ratio: they are not elastic
//! solids, so those fields are absent (`None`) rather than a made-up zero.
//! The properties card one material writes depends on the study module: a
//! structural study gets `E`/`nu`/`rho`, a thermal one `k`/`rho`/`cp`, a fluid
//! dynamics one `rho`/`mu`, matching the module defaults in `lib.rs`.

use alloc::format;
use alloc::string::String;
use alloc::vec::Vec;

/// One material of the embedded library.
pub struct Material {
    /// The library name, unique and matched ignoring case.
    pub name: &'static str,
    /// The group the Materials panel lists it under.
    pub category: &'static str,
    /// Young's modulus in MPa; absent for fluids.
    pub youngs_modulus_mpa: Option<f64>,
    /// Poisson ratio; absent for fluids.
    pub poisson: Option<f64>,
    /// Density in kg/m3.
    pub density: f64,
    /// Thermal conductivity in W/(m K).
    pub thermal_conductivity: f64,
    /// Specific heat in J/(kg K).
    pub specific_heat: f64,
    /// Dynamic viscosity in Pa s; fluids only.
    pub dynamic_viscosity: Option<f64>,
}

/// The library, grouped by category in display order. Values are typical
/// room-temperature engineering data; a real design should use its supplier's
/// numbers when they matter.
pub const MATERIALS: &[Material] = &[
    // Metals.
    Material {
        name: "steel",
        category: "Metals",
        youngs_modulus_mpa: Some(210000.0),
        poisson: Some(0.3),
        density: 7850.0,
        thermal_conductivity: 45.0,
        specific_heat: 470.0,
        dynamic_viscosity: None,
    },
    Material {
        name: "stainless steel",
        category: "Metals",
        youngs_modulus_mpa: Some(193000.0),
        poisson: Some(0.29),
        density: 8000.0,
        thermal_conductivity: 16.0,
        specific_heat: 500.0,
        dynamic_viscosity: None,
    },
    Material {
        name: "aluminium",
        category: "Metals",
        youngs_modulus_mpa: Some(69000.0),
        poisson: Some(0.33),
        density: 2700.0,
        thermal_conductivity: 237.0,
        specific_heat: 897.0,
        dynamic_viscosity: None,
    },
    Material {
        name: "copper",
        category: "Metals",
        youngs_modulus_mpa: Some(110000.0),
        poisson: Some(0.34),
        density: 8960.0,
        thermal_conductivity: 401.0,
        specific_heat: 385.0,
        dynamic_viscosity: None,
    },
    Material {
        name: "titanium",
        category: "Metals",
        youngs_modulus_mpa: Some(105000.0),
        poisson: Some(0.34),
        density: 4506.0,
        thermal_conductivity: 21.9,
        specific_heat: 520.0,
        dynamic_viscosity: None,
    },
    Material {
        name: "cast iron",
        category: "Metals",
        youngs_modulus_mpa: Some(100000.0),
        poisson: Some(0.26),
        density: 7200.0,
        thermal_conductivity: 52.0,
        specific_heat: 460.0,
        dynamic_viscosity: None,
    },
    // Non-metals.
    Material {
        name: "concrete",
        category: "Non-metals",
        youngs_modulus_mpa: Some(30000.0),
        poisson: Some(0.2),
        density: 2400.0,
        thermal_conductivity: 1.7,
        specific_heat: 880.0,
        dynamic_viscosity: None,
    },
    // Fluids.
    Material {
        name: "air",
        category: "Fluids",
        youngs_modulus_mpa: None,
        poisson: None,
        density: 1.204,
        thermal_conductivity: 0.026,
        specific_heat: 1005.0,
        dynamic_viscosity: Some(1.81e-5),
    },
    Material {
        name: "water",
        category: "Fluids",
        youngs_modulus_mpa: None,
        poisson: None,
        density: 1000.0,
        thermal_conductivity: 0.6,
        specific_heat: 4182.0,
        dynamic_viscosity: Some(1.002e-3),
    },
    Material {
        name: "oil",
        category: "Fluids",
        youngs_modulus_mpa: None,
        poisson: None,
        density: 870.0,
        thermal_conductivity: 0.145,
        specific_heat: 1900.0,
        dynamic_viscosity: Some(0.03),
    },
];

/// Other spellings accepted for a library name.
const ALIASES: &[(&str, &str)] = &[("aluminum", "aluminium"), ("stainless", "stainless steel")];

impl Material {
    /// The `material_properties` card for a study of `module` (an entry id),
    /// as `name=value; name=value` pairs the study parser accepts.
    ///
    /// The keys are the ones that module's solver reads: `E`, `nu` and `rho`
    /// for a structural study, `k`, `rho` and `cp` for a thermal one, `rho`
    /// and `mu` for fluid dynamics. Multiphysics adds `k` to the structural
    /// card. A fluid in a structural study gets its fluid card instead: there
    /// is no Young's modulus to write.
    pub fn properties(&self, module: &str) -> String {
        let mut parts: Vec<String> = Vec::new();
        match module {
            "thermal" => {
                parts.push(format!("k={} W/(m K)", self.thermal_conductivity));
                parts.push(format!("rho={} kg/m3", self.density));
                parts.push(format!("cp={} J/(kg K)", self.specific_heat));
                return parts.join("; ");
            }
            "cfd" => {
                parts.push(format!("rho={} kg/m3", self.density));
                if let Some(mu) = self.dynamic_viscosity {
                    parts.push(format!("mu={} Pa s", mu));
                }
                return parts.join("; ");
            }
            _ => {}
        }
        match (self.youngs_modulus_mpa, self.poisson) {
            (Some(e), Some(nu)) => {
                parts.push(format!("E={e} MPa"));
                parts.push(format!("nu={nu}"));
                parts.push(format!("rho={} kg/m3", self.density));
                if module == "multiphysics" {
                    parts.push(format!("k={} W/(m K)", self.thermal_conductivity));
                }
            }
            _ => {
                parts.push(format!("rho={} kg/m3", self.density));
                if let Some(mu) = self.dynamic_viscosity {
                    parts.push(format!("mu={mu} Pa s"));
                }
                if module == "multiphysics" {
                    parts.push(format!("k={} W/(m K)", self.thermal_conductivity));
                }
            }
        }
        parts.join("; ")
    }

    /// The one-line description under a row of the Materials panel: the
    /// category and the properties the solver may read.
    pub fn summary(&self) -> String {
        let mut text = String::from(self.category);
        text.push_str(" - ");
        if let (Some(e), Some(nu)) = (self.youngs_modulus_mpa, self.poisson) {
            text.push_str(&format!("E={e} MPa, nu={nu}, "));
        }
        text.push_str(&format!(
            "rho={} kg/m3, k={} W/(m K), cp={} J/(kg K)",
            self.density, self.thermal_conductivity, self.specific_heat
        ));
        if let Some(mu) = self.dynamic_viscosity {
            text.push_str(&format!(", mu={mu} Pa s"));
        }
        text
    }
}

/// The material named `name`, ignoring case and surrounding spaces, or one of
/// its aliases.
pub fn find(name: &str) -> Option<&'static Material> {
    let name = name.trim();
    if let Some(material) = MATERIALS.iter().find(|material| material.name.eq_ignore_ascii_case(name)) {
        return Some(material);
    }
    ALIASES
        .iter()
        .find(|(alias, _)| alias.eq_ignore_ascii_case(name))
        .and_then(|(_, target)| MATERIALS.iter().find(|material| material.name == *target))
}

/// The materials whose name or category contains `search`, ignoring case,
/// in library order (so a category's materials stay together). An empty
/// search matches everything.
pub fn matching(search: &str) -> Vec<&'static Material> {
    let needle = search.trim().to_ascii_lowercase();
    MATERIALS
        .iter()
        .filter(|material| {
            needle.is_empty()
                || material.name.to_ascii_lowercase().contains(&needle)
                || material.category.to_ascii_lowercase().contains(&needle)
        })
        .collect()
}

/// The library names in display order, for an error message.
pub fn names() -> String {
    let names: Vec<&str> = MATERIALS.iter().map(|material| material.name).collect();
    names.join(", ")
}
