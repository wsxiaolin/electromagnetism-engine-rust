//! Data-only electromagnetic field and force calculations.
//!
//! The crate has no Unity, renderer, DOM, or frontend dependency. Its JSON
//! entry point is also exported through `wasm-bindgen` on `wasm32`.

pub mod api;
pub mod field_lines;
pub mod math;
pub mod physics;

pub use api::process_json;
pub use math::Vec3;
pub use physics::{
    BarMagnet, Charge, CompassProbe, ForceSample, ForceTargetKind, MagneticDipole, UniformFields,
    World,
};

/// Process one JSON request and return a JSON response. This same function is
/// available to native Rust hosts; WebAssembly hosts can call `run_json`.
pub const ENGINE_VERSION: &str = env!("CARGO_PKG_VERSION");

#[cfg(target_arch = "wasm32")]
mod wasm_api {
    use wasm_bindgen::prelude::*;

    /// Runs a stateless field, force, and field-line request encoded as JSON.
    #[wasm_bindgen]
    pub fn run_json(input: &str) -> Result<String, JsValue> {
        crate::api::process_json(input).map_err(|error| JsValue::from_str(&error))
    }

    /// Returns the engine crate version.
    #[wasm_bindgen]
    pub fn version() -> String {
        crate::ENGINE_VERSION.to_owned()
    }
}
