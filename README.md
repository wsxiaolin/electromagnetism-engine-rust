# Electromagnetism Engine (Rust)

A data-only Rust core for electric and magnetic fields, forces, torques, and field-line traces. The crate builds to WebAssembly and exports a JSON-in/JSON-out JavaScript API. It is a new standalone project: it has no Unity or frontend dependencies.

## Supported components

The input follows the Physics Lab component names and defaults for the eight requested elements.

| Component | JSON input | Default behavior |
| --- | --- | --- |
| Positive Charge | `charges[].modelId` | `+1e-7 C` |
| Negative Charge | `charges[].modelId` | `-1e-7 C` |
| Positive Test Charge | `charges[].modelId` | `+1e-12 C` |
| Negative Test Charge | `charges[].modelId` | `-1e-12 C` |
| Uniform Electric Field | `uniformElectricField` | `1000 V/m`, angle `0°`, along `+Z` |
| Bar Magnet | `barMagnets[]` | Total moment `1 A·m²`, length `6 m`, 10 dipole segments along `+Y` |
| Compass | `compasses[]` | A `1 A·m²` probe pointed along `+Z`; it does not produce a magnetic field |
| Uniform Magnetic Field | `uniformMagneticField` | `1000 T`, direction `+1`, along `-Y` |

Unity's electric-field calculation ignores source charges whose magnitude is at most `1e-10 C`. The default test charges still receive electric and magnetic forces, but do not contribute to electric-field samples. Field lines start at positions explicitly supplied by the caller.

The engine computes point-charge electric fields, point-dipole magnetic fields, Lorentz force `q(E + v × B)`, magnetic-dipole force and torque, compass torque, and Euler, midpoint, or RK4 field-line traces. Magnetic dipole gradients use an analytic derivative. A configurable minimum distance keeps point-source calculations finite near a source.

## Build for WebAssembly

Install the Rust target and the `wasm-bindgen` command once. The CLI version must match the version in `Cargo.lock` (`0.2.130`):

```sh
rustup target add wasm32-unknown-unknown
cargo install wasm-bindgen-cli --version 0.2.130 --locked --jobs 2
```

Build the browser-loadable package:

```sh
sh scripts/build-wasm.sh
```

The script checks that `wasm-bindgen` CLI is exactly `0.2.130`, then runs a locked release build for `wasm32-unknown-unknown` and writes the browser `--target web` bindings and `.wasm` file into `pkg/`. This repository contains the engine and bindings only, with no web application.

A browser host can load it like this:

```js
import init, { run_json, version } from "./pkg/electromagnetism_engine.js";

await init();
console.log(version());
const result = JSON.parse(run_json(JSON.stringify(request)));
```

Native Rust callers can use `process_json(&str)` from the library.

## Tests and CI

Run the focused JSON API regression tests locally with:

```sh
cargo test --locked
```

GitHub Actions runs these tests for pushes and pull requests, including pushes to `main`. The same low-resource job builds the browser WASM package using the pinned `wasm-bindgen-cli` version and uploads `pkg/` as the `electromagnetism-engine-wasm` artifact. The artifact is retained for 7 days and can be downloaded by downstream Web CI jobs.

## JSON request

Vectors are `[x, y, z]` arrays in SI coordinates. IDs are unsigned integers; an omitted `bodyId` defaults to `id`. Fields may be omitted. Omitting a uniform-field object disables that field, while `{}` enables its Unity defaults.

```json
{
  "charges": [
    {
      "id": 1,
      "modelId": "Positive Charge",
      "position": [0.0, 0.0, 0.0]
    },
    {
      "id": 2,
      "modelId": "Positive Test Charge",
      "position": [0.0, 0.0, 0.5],
      "velocity": [0.0, 0.0, 0.0]
    }
  ],
  "barMagnets": [
    {
      "id": 10,
      "position": [0.0, 0.0, 0.0],
      "axis": [0.0, 1.0, 0.0]
    }
  ],
  "compasses": [
    {
      "id": 20,
      "position": [0.5, 0.0, 0.0],
      "direction": [0.0, 0.0, 1.0]
    }
  ],
  "uniformElectricField": {},
  "uniformMagneticField": null,
  "fieldQueries": [
    { "position": [0.25, 0.0, 0.0] }
  ],
  "fieldLines": [
    {
      "field": "electric",
      "start": [0.02, 0.0, 0.0],
      "direction": 1.0
    }
  ]
}
```

Charge entries require `id`, `modelId`, and `position`. The accepted `modelId` values are exactly `Positive Charge`, `Negative Charge`, `Positive Test Charge`, and `Negative Test Charge`. Set `chargeC` to override the default charge. A charge may also provide `bodyId` and `velocity`.

Bar magnets accept `position`, `axis`, `lengthM`, `strengthAm2`, and `segmentCount`. Their force response contains one sample per dipole segment; sum entries with the same `bodyId` to obtain a rigid-body total. Compasses accept `position`, `direction`, and `strengthAm2`, and return torque only.

A field query accepts `position` and optional `excludeBodyId`. A field-line request accepts `field` (`electric` or `magnetic`), `start`, optional `direction`, `excludeBodyId`, and an optional `config`. The config supports `integrator` (`euler`, `midpoint`, `rungeKutta4`, or `rk4`), step and stopping parameters, plus optional axis-aligned `bounds`.

`minimumDistanceM` optionally overrides the point-source softening distance. Its default is `1e-6 m`.

## JSON response

The response contains:

- `engineVersion`
- `fieldQueries`, each with `position`, `electricFieldVPerM`, and `magneticFieldTesla`
- `fieldLines`, each with the requested field, direction, and an array of 3D points
- `forces`, containing `kind`, IDs, `position`, `forceN`, `torqueNm`, and `valid`

`forces` are physical force and torque samples. The host is responsible for integrating object motion, applying constraints and collisions, and rendering the result. The crate does not include Unity rigid-body simulation, collision handling, or frontend code.
