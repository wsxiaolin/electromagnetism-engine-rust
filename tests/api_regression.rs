use electromagnetism_engine_rust::process_json;
use serde_json::Value;

fn response(request: &str) -> Value {
    let output = process_json(request).expect("request should be accepted");
    serde_json::from_str(&output).expect("response should be valid JSON")
}

fn assert_vector_close(actual: &Value, expected: [f64; 3], tolerance: f64) {
    let actual = actual.as_array().expect("vector should be a JSON array");
    assert_eq!(actual.len(), 3);

    for (component, expected) in actual.iter().zip(expected) {
        let actual = component.as_f64().expect("vector components should be numbers");
        assert!(
            (actual - expected).abs() <= tolerance,
            "expected {expected}, got {actual}"
        );
    }
}

#[test]
fn uniform_electric_field_defaults_and_angle_map_to_expected_vectors() {
    let defaults = response(
        r#"{"uniformElectricField":{},"fieldQueries":[{"position":[0,0,0]}]}"#,
    );
    assert_vector_close(
        &defaults["fieldQueries"][0]["electricFieldVPerM"],
        [0.0, 0.0, 1000.0],
        1.0e-12,
    );

    let rotated = response(
        r#"{"uniformElectricField":{"strengthVPerM":20,"angleDegrees":90},"fieldQueries":[{"position":[0,0,0]}]}"#,
    );
    assert_vector_close(
        &rotated["fieldQueries"][0]["electricFieldVPerM"],
        [20.0, 0.0, 0.0],
        1.0e-12,
    );
}

#[test]
fn positive_point_charge_field_and_negative_test_charge_force_have_expected_signs() {
    let result = response(
        r#"{
            "charges":[
                {"id":1,"modelId":"Positive Charge","position":[0,0,0]},
                {"id":2,"modelId":"Negative Test Charge","position":[0,0,1]}
            ],
            "fieldQueries":[{"position":[0,0,1]}]
        }"#,
    );

    let electric_field = &result["fieldQueries"][0]["electricFieldVPerM"];
    let field_z = electric_field[2].as_f64().expect("field z should be numeric");
    assert!(field_z > 0.0, "positive source charge should point +Z: {electric_field}");
    assert_eq!(electric_field[0].as_f64(), Some(0.0));
    assert_eq!(electric_field[1].as_f64(), Some(0.0));

    let force = result["forces"]
        .as_array()
        .expect("forces should be an array")
        .iter()
        .find(|force| force["id"].as_u64() == Some(2))
        .expect("response should include the negative test charge force");
    let force_z = force["forceN"][2]
        .as_f64()
        .expect("force z should be numeric");
    assert!(force_z < 0.0, "negative charge should feel force -Z: {force}");
}

#[test]
fn invalid_models_segment_counts_and_malformed_schema_return_errors() {
    let invalid_model = process_json(
        r#"{"charges":[{"id":1,"modelId":"not-a-charge","position":[0,0,0]}]}"#,
    )
    .expect_err("unknown charge model should be rejected");
    assert!(invalid_model.contains("unsupported charge modelId"));

    let invalid_segments = process_json(
        r#"{"barMagnets":[{"id":1,"position":[0,0,0],"segmentCount":0}]}"#,
    )
    .expect_err("zero magnet segments should be rejected");
    assert!(invalid_segments.contains("segmentCount greater than zero"));

    let malformed_schema = process_json(r#"{"fieldQueries":[{"position":[0,1]}]}"#)
        .expect_err("a two-component position should be rejected");
    assert!(malformed_schema.starts_with("invalid request JSON/schema:"));
}

#[test]
fn magnetic_field_response_and_field_line_respect_explicit_bounds() {
    let result = response(
        r#"{
            "uniformMagneticField":{},
            "fieldQueries":[{"position":[0,0,0]}],
            "fieldLines":[{
                "field":"magnetic",
                "start":[0,0,0],
                "config":{
                    "integrator":"euler",
                    "segmentLengthM":0.1,
                    "minStepFactor":1.0,
                    "maxStepFactor":1.0,
                    "maxSegments":4,
                    "bounds":{"min":[-1,-0.15,-1],"max":[1,0.01,1]}
                }
            }]
        }"#,
    );

    assert_vector_close(
        &result["fieldQueries"][0]["magneticFieldTesla"],
        [0.0, -1000.0, 0.0],
        1.0e-12,
    );

    let points = result["fieldLines"][0]["points"]
        .as_array()
        .expect("field-line points should be an array");
    assert!(
        (2..=5).contains(&points.len()),
        "the trace should progress and stay within maxSegments + 1 points"
    );
    assert_eq!(points[0], serde_json::json!([0.0, 0.0, 0.0]));
    for point in points {
        let x = point[0].as_f64().expect("point x should be numeric");
        let y = point[1].as_f64().expect("point y should be numeric");
        let z = point[2].as_f64().expect("point z should be numeric");
        assert!((-1.0..=1.0).contains(&x));
        assert!((-0.15..=0.01).contains(&y));
        assert!((-1.0..=1.0).contains(&z));
    }
    let endpoint_y = points[points.len() - 1][1]
        .as_f64()
        .expect("endpoint y should be numeric");
    assert!(endpoint_y < 0.0);
}
