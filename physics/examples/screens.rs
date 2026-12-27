//! Solve a JSON scene with source, receiver, ground_factor, walls (ends, absorption),
//! temperature_c, humidity_pct and favourable_probability. Coordinates are in metres.
use physics::{
    atmosphere::alpha_bands,
    cnossos::scene::{Scene, Wall},
};
use serde_json::Value;
use std::{env, fs};

fn main() {
    let file = env::args().nth(1).expect("provide a scene JSON file");
    let scene: Value = serde_json::from_slice(&fs::read(file).unwrap()).unwrap();
    let walls: Vec<Wall> = scene["walls"]
        .as_array()
        .unwrap()
        .iter()
        .map(|wall| Wall {
            ends: serde_json::from_value(wall["ends"].clone()).unwrap(),
            absorption: serde_json::from_value(wall["absorption"].clone()).unwrap(),
        })
        .collect();
    let geometry = Scene {
        source: serde_json::from_value(scene["source"].clone()).unwrap(),
        receiver: serde_json::from_value(scene["receiver"].clone()).unwrap(),
        ground_factor: scene["ground_factor"].as_f64().unwrap(),
        walls: &walls,
    };
    let air = alpha_bands(
        scene["temperature_c"].as_f64().unwrap(),
        scene["humidity_pct"].as_f64().unwrap(),
    );
    let gain = geometry
        .propagation(&air)
        .unwrap()
        .mixed(scene["favourable_probability"].as_f64().unwrap());
    println!("{:?}", gain.map(|v| 10. * v.log10()));
}
