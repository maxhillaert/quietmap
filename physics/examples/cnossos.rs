//! Evaluate ordered NoiseModelling point-source cuts. Each argument names a JSON profile.
//! Output is signed gain in dB relative to source power, plus individual losses.
use physics::{
    atmosphere::alpha_bands,
    cnossos::{MeteorologicalState::*, VerticalPathScratch, multipath::*},
};
use serde_json::Value;
use std::{env, fs};

fn point(p: &Value) -> [f64; 3] {
    ["x", "y", "z"].map(|k| p[k].as_f64().unwrap())
}
fn cut(p: &Value) -> Cut {
    let xyz = point(&p["coordinate"]);
    let feature = match p["type"].as_str().unwrap() {
        "Source" | "Topography" | "Receiver" => Feature::Terrain,
        "GroundEffect" => Feature::Material,
        "VEdgeDiffraction" => Feature::Corner,
        "Wall" => match p["intersectionType"].as_str().unwrap() {
            "BUILDING_ENTER" => Feature::RoofStart,
            "BUILDING_EXIT" => Feature::RoofEnd,
            "THIN_WALL_ENTER_EXIT" => Feature::Screen,
            k => panic!("Unknown wall {k}"),
        },
        "Reflection" => {
            let [a, b] = ["p0", "p1"].map(|k| point(&p["wall"][k]));
            let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
            let t = ((xyz[0] - a[0]) * dx + (xyz[1] - a[1]) * dy) / (dx * dx + dy * dy);
            Feature::Reflection {
                top_m: a[2] + t * (b[2] - a[2]),
                absorption: match p["wallAlpha"].as_array().unwrap().as_slice() {
                    [value] => [value.as_f64().unwrap(); 8],
                    _ => serde_json::from_value(p["wallAlpha"].clone()).unwrap(),
                },
            }
        }
        k => panic!("Unknown cut {k}"),
    };
    Cut {
        xyz,
        feature,
        g: p["groundCoefficient"].as_f64().unwrap(),
        ground_m: p["zGround"].as_f64().unwrap(),
    }
}

fn main() {
    let mut sum = PathSum::default();
    let mut scratch = VerticalPathScratch::default();
    let alpha = alpha_bands(10., 70.);
    let mut weight = None;
    for file in env::args().skip(1) {
        let profile: Value = serde_json::from_slice(&fs::read(file).unwrap()).unwrap();
        let li = profile["cutPoints"][0]["li"].as_f64().unwrap_or(1.0);
        assert_eq!(
            *weight.get_or_insert(li),
            li,
            "use cuts of one source element"
        );
        let name = profile["profileType"].as_str().unwrap();
        let cuts: Vec<_> = profile["cutPoints"]
            .as_array()
            .unwrap()
            .iter()
            .map(cut)
            .collect();
        for (state, k) in [(Homogeneous, "H"), (Favourable, "F")] {
            if matches!(name, "LEFT" | "RIGHT")
                && (state == Favourable) != profile["curvedPath"].as_bool().unwrap()
            {
                continue;
            }
            if let Some(loss) = evaluate(&cuts, state, &alpha, &mut scratch).unwrap() {
                sum.add(state, &loss);
                for (metric, values) in [
                    ("L", loss.total().map(|x| -x)),
                    ("ABoundary", loss.boundary),
                    ("AAtm", loss.air),
                    ("ADiv", [loss.divergence; 8]),
                    ("Retro", loss.retro),
                    ("Reflection", loss.reflection),
                ] {
                    println!("{name},{metric}{k},{values:?}");
                }
            }
        }
    }
    println!(
        "ALL,L,{:?}",
        sum.mixed(0.5).map(|v| 10. * (v * weight.unwrap()).log10())
    );
}
