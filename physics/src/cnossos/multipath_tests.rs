//! Geometry, propagation and energy accounting for finite screens and reflections.
use super::{
    MeteorologicalState::*,
    VerticalPathScratch,
    multipath::*,
    scene::{Scene, Wall},
};
use crate::atmosphere::alpha_bands;
use crate::bands::energy;

fn scene(walls: &[Wall]) -> Scene<'_> {
    Scene {
        source: [0., 0., 2.],
        receiver: [40., 0., 2.],
        walls,
        ground_factor: 0.,
    }
}
fn barrier(x: f64, h: f64) -> Wall {
    Wall {
        ends: [[x, -4., h], [x, 6., h]],
        absorption: [0.2; 8],
    }
}
fn mirror(y: f64, h: f64) -> Wall {
    Wall {
        ends: [[0., y, h], [40., y, h]],
        absorption: [0.2; 8],
    }
}
#[test]
fn multiple_corners_are_in_source_order_on_each_side() {
    let walls = [barrier(28., 8.), barrier(12., 8.)];
    let s = scene(&walls);
    for (left, y) in [(true, 6.), (false, -4.)] {
        let path = s.lateral(Homogeneous, left).unwrap();
        assert_eq!(path.len(), 4);
        assert_eq!(path[1].xyz, [12., y, 2.]);
        assert_eq!(path[2].xyz, [28., y, 2.]);
        let loss = evaluate(
            &path,
            Homogeneous,
            &[1.; 8],
            &mut VerticalPathScratch::default(),
        )
        .unwrap()
        .unwrap();
        assert!((loss.divergence - 11. - 20. * 40f64.log10()).abs() < 1e-10);
        assert!(loss.air[0] > 0.04);
    }
}
#[test]
fn curvature_removes_a_grazing_detour_and_a_low_reflection() {
    let low = [barrier(20., 2.1)];
    assert!(scene(&low).lateral(Homogeneous, true).is_some());
    assert!(scene(&low).lateral(Favourable, true).is_none());
    let walls = [mirror(10., 2.1)];
    let cuts = scene(&walls).specular(&[0]).unwrap();
    let mut buf = VerticalPathScratch::default();
    assert!(
        evaluate(&cuts, Homogeneous, &[0.; 8], &mut buf)
            .unwrap()
            .is_some()
    );
    assert!(
        evaluate(&cuts, Favourable, &[0.; 8], &mut buf)
            .unwrap()
            .is_none()
    );
}
#[test]
fn a_finite_wall_must_contain_the_image_intersection() {
    let mut wall = mirror(10., 8.);
    let cuts = scene(&[wall]).specular(&[0]).unwrap();
    assert_eq!(cuts[1].xyz, [20., 10., 2.]);
    wall.ends[1][0] = 19.;
    assert!(scene(&[wall]).specular(&[0]).is_none());
    assert!(scene(&[barrier(10., 9.)]).specular(&[0]).is_none());
}
#[test]
fn two_bounces_multiply_band_reflectances() {
    let mut walls = [mirror(10., 20.), mirror(-10., 20.)];
    walls[1].absorption[0] = 1.;
    let cuts = scene(&walls).specular(&[0, 1]).unwrap();
    assert_eq!(cuts.len(), 4);
    let loss = evaluate(
        &cuts,
        Homogeneous,
        &[0.; 8],
        &mut VerticalPathScratch::default(),
    )
    .unwrap()
    .unwrap();
    assert_eq!(energy(-loss.total()[0]), 0.);
    assert!((energy(-loss.reflection[1]) - 0.64).abs() < 1e-12);
}
#[test]
fn the_two_weather_energies_are_mixed_after_adding_paths() {
    let walls = [barrier(20., 8.), mirror(10., 12.)];
    let sum = scene(&walls).propagation(&alpha_bands(10., 70.)).unwrap();
    // Independent NoiseModelling calculation with these two walls and both diffraction modes.
    let reference = [
        -40.451, -41.055, -41.493, -41.780, -41.994, -42.328, -43.385, -47.156,
    ];
    for (gain, expected) in sum.mixed(0.5).into_iter().zip(reference) {
        assert!((10. * gain.log10() - expected).abs() < 0.1);
    }
    let transfer = sum.transfer(40., [0., 0.5, 1.]);
    assert_eq!(transfer.periods[0], transfer.states[0]);
    assert_eq!(transfer.periods[2], transfer.states[1]);
    assert!((transfer.periods[1][0] / (1600. * energy(11.)) - sum.mixed(0.5)[0]).abs() < 1e-12);
}
#[test]
fn a_reflected_leg_can_diffract_over_an_intervening_screen() {
    let walls = [mirror(10., 16.), barrier(8., 7.)];
    let cuts = scene(&walls).specular(&[0]).unwrap();
    assert!(matches!(cuts[1].feature, Feature::Screen));
    let mut scratch = VerticalPathScratch::default();
    assert!(
        evaluate(&cuts, Homogeneous, &[0.; 8], &mut scratch)
            .unwrap()
            .is_some()
    );
    assert!(scratch.path.blocked);
    assert_eq!(scratch.path.points.len(), 1);
}
#[test]
fn invalid_geometry_is_rejected() {
    let mut wall = mirror(10., 8.);
    wall.absorption[3] = 1.1;
    assert!(scene(&[wall]).propagation(&[0.; 8]).is_err());
    let mut s = scene(&[]);
    s.receiver = s.source;
    assert!(s.propagation(&[0.; 8]).is_err());
}

#[test]
fn a_clear_roof_uses_the_entry_for_rayleigh_and_ground_after_the_exit() {
    let cuts = [
        (0., 10., Feature::Terrain),
        (15., 6., Feature::RoofStart),
        (18., 6., Feature::RoofEnd),
        (40., 2., Feature::Terrain),
    ]
    .map(|(x, z, feature)| Cut {
        xyz: [x, 0., z],
        ground_m: 0.,
        g: 0.,
        feature,
    });
    let mut scratch = VerticalPathScratch::default();
    evaluate(&cuts, Homogeneous, &[0.; 8], &mut scratch)
        .unwrap()
        .unwrap();
    assert!(!scratch.path.blocked);
    assert_eq!(scratch.path.points, vec![(15., 6.)]);
}
