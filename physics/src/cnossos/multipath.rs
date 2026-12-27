//! CNOSSOS-EU point-source propagation over folded terrain cuts, in metres and octave bands.
//! A lateral cut belongs to one weather state. A reflection is unfolded into the vertical
//! plane along the image path. Sum independent path energies before weighting the weather.
use super::diffraction::{diffraction_db, edge_coefficients, source_side_factors};
use super::ground::{ground_attenuation_bands, ground_factor_near_source};
use super::mean_plane::{EquivalentGeometry, fit_mean_plane};
use super::rubber_band::{StateRay, distance};
use super::{
    MeteorologicalState as State, VerticalPath, VerticalPathScratch, VerticalProfile,
    boundary_on_candidates, collect_candidates,
};
use crate::bands::{BANDS, PERIODS, energy};
use crate::bound::POINT_DIVERGENCE_OFFSET_DB;
use crate::ray::Transfer;

pub type Spectrum = [f64; BANDS];
#[derive(Clone, Copy, Debug)]
pub enum Feature {
    Terrain,
    Material,
    Screen,
    RoofStart,
    RoofEnd,
    Corner,
    Reflection { top_m: f64, absorption: Spectrum },
}

/// At a corner z is the ray altitude, at a screen or roof it is the top altitude.
/// G applies to the stretch after this vertex. Include source and receiver as Terrain.
#[derive(Clone, Copy, Debug)]
pub struct Cut {
    pub xyz: [f64; 3],
    pub ground_m: f64,
    pub g: f64,
    pub feature: Feature,
}

impl Cut {
    fn horizontal(&self, b: &Self) -> f64 {
        (self.xyz[0] - b.xyz[0]).hypot(self.xyz[1] - b.xyz[1])
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Loss {
    pub divergence: f64,
    pub air: Spectrum,
    pub boundary: Spectrum,
    pub reflection: Spectrum,
    pub retro: Spectrum,
}

impl Loss {
    pub fn total(&self) -> Spectrum {
        std::array::from_fn(|i| {
            self.divergence + self.air[i] + self.boundary[i] + self.reflection[i] + self.retro[i]
        })
    }
}

/// Losses in dB, including spreading. None means the reflected ray misses the reflector.
pub fn evaluate(
    cuts: &[Cut],
    state: State,
    alpha: &Spectrum,
    scratch: &mut VerticalPathScratch,
) -> Result<Option<Loss>, &'static str> {
    use Feature::*;
    if cuts.len() < 2 {
        return Err("missing endpoints");
    }
    let s = &cuts[0];
    let r = cuts.last().unwrap();
    let chord = s.horizontal(r).hypot(r.xyz[2] - s.xyz[2]);
    if chord <= 0. || s.xyz[2] < s.ground_m || r.xyz[2] < r.ground_m {
        return Err("invalid endpoints");
    }
    if !matches!(s.feature, Terrain)
        || !matches!(r.feature, Terrain)
        || alpha.iter().any(|a| !a.is_finite() || *a < 0.)
    {
        return Err("invalid atmospheric coefficients or endpoint type");
    }
    let length = cuts
        .windows(2)
        .map(|pair| pair[0].horizontal(&pair[1]))
        .sum::<f64>();
    if !length.is_finite() || length <= 0. {
        return Err("invalid horizontal distance");
    }
    let source = (0., s.xyz[2]);
    let receiver = (length, r.xyz[2]);
    let ray = StateRay::between(state, source, receiver);
    let sag = ray.sag(source, receiver);
    let mut x = 0.;
    let mut ground = Vec::new();
    let mut terrain = Vec::new();
    let mut tops = Vec::new();
    let mut corners = Vec::new();
    let mut mirrors = Vec::new();
    let mut roof = false;
    let mut g = s.g;
    for (i, c) in cuts.iter().enumerate() {
        if !c.xyz.iter().all(|v| v.is_finite())
            || !c.ground_m.is_finite()
            || !(0.0..=1.0).contains(&c.g)
        {
            return Err("invalid geometry or ground factor");
        }
        if i > 0 {
            x += c.horizontal(&cuts[i - 1]);
        }
        let z = c.xyz[2];
        if !roof {
            ground.push((x, c.ground_m, g));
        }
        match c.feature {
            RoofStart if !roof => {
                roof = true;
                tops.push((x, z));
                ground.push((x, z, 0.));
            }
            RoofEnd | Screen => {
                // The ground vertex after a roof exit or thin wall is at its foot.
                // Use the top for blocking, the outgoing ground for Rayleigh.
                if matches!(c.feature, RoofEnd) {
                    if !roof {
                        return Err("unpaired roof");
                    }
                    roof = false;
                    ground.push((x, z, 0.));
                }
                terrain.push((x, c.ground_m));
                if z > source.1 + (receiver.1 - source.1) * x / length + sag.at(x) {
                    tops.push((x, z));
                }
            }
            RoofStart => return Err("nested roof"),
            Corner => corners.push((x, z)),
            Terrain if !roof => terrain.push((x, c.ground_m)),
            Reflection { top_m, absorption } => {
                if !top_m.is_finite()
                    || top_m < c.ground_m
                    || absorption.iter().any(|a| !(0.0..=1.0).contains(a))
                {
                    return Err("invalid reflector");
                }
                mirrors.push((x, top_m, absorption));
            }
            _ => {}
        }
        g = if roof { 0. } else { c.g };
        if !roof {
            ground.push((x, c.ground_m, g));
        }
    }
    if roof || x <= 0. {
        return Err("incomplete ground profile");
    }
    let distances: Vec<_> = ground.iter().map(|p| p.0).collect();
    let heights: Vec<_> = ground.iter().map(|p| p.1).collect();
    let factors: Vec<_> = ground.iter().map(|p| p.2).collect();
    let profile = VerticalProfile {
        distance_m: &distances,
        altitude_m: &heights,
        ground_factor: &factors,
    };

    let folded = distance(source, receiver);
    let lateral = !corners.is_empty();
    let mut loss = Loss {
        divergence: POINT_DIVERGENCE_OFFSET_DB
            + 20. * (if lateral { chord } else { folded }).log10(),
        air: alpha.map(|a| a * folded / 1000.),
        boundary: [0.; BANDS],
        reflection: [0.; BANDS],
        retro: [0.; BANDS],
    };
    if lateral {
        if !mirrors.is_empty() {
            return Err("separate lateral and reflected routes");
        }
        let plane = fit_mean_plane(&profile, 0., x);
        let mut geometry = EquivalentGeometry::over(plane, source, receiver);
        // Folded side planes use the unsigned projection distances.
        geometry.source_side_height_m = plane.signed_height(0., source.1).abs();
        geometry.receiver_side_height_m = plane.signed_height(x, receiver.1).abs();
        let mean = profile.mean_ground_factor(0., x);
        let near = ground_factor_near_source(&geometry, mean, s.g);
        let ground =
            ground_attenuation_bands(&geometry, source_side_factors(state, mean, near), state);
        let span = corners
            .windows(2)
            .map(|w| distance(w[0], w[1]))
            .sum::<f64>();
        let detour =
            distance(source, corners[0]) + span + distance(*corners.last().unwrap(), receiver)
                - chord;
        let dif = diffraction_db(detour.max(0.), &edge_coefficients(span));
        loss.boundary = std::array::from_fn(|i| ground[i] + dif[i]);
    } else {
        let path = VerticalPath {
            profile,
            source,
            receiver,
            source_ground_factor: s.g,
            terrain_candidates: &terrain,
            obstacle_tops: &tops,
        };
        collect_candidates(&path, &mut scratch.candidates);
        let direct = super::diffraction::DirectPath::of(&path);
        loss.boundary = boundary_on_candidates(&path, state, &direct, scratch).attenuation_db;
        let favourable = state == State::Favourable;
        let edges = &scratch.path;
        let points = if edges.blocked {
            edges.points.as_slice()
        } else {
            &[]
        };
        let span = points.windows(2).map(|w| distance(w[0], w[1])).sum::<f64>();
        for (at, top, absorption) in mirrors {
            let index = points.partition_point(|p| p.0 < at);
            let a = if index == 0 {
                source
            } else {
                points[index - 1]
            };
            let b = points.get(index).copied().unwrap_or(receiver);
            let rim = (at, top);
            // A finite reflector loses energy over its upper edge (2.5.36–37).
            if at <= a.0 || at >= b.0 {
                return Err("degenerate reflection leg");
            }
            let h = a.1 + (at - a.0) / (b.0 - a.0) * (b.1 - a.1);
            if h + ray.sag(a, b).at(at - a.0) > top + 1e-8 {
                return Ok(None);
            }
            let delta = ray.length(a, b) - ray.length(a, rim) - ray.length(rim, b);
            let retro = diffraction_db(
                delta,
                &edge_coefficients(if favourable { span } else { 0. }),
            );
            for i in 0..BANDS {
                loss.reflection[i] -= 10. * (1. - absorption[i]).log10();
                loss.retro[i] += retro[i];
            }
        }
    }
    Ok(Some(loss))
}

/// Energy gain relative to a unit point source, including geometric spreading.
#[derive(Default, Clone, Debug)]
pub struct PathSum {
    pub states: [Spectrum; 2],
}
impl PathSum {
    pub fn add(&mut self, state: State, loss: &Loss) {
        let target = &mut self.states[usize::from(state == State::Favourable)];
        for (sum, db) in target.iter_mut().zip(loss.total()) {
            *sum += energy(-db);
        }
    }
    pub fn mixed(&self, p: f64) -> Spectrum {
        assert!((0.0..=1.).contains(&p));
        std::array::from_fn(|i| (1. - p) * self.states[0][i] + p * self.states[1][i])
    }
    /// Convert to QuietMap's transfer convention. Its callers apply direct divergence once.
    pub fn transfer(&self, slant_m: f64, probability: [f64; PERIODS]) -> Transfer {
        let scale = energy(POINT_DIVERGENCE_OFFSET_DB + 20. * slant_m.log10());
        Transfer {
            slant_m,
            states: self.states.map(|a| a.map(|v| v * scale)),
            periods: probability.map(|p| self.mixed(p).map(|v| v * scale)),
        }
    }
}
