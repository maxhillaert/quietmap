//! Finite vertical screens over level ground. Trace each side of the shadow and specular
//! image paths, then evaluate their cuts with the same kernel used for surveyed terrain.
use super::{
    MeteorologicalState as State, VerticalPathScratch,
    multipath::{Cut, Feature, PathSum, Spectrum, evaluate},
    rubber_band::StateRay,
};
use crate::bands::BANDS;

type Point = [f64; 3];
type XY = [f64; 2];
const EPS: f64 = 1e-9;

#[derive(Clone, Copy, Debug)]
pub struct Wall {
    /// Two top endpoints in local metric coordinates. Heights are relative to ground.
    pub ends: [Point; 2],
    /// Fraction of incident energy absorbed. All ones denote a non-reflecting screen.
    pub absorption: Spectrum,
}
#[derive(Debug, Clone, Copy)]
pub struct Scene<'a> {
    pub source: Point,
    pub receiver: Point,
    pub ground_factor: f64,
    pub walls: &'a [Wall],
}

fn xy(p: Point) -> XY {
    [p[0], p[1]]
}
fn sub(a: XY, b: XY) -> XY {
    [a[0] - b[0], a[1] - b[1]]
}
fn dot(a: XY, b: XY) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}
fn cross(a: XY, b: XY) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}
fn length(a: XY, b: XY) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}
fn lerp(a: XY, b: XY, t: f64) -> XY {
    [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]
}

impl Wall {
    fn hit(&self, a: XY, b: XY) -> Option<(f64, f64)> {
        let [p, q] = self.ends.map(xy);
        let (u, v, w) = (sub(b, a), sub(q, p), sub(p, a));
        let det = cross(u, v);
        if det.abs() < EPS {
            return None;
        }
        let (t, f) = (cross(w, v) / det, cross(w, u) / det);
        ((EPS..1. - EPS).contains(&t) && (0.0..=1.).contains(&f))
            .then_some((t, self.ends[0][2] + f * (self.ends[1][2] - self.ends[0][2])))
    }
    fn image(&self, p: XY) -> XY {
        let [a, b] = self.ends.map(xy);
        let u = sub(b, a);
        lerp(p, lerp(a, b, dot(sub(p, a), u) / dot(u, u)), 2.)
    }
}

impl Scene<'_> {
    fn cut(&self, p: XY, z: f64, feature: Feature) -> Cut {
        Cut {
            xyz: [p[0], p[1], z],
            ground_m: 0.,
            g: self.ground_factor,
            feature,
        }
    }
    fn ray_height(&self, state: State, t: f64, length: f64) -> f64 {
        let (a, b) = ((0., self.source[2]), (length, self.receiver[2]));
        a.1 + t * (b.1 - a.1) + StateRay::between(state, a, b).sag(a, b).at(t * length)
    }

    /// Taut path on one side. Newly intersected screens can extend the hull, so repeat
    /// until every leg clears all remaining screens. A segment may be clear downwind only.
    pub fn lateral(&self, state: State, left: bool) -> Option<Vec<Cut>> {
        let (s, r) = (xy(self.source), xy(self.receiver));
        let axis = sub(r, s);
        let sign = if left { 1. } else { -1. };
        let mut hull = vec![s, r];
        let mut vertices = hull.clone();
        let mut seen = vec![false; self.walls.len()];
        loop {
            let total = hull.windows(2).map(|w| length(w[0], w[1])).sum::<f64>();
            let mut before = 0.;
            let mut added = false;
            for leg in hull.windows(2) {
                let d = length(leg[0], leg[1]);
                for (i, wall) in self.walls.iter().enumerate() {
                    if let Some((t, top)) = wall.hit(leg[0], leg[1])
                        && top > self.ray_height(state, (before + t * d) / total, total) + EPS
                    {
                        if seen[i] {
                            return None;
                        }
                        seen[i] = true;
                        added = true;
                        for p in wall.ends.map(xy) {
                            let v = sub(p, s);
                            if sign * cross(axis, v) > EPS
                                && dot(v, axis) > 0.
                                && dot(v, axis) < dot(axis, axis)
                            {
                                vertices.push(p)
                            }
                        }
                    }
                }
                before += d;
            }
            if !added {
                if hull.len() < 3 {
                    return None;
                }
                let mut x = 0.;
                return Some(
                    hull.iter()
                        .enumerate()
                        .map(|(i, &p)| {
                            if i > 0 {
                                x += length(hull[i - 1], p)
                            }
                            let z =
                                self.source[2] + (self.receiver[2] - self.source[2]) * x / total;
                            self.cut(
                                p,
                                z,
                                if i == 0 || i + 1 == hull.len() {
                                    Feature::Terrain
                                } else {
                                    Feature::Corner
                                },
                            )
                        })
                        .collect(),
                );
            }
            vertices.sort_by(|a, b| dot(sub(*a, s), axis).total_cmp(&dot(sub(*b, s), axis)));
            vertices.dedup();
            hull.clear();
            for &p in &vertices {
                while hull.len() >= 2 {
                    let a = hull[hull.len() - 2];
                    let b = hull[hull.len() - 1];
                    if sign * cross(sub(b, a), sub(p, b)) < -EPS {
                        break;
                    }
                    hull.pop();
                }
                hull.push(p);
            }
        }
    }

    /// Images are formed from the source in wall order and intersected in reverse.
    /// An empty sequence gives the direct path, including intervening screens.
    pub fn specular(&self, order: &[usize]) -> Option<Vec<Cut>> {
        let mut images = vec![xy(self.source)];
        for &id in order {
            let wall = self.walls.get(id)?;
            if wall.absorption == [1.; BANDS] {
                return None;
            }
            images.push(wall.image(*images.last()?));
        }
        let mut next = xy(self.receiver);
        let mut pivots = vec![(next, Feature::Terrain)];
        for (&id, &image) in order.iter().zip(images.iter().skip(1)).rev() {
            let wall = &self.walls[id];
            let (t, top_m) = wall.hit(next, image)?;
            next = lerp(next, image, t);
            pivots.push((
                next,
                Feature::Reflection {
                    top_m,
                    absorption: wall.absorption,
                },
            ));
        }
        pivots.push((xy(self.source), Feature::Terrain));
        pivots.reverse();
        let total = pivots
            .windows(2)
            .map(|w| length(w[0].0, w[1].0))
            .sum::<f64>();
        let mut cuts = vec![self.cut(xy(self.source), self.source[2], Feature::Terrain)];
        let mut x = 0.;
        for leg in pivots.windows(2) {
            let (a, b) = (leg[0].0, leg[1].0);
            let mut hits: Vec<_> = self.walls.iter().filter_map(|w| w.hit(a, b)).collect();
            hits.sort_by(|a, b| a.0.total_cmp(&b.0));
            for (t, z) in hits {
                cuts.push(self.cut(lerp(a, b, t), z, Feature::Screen));
            }
            x += length(a, b);
            cuts.push(self.cut(
                b,
                self.source[2] + (self.receiver[2] - self.source[2]) * x / total,
                leg[1].1,
            ));
        }
        Some(cuts)
    }

    /// Point-source transfer including the direct ray, both lateral sides and one reflection
    /// from each wall. Higher orders can be added with explicitly selected wall sequences.
    pub fn propagation(&self, alpha: &Spectrum) -> Result<PathSum, &'static str> {
        if self.walls.iter().any(|w| {
            length(xy(w.ends[0]), xy(w.ends[1])) <= EPS
                || w.ends
                    .iter()
                    .any(|p| p[2] < 0. || !p.iter().all(|v| v.is_finite()))
                || w.absorption.iter().any(|a| !(0.0..=1.).contains(a))
        }) {
            return Err("invalid wall");
        }
        let mut scratch = VerticalPathScratch::default();
        let mut sum = PathSum::default();
        let mut add = |cuts: &[Cut], state| {
            if let Some(loss) = evaluate(cuts, state, alpha, &mut scratch)? {
                sum.add(state, &loss)
            }
            Ok::<_, &'static str>(())
        };
        let states = [State::Homogeneous, State::Favourable];
        let direct = self.specular(&[]).ok_or("no direct cut")?;
        for state in states {
            add(&direct, state)?;
            for left in [false, true] {
                if let Some(side) = self.lateral(state, left) {
                    add(&side, state)?
                }
            }
        }
        for i in 0..self.walls.len() {
            if let Some(cuts) = self.specular(&[i]) {
                for state in states {
                    add(&cuts, state)?
                }
            }
        }
        Ok(sum)
    }
}
