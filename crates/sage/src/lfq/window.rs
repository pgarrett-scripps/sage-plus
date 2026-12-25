//! Where LFQ looks for MS1 peaks: the m/z window of each file, and the file's
//! MS1 mass error it can be centered on.

use super::ms1_error::{Ms1Error, MIN_PRECURSORS};
use super::LfqSettings;
use crate::mass_recalibration::{median, median_mad};
use serde::{Deserialize, Serialize};

/// Half width around the center that must hold most errors.
const CENTER_PPM: f32 = 5.0;
const MIN_CENTERED_SHARE: f32 = 0.5;
/// Points used for the slope: all their pairs are compared.
const MAX_SLOPE_POINTS: usize = 1000;

/// How the m/z window of LFQ is placed.
#[derive(
    Copy, Clone, Debug, Default, Deserialize, Eq, PartialEq, Serialize, schemars::JsonSchema,
)]
#[serde(rename_all = "snake_case")]
pub enum PpmWindow {
    /// `ppm_tolerance` around the theoretical m/z.
    #[default]
    Fixed,
    /// `ppm_tolerance` around the theoretical m/z plus the file's own MS1
    /// error, a line in m/z.
    Centered,
}

impl PpmWindow {
    /// Omitted from `results.json` when it is the default.
    pub(super) fn is_fixed(&self) -> bool {
        *self == Self::Fixed
    }
}

/// The error a file's m/z window is centered on.
#[derive(Copy, Clone, Debug, PartialEq)]
struct Center {
    /// Error in ppm at `pivot`, and its change per unit of mass over charge.
    offset: f32,
    slope: f32,
    pivot: f32,
    /// Masses over charge it was measured on; constant outside.
    range: (f32, f32),
}

/// The m/z window of one file.
#[derive(Copy, Clone, Debug, Default, PartialEq)]
pub struct FileWindow(Option<Center>);

impl FileWindow {
    /// The window `settings` asks for, given the file's MS1 error. A file with
    /// too few measured precursors, or whose errors have no clear center, keeps
    /// the fixed window.
    pub fn new(settings: &LfqSettings, error: &Ms1Error) -> Self {
        match settings.ppm_window {
            PpmWindow::Fixed => Self::default(),
            PpmWindow::Centered => Self(Center::fit(&error.points)),
        }
    }

    /// Whether the window is centered on the file's error.
    pub fn is_centered(&self) -> bool {
        self.0.is_some()
    }

    /// Center of the window in ppm from a theoretical mass over charge.
    pub fn center(&self, mass: f32) -> f32 {
        self.0.map_or(0.0, |center| center.at(mass))
    }

    /// `mass` without the file's error.
    pub(super) fn correct(&self, mass: f32) -> f32 {
        match &self.0 {
            Some(center) => (f64::from(mass) / (1.0 + f64::from(center.at(mass)) * 1e-6)) as f32,
            None => mass,
        }
    }
}

impl Center {
    fn at(&self, mass: f32) -> f32 {
        self.offset + self.slope * (mass.clamp(self.range.0, self.range.1) - self.pivot)
    }

    /// Fit a line to `(mass over charge, error in ppm)` points.
    fn fit(points: &[(f32, f32)]) -> Option<Self> {
        if points.len() < MIN_PRECURSORS {
            return None;
        }
        let mut points = points.to_vec();
        points.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
        let slope = theil_sen(&points);
        let pivot = points[points.len() / 2].0;
        let rest = points
            .iter()
            .map(|&(mass, error)| error - slope * (mass - pivot))
            .collect::<Vec<_>>();
        let center = Self {
            offset: median_mad(&rest).0,
            slope,
            pivot,
            range: (points[0].0, points[points.len() - 1].0),
        };
        let near = points
            .iter()
            .filter(|&&(mass, error)| (error - center.at(mass)).abs() <= CENTER_PPM)
            .count();
        (near as f32 >= MIN_CENTERED_SHARE * points.len() as f32).then_some(center)
    }
}

/// Median of the slopes of all pairs of (evenly thinned) points, sorted by mass.
fn theil_sen(points: &[(f32, f32)]) -> f32 {
    let used = points.len().min(MAX_SLOPE_POINTS);
    let points = (0..used)
        .map(|i| points[i * points.len() / used])
        .collect::<Vec<_>>();
    let mut slopes = Vec::with_capacity(used * used / 2);
    for (i, a) in points.iter().enumerate() {
        for b in &points[i + 1..] {
            if b.0 > a.0 {
                slopes.push((b.1 - a.1) / (b.0 - a.0));
            }
        }
    }
    if slopes.is_empty() {
        0.0
    } else {
        median(&slopes)
    }
}

#[cfg(test)]
#[path = "../../tests/unit/lfq_window.rs"]
mod tests;
