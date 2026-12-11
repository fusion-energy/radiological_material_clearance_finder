//! Finding when a material becomes clearable.
//!
//! This crate computes no decay of its own. The caller supplies a series of
//! materials at increasing cooling times, which is what a depletion or
//! transmutation calculation already produces, and this finds where the
//! clearance index crosses the threshold.

use crate::error::{Error, Result};
use crate::fmt::g;
use crate::index::{clearance_index, ClearanceOptions, ClearanceResult};
use crate::limits::LimitSet;
use crate::material::Material;

/// Assess the material at each cooling time.
///
/// `series` pairs a cooling time in seconds with the material at that time,
/// in any order. Returns `(time, result)` ordered by time. Two entries at the
/// same time are an error, since they could disagree.
pub fn clearance_series<'a, I>(
    series: I,
    limit_set: &LimitSet,
    options: ClearanceOptions,
) -> Result<Vec<(f64, ClearanceResult)>>
where
    I: IntoIterator<Item = (f64, &'a Material)>,
{
    let mut entries: Vec<(f64, &Material)> = series.into_iter().collect();
    if let Some((t, _)) = entries.iter().find(|(t, _)| !t.is_finite()) {
        return Err(Error::Invalid(format!("cooling time {t:?} is not finite")));
    }
    entries.sort_by(|a, b| a.0.total_cmp(&b.0));
    if let Some(pair) = entries.windows(2).find(|w| w[0].0 == w[1].0) {
        return Err(Error::Invalid(format!(
            "cooling time {:?} appears more than once in the series",
            pair[0].0
        )));
    }
    entries
        .into_iter()
        .map(|(t, m)| Ok((t, clearance_index(m, limit_set, options)?)))
        .collect()
}

/// Evaluate the clearance index at each cooling time.
///
/// As [`clearance_series`], keeping only the index: `(time, index)` ordered by
/// time. The index alone does not always say whether a sample is clearable. A
/// set with a short half-life scope rule, such as the UK 100 second rule, puts
/// a material outside the regulation whatever its index, and a set of gross
/// limits is met at the threshold itself. [`time_to_clear`] takes both into
/// account; use [`clearance_series`] to see them for each sample.
pub fn index_series<'a, I>(
    series: I,
    limit_set: &LimitSet,
    options: ClearanceOptions,
) -> Result<Vec<(f64, f64)>>
where
    I: IntoIterator<Item = (f64, &'a Material)>,
{
    Ok(clearance_series(series, limit_set, options)?
        .into_iter()
        .map(|(t, result)| (t, result.index))
        .collect())
}

/// Find the cooling time at which a material first meets a set of limits.
///
/// The index falls roughly exponentially with cooling time, so this
/// interpolates logarithmically in the index between the two samples that
/// bracket the threshold. Interpolating linearly instead would place the
/// crossing systematically late, by a factor that grows with the spacing of
/// the samples.
///
/// Returns the cooling time in seconds at which the material first meets the
/// limits, in the sense of [`ClearanceResult::clearable`]. If the earliest
/// sample already meets them, that sample's time is returned rather than zero,
/// since the series says nothing about anything earlier. `None` if the series
/// never meets them.
///
/// A sample can be clearable without its index being below the threshold: the
/// set's scope rule can put the material outside the regulation once every
/// long lived nuclide has gone. There is no index to interpolate towards in
/// that case, so the time of the first such sample is returned, which is the
/// latest the crossing can have been.
///
/// A sample that fails again at a later time means a daughter is growing in
/// faster than its parent decays, so the material does not stay clear, and
/// reporting only the first crossing would be misleading. That is an
/// [`Error::Ingrowth`] unless `allow_ingrowth` is set.
pub fn time_to_clear<'a, I>(
    series: I,
    limit_set: &LimitSet,
    options: ClearanceOptions,
    allow_ingrowth: bool,
) -> Result<Option<f64>>
where
    I: IntoIterator<Item = (f64, &'a Material)>,
{
    let threshold = limit_set.threshold();
    let samples = clearance_series(series, limit_set, options)?;
    if samples.len() < 2 {
        return Err(Error::Invalid(
            "a cooling series needs at least two times to interpolate between".into(),
        ));
    }

    let crossing = if samples[0].1.clearable() {
        Some(samples[0].0)
    } else {
        samples.windows(2).find(|w| w[1].1.clearable()).map(|w| {
            let (time_a, index_a) = (w[0].0, w[0].1.index);
            let (time_b, index_b) = (w[1].0, w[1].1.index);
            if index_a >= threshold && index_b < threshold {
                interpolate(time_a, index_a, time_b, index_b, threshold)
            } else {
                // Clearable by the scope rule, or sitting exactly on a gross
                // limit: the index does not cross between these two samples,
                // so there is nothing to interpolate.
                time_b
            }
        })
    };
    let Some(crossing) = crossing else {
        return Ok(None);
    };

    if !allow_ingrowth {
        if let Some((time, value)) = samples
            .iter()
            .find(|(t, result)| *t > crossing && !result.clearable())
            .map(|(t, result)| (*t, result.index))
        {
            return Err(Error::Ingrowth(format!(
                "the index first falls below {} at {} s but climbs back to {} at {} s, so \
                 the material does not stay clear. Pass allow_ingrowth to take the first \
                 crossing anyway.",
                g(threshold, 6),
                g(crossing, 4),
                g(value, 4),
                g(time, 4)
            )));
        }
    }
    Ok(Some(crossing))
}

/// Interpolate the crossing time, logarithmically in the index.
fn interpolate(time_a: f64, index_a: f64, time_b: f64, index_b: f64, threshold: f64) -> f64 {
    if index_a == index_b {
        return time_b;
    }
    let fraction = if index_a <= 0.0 || index_b <= 0.0 {
        // Linear when a log is not defined.
        (index_a - threshold) / (index_a - index_b)
    } else {
        (index_a.ln() - threshold.ln()) / (index_a.ln() - index_b.ln())
    };
    time_a + fraction.clamp(0.0, 1.0) * (time_b - time_a)
}
