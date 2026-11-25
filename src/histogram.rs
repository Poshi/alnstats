//! Integer histogram with the summary statistics used by Picard (`htsjdk.samtools.util.Histogram`).

use serde::Serialize;
use std::collections::BTreeMap;
use std::ops::AddAssign;

/// Values below this limit are counted in a dense vector (fast increments);
/// larger, rarer values go to a sorted map.
const DENSE_LIMIT: u64 = 4096;

#[derive(Debug, Clone, Default)]
pub struct Histogram {
    /// Counts of the values below `DENSE_LIMIT`, indexed by value.
    dense: Vec<u64>,
    /// Counts of the values from `DENSE_LIMIT` on.
    sparse: BTreeMap<u64, u64>,
}

impl Histogram {
    #[inline]
    pub fn increment(&mut self, value: u64) {
        self.increment_by(value, 1);
    }

    #[inline]
    pub fn increment_by(&mut self, value: u64, count: u64) {
        if count == 0 {
            return;
        }
        if value < DENSE_LIMIT {
            let index = value as usize;
            if index >= self.dense.len() {
                self.dense.resize(index + 1, 0);
            }
            self.dense[index] += count;
        } else {
            *self.sparse.entry(value).or_default() += count;
        }
    }

    /// The `(value, count)` pairs of the observed values, sorted by value.
    pub fn bins(&self) -> impl Iterator<Item = (u64, u64)> + Clone + '_ {
        self.dense
            .iter()
            .enumerate()
            .filter(|(_, count)| **count > 0)
            .map(|(value, &count)| (value as u64, count))
            .chain(self.sparse.iter().map(|(&value, &count)| (value, count)))
    }

    pub fn get(&self, value: u64) -> u64 {
        if value < DENSE_LIMIT {
            self.dense.get(value as usize).copied().unwrap_or(0)
        } else {
            self.sparse.get(&value).copied().unwrap_or(0)
        }
    }

    /// Total number of observations.
    pub fn count(&self) -> u64 {
        self.bins().map(|(_, count)| count).sum()
    }

    /// Sum of all the observed values.
    pub fn sum(&self) -> u64 {
        self.bins().map(|(value, count)| value * count).sum()
    }

    pub fn min(&self) -> Option<u64> {
        self.bins().next().map(|(value, _)| value)
    }

    pub fn max(&self) -> Option<u64> {
        match self.sparse.keys().next_back() {
            Some(&value) => Some(value),
            None => self
                .dense
                .iter()
                .rposition(|&count| count > 0)
                .map(|value| value as u64),
        }
    }

    pub fn mean(&self) -> f64 {
        let count = self.count();
        if count == 0 {
            return 0.0;
        }
        self.sum() as f64 / count as f64
    }

    /// Sample standard deviation (n - 1 denominator), as Picard computes it.
    pub fn standard_deviation(&self) -> f64 {
        let count = self.count();
        if count < 2 {
            return 0.0;
        }
        let mean = self.mean();
        let sum_sq: f64 = self
            .bins()
            .map(|(k, v)| v as f64 * (k as f64 - mean).powi(2))
            .sum();
        (sum_sq / (count - 1) as f64).sqrt()
    }

    /// Median, averaging the two middle values when the count is even.
    pub fn median(&self) -> f64 {
        median_of(self.bins().map(|(k, v)| (k as f64, v)))
    }

    /// The most frequent value (the smallest one in case of ties).
    pub fn mode(&self) -> Option<u64> {
        self.bins()
            .fold(None, |best: Option<(u64, u64)>, (k, v)| match best {
                Some((_, best_count)) if best_count >= v => best,
                _ => Some((k, v)),
            })
            .map(|(k, _)| k)
    }

    /// Median absolute deviation from the median (unscaled).
    pub fn median_absolute_deviation(&self) -> f64 {
        let median = self.median();
        let mut deviations: Vec<(f64, u64)> = self
            .bins()
            .map(|(k, v)| ((k as f64 - median).abs(), v))
            .collect();
        deviations.sort_by(|a, b| a.0.total_cmp(&b.0));
        median_of(deviations.into_iter())
    }

    /// The counts of every observed value, sorted by value.
    pub fn iter_counts(&self) -> impl Iterator<Item = u64> + '_ {
        self.bins().map(|(_, count)| count)
    }

    /// Remove all the values above `width`.
    pub fn trim_by_width(&mut self, width: u64) {
        if width < DENSE_LIMIT {
            self.dense.truncate(width as usize + 1);
        }
        self.sparse.retain(|&k, _| k <= width);
    }
}

/// Two histograms are equal when they hold the same observations.
impl PartialEq for Histogram {
    fn eq(&self, other: &Self) -> bool {
        self.bins().eq(other.bins())
    }
}

/// Median of sorted `(value, count)` bins, following Picard's `Histogram.getMedian`.
fn median_of(bins: impl Iterator<Item = (f64, u64)> + Clone) -> f64 {
    let count: u64 = bins.clone().map(|(_, v)| v).sum();
    if count == 0 {
        return 0.0;
    }

    let (mid_low, mid_high) = if count.is_multiple_of(2) {
        (count / 2, count / 2 + 1)
    } else {
        (count.div_ceil(2), count.div_ceil(2))
    };

    let mut total = 0;
    let mut mid_low_value = None;
    for (value, n) in bins {
        total += n;
        if mid_low_value.is_none() && total >= mid_low {
            mid_low_value = Some(value);
        }
        if total >= mid_high {
            return (mid_low_value.unwrap_or(value) + value) / 2.0;
        }
    }

    unreachable!("the bins add up to count")
}

impl AddAssign<&Self> for Histogram {
    fn add_assign(&mut self, rhs: &Self) {
        if self.dense.len() < rhs.dense.len() {
            self.dense.resize(rhs.dense.len(), 0);
        }
        for (count, rhs_count) in self.dense.iter_mut().zip(&rhs.dense) {
            *count += rhs_count;
        }
        for (&k, &v) in &rhs.sparse {
            self.increment_by(k, v);
        }
    }
}

/// Serialized as a list of `[value, count]` pairs, sorted by value.
impl Serialize for Histogram {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.collect_seq(self.bins().map(|(k, v)| [k, v]))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hist(values: &[u64]) -> Histogram {
        let mut h = Histogram::default();
        values.iter().for_each(|&v| h.increment(v));
        h
    }

    #[test]
    fn test_empty() {
        let h = Histogram::default();
        assert_eq!(h.count(), 0);
        assert_eq!(h.mean(), 0.0);
        assert_eq!(h.median(), 0.0);
        assert_eq!(h.standard_deviation(), 0.0);
        assert_eq!(h.median_absolute_deviation(), 0.0);
        assert_eq!(h.min(), None);
        assert_eq!(h.max(), None);
        assert_eq!(h.mode(), None);
    }

    #[test]
    fn test_basic_stats() {
        let h = hist(&[1, 2, 2, 3, 10]);
        assert_eq!(h.count(), 5);
        assert_eq!(h.sum(), 18);
        assert_eq!(h.min(), Some(1));
        assert_eq!(h.max(), Some(10));
        assert_eq!(h.mode(), Some(2));
        assert_eq!(h.get(2), 2);
        assert_eq!(h.get(4), 0);
        assert!((h.mean() - 3.6).abs() < 1e-12);
        // sum of squared deviations = 6.76+2.56+2.56+0.36+40.96 = 53.2; / 4 = 13.3
        assert!((h.standard_deviation() - 13.3_f64.sqrt()).abs() < 1e-12);
    }

    #[test]
    fn test_median() {
        assert_eq!(hist(&[5]).median(), 5.0);
        assert_eq!(hist(&[1, 2, 3]).median(), 2.0);
        assert_eq!(hist(&[1, 2, 3, 4]).median(), 2.5);
        assert_eq!(hist(&[1, 1, 1, 4]).median(), 1.0);
        assert_eq!(hist(&[1, 1, 4, 4]).median(), 2.5);
    }

    #[test]
    fn test_median_absolute_deviation() {
        // median = 2, deviations = 1, 0, 0, 1, 8 -> median 1
        assert_eq!(hist(&[1, 2, 2, 3, 10]).median_absolute_deviation(), 1.0);
        // median = 2.5, deviations = 1.5, 0.5, 0.5, 1.5 -> median 1.0
        assert_eq!(hist(&[1, 2, 3, 4]).median_absolute_deviation(), 1.0);
    }

    #[test]
    fn test_mode_ties_take_smallest() {
        assert_eq!(hist(&[3, 3, 1, 1, 2]).mode(), Some(1));
    }

    #[test]
    fn test_trim_and_add_assign() {
        let mut a = hist(&[1, 5, 10]);
        a += &hist(&[5, 20]);
        assert_eq!(a.get(5), 2);
        assert_eq!(a.count(), 5);
        a.trim_by_width(10);
        assert_eq!(a.max(), Some(10));
        assert_eq!(a.count(), 4);
    }

    #[test]
    fn test_dense_and_sparse_values() {
        let mut h = hist(&[3, DENSE_LIMIT - 1, DENSE_LIMIT, 1_000_000, 3]);
        assert_eq!(h.count(), 5);
        assert_eq!(h.min(), Some(3));
        assert_eq!(h.max(), Some(1_000_000));
        assert_eq!(h.get(3), 2);
        assert_eq!(h.get(DENSE_LIMIT), 1);
        assert_eq!(
            h.bins().collect::<Vec<_>>(),
            vec![
                (3, 2),
                (DENSE_LIMIT - 1, 1),
                (DENSE_LIMIT, 1),
                (1_000_000, 1)
            ]
        );
        assert_eq!(h.mode(), Some(3));

        h.trim_by_width(DENSE_LIMIT);
        assert_eq!(h.max(), Some(DENSE_LIMIT));
        h.trim_by_width(10);
        assert_eq!(h.max(), Some(3));
        assert_eq!(h.count(), 2);
    }

    #[test]
    fn test_equality_ignores_storage() {
        let mut a = hist(&[1, 2]);
        let b = hist(&[1, 2]);
        // Grow the dense storage of `a` without adding observations
        a += &hist(&[100]);
        a.trim_by_width(50);
        assert_eq!(a, b);
    }

    #[test]
    fn test_serialize() {
        let json = serde_json::to_value(hist(&[2, 1, 2])).unwrap();
        assert_eq!(json, serde_json::json!([[1, 1], [2, 2]]));
    }
}
