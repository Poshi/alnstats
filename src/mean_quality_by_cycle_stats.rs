//! Mean quality by cycle, equivalent to Picard `MeanQualityByCycle` (Picard 3.5.0).
//!
//! As with Picard's defaults, secondary and supplementary alignments are
//! ignored, and both PF and non PF, aligned and unaligned reads are used.
//! Mean original qualities (`OQ` tag) are reported when present.

use std::collections::BTreeMap;
use std::ops::AddAssign;

use serde_json::{Map, Value, json};

use crate::constants::StatisticKind;
use crate::error::AppError;
use crate::record_view::{Needs, RecordView};
use crate::statistic::Statistic;

fn should_skip(view: &RecordView<'_>) -> bool {
    view.flags.is_secondary() || view.flags.is_supplementary()
}

fn is_second_of_pair(view: &RecordView<'_>) -> bool {
    view.flags.is_segmented() && view.flags.is_last_segment()
}

/// Add `rhs` into `lhs` element-wise, growing `lhs` if needed.
fn add_vec(lhs: &mut Vec<u64>, rhs: &[u64]) {
    if lhs.len() < rhs.len() {
        lhs.resize(rhs.len(), 0);
    }
    for (l, r) in lhs.iter_mut().zip(rhs) {
        *l += r;
    }
}

/// Quality sums and counts per cycle (port of Picard's `HistogramGenerator`).
///
/// Arrays are indexed by the 1-based cycle, as in Picard.
#[derive(Debug, Clone, Default, PartialEq)]
struct QualityByCycle {
    first_totals: Vec<u64>,
    first_counts: Vec<u64>,
    second_totals: Vec<u64>,
    second_counts: Vec<u64>,
    /// Whether any record was added (Picard reports the original qualities
    /// only when some record had them).
    seen: bool,
}

impl QualityByCycle {
    fn add(&mut self, qualities: &[u8], reverse: bool, second_of_pair: bool) {
        self.seen = true;
        let length = qualities.len();
        let (totals, counts) = if second_of_pair {
            (&mut self.second_totals, &mut self.second_counts)
        } else {
            (&mut self.first_totals, &mut self.first_counts)
        };
        if totals.len() < length + 1 {
            totals.resize(length + 1, 0);
            counts.resize(length + 1, 0);
        }

        for (i, &q) in qualities.iter().enumerate() {
            let cycle = if reverse { length - i } else { i + 1 };
            totals[cycle] += u64::from(q);
            counts[cycle] += 1;
        }
    }

    /// Mean quality per cycle; second of pair cycles follow the first of pair ones.
    fn means(&self) -> Vec<(usize, f64)> {
        let mut means = Vec::new();

        // As Picard: first of pair cycles are reported when their total is > 0
        let mut first_read_length = 0;
        for (cycle, (&total, &count)) in
            self.first_totals.iter().zip(&self.first_counts).enumerate()
        {
            if total > 0 {
                means.push((cycle, total as f64 / count as f64));
                first_read_length = cycle;
            }
        }

        for (i, (&total, &count)) in self
            .second_totals
            .iter()
            .zip(&self.second_counts)
            .enumerate()
        {
            if count > 0 {
                means.push((first_read_length + i, total as f64 / count as f64));
            }
        }

        means
    }
}

impl AddAssign<&Self> for QualityByCycle {
    fn add_assign(&mut self, rhs: &Self) {
        add_vec(&mut self.first_totals, &rhs.first_totals);
        add_vec(&mut self.first_counts, &rhs.first_counts);
        add_vec(&mut self.second_totals, &rhs.second_totals);
        add_vec(&mut self.second_counts, &rhs.second_counts);
        // Seen in either of them
        self.seen = self.seen || rhs.seen;
    }
}

/// Mean base quality per cycle (Picard `MeanQualityByCycle`).
#[derive(Debug, Clone, Default)]
pub struct MeanQualityByCycleStats {
    qualities: QualityByCycle,
    original_qualities: QualityByCycle,
    oq_buffer: Vec<u8>,
}

impl MeanQualityByCycleStats {
    /// Rows with the cycle, its mean quality and, if there are original
    /// qualities, its mean original quality.
    fn rows(&self) -> Vec<Value> {
        let mut by_cycle: BTreeMap<usize, (Option<f64>, Option<f64>)> = BTreeMap::new();
        for (cycle, mean) in self.qualities.means() {
            by_cycle.entry(cycle).or_default().0 = Some(mean);
        }
        let with_original = self.original_qualities.seen;
        if with_original {
            for (cycle, mean) in self.original_qualities.means() {
                by_cycle.entry(cycle).or_default().1 = Some(mean);
            }
        }

        by_cycle
            .into_iter()
            .map(|(cycle, (mean, original_mean))| {
                let mut row = Map::new();
                row.insert("CYCLE".to_string(), json!(cycle));
                row.insert("MEAN_QUALITY".to_string(), json!(mean));
                if with_original {
                    row.insert("MEAN_ORIGINAL_QUALITY".to_string(), json!(original_mean));
                }
                Value::Object(row)
            })
            .collect()
    }
}

impl Statistic for MeanQualityByCycleStats {
    fn needs(&self) -> Needs {
        Needs {
            quality_scores: true,
            ..Default::default()
        }
    }

    fn add_view(&mut self, view: &RecordView<'_>) -> Result<(), AppError> {
        if should_skip(view) {
            return Ok(());
        }

        let reverse = view.flags.is_reverse_complemented();
        let second = is_second_of_pair(view);

        self.qualities.add(view.quality_scores, reverse, second);
        if view.original_quality_scores(&mut self.oq_buffer) {
            self.original_qualities
                .add(&self.oq_buffer, reverse, second);
        }

        Ok(())
    }

    fn as_json(&self) -> Result<Value, AppError> {
        Ok(Value::Array(self.rows()))
    }

    fn kind(&self) -> StatisticKind {
        StatisticKind::MeanQualityByCycle
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn add_assign_to_statistic(&mut self, other: &dyn Statistic) {
        if let Some(other) = other.as_any().downcast_ref::<Self>() {
            self.qualities += &other.qualities;
            self.original_qualities += &other.original_qualities;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles::sam::alignment::RecordBuf;
    use noodles::sam::alignment::record::Flags;
    use noodles::sam::alignment::record::data::field::Tag;
    use noodles::sam::alignment::record_buf::data::field::Value as BufValue;
    use noodles::sam::alignment::record_buf::{QualityScores, Sequence};

    fn record(flags: Flags, seq: &[u8], quals: &[u8], oq: Option<&str>) -> RecordBuf {
        let mut record = RecordBuf::builder()
            .set_flags(flags)
            .set_sequence(Sequence::from(seq.to_vec()))
            .set_quality_scores(QualityScores::from(quals.to_vec()))
            .build();
        if let Some(oq) = oq {
            record
                .data_mut()
                .insert(Tag::ORIGINAL_QUALITY_SCORES, BufValue::from(oq));
        }
        record
    }

    const R1: Flags = Flags::SEGMENTED.union(Flags::FIRST_SEGMENT);
    const R2: Flags = Flags::SEGMENTED.union(Flags::LAST_SEGMENT);

    #[test]
    fn test_mean_quality_by_cycle() {
        let mut stats = MeanQualityByCycleStats::default();
        stats
            .add_record(&record(R1, b"ACG", &[10, 20, 30], None))
            .unwrap();
        stats
            .add_record(&record(R1, b"ACG", &[30, 20, 10], None))
            .unwrap();
        // Reverse strand: cycles are reversed
        stats
            .add_record(&record(
                R1 | Flags::REVERSE_COMPLEMENTED,
                b"ACG",
                &[5, 5, 20],
                None,
            ))
            .unwrap();
        stats
            .add_record(&record(R2, b"AC", &[40, 0], None))
            .unwrap();
        // Ignored
        stats
            .add_record(&record(R1 | Flags::SECONDARY, b"ACG", &[0, 0, 0], None))
            .unwrap();
        stats
            .add_record(&record(R1 | Flags::SUPPLEMENTARY, b"ACG", &[0, 0, 0], None))
            .unwrap();

        let rows = stats.rows();
        let cycles: Vec<_> = rows.iter().map(|r| r["CYCLE"].as_u64().unwrap()).collect();
        assert_eq!(cycles, vec![1, 2, 3, 4, 5]);
        assert_eq!(rows[0]["MEAN_QUALITY"], json!(20.0)); // (10 + 30 + 20) / 3
        assert_eq!(rows[1]["MEAN_QUALITY"], json!(15.0)); // (20 + 20 + 5) / 3
        assert_eq!(rows[2]["MEAN_QUALITY"], json!(15.0)); // (30 + 10 + 5) / 3
        // Second of pair cycles numbered after the first of pair ones
        assert_eq!(rows[3]["MEAN_QUALITY"], json!(40.0));
        assert_eq!(rows[4]["MEAN_QUALITY"], json!(0.0));
        assert!(rows[0].get("MEAN_ORIGINAL_QUALITY").is_none());
    }

    #[test]
    fn test_first_of_pair_cycles_with_zero_total_are_skipped() {
        // As Picard: a first of pair cycle with only Q0 bases is not reported
        let mut stats = MeanQualityByCycleStats::default();
        stats
            .add_record(&record(R1, b"AC", &[0, 30], None))
            .unwrap();
        let rows = stats.rows();
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0]["CYCLE"], json!(2));
    }

    #[test]
    fn test_mean_original_quality() {
        let mut stats = MeanQualityByCycleStats::default();
        // OQ "5?" = [20, 30]
        stats
            .add_record(&record(R1, b"AC", &[10, 10], Some("5?")))
            .unwrap();
        stats
            .add_record(&record(R1, b"AC", &[20, 20], None))
            .unwrap();

        let rows = stats.rows();
        assert_eq!(rows[0]["MEAN_QUALITY"], json!(15.0));
        assert_eq!(rows[0]["MEAN_ORIGINAL_QUALITY"], json!(20.0));
        assert_eq!(rows[1]["MEAN_ORIGINAL_QUALITY"], json!(30.0));
    }

    #[test]
    fn test_mean_quality_merge() {
        let mut a = MeanQualityByCycleStats::default();
        a.add_record(&record(R1, b"A", &[10], None)).unwrap();
        let mut b = MeanQualityByCycleStats::default();
        b.add_record(&record(R1, b"AC", &[20, 30], Some("??")))
            .unwrap();

        a.add_assign_to_statistic(&b);

        let rows = a.rows();
        assert_eq!(rows[0]["MEAN_QUALITY"], json!(15.0));
        assert_eq!(rows[1]["MEAN_QUALITY"], json!(30.0));
        assert_eq!(rows[0]["MEAN_ORIGINAL_QUALITY"], json!(30.0));
    }

    #[test]
    fn test_kind() {
        assert_eq!(
            MeanQualityByCycleStats::default().kind(),
            StatisticKind::MeanQualityByCycle
        );
    }
}
