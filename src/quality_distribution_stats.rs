//! Quality score distribution, equivalent to Picard `QualityScoreDistribution`
//! (Picard 3.5.0).
//!
//! As with Picard's defaults, secondary and supplementary alignments are
//! ignored, both PF and non PF, aligned and unaligned reads are used, and
//! no-call bases are not counted. Original qualities (`OQ` tag) are counted
//! when present.

use serde_json::{Map, Value, json};

use crate::alignment_summary_stats::is_no_call;
use crate::constants::StatisticKind;
use crate::error::AppError;
use crate::record_view::{Needs, RecordView};
use crate::statistic::Statistic;

fn should_skip(view: &RecordView<'_>) -> bool {
    view.flags.is_secondary() || view.flags.is_supplementary()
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

/// Number of bases per quality score (Picard `QualityScoreDistribution`).
#[derive(Debug, Clone)]
pub struct QualityScoreDistributionStats {
    counts: Vec<u64>,
    original_counts: Vec<u64>,
    oq_buffer: Vec<u8>,
}

impl Default for QualityScoreDistributionStats {
    fn default() -> Self {
        Self {
            counts: vec![0; 256],
            original_counts: vec![0; 256],
            oq_buffer: Vec::new(),
        }
    }
}

impl QualityScoreDistributionStats {
    fn rows(&self) -> Vec<Value> {
        let with_original = self.original_counts.iter().any(|&n| n > 0);

        (0..256)
            .filter(|&q| self.counts[q] > 0 || self.original_counts[q] > 0)
            .map(|q| {
                let mut row = Map::new();
                row.insert("QUALITY".to_string(), json!(q));
                row.insert("COUNT_OF_Q".to_string(), json!(self.counts[q]));
                if with_original {
                    row.insert("COUNT_OF_OQ".to_string(), json!(self.original_counts[q]));
                }
                Value::Object(row)
            })
            .collect()
    }
}

impl Statistic for QualityScoreDistributionStats {
    fn needs(&self) -> Needs {
        Needs {
            bases: true,
            quality_scores: true,
            ..Default::default()
        }
    }

    fn add_view(&mut self, view: &RecordView<'_>) -> Result<(), AppError> {
        if should_skip(view) {
            return Ok(());
        }

        let has_original = view.original_quality_scores(&mut self.oq_buffer);

        // No-call bases are not counted (Picard's INCLUDE_NO_CALLS=false)
        for (i, (&q, &base)) in view.quality_scores.iter().zip(view.bases).enumerate() {
            if is_no_call(base) {
                continue;
            }
            self.counts[usize::from(q)] += 1;
            if has_original && let Some(&oq) = self.oq_buffer.get(i) {
                self.original_counts[usize::from(oq)] += 1;
            }
        }

        Ok(())
    }

    fn as_json(&self) -> Result<Value, AppError> {
        Ok(Value::Array(self.rows()))
    }

    fn kind(&self) -> StatisticKind {
        StatisticKind::QualityScoreDistribution
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn add_assign_to_statistic(&mut self, other: &dyn Statistic) {
        if let Some(other) = other.as_any().downcast_ref::<Self>() {
            add_vec(&mut self.counts, &other.counts);
            add_vec(&mut self.original_counts, &other.original_counts);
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
    fn test_quality_score_distribution() {
        let mut stats = QualityScoreDistributionStats::default();
        stats
            .add_record(&record(R1, b"ACGN", &[30, 30, 20, 2], None))
            .unwrap();
        stats
            .add_record(&record(R2, b"A.n", &[30, 5, 5], None))
            .unwrap();
        stats
            .add_record(&record(Flags::SECONDARY, b"AAAA", &[40, 40, 40, 40], None))
            .unwrap();

        let rows = stats.rows();
        assert_eq!(
            rows,
            vec![
                json!({"QUALITY": 20, "COUNT_OF_Q": 1}),
                json!({"QUALITY": 30, "COUNT_OF_Q": 3}),
            ]
        );
        assert_eq!(stats.kind(), StatisticKind::QualityScoreDistribution);
    }

    #[test]
    fn test_quality_score_distribution_with_original_qualities() {
        let mut stats = QualityScoreDistributionStats::default();
        // OQ "5?I" = [20, 30, 40]; the N base is not counted
        stats
            .add_record(&record(R1, b"ACN", &[10, 10, 10], Some("5?I")))
            .unwrap();
        let mut other = QualityScoreDistributionStats::default();
        other.add_record(&record(R1, b"A", &[20], None)).unwrap();
        stats.add_assign_to_statistic(&other);

        assert_eq!(
            stats.rows(),
            vec![
                json!({"QUALITY": 10, "COUNT_OF_Q": 2, "COUNT_OF_OQ": 0}),
                json!({"QUALITY": 20, "COUNT_OF_Q": 1, "COUNT_OF_OQ": 1}),
                json!({"QUALITY": 30, "COUNT_OF_Q": 0, "COUNT_OF_OQ": 1}),
            ]
        );
    }
}
