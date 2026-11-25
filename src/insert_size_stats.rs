//! Insert size statistics, equivalent to Picard `CollectInsertSizeMetrics`.

use crate::constants::StatisticKind;
use crate::error::AppError;
use crate::histogram::Histogram;
use crate::record_view::{Needs, RecordView, TagValue};
use crate::statistic::Statistic;
use noodles::sam::alignment::Record;
use noodles::sam::alignment::record::cigar::Op;
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record::data::field::Tag;
use serde::Serialize;
use std::collections::BTreeMap;
use std::io;
use std::ops::AddAssign;
use std::sync::Arc;

use noodles::sam::Header;

/// Relative orientation of the two reads of a pair (Picard `SamPairUtil.PairOrientation`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize)]
pub enum PairOrientation {
    FR,
    RF,
    #[serde(rename = "TANDEM")]
    Tandem,
}

fn missing(field: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("missing {field}"))
}

/// Number of reference bases covered by a CIGAR.
pub(crate) fn reference_span(cigar: &[Op]) -> i64 {
    cigar
        .iter()
        .filter(|op| {
            matches!(
                op.kind(),
                Kind::Match
                    | Kind::Deletion
                    | Kind::Skip
                    | Kind::SequenceMatch
                    | Kind::SequenceMismatch
            )
        })
        .map(|op| op.len() as i64)
        .sum()
}

/// Reference span of the mate alignment, from the mate CIGAR (`MC` tag), if present.
/// Reference span of a CIGAR in text form (as found in the `MC` tag).
fn mate_cigar_span(mate_cigar: &[u8]) -> io::Result<i64> {
    let invalid = || io::Error::new(io::ErrorKind::InvalidData, "invalid mate CIGAR");

    let mut span = 0i64;
    let mut len: Option<i64> = None;
    for &b in mate_cigar {
        match b {
            b'0'..=b'9' => {
                let digit = i64::from(b - b'0');
                len = Some(
                    len.unwrap_or(0)
                        .checked_mul(10)
                        .and_then(|n| n.checked_add(digit))
                        .ok_or_else(invalid)?,
                );
            }
            b'M' | b'D' | b'N' | b'=' | b'X' => span += len.take().ok_or_else(invalid)?,
            b'I' | b'S' | b'H' | b'P' => {
                len.take().ok_or_else(invalid)?;
            }
            _ => return Err(invalid()),
        }
    }

    if len.is_some() {
        return Err(invalid());
    }
    Ok(span)
}

/// Port of htsjdk `SamPairUtil.getPairOrientation` (htsjdk 5.0.0, used by Picard 3.5).
///
/// The record must be paired and both it and its mate must be mapped.
///
/// `cigar` is the record CIGAR and `mate_cigar` the value of its `MC` tag, if any.
pub(crate) fn pair_orientation(
    record: &dyn Record,
    cigar: &[Op],
    mate_cigar: Option<&[u8]>,
) -> io::Result<PairOrientation> {
    let flags = record.flags()?;
    let is_reverse = flags.is_reverse_complemented();

    if is_reverse == flags.is_mate_reverse_complemented() {
        return Ok(PairOrientation::Tandem);
    }

    let positive_strand_five_prime = if is_reverse {
        record
            .mate_alignment_start()
            .ok_or_else(|| missing("mate alignment start"))??
            .get() as i64
    } else {
        record
            .alignment_start()
            .ok_or_else(|| missing("alignment start"))??
            .get() as i64
    };

    let negative_strand_five_prime = if is_reverse {
        // Read's 5' position, derived from its CIGAR
        let start = record
            .alignment_start()
            .ok_or_else(|| missing("alignment start"))??
            .get() as i64;
        let span = reference_span(cigar);
        if span == 0 { start } else { start + span - 1 }
    } else {
        // Mate's 5' position: from the mate CIGAR (MC tag) when available,
        // otherwise derived from TLEN (htsjdk's CoordMath.getEnd)
        match mate_cigar.map(mate_cigar_span).transpose()? {
            Some(span) => {
                record
                    .mate_alignment_start()
                    .ok_or_else(|| missing("mate alignment start"))??
                    .get() as i64
                    + span
                    - 1
            }
            None => {
                record
                    .alignment_start()
                    .ok_or_else(|| missing("alignment start"))??
                    .get() as i64
                    + i64::from(record.template_length()?)
                    - 1
            }
        }
    };

    // Picard 3.5 (htsjdk) considers overlapping 5' ends as FR
    Ok(
        if positive_strand_five_prime <= negative_strand_five_prime {
            PairOrientation::FR
        } else {
            PairOrientation::RF
        },
    )
}

/// Parameters controlling the insert size metrics, with Picard's defaults.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct InsertSizeParams {
    /// Histogram is trimmed at `median + deviations * MAD` to compute mean and SD.
    pub deviations: f64,
    /// Orientations with less than this fraction of the pairs are not reported.
    pub minimum_pct: f64,
    /// Whether to include reads marked as duplicates.
    pub include_duplicates: bool,
}

impl Default for InsertSizeParams {
    fn default() -> Self {
        Self {
            deviations: 10.0,
            // Picard's MINIMUM_PCT is a float
            minimum_pct: f64::from(0.05_f32),
            include_duplicates: false,
        }
    }
}

#[derive(Debug, PartialEq, Clone, Default)]
pub struct InsertSizeStats {
    params: InsertSizeParams,
    histograms: BTreeMap<PairOrientation, Histogram>,
    header: Arc<Header>,
}

#[derive(Debug, Serialize, PartialEq)]
struct InsertSizeMetricsJson {
    #[serde(rename = "MEDIAN_INSERT_SIZE")]
    median_insert_size: f64,
    #[serde(rename = "MODE_INSERT_SIZE")]
    mode_insert_size: u64,
    #[serde(rename = "MEDIAN_ABSOLUTE_DEVIATION")]
    median_absolute_deviation: f64,
    #[serde(rename = "MIN_INSERT_SIZE")]
    min_insert_size: u64,
    #[serde(rename = "MAX_INSERT_SIZE")]
    max_insert_size: u64,
    #[serde(rename = "MEAN_INSERT_SIZE")]
    mean_insert_size: f64,
    #[serde(rename = "STANDARD_DEVIATION")]
    standard_deviation: f64,
    #[serde(rename = "READ_PAIRS")]
    read_pairs: u64,
    #[serde(rename = "PAIR_ORIENTATION")]
    pair_orientation: PairOrientation,
    #[serde(rename = "WIDTH_OF_10_PERCENT")]
    width_of_10_percent: u64,
    #[serde(rename = "WIDTH_OF_20_PERCENT")]
    width_of_20_percent: u64,
    #[serde(rename = "WIDTH_OF_30_PERCENT")]
    width_of_30_percent: u64,
    #[serde(rename = "WIDTH_OF_40_PERCENT")]
    width_of_40_percent: u64,
    #[serde(rename = "WIDTH_OF_50_PERCENT")]
    width_of_50_percent: u64,
    #[serde(rename = "WIDTH_OF_60_PERCENT")]
    width_of_60_percent: u64,
    #[serde(rename = "WIDTH_OF_70_PERCENT")]
    width_of_70_percent: u64,
    #[serde(rename = "WIDTH_OF_80_PERCENT")]
    width_of_80_percent: u64,
    #[serde(rename = "WIDTH_OF_90_PERCENT")]
    width_of_90_percent: u64,
    #[serde(rename = "WIDTH_OF_95_PERCENT")]
    width_of_95_percent: u64,
    #[serde(rename = "WIDTH_OF_99_PERCENT")]
    width_of_99_percent: u64,
}

#[derive(Debug, Serialize, PartialEq)]
struct InsertSizeJson {
    #[serde(rename = "METRICS")]
    metrics: Vec<InsertSizeMetricsJson>,
    /// Trimmed histograms of the reported orientations, as Picard outputs them.
    #[serde(rename = "HISTOGRAM")]
    histogram: BTreeMap<PairOrientation, Histogram>,
}

const WIDTH_FRACTIONS: [f64; 11] = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99];

/// Width of the windows centered on the median covering each fraction of `WIDTH_FRACTIONS`.
///
/// Faithful port of Picard's loop, including its handling of non-integer medians.
fn widths_around_median(histogram: &Histogram) -> [u64; 11] {
    let mut widths = [0u64; 11];
    let (Some(min), Some(max)) = (histogram.min(), histogram.max()) else {
        return widths;
    };
    let total = histogram.count() as f64;
    let median = histogram.median();

    let mut covered = 0u64;
    let mut low = median;
    let mut high = median;

    while low >= min as f64 - 1.0 || high <= max as f64 + 1.0 {
        if low >= 0.0 {
            covered += histogram.get(low as u64);
        }
        if low != high {
            covered += histogram.get(high as u64);
        }

        let percent_covered = covered as f64 / total;
        let distance = (high - low) as u64 + 1;
        for (width, &fraction) in widths.iter_mut().zip(&WIDTH_FRACTIONS) {
            if percent_covered >= fraction && *width == 0 {
                *width = distance;
            }
        }

        // Once the widest window is known nothing can change anymore (Picard keeps
        // looping up to the maximum insert size, which can be very large)
        if widths[widths.len() - 1] != 0 {
            break;
        }

        low -= 1.0;
        high += 1.0;
    }

    widths
}

impl InsertSizeStats {
    pub fn new(params: InsertSizeParams, header: Arc<Header>) -> Self {
        Self {
            params,
            histograms: BTreeMap::new(),
            header,
        }
    }

    fn summarize(&self) -> InsertSizeJson {
        let total_inserts: u64 = self.histograms.values().map(Histogram::count).sum();
        if total_inserts == 0 {
            return InsertSizeJson {
                metrics: Vec::new(),
                histogram: BTreeMap::new(),
            };
        }
        let mut metrics = Vec::new();
        let mut histograms = BTreeMap::new();

        // Picard always keeps the three orientations, even when empty
        let empty = Histogram::default();
        for orientation in [
            PairOrientation::FR,
            PairOrientation::RF,
            PairOrientation::Tandem,
        ] {
            let histogram = self.histograms.get(&orientation).unwrap_or(&empty);
            let total = histogram.count();
            if (total as f64) < total_inserts as f64 * self.params.minimum_pct {
                continue;
            }

            let median = histogram.median();
            let mad = histogram.median_absolute_deviation();
            let w = widths_around_median(histogram);

            let mut trimmed = histogram.clone();
            trimmed.trim_by_width((median + self.params.deviations * mad) as u64);

            metrics.push(InsertSizeMetricsJson {
                median_insert_size: median,
                mode_insert_size: histogram.mode().unwrap_or(0),
                median_absolute_deviation: mad,
                min_insert_size: histogram.min().unwrap_or(0),
                max_insert_size: histogram.max().unwrap_or(0),
                mean_insert_size: trimmed.mean(),
                standard_deviation: trimmed.standard_deviation(),
                read_pairs: total,
                pair_orientation: orientation,
                width_of_10_percent: w[0],
                width_of_20_percent: w[1],
                width_of_30_percent: w[2],
                width_of_40_percent: w[3],
                width_of_50_percent: w[4],
                width_of_60_percent: w[5],
                width_of_70_percent: w[6],
                width_of_80_percent: w[7],
                width_of_90_percent: w[8],
                width_of_95_percent: w[9],
                width_of_99_percent: w[10],
            });
            histograms.insert(orientation, trimmed);
        }

        InsertSizeJson {
            metrics,
            histogram: histograms,
        }
    }
}

impl Statistic for InsertSizeStats {
    fn needs(&self) -> Needs {
        Needs {
            cigar: true,
            ..Default::default()
        }
    }

    fn add_view(&mut self, view: &RecordView<'_>) -> Result<(), AppError> {
        let record = view.record;
        let flags = view.flags;

        // Same filters as Picard: only the second read of each mapped pair is counted
        if !flags.is_segmented()
            || flags.is_unmapped()
            || flags.is_mate_unmapped()
            || flags.is_first_segment()
            || flags.is_secondary()
            || flags.is_supplementary()
            || (flags.is_duplicate() && !self.params.include_duplicates)
        {
            return Ok(());
        }

        let template_length = record.template_length()?;
        if template_length == 0 {
            return Ok(());
        }

        // Both reads must be on the same reference sequence
        let reference_id = record.reference_sequence_id(&self.header).transpose()?;
        let mate_reference_id = record
            .mate_reference_sequence_id(&self.header)
            .transpose()?;
        if reference_id != mate_reference_id {
            return Ok(());
        }

        let [mate_cigar] = view.tags([Tag::MATE_CIGAR]);
        let mate_cigar = mate_cigar.as_ref().and_then(TagValue::as_bytes);
        let orientation = pair_orientation(record, view.cigar, mate_cigar)?;
        self.histograms
            .entry(orientation)
            .or_default()
            .increment(u64::from(template_length.unsigned_abs()));

        Ok(())
    }

    fn as_json(&self) -> Result<serde_json::Value, AppError> {
        Ok(serde_json::to_value(self.summarize())?)
    }

    fn kind(&self) -> StatisticKind {
        StatisticKind::InsertSize
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn add_assign_to_statistic(&mut self, other: &dyn Statistic) {
        if let Some(other_concrete) = other.as_any().downcast_ref::<Self>() {
            *self += other_concrete;
        }
    }
}

impl AddAssign<&Self> for InsertSizeStats {
    fn add_assign(&mut self, rhs: &Self) {
        for (orientation, histogram) in &rhs.histograms {
            *self.histograms.entry(*orientation).or_default() += histogram;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles::core::Position;
    use noodles::sam::alignment::RecordBuf;
    use noodles::sam::alignment::record::Flags;
    use noodles::sam::alignment::record::cigar::Op;
    use noodles::sam::alignment::record::cigar::op::Kind;

    const R2: Flags = Flags::SEGMENTED.union(Flags::LAST_SEGMENT);

    /// A 100M second-of-pair record.
    fn pair_record(flags: Flags, start: usize, mate_start: usize, tlen: i32) -> RecordBuf {
        RecordBuf::builder()
            .set_flags(flags)
            .set_alignment_start(Position::new(start).unwrap())
            .set_mate_alignment_start(Position::new(mate_start).unwrap())
            .set_cigar([Op::new(Kind::Match, 100)].into_iter().collect())
            .set_template_length(tlen)
            .build()
    }

    #[test]
    fn test_pair_orientation() {
        // Forward read at 100, mate reverse ending at 399: FR
        let fr = pair_record(R2 | Flags::MATE_REVERSE_COMPLEMENTED, 100, 300, 300);
        assert_eq!(
            pair_orientation(&fr, fr.cigar().as_ref(), None).unwrap(),
            PairOrientation::FR
        );

        // Reverse read at 300-399, mate forward at 100: FR
        let fr_rev = pair_record(R2 | Flags::REVERSE_COMPLEMENTED, 300, 100, -300);
        assert_eq!(
            pair_orientation(&fr_rev, fr_rev.cigar().as_ref(), None).unwrap(),
            PairOrientation::FR
        );

        // Forward read at 300, mate reverse at 100-199: RF
        let rf = pair_record(R2 | Flags::MATE_REVERSE_COMPLEMENTED, 300, 100, -200);
        assert_eq!(
            pair_orientation(&rf, rf.cigar().as_ref(), None).unwrap(),
            PairOrientation::RF
        );

        // Both 5' ends at the same position: FR (real case: 145M with TLEN -1)
        let same_5p = pair_record(R2 | Flags::REVERSE_COMPLEMENTED, 93470443, 93470542, -1);
        assert_eq!(
            pair_orientation(&same_5p, same_5p.cigar().as_ref(), None).unwrap(),
            PairOrientation::FR
        );

        // Forward read with negative TLEN: RF
        let rf_tlen = pair_record(
            R2 | Flags::MATE_REVERSE_COMPLEMENTED,
            178953621,
            178953534,
            -1,
        );
        assert_eq!(
            pair_orientation(&rf_tlen, rf_tlen.cigar().as_ref(), None).unwrap(),
            PairOrientation::RF
        );

        // Same strand: TANDEM
        let tandem = pair_record(R2, 100, 300, 300);
        assert_eq!(
            pair_orientation(&tandem, tandem.cigar().as_ref(), None).unwrap(),
            PairOrientation::Tandem
        );
    }

    #[test]
    fn test_pair_orientation_uses_mate_cigar() {
        // Forward read at 100, mate reverse at 300. A (bogus) negative TLEN would
        // make the TLEN fallback return RF, but the MC tag gives the mate's 5' end
        let mut record = pair_record(R2 | Flags::MATE_REVERSE_COMPLEMENTED, 100, 300, -50);
        assert_eq!(
            pair_orientation(&record, record.cigar().as_ref(), None).unwrap(),
            PairOrientation::RF
        );

        assert_eq!(
            pair_orientation(&record, record.cigar().as_ref(), Some(b"50M")).unwrap(),
            PairOrientation::FR
        );

        // The MC tag is read from the record by the statistic
        let mut stats = InsertSizeStats::default();
        stats.add_record(&record).unwrap();
        assert!(stats.histograms.contains_key(&PairOrientation::RF));
        record.data_mut().insert(
            Tag::MATE_CIGAR,
            noodles::sam::alignment::record_buf::data::field::Value::from("50M"),
        );
        stats.add_record(&record).unwrap();
        assert!(stats.histograms.contains_key(&PairOrientation::FR));
        assert_eq!(mate_cigar_span(b"50M").unwrap(), 50);
        assert_eq!(mate_cigar_span(b"5S10M2I3M4D1N2=1X6H").unwrap(), 21);
        assert_eq!(mate_cigar_span(b"").unwrap(), 0);
        assert!(mate_cigar_span(b"10").is_err());
        assert!(mate_cigar_span(b"M").is_err());
        assert!(mate_cigar_span(b"10Q").is_err());
    }

    #[test]
    fn test_zero_min_pct_reports_all_orientations() {
        let mut stats = InsertSizeStats::new(
            InsertSizeParams {
                minimum_pct: 0.0,
                ..Default::default()
            },
            Arc::default(),
        );
        let fr = R2 | Flags::MATE_REVERSE_COMPLEMENTED;
        stats.add_record(&pair_record(fr, 100, 300, 300)).unwrap();

        let summary = stats.summarize();
        let orientations: Vec<_> = summary.metrics.iter().map(|m| m.pair_orientation).collect();
        assert_eq!(
            orientations,
            vec![
                PairOrientation::FR,
                PairOrientation::RF,
                PairOrientation::Tandem
            ]
        );
        assert_eq!(summary.metrics[1].read_pairs, 0);
        assert_eq!(summary.metrics[1].mean_insert_size, 0.0);
    }

    #[test]
    fn test_filters() {
        let mut stats = InsertSizeStats::default();
        let fr = R2 | Flags::MATE_REVERSE_COMPLEMENTED;

        // Counted
        stats.add_record(&pair_record(fr, 100, 300, 300)).unwrap();
        // First of pair: skipped
        let r1 = Flags::SEGMENTED | Flags::FIRST_SEGMENT | Flags::MATE_REVERSE_COMPLEMENTED;
        stats.add_record(&pair_record(r1, 100, 300, 300)).unwrap();
        // Duplicate: skipped by default
        stats
            .add_record(&pair_record(fr | Flags::DUPLICATE, 100, 300, 300))
            .unwrap();
        // Unmapped mate, secondary, supplementary: skipped
        for extra in [Flags::MATE_UNMAPPED, Flags::SECONDARY, Flags::SUPPLEMENTARY] {
            stats
                .add_record(&pair_record(fr | extra, 100, 300, 300))
                .unwrap();
        }
        // Zero template length: skipped
        stats.add_record(&pair_record(fr, 100, 300, 0)).unwrap();

        assert_eq!(stats.histograms.len(), 1);
        assert_eq!(stats.histograms[&PairOrientation::FR].count(), 1);
        assert_eq!(stats.histograms[&PairOrientation::FR].get(300), 1);
    }

    #[test]
    fn test_mate_on_other_reference_is_skipped() {
        let mut stats = InsertSizeStats::default();
        let mut record = pair_record(R2 | Flags::MATE_REVERSE_COMPLEMENTED, 100, 300, 300);
        *record.reference_sequence_id_mut() = Some(0);
        *record.mate_reference_sequence_id_mut() = Some(1);
        stats.add_record(&record).unwrap();
        assert!(stats.histograms.is_empty());

        *record.mate_reference_sequence_id_mut() = Some(0);
        stats.add_record(&record).unwrap();
        assert_eq!(stats.histograms[&PairOrientation::FR].count(), 1);
    }

    #[test]
    fn test_include_duplicates() {
        let mut stats = InsertSizeStats::new(
            InsertSizeParams {
                include_duplicates: true,
                ..Default::default()
            },
            Arc::default(),
        );
        let fr = R2 | Flags::MATE_REVERSE_COMPLEMENTED | Flags::DUPLICATE;
        stats.add_record(&pair_record(fr, 100, 300, 300)).unwrap();
        assert_eq!(stats.histograms[&PairOrientation::FR].count(), 1);
    }

    #[test]
    fn test_widths_around_median() {
        let mut h = Histogram::default();
        for v in 1..=10 {
            h.increment(v * 10);
        }
        h.increment(50);
        // 11 values; median = 50 (2 counts, 18% of total)
        let w = widths_around_median(&h);
        assert_eq!(w[0], 1);
        assert_eq!(w[1], 21); // 40..60 -> 4 counts, 36%
        assert_eq!(w[10], 101);
    }

    #[test]
    fn test_summarize() {
        let mut stats = InsertSizeStats::default();
        let fr = R2 | Flags::MATE_REVERSE_COMPLEMENTED;
        for tlen in [290, 300, 300, 310, 5000] {
            stats.add_record(&pair_record(fr, 100, 300, tlen)).unwrap();
        }
        // A single RF pair (< 5% of 21 pairs once more FR are added) is not reported
        for _ in 0..15 {
            stats.add_record(&pair_record(fr, 100, 300, 300)).unwrap();
        }
        let rf = R2 | Flags::MATE_REVERSE_COMPLEMENTED;
        stats.add_record(&pair_record(rf, 300, 100, -200)).unwrap();

        let summary = stats.summarize();
        assert_eq!(summary.metrics.len(), 1);
        let m = &summary.metrics[0];
        assert_eq!(m.pair_orientation, PairOrientation::FR);
        assert_eq!(m.read_pairs, 20);
        assert_eq!(m.median_insert_size, 300.0);
        assert_eq!(m.mode_insert_size, 300);
        assert_eq!(m.median_absolute_deviation, 0.0);
        assert_eq!(m.min_insert_size, 290);
        assert_eq!(m.max_insert_size, 5000);
        // MAD is 0, so the histogram is trimmed at the median
        assert_eq!(m.mean_insert_size, (290.0 + 300.0 * 17.0) / 18.0);
        assert!(!summary.histogram.contains_key(&PairOrientation::RF));
        assert_eq!(summary.histogram[&PairOrientation::FR].max(), Some(300));
    }

    #[test]
    fn test_add_assign() {
        let fr = R2 | Flags::MATE_REVERSE_COMPLEMENTED;
        let mut a = InsertSizeStats::default();
        a.add_record(&pair_record(fr, 100, 300, 300)).unwrap();
        let mut b = InsertSizeStats::default();
        b.add_record(&pair_record(fr, 100, 300, 300)).unwrap();
        b.add_record(&pair_record(R2, 100, 300, 300)).unwrap();

        a.add_assign_to_statistic(&b);

        assert_eq!(a.histograms[&PairOrientation::FR].get(300), 2);
        assert_eq!(a.histograms[&PairOrientation::Tandem].get(300), 1);
    }
}
