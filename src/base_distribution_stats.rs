//! Base distribution by cycle, equivalent to Picard `CollectBaseDistributionByCycle`.

use crate::constants::StatisticKind;
use crate::error::AppError;
use crate::statistic::Statistic;
use noodles::sam::alignment::Record;
use serde::Serialize;
use std::ops::AddAssign;

/// Number of base categories tracked: A, C, G, T and N (anything else).
const N_BASES: usize = 5;

/// Base counts for each cycle, indexed by the 0-based cycle.
pub type CycleCounts = Vec<[u64; N_BASES]>;

/// Map a base to its category index (A, C, G, T, N/other).
fn base_index(base: u8) -> usize {
    match base {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// Add `rhs` into `lhs`, growing `lhs` if needed.
fn add_cycle_counts(lhs: &mut CycleCounts, rhs: &CycleCounts) {
    if lhs.len() < rhs.len() {
        lhs.resize(rhs.len(), [0; N_BASES]);
    }
    for (l, r) in lhs.iter_mut().zip(rhs) {
        for (lb, rb) in l.iter_mut().zip(r) {
            *lb += rb;
        }
    }
}

/// Count the bases of a record per sequencing cycle.
///
/// As Picard does, bases are counted as stored in the record (no complement),
/// but the cycle is reversed for reads aligned to the negative strand.
pub(crate) fn count_bases_by_cycle(counts: &mut CycleCounts, record: &dyn Record, reverse: bool) {
    let sequence = record.sequence();
    let length = sequence.len();

    if counts.len() < length {
        counts.resize(length, [0; N_BASES]);
    }

    for (i, base) in sequence.iter().enumerate() {
        let cycle = if reverse { length - 1 - i } else { i };
        counts[cycle][base_index(base)] += 1;
    }
}

#[derive(Debug, PartialEq, Clone, Default)]
pub struct BaseDistributionByCycleStats {
    first_end: CycleCounts,
    second_end: CycleCounts,
}

#[derive(Debug, Serialize, PartialEq)]
struct BaseDistributionByCycleJson {
    #[serde(rename = "READ_END")]
    read_end: u8,

    #[serde(rename = "CYCLE")]
    cycle: usize,

    #[serde(rename = "PCT_A")]
    pct_a: f64,

    #[serde(rename = "PCT_C")]
    pct_c: f64,

    #[serde(rename = "PCT_G")]
    pct_g: f64,

    #[serde(rename = "PCT_T")]
    pct_t: f64,

    #[serde(rename = "PCT_N")]
    pct_n: f64,
}

impl BaseDistributionByCycleJson {
    /// Build a row, or `None` if no base was observed in that cycle.
    fn new(read_end: u8, cycle: usize, counts: &[u64; N_BASES]) -> Option<Self> {
        let total: u64 = counts.iter().sum();
        if total == 0 {
            return None;
        }
        let pct = |i: usize| 100.0 * counts[i] as f64 / total as f64;

        Some(Self {
            read_end,
            cycle,
            pct_a: pct(0),
            pct_c: pct(1),
            pct_g: pct(2),
            pct_t: pct(3),
            pct_n: pct(4),
        })
    }
}

impl BaseDistributionByCycleStats {
    fn rows(&self) -> Vec<BaseDistributionByCycleJson> {
        // Second end cycles are numbered after the last first end cycle, as Picard does
        let first_end_cycles = self.first_end.len();

        let first = self
            .first_end
            .iter()
            .enumerate()
            .filter_map(|(i, counts)| BaseDistributionByCycleJson::new(1, i + 1, counts));

        let second = self
            .second_end
            .iter()
            .enumerate()
            .filter_map(|(i, counts)| {
                BaseDistributionByCycleJson::new(2, first_end_cycles + i + 1, counts)
            });

        first.chain(second).collect()
    }
}

impl Statistic for BaseDistributionByCycleStats {
    fn add_record(&mut self, record: &dyn Record) -> Result<(), AppError> {
        let flags = record.flags()?;

        if flags.is_secondary() || flags.is_supplementary() {
            return Ok(());
        }

        // As Picard: paired reads with the second of pair flag (regardless of the first one)
        let counts = if flags.is_segmented() && flags.is_last_segment() {
            &mut self.second_end
        } else {
            &mut self.first_end
        };

        count_bases_by_cycle(counts, record, flags.is_reverse_complemented());

        Ok(())
    }

    fn as_json(&self) -> Result<serde_json::Value, AppError> {
        Ok(serde_json::to_value(self.rows())?)
    }

    fn kind(&self) -> StatisticKind {
        StatisticKind::BaseDistributionByCycle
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

impl AddAssign<&Self> for BaseDistributionByCycleStats {
    fn add_assign(&mut self, rhs: &Self) {
        add_cycle_counts(&mut self.first_end, &rhs.first_end);
        add_cycle_counts(&mut self.second_end, &rhs.second_end);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles::sam::alignment::RecordBuf;
    use noodles::sam::alignment::record::Flags;
    use noodles::sam::alignment::record_buf::Sequence;

    fn record(flags: Flags, seq: &[u8]) -> RecordBuf {
        RecordBuf::builder()
            .set_flags(flags)
            .set_sequence(Sequence::from(seq.to_vec()))
            .build()
    }

    #[test]
    fn test_base_index() {
        assert_eq!(base_index(b'A'), 0);
        assert_eq!(base_index(b'c'), 1);
        assert_eq!(base_index(b'G'), 2);
        assert_eq!(base_index(b't'), 3);
        assert_eq!(base_index(b'N'), 4);
        assert_eq!(base_index(b'R'), 4);
    }

    #[test]
    fn test_forward_read() {
        let mut stats = BaseDistributionByCycleStats::default();
        stats.add_record(&record(Flags::empty(), b"ACGTN")).unwrap();

        assert_eq!(
            stats.first_end,
            vec![
                [1, 0, 0, 0, 0],
                [0, 1, 0, 0, 0],
                [0, 0, 1, 0, 0],
                [0, 0, 0, 1, 0],
                [0, 0, 0, 0, 1]
            ]
        );
        assert!(stats.second_end.is_empty());
    }

    #[test]
    fn test_reverse_read_reverses_cycles_without_complement() {
        let mut stats = BaseDistributionByCycleStats::default();
        stats
            .add_record(&record(Flags::REVERSE_COMPLEMENTED, b"AAC"))
            .unwrap();

        assert_eq!(
            stats.first_end,
            vec![[0, 1, 0, 0, 0], [1, 0, 0, 0, 0], [1, 0, 0, 0, 0]]
        );
    }

    #[test]
    fn test_second_end_and_skipped_records() {
        let mut stats = BaseDistributionByCycleStats::default();
        stats
            .add_record(&record(Flags::SEGMENTED | Flags::LAST_SEGMENT, b"GG"))
            .unwrap();
        stats
            .add_record(&record(Flags::SEGMENTED | Flags::FIRST_SEGMENT, b"T"))
            .unwrap();
        // Both first and last segment flags: counted as second end, as Picard does
        stats
            .add_record(&record(
                Flags::SEGMENTED | Flags::FIRST_SEGMENT | Flags::LAST_SEGMENT,
                b"CC",
            ))
            .unwrap();
        stats
            .add_record(&record(Flags::SECONDARY, b"AAAA"))
            .unwrap();
        stats
            .add_record(&record(Flags::SUPPLEMENTARY, b"AAAA"))
            .unwrap();

        assert_eq!(stats.first_end, vec![[0, 0, 0, 1, 0]]);
        assert_eq!(stats.second_end, vec![[0, 1, 1, 0, 0], [0, 1, 1, 0, 0]]);
    }

    #[test]
    fn test_add_assign_different_lengths() {
        let mut a = BaseDistributionByCycleStats::default();
        a.add_record(&record(Flags::empty(), b"A")).unwrap();
        let mut b = BaseDistributionByCycleStats::default();
        b.add_record(&record(Flags::empty(), b"AC")).unwrap();

        a.add_assign_to_statistic(&b);

        assert_eq!(a.first_end, vec![[2, 0, 0, 0, 0], [0, 1, 0, 0, 0]]);
    }

    #[test]
    fn test_as_json() {
        let mut stats = BaseDistributionByCycleStats::default();
        stats
            .add_record(&record(Flags::SEGMENTED | Flags::FIRST_SEGMENT, b"AC"))
            .unwrap();
        stats
            .add_record(&record(Flags::SEGMENTED | Flags::FIRST_SEGMENT, b"AG"))
            .unwrap();
        stats
            .add_record(&record(Flags::SEGMENTED | Flags::LAST_SEGMENT, b"T"))
            .unwrap();

        let json = stats.as_json().unwrap();
        let rows = json.as_array().unwrap();

        assert_eq!(rows.len(), 3);
        assert_eq!(rows[0]["READ_END"], 1);
        assert_eq!(rows[0]["CYCLE"], 1);
        assert_eq!(rows[0]["PCT_A"], 100.0);
        assert_eq!(rows[1]["CYCLE"], 2);
        assert_eq!(rows[1]["PCT_C"], 50.0);
        assert_eq!(rows[1]["PCT_G"], 50.0);
        assert_eq!(rows[2]["READ_END"], 2);
        assert_eq!(rows[2]["CYCLE"], 3);
        assert_eq!(rows[2]["PCT_T"], 100.0);
    }

    #[test]
    fn test_kind() {
        assert_eq!(
            BaseDistributionByCycleStats::default().kind(),
            StatisticKind::BaseDistributionByCycle
        );
    }
}
